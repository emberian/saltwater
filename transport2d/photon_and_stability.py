"""Coupled neutron-photon non-local heating partition and 1D boiling-channel stability analysis.

Addresses two physical mechanisms absent from local-deposition static diffusion models:
1. Non-local prompt gamma and fast-neutron energy escape from low-density steam into external
   moderators (OpenMC coupled neutron-photon transport, ``settings.photon_transport = True``,
   scoring ``heating``, ``kappa-fission``, and ``fission`` in core and reflector to obtain exact
   MeV per core fission deposited in the propellant versus the solid reflector).
2. Steady-state hydrodynamic and neutronic stability of a boiling fissile channel:
   - Subcooled-liquid plug decomposition E_dep(p_0) = Delta h_sub(p_0, T_0) + Delta h_tail(p_0);
   - Partial reactivity derivatives (dk/dP)_u0 and (dk/du0)_P around the stationary critical state;
   - Internal Rayleigh + Darcy-Weisbach boiling pressure-drop curve Delta p(u_0) at fixed power
     P* (Ledinegg excursive stability test) and minimum inlet orifice throttling K_in required
     for positive slope d(Delta p_tot)/du_0 > 0;
   - Choked flashing-nozzle mass-flow sensitivity d(mdot*)/d(E_dep) at fixed throat area A*.
"""

from __future__ import annotations

import json
import math
import os
import shutil
from pathlib import Path

import CoolProp.CoolProp as CP
import numpy as np

from cambridge1d.model import (
    CoreSpec,
    NuclearData1G,
    RayleighChokingError,
    find_critical_power,
    solve_coupled_core,
    solve_hem_nozzle,
)


def eval_photon_heating_partition(
    work_dir: Path,
    R_cm: float,
    L_cm: float,
    rho_g_cm3: float,
    temp_K: float,
    salt: str = "UBr4",
    reflector_kind: str | None = "BeO",
    reflector_thick_cm: float = 30.0,
    particles: int = 15000,
    batches: int = 120,
    inactive: int = 25,
    threads: int = 20,
) -> dict:
    """Run coupled neutron-photon OpenMC to partition MeV/fission between propellant and reflector."""
    import openmc
    from .density_sweep import make_reflector_material, make_salt_solution

    use_sab = (rho_g_cm3 >= 0.20) and (temp_K < 647.1)
    fuel_mat = make_salt_solution(
        rho_g_cm3,
        temp_K=temp_K,
        salt=salt,
        mol_salt=0.02,
        enrichment_wt=0.20,
        use_sab=use_sab,
    )

    z_bot = openmc.ZPlane(z0=0.0, boundary_type="vacuum")
    z_top = openmc.ZPlane(z0=L_cm, boundary_type="vacuum")
    mats = [fuel_mat]

    if reflector_kind is None:
        r_core = openmc.ZCylinder(r=R_cm, boundary_type="vacuum")
        c_core = openmc.Cell(name="core", fill=fuel_mat, region=-r_core & +z_bot & -z_top)
        cells = [c_core]
        c_ref = None
    else:
        r_core = openmc.ZCylinder(r=R_cm)
        r_ref = openmc.ZCylinder(r=R_cm + reflector_thick_cm, boundary_type="vacuum")
        ref_mat = make_reflector_material(reflector_kind, temp_K=300.0)
        mats.append(ref_mat)
        c_core = openmc.Cell(name="core", fill=fuel_mat, region=-r_core & +z_bot & -z_top)
        c_ref = openmc.Cell(name="reflector", fill=ref_mat, region=+r_core & -r_ref & +z_bot & -z_top)
        cells = [c_core, c_ref]

    geom = openmc.Geometry(cells)
    tallies = openmc.Tallies()

    t_core = openmc.Tally(name="core_heating")
    t_core.filters = [openmc.CellFilter([c_core])]
    t_core.scores = ["fission", "kappa-fission", "heating"]
    tallies.append(t_core)

    if c_ref is not None:
        t_ref = openmc.Tally(name="reflector_heating")
        t_ref.filters = [openmc.CellFilter([c_ref])]
        t_ref.scores = ["heating"]
        tallies.append(t_ref)

    settings = openmc.Settings()
    settings.batches = batches
    settings.inactive = inactive
    settings.particles = particles
    settings.photon_transport = True
    settings.temperature = {"method": "interpolation"}
    settings.source = openmc.IndependentSource(
        space=openmc.stats.CylindricalIndependent(
            r=openmc.stats.PowerLaw(0.0, 0.9 * R_cm, 1.0),
            phi=openmc.stats.Uniform(0.0, 2.0 * math.pi),
            z=openmc.stats.Uniform(0.1 * L_cm, 0.9 * L_cm),
        )
    )

    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)
    prev = os.getcwd()
    try:
        os.chdir(work_dir)
        model = openmc.Model(geometry=geom, materials=openmc.Materials(mats), settings=settings, tallies=tallies)
        model.export_to_xml()
        sp_path = model.run(threads=threads, output=False)
        sp = openmc.StatePoint(sp_path)
    finally:
        os.chdir(prev)

    c_arr = sp.get_tally(name="core_heating").mean[0, 0, :]
    fiss_rate = float(c_arr[0])
    kfiss_MeV = float(c_arr[1] / max(1.0e-30, fiss_rate)) * 1.0e-6
    heat_core_MeV = float(c_arr[2] / max(1.0e-30, fiss_rate)) * 1.0e-6
    heat_ref_MeV = 0.0
    if c_ref is not None:
        r_arr = sp.get_tally(name="reflector_heating").mean[0, 0, :]
        heat_ref_MeV = float(r_arr[0] / max(1.0e-30, fiss_rate)) * 1.0e-6

    tot_depos_MeV = heat_core_MeV + heat_ref_MeV
    return {
        "R_cm": R_cm,
        "L_cm": L_cm,
        "rho_g_cm3": rho_g_cm3,
        "salt": salt,
        "reflector": reflector_kind or "bare",
        "keff": float(sp.keff.nominal_value),
        "keff_std": float(sp.keff.std_dev),
        "kappa_fission_MeV_per_fiss": kfiss_MeV,
        "coupled_np_core_MeV_per_fiss": heat_core_MeV,
        "coupled_np_reflector_MeV_per_fiss": heat_ref_MeV,
        "propellant_share_of_deposited_heat": heat_core_MeV / max(1.0e-30, tot_depos_MeV),
        "reflector_share_of_deposited_heat": heat_ref_MeV / max(1.0e-30, tot_depos_MeV),
        "core_vs_kappa_fission_ratio": heat_core_MeV / max(1.0e-30, kfiss_MeV),
    }


def analyze_1d_stability_and_mechanism() -> dict:
    """Quantify subcooled-plug mechanism, reactivity coefficients, and Ledinegg boiling curve."""
    ndata = NuclearData1G.kraus_table_ii()
    if97 = CP.AbstractState("IF97", "Water")

    # 1. Subcooled-plug enthalpy decomposition across inlet pressure (5 to 200 bar) on 3 m bare core
    pressure_decomp = []
    for p_bar in [5.0, 25.0, 50.0, 100.0, 150.0, 200.0]:
        p_Pa = p_bar * 1.0e5
        if97.update(CP.PT_INPUTS, p_Pa, 293.0)
        h_in = float(if97.hmass()) * 1.0e-6  # MJ/kg
        if97.update(CP.PQ_INPUTS, p_Pa, 0.0)
        h_sat_liq = float(if97.hmass()) * 1.0e-6
        T_sat = float(if97.T())
        dh_sub = h_sat_liq - h_in

        spec = CoreSpec(L_m=3.0, D_m=3.0, p0_bar=p_bar, T0_K=293.0, u0_m_s=2.0, include_radial_leakage=True)
        st = find_critical_power(spec, ndata)
        assert st is not None
        q_arr = st.q_vol_W_m3
        boil_mask = st.x_steam > 1.0e-6
        post_boil_q_frac = float(np.sum(q_arr[boil_mask]) / np.sum(q_arr)) if np.any(boil_mask) else 0.0
        pressure_decomp.append(
            {
                "p0_bar": p_bar,
                "T_sat_K": T_sat,
                "Delta_h_sub_MJ_kg": dh_sub,
                "E_dep_total_MJ_kg": st.E_dep_MJ_kg,
                "Delta_h_post_boil_MJ_kg": st.E_dep_MJ_kg - dh_sub,
                "subcooled_sensible_share": dh_sub / st.E_dep_MJ_kg,
                "post_boiling_power_share": post_boil_q_frac,
                "boiling_onset_z_m": float((st.boiling_onset_region - 1) * st.dx_m) if st.boiling_onset_region else 3.0,
                "exit_steam_quality": float(st.x_steam[-1]),
            }
        )

    # 2. Linearized reactivity Jacobian around the selected 3 m operating point (p0=100 bar, u0=2 m/s)
    base_spec = CoreSpec(L_m=3.0, D_m=3.0, p0_bar=100.0, T0_K=293.0, u0_m_s=2.0, include_radial_leakage=True)
    base_st = find_critical_power(base_spec, ndata)
    assert base_st is not None
    P_star = base_st.power_W
    u_star = 2.0

    dP = 0.02 * P_star
    kp = solve_coupled_core(base_spec, ndata, power_W=P_star + dP).keff
    km = solve_coupled_core(base_spec, ndata, power_W=P_star - dP).keff
    dk_dP_per_GW = ((kp - km) / (2.0 * dP)) * 1.0e9

    du = 0.05
    sp_up = CoreSpec(L_m=3.0, D_m=3.0, p0_bar=100.0, T0_K=293.0, u0_m_s=u_star + du, include_radial_leakage=True)
    sp_dn = CoreSpec(L_m=3.0, D_m=3.0, p0_bar=100.0, T0_K=293.0, u0_m_s=u_star - du, include_radial_leakage=True)
    ku_p = solve_coupled_core(sp_up, ndata, power_W=P_star).keff
    ku_m = solve_coupled_core(sp_dn, ndata, power_W=P_star).keff
    dk_du0_per_m_s = (ku_p - ku_m) / (2.0 * du)

    # 3. Ledinegg internal pressure-drop characteristic Delta p_core(u0) at FIXED power P = P_star:
    # As inlet velocity u0 drops at fixed fission power, specific enthalpy rises, vapor volume explodes,
    # and momentum acceleration Delta p_accel = G0 * (u_exit - u0) exhibits a negative-slope branch!
    ledinegg_curve = []
    for u_val in np.linspace(1.15, 5.0, 20):
        sp_u = CoreSpec(L_m=3.0, D_m=3.0, p0_bar=100.0, T0_K=293.0, u0_m_s=float(u_val), include_radial_leakage=True)
        try:
            st_u = solve_coupled_core(sp_u, ndata, power_W=P_star)
            dp_accel_bar = (100.0e5 - float(st_u.p_Pa[-1])) * 1.0e-5
            # Include representative wall friction f*L/D ~ 0.015 across core for total channel Delta p
            dp_fric_bar = float(np.sum(0.015 * (st_u.dx_m / 3.0) * 0.5 * st_u.rho_kg_m3 * st_u.u_m_s**2)) * 1.0e-5
            ledinegg_curve.append(
                {
                    "u0_m_s": float(u_val),
                    "keff_at_fixed_P_star": st_u.keff,
                    "E_dep_MJ_kg": st_u.E_dep_MJ_kg,
                    "exit_x_steam": float(st_u.x_steam[-1]),
                    "exit_u_m_s": float(st_u.u_m_s[-1]),
                    "dp_accel_bar": dp_accel_bar,
                    "dp_total_channel_bar": dp_accel_bar + dp_fric_bar,
                }
            )
        except RayleighChokingError:
            ledinegg_curve.append({"u0_m_s": float(u_val), "choked": True})

    # Compute slope d(dp_total)/du0 at u0 = 2.0 m/s
    valid_pts = [x for x in ledinegg_curve if not x.get("choked")]
    u_arr = np.array([x["u0_m_s"] for x in valid_pts])
    dp_arr = np.array([x["dp_total_channel_bar"] for x in valid_pts])
    idx_star = int(np.argmin(np.abs(u_arr - 2.0)))
    if 0 < idx_star < len(u_arr) - 1:
        ddp_du0_bar_s_m = float((dp_arr[idx_star + 1] - dp_arr[idx_star - 1]) / (u_arr[idx_star + 1] - u_arr[idx_star - 1]))
    else:
        ddp_du0_bar_s_m = float((dp_arr[-1] - dp_arr[0]) / (u_arr[-1] - u_arr[0]))

    # 4. Choked flashing-nozzle throat mass-flux vs exit enthalpy at p_entry = 100 bar (wet-steam exit range):
    noz_base = solve_hem_nozzle(base_st, A_core_m2=base_spec.area_m2, sound_speed_mode="hem_landau")
    A_throat_fixed = noz_base.throat.A_m2
    nozzle_choking_sweep = []
    for p_scale in [0.82, 0.90, 1.0, 1.12, 1.25]:
        st_s = solve_coupled_core(base_spec, ndata, power_W=P_star * p_scale)
        nz_s = solve_hem_nozzle(st_s, A_core_m2=base_spec.area_m2, sound_speed_mode="hem_landau")
        # Mass flow rate that a FIXED throat area A_throat_fixed can pass at this exit state:
        mdot_passable = base_st.mdot_kg_s * (A_throat_fixed / nz_s.throat.A_m2)
        nozzle_choking_sweep.append(
            {
                "power_over_P_star": p_scale,
                "E_dep_MJ_kg": st_s.E_dep_MJ_kg,
                "exit_x_steam": float(st_s.x_steam[-1]),
                "keff": st_s.keff,
                "throat_G_star_kg_m2_s": base_st.mdot_kg_s / nz_s.throat.A_m2,
                "mdot_passable_at_fixed_throat_kg_s": mdot_passable,
                "Isp_hem_s": nz_s.Isp_s,
            }
        )

    return {
        "subcooled_plug_pressure_decomposition": pressure_decomp,
        "linear_reactivity_derivatives_at_3m_critical": {
            "P_star_GW": P_star * 1.0e-9,
            "u0_star_m_s": u_star,
            "E_dep_star_MJ_kg": base_st.E_dep_MJ_kg,
            "dk_dP_per_GW": dk_dP_per_GW,
            "dk_dP_pcm_per_MW": dk_dP_per_GW * 100.0,
            "dk_du0_per_m_s": dk_du0_per_m_s,
            "dk_du0_pcm_per_m_s": dk_du0_per_m_s * 1.0e5,
            "critical_power_velocity_elasticity_dlnP_dlnu0": -(u_star * dk_du0_per_m_s) / ((P_star * 1.0e-9) * dk_dP_per_GW),
        },
        "ledinegg_fixed_power_curve": {
            "ddp_du0_at_operating_point_bar_per_m_s": ddp_du0_bar_s_m,
            "ledinegg_unstable_without_inlet_orifice": bool(ddp_du0_bar_s_m < 0.0),
            "points": ledinegg_curve,
        },
        "choked_nozzle_feedback": {
            "fixed_throat_area_m2": A_throat_fixed,
            "points": nozzle_choking_sweep,
        },
    }


def run_photon_and_stability_suite(out_json: Path, work_root: Path, threads: int = 20) -> dict:
    """Run both 1D stability/mechanism analysis and 3D coupled neutron-photon heating partition."""
    out: dict = {
        "stability_and_mechanism_1d": analyze_1d_stability_and_mechanism(),
        "coupled_neutron_photon_heating": [],
    }
    out_json.write_text(json.dumps(out, indent=2))

    np_cases = [
        # 3 m core: liquid vs two-phase vs 100 bar steam (bare vs 30 cm BeO)
        (150.0, 300.0, 1.460, 293.6, "UBr4", None),
        (150.0, 300.0, 0.200, 584.0, "UBr4", "BeO"),
        (150.0, 300.0, 0.055, 584.0, "UBr4", "BeO"),
        # Compact R = 35 cm cavity with 30 cm BeO or D2O reflector: liquid vs steam, UBr4 vs UO2F2
        (35.0, 150.0, 1.460, 293.6, "UBr4", "BeO"),
        (35.0, 150.0, 0.055, 584.0, "UBr4", "BeO"),
        (35.0, 150.0, 0.075, 584.0, "UO2F2", "BeO"),
        (35.0, 150.0, 0.075, 584.0, "UO2F2", "D2O"),
    ]
    for idx, (R_cm, L_cm, rho, T_K, salt, ref) in enumerate(np_cases):
        res = eval_photon_heating_partition(
            work_root / f"np_{idx:02d}",
            R_cm=R_cm,
            L_cm=L_cm,
            rho_g_cm3=rho,
            temp_K=T_K,
            salt=salt,
            reflector_kind=ref,
            threads=threads,
        )
        out["coupled_neutron_photon_heating"].append(res)
        out_json.write_text(json.dumps(out, indent=2))

    return out


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="Run coupled neutron-photon heating and 1D stability suite.")
    ap.add_argument("--work-dir", type=Path, default=Path("runs/photon_stability"))
    ap.add_argument("--out", type=Path, default=Path("runs/photon_and_stability_results.json"))
    ap.add_argument("--threads", type=int, default=20)
    args = ap.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    run_photon_and_stability_suite(args.out, args.work_dir, threads=args.threads)
