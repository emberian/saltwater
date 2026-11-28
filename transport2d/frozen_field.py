"""2D axisymmetric continuous-energy Monte Carlo on frozen 1D thermal-hydraulic profiles.

Addresses the second static calculation in START.md:
- Maps the 100-region axial density, pressure, temperature, and vapor-quality profile from
  the 1D boiling solution into a 2D axisymmetric (r, z) cylindrical OpenMC model.
- Tallies 2D (r, z) recoverable fission site energy (kappa-fission) and two-group scalar flux
  on an equal-area radial ring x 100-slice cylindrical mesh.
- Compares:
  1. Bare vacuum boundaries with two-phase bound/vapor hydrogen partitioning (direct 2D
     transport test of Cambridge's 1D diffusion result);
  2. Upstream B4C-coated storage pipe bundle boundary at z < 0;
  3. External radial reflectors (30 cm BeO, 30 cm D2O) at 300 K;
  4. Exact Zivi two-phase slip holdup (S = (rho_L / rho_V)^(1/3)) conserving water and
     non-volatile uranium salt mass fluxes separately;
  5. Low-capture UO2F2 salt substitution in both 3 m and compact (R = 35 cm) cores.
"""

from __future__ import annotations

import json
import math
import os
import shutil
from pathlib import Path

import CoolProp.CoolProp as CP
import numpy as np
import openmc

from .density_sweep import make_reflector_material, make_salt_solution, make_two_phase_salt_material


def make_b4c_inlet_mixture(temp_K: float = 293.6) -> openmc.Material:
    """Homogenized B4C-coated feed-tube bundle upstream of z = 0 (35 vol% B4C + 65 vol% solution)."""
    b4c = openmc.Material(name="B4C_wall")
    b4c.set_density("g/cm3", 2.52)
    b4c.add_nuclide("B10", 4.0 * 0.199, "ao")
    b4c.add_nuclide("B11", 4.0 * 0.801, "ao")
    b4c.add_element("C", 1.0, "ao")
    b4c.temperature = temp_K

    # Omit S(alpha, beta) on ingredient prior to mix_materials (OpenMC v0.16 requirement), then attach to mix
    sol = make_salt_solution(
        1.00272,
        temp_K=temp_K,
        salt="UBr4",
        mol_salt=0.02,
        enrichment_wt=0.20,
        use_sab=False,
    )
    mix = openmc.Material.mix_materials([b4c, sol], [0.35, 0.65], "vo", name="B4C_feed_bundle")
    mix.add_s_alpha_beta("c_H_in_H2O")
    mix.temperature = temp_K
    return mix


def _sat_water_densities_g_cm3(if97_state: CP.AbstractState, p_bar: float) -> tuple[float, float]:
    """Return saturated liquid and vapor water densities [g/cm^3] at pressure p_bar."""
    p_Pa = min(220.0e5, max(0.05e5, p_bar * 1.0e5))
    if97_state.update(CP.PQ_INPUTS, p_Pa, 0.0)
    rho_L = float(if97_state.rhomass()) * 1.0e-3
    if97_state.update(CP.PQ_INPUTS, p_Pa, 1.0)
    rho_V = float(if97_state.rhomass()) * 1.0e-3
    return rho_L, rho_V


def run_frozen_2d_case(
    work_dir: Path,
    profile: dict,
    R_cm: float = 150.0,
    L_cm: float = 300.0,
    salt: str = "UBr4",
    liquid_density_scale: float = 1.0,
    reflector_kind: str | None = None,
    reflector_thick_cm: float = 30.0,
    include_b4c_inlet: bool = False,
    two_phase_slip_zivi: bool = False,
    n_radial_rings: int = 15,
    particles: int = 12000,
    batches: int = 110,
    inactive: int = 25,
    threads: int = 20,
) -> dict:
    """Build and run 2D axisymmetric continuous-energy OpenMC on a 100-zone axial profile."""
    rho_1d = np.array(profile["rho_kg_m3"], dtype=np.float64) * 1.0e-3  # g/cm^3
    T_1d = np.array(profile["T_K"], dtype=np.float64)
    x_st_1d = np.array(profile["x_steam"], dtype=np.float64)
    p_bar_1d = np.array(profile.get("p_bar", np.full_like(rho_1d, 100.0)), dtype=np.float64)
    N_z = len(rho_1d)
    dz_cm = L_cm / N_z

    if97 = CP.AbstractState("IF97", "Water")
    mats = []
    zone_materials = []
    zone_rho_used = []
    zone_u_molarity = []

    for i in range(N_z):
        rho_val = float(rho_1d[i]) * liquid_density_scale
        T_val = float(np.clip(T_1d[i], 293.6, 2400.0))
        x_val = float(x_st_1d[i])
        p_val = float(p_bar_1d[i])

        if 1.0e-6 < x_val < 0.999999 and p_val < 220.64:
            rho_L, rho_V = _sat_water_densities_g_cm3(if97, p_val)
            slip = ((rho_L * liquid_density_scale) / rho_V) ** (1.0 / 3.0) if two_phase_slip_zivi else 1.0
            m_zone, st = make_two_phase_salt_material(
                rho_liq_water_g_cm3=rho_L,
                rho_vap_water_g_cm3=rho_V,
                x_water_vap=x_val,
                temp_K=T_val,
                salt=salt,
                mol_salt=0.02,
                enrichment_wt=0.20,
                liquid_density_scale=liquid_density_scale,
                slip_ratio=slip,
                use_sab=True,
            )
            zone_rho_used.append(st["rho_mix_g_cm3"])
            zone_u_molarity.append(st["c_salt_mol_cm3"] * 1000.0)
        else:
            is_liq = (x_val <= 1.0e-6) and (T_val < 647.1)
            m_zone = make_salt_solution(
                rho_val if is_liq else float(rho_1d[i]),
                temp_K=T_val,
                salt=salt,
                mol_salt=0.02,
                enrichment_wt=0.20,
                use_sab=is_liq,
            )
            zone_rho_used.append(rho_val if is_liq else float(rho_1d[i]))
            zone_u_molarity.append(0.0)

        mats.append(m_zone)
        zone_materials.append(m_zone)

    z_planes = [openmc.ZPlane(z0=i * dz_cm) for i in range(N_z + 1)]
    if not include_b4c_inlet:
        z_planes[0].boundary_type = "vacuum"
    z_planes[-1].boundary_type = "vacuum"

    r_core = openmc.ZCylinder(r=R_cm, boundary_type="vacuum" if reflector_kind is None else "transmission")
    cells = []
    for i in range(N_z):
        cells.append(openmc.Cell(fill=zone_materials[i], region=-r_core & +z_planes[i] & -z_planes[i + 1]))

    r_outer_bound = r_core
    if reflector_kind is not None:
        r_ref = openmc.ZCylinder(r=R_cm + reflector_thick_cm, boundary_type="vacuum")
        ref_mat = make_reflector_material(reflector_kind, temp_K=300.0)
        mats.append(ref_mat)
        cells.append(openmc.Cell(fill=ref_mat, region=+r_core & -r_ref & +z_planes[0] & -z_planes[-1]))
        r_outer_bound = r_ref

    b4c_cell = None
    if include_b4c_inlet:
        z_inlet = openmc.ZPlane(z0=-20.0, boundary_type="vacuum")
        b4c_mat = make_b4c_inlet_mixture(temp_K=293.6)
        mats.append(b4c_mat)
        b4c_cell = openmc.Cell(fill=b4c_mat, region=-r_outer_bound & +z_inlet & -z_planes[0])
        cells.append(b4c_cell)

    geom = openmc.Geometry(cells)

    # 2D axisymmetric cylindrical mesh tally: equal-area radial rings x N_z axial bins
    r_grid = [R_cm * math.sqrt(k / n_radial_rings) for k in range(n_radial_rings + 1)]
    z_grid = [i * dz_cm for i in range(N_z + 1)]
    cyl_mesh = openmc.CylindricalMesh(r_grid=r_grid, z_grid=z_grid, phi_grid=[0.0, 2.0 * math.pi])

    tallies = openmc.Tallies()
    t_rz = openmc.Tally(name="rz_fission_and_flux")
    t_rz.filters = [openmc.MeshFilter(cyl_mesh), openmc.EnergyFilter([0.0, 0.625, 20.0e6])]
    t_rz.scores = ["flux", "fission", "kappa-fission"]
    tallies.append(t_rz)

    if b4c_cell is not None:
        t_b4c = openmc.Tally(name="b4c_inlet_tally")
        t_b4c.filters = [openmc.CellFilter([b4c_cell])]
        t_b4c.scores = ["absorption", "fission", "kappa-fission"]
        tallies.append(t_b4c)

    settings = openmc.Settings()
    settings.batches = batches
    settings.inactive = inactive
    settings.particles = particles
    settings.temperature = {"method": "interpolation"}
    settings.source = openmc.IndependentSource(
        space=openmc.stats.CylindricalIndependent(
            r=openmc.stats.PowerLaw(0.0, 0.85 * R_cm, 1.0),
            phi=openmc.stats.Uniform(0.0, 2.0 * math.pi),
            z=openmc.stats.Uniform(2.0, min(80.0, 0.5 * L_cm)),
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

    # OpenMC CylindricalMesh bin index = ir + n_r * (iphi + 1 * iz), followed by EnergyFilter(2):
    # C-order reshape to (N_z, n_radial_rings, 2, 3) maps directly to [z, r, energy, score].
    t_arr = sp.get_tally(name="rz_fission_and_flux").mean
    raw = t_arr.reshape((N_z, n_radial_rings, 2, 3))

    kfiss_rz = raw[:, :, 0, 2] + raw[:, :, 1, 2]
    kfiss_z = np.sum(kfiss_rz, axis=1)
    kfiss_fast_z = np.sum(raw[:, :, 1, 2], axis=1)
    flux_th_z = np.sum(raw[:, :, 0, 0], axis=1)
    flux_fast_z = np.sum(raw[:, :, 1, 0], axis=1)

    boil_mask = x_st_1d > 1.0e-6
    has_boil = bool(np.any(boil_mask))
    first_boil_idx = int(np.argmax(boil_mask)) if has_boil else N_z
    tot_heat = float(np.sum(kfiss_z))
    # Sum strictly over cells where x_steam > 1e-6 (robust even if recondensation occurred)
    post_boil_heat_frac = float(np.sum(kfiss_z[boil_mask]) / tot_heat) if (has_boil and tot_heat > 0) else 0.0
    post_boil_epithermal_share = (
        float(np.sum(kfiss_fast_z[boil_mask]) / max(1.0e-30, np.sum(kfiss_z[boil_mask])))
        if has_boil
        else 0.0
    )

    liq_mask = ~boil_mask
    rad_profile_liq = np.mean(kfiss_rz[liq_mask, :], axis=0) if np.any(liq_mask) else np.zeros(n_radial_rings)
    rad_profile_stm = np.mean(kfiss_rz[boil_mask, :], axis=0) if has_boil else np.zeros(n_radial_rings)

    b4c_info = None
    if b4c_cell is not None:
        tb = sp.get_tally(name="b4c_inlet_tally").mean[0, 0, :]
        b4c_info = {
            "abs_per_source": float(tb[0]),
            "fiss_per_source": float(tb[1]),
            "inlet_fiss_fraction_vs_core": float(tb[2] / max(1.0e-30, tot_heat)),
        }

    return {
        "keff": float(sp.keff.nominal_value),
        "keff_std": float(sp.keff.std_dev),
        "first_boiling_region_1based": (first_boil_idx + 1) if has_boil else None,
        "post_boiling_fission_energy_fraction": post_boil_heat_frac,
        "post_boiling_fast_epithermal_fission_share": post_boil_epithermal_share,
        "peak_heating_z_m": float((int(np.argmax(kfiss_z)) + 0.5) * (dz_cm / 100.0)),
        "outlet_over_peak_heating": float(kfiss_z[-1] / max(1.0e-30, np.max(kfiss_z))),
        "radial_edge_to_center_liq": float(rad_profile_liq[-1] / max(1.0e-30, rad_profile_liq[0])) if np.max(rad_profile_liq) > 0 else 0.0,
        "radial_edge_to_center_steam": float(rad_profile_stm[-1] / max(1.0e-30, rad_profile_stm[0])) if np.max(rad_profile_stm) > 0 else 0.0,
        "outlet_rho_used_g_cm3": float(zone_rho_used[-1]),
        "b4c_inlet": b4c_info,
        "axial_heating_norm": (kfiss_z / max(1.0e-30, np.mean(kfiss_z))).tolist(),
        "axial_thermal_flux_norm": (flux_th_z / max(1.0e-30, np.max(flux_th_z))).tolist(),
        "axial_fast_flux_norm": (flux_fast_z / max(1.0e-30, np.max(flux_fast_z))).tolist(),
        "radial_heating_liq_norm": (rad_profile_liq / max(1.0e-30, np.mean(rad_profile_liq))).tolist() if np.max(rad_profile_liq) > 0 else [],
        "radial_heating_stm_norm": (rad_profile_stm / max(1.0e-30, np.mean(rad_profile_stm))).tolist() if np.max(rad_profile_stm) > 0 else [],
    }


def run_frozen_suite(profile_json: Path, out_json: Path, work_root: Path, threads: int = 20) -> dict:
    data = json.loads(profile_json.read_text())
    prof = data["selected_3m_profile"]
    sel_meta = data.get("selected_3m_core", {})
    q_1d = np.array(prof["q_vol_MW_m3"], dtype=np.float64)
    x_st = np.array(prof["x_steam"], dtype=np.float64)
    boil_mask = x_st > 1.0e-6
    has_boil = bool(np.any(boil_mask))
    boil_idx = int(np.argmax(boil_mask)) if has_boil else len(x_st)
    diff_post_boil_frac = float(np.sum(q_1d[boil_mask]) / np.sum(q_1d)) if (has_boil and np.sum(q_1d) > 0) else 0.0

    suite: dict = {
        "cambridge_1d_diffusion_baseline": {
            "keff": float(sel_meta.get("keff", 1.0)),
            "first_boiling_region_1based": (boil_idx + 1) if has_boil else None,
            "post_boiling_fission_energy_fraction": diff_post_boil_frac,
            "peak_heating_z_m": float(prof["x_m"][int(np.argmax(q_1d))]),
            "outlet_over_peak_heating": float(q_1d[-1] / np.max(q_1d)),
        },
        "cases": {},
    }

    configs = [
        ("A_bare_3m_UBr4_purewater_scale", dict(R_cm=150.0, L_cm=300.0, salt="UBr4", liquid_density_scale=1.0, reflector_kind=None)),
        ("A2_bare_3m_UBr4_physical_rho146", dict(R_cm=150.0, L_cm=300.0, salt="UBr4", liquid_density_scale=1.456, reflector_kind=None)),
        ("B_bare_3m_B4C_inlet", dict(R_cm=150.0, L_cm=300.0, salt="UBr4", liquid_density_scale=1.0, reflector_kind=None, include_b4c_inlet=True)),
        ("C_BeO30cm_3m_UBr4", dict(R_cm=150.0, L_cm=300.0, salt="UBr4", liquid_density_scale=1.0, reflector_kind="BeO", reflector_thick_cm=30.0)),
        ("C2_D2O30cm_3m_UBr4", dict(R_cm=150.0, L_cm=300.0, salt="UBr4", liquid_density_scale=1.0, reflector_kind="D2O", reflector_thick_cm=30.0)),
        ("D_BeO30cm_3m_UBr4_slip_Zivi", dict(R_cm=150.0, L_cm=300.0, salt="UBr4", liquid_density_scale=1.0, reflector_kind="BeO", reflector_thick_cm=30.0, two_phase_slip_zivi=True)),
        ("E_BeO30cm_3m_UO2F2_slip_Zivi", dict(R_cm=150.0, L_cm=300.0, salt="UO2F2", liquid_density_scale=1.294, reflector_kind="BeO", reflector_thick_cm=30.0, two_phase_slip_zivi=True)),
        ("F_compact_R35cm_BeO30cm_UO2F2_slip", dict(R_cm=35.0, L_cm=200.0, salt="UO2F2", liquid_density_scale=1.294, reflector_kind="BeO", reflector_thick_cm=30.0, two_phase_slip_zivi=True)),
    ]

    for name, kw in configs:
        suite["cases"][name] = run_frozen_2d_case(work_root / name, prof, threads=threads, **kw)
        out_json.write_text(json.dumps(suite, indent=2))

    return suite


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="Run 2D axisymmetric OpenMC on frozen 1D boiling profile.")
    ap.add_argument("--profile", type=Path, default=Path("cambridge1d_reproduction.json"))
    ap.add_argument("--work-dir", type=Path, default=Path("runs/frozen2d"))
    ap.add_argument("--out", type=Path, default=Path("runs/frozen2d_results.json"))
    ap.add_argument("--threads", type=int, default=20)
    args = ap.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    run_frozen_suite(args.profile, args.out, args.work_dir, threads=args.threads)
