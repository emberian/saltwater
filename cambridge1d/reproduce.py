"""Reproduce every published test case and table in Kraus, Read, and Shwageraus (NETS 2024)."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from .model import (
    CoreSpec,
    NuclearData1G,
    find_critical_power,
    solve_coupled_core,
    solve_hem_nozzle,
    solve_neutronics_fem,
)


def run_all_cambridge_cases() -> dict:
    ndata = NuclearData1G.kraus_table_ii()
    out: dict = {}

    # 1. Section II.B: Uncoupled 2 m slab, no radial leakage
    N = 100
    Sa_un = np.full(N, ndata.Sigma_a0_cm)
    Sf_un = np.full(N, ndata.Sigma_f0_cm)
    D_un = np.full(N, ndata.D0_cm)
    for label, u_ms, expected_k in [("case1_u66", 66.0, 1.13), ("case2_u3300", 3300.0, 0.44)]:
        keff, phi_node, _ = solve_neutronics_fem(
            L_cm=200.0,
            u_cm_s=np.full(N, u_ms * 100.0),
            Sigma_a_corr_cm=Sa_un,
            Sigma_f_cm=Sf_un,
            D_cm=D_un,
            nu=ndata.nu,
            v_cm_s=ndata.v_cm_s,
        )
        peak_x_m = float(np.argmax(phi_node) * (2.0 / N))
        out[label] = {"keff": keff, "paper_keff": expected_k, "peak_x_m": peak_x_m}

    # 2. Section III.B: Zubrin 1991 configuration (D=6.15 cm, L=65 cm, u0=66 m/s, p0=100 bar, T0=293 K)
    zub_1d = CoreSpec(L_m=0.65, D_m=0.0615, p0_bar=100.0, T0_K=293.0, u0_m_s=66.0, include_radial_leakage=False)
    zub_rad = CoreSpec(L_m=0.65, D_m=0.0615, p0_bar=100.0, T0_K=293.0, u0_m_s=66.0, include_radial_leakage=True)
    f_zub_1d = solve_coupled_core(zub_1d, ndata, power_W=0.0)
    f_zub_rad = solve_coupled_core(zub_rad, ndata, power_W=0.0)
    f_zub_1mw = solve_coupled_core(zub_rad, ndata, power_W=1.0e6)
    out["zubrin_1991"] = {
        "bare_1d": {"keff": f_zub_1d.keff, "paper_keff": 1.0261},
        "with_radial_leakage": {"keff": f_zub_rad.keff, "paper_keff": 0.0415},
        "coupled_1MW": {"keff": f_zub_1mw.keff, "paper_keff": 0.0417},
    }

    # 3. Section III.C.3 & Tables V-VI: Selected core (p0=100 bar, u0=2 m/s, L=3 m, D/L=1)
    sel_spec = CoreSpec(L_m=3.0, D_m=3.0, p0_bar=100.0, T0_K=293.0, u0_m_s=2.0, include_radial_leakage=True)
    sel_field = find_critical_power(sel_spec, ndata)
    assert sel_field is not None, "Selected 3 m core failed to find critical state!"
    noz_hem = solve_hem_nozzle(sel_field, A_core_m2=sel_spec.area_m2, sound_speed_mode="hem_landau")
    noz_wood = solve_hem_nozzle(sel_field, A_core_m2=sel_spec.area_m2, sound_speed_mode="wood_frozen")

    # Check both burnup conventions for eta (flow-rate burnup vs static-core-inventory burnup per s)
    # Wait: look at Eq. (19) of Kraus: eta = int(phi * Sigma_f dV dx?) / N_{U-235,tot}!
    # Residence time tau = int dx / u(x): N_U235_tot = A * int (rho * n_U235_per_kg) dx!
    n_u235_tot = float(np.sum(sel_field.rho_kg_m3 * ndata.u235_atoms_per_kg * sel_spec.area_m2 * sel_field.dx_m))
    fiss_per_s = sel_field.power_W / (ndata.E_fiss_MeV * 1.602176634e-13)
    tau_res = float(np.sum(sel_field.dx_m / sel_field.u_m_s))

    out["selected_3m_core"] = {
        "power_GW": sel_field.power_W * 1.0e-9,
        "keff": sel_field.keff,
        "outer_iters": sel_field.outer_iters,
        "converged": sel_field.converged,
        "mdot_kg_s": sel_field.mdot_kg_s,
        "E_dep_MJ_kg": sel_field.E_dep_MJ_kg,
        "paper_E_dep_MJ_kg": 1.67,
        "fission_yield_pct_flow": sel_field.fission_yield_pct,
        "fission_yield_pct_per_s_inventory": 100.0 * fiss_per_s / n_u235_tot,
        "residence_time_s": tau_res,
        "paper_fission_yield_pct": 0.0025,
        "boiling_onset_region": sel_field.boiling_onset_region,
        "paper_boiling_onset_region": 19,
        "flux_peak_x_m": float(sel_field.x_m[int(np.argmax(sel_field.phi_cell_cm2_s))]),
        "flux_outlet_over_peak": float(sel_field.phi_cell_cm2_s[-1] / np.max(sel_field.phi_cell_cm2_s)),
        "nozzle_hem_landau": {
            "entry": noz_hem.entry.__dict__,
            "throat": noz_hem.throat.__dict__,
            "exit": noz_hem.exit.__dict__,
            "F_thrust_MN": noz_hem.F_thrust_MN,
            "Isp_s": noz_hem.Isp_s,
        },
        "nozzle_wood_frozen": {
            "throat": noz_wood.throat.__dict__,
            "exit": noz_wood.exit.__dict__,
            "F_thrust_MN": noz_wood.F_thrust_MN,
            "Isp_s": noz_wood.Isp_s,
        },
        "paper_table_V_VI": {
            "entry": {"u_m_s": 13.4, "h_kJ_kg": 1821.2, "T_K": 584.0, "p_bar": 99.8, "A_m2": 7.1, "x_steam_pct": 31.4},
            "throat": {"u_m_s": 322.2, "h_kJ_kg": 1769.4, "T_K": 536.0, "p_bar": 49.1, "A_m2": 0.7, "x_steam_pct": 37.7},
            "exit": {"u_m_s": 796.4, "h_kJ_kg": 1504.1, "T_K": 393.8, "p_bar": 2.0, "A_m2": 7.1, "x_steam_pct": 45.3},
            "F_thrust_MN": 12.72,
            "Isp_s": 91.49,
        },
    }

    # Save frozen 1D profile of the selected 3 m core for 2D axisymmetric Monte Carlo transport!
    out["selected_3m_profile"] = {
        "x_m": sel_field.x_m.tolist(),
        "rho_kg_m3": sel_field.rho_kg_m3.tolist(),
        "T_K": sel_field.T_K.tolist(),
        "x_steam": sel_field.x_steam.tolist(),
        "u_m_s": sel_field.u_m_s.tolist(),
        "p_bar": (sel_field.p_Pa * 1.0e-5).tolist(),
        "h_kJ_kg": (sel_field.h_J_kg * 1.0e-3).tolist(),
        "phi_cell_cm2_s": sel_field.phi_cell_cm2_s.tolist(),
        "q_vol_MW_m3": (sel_field.q_vol_W_m3 * 1.0e-6).tolist(),
    }

    # 4. Section III.C.2: Parametric study around reference core (p0=100 bar, L=2 m, D/L=1, u0=1 m/s)
    sweeps: dict = {}
    for p_bar in [5.0, 25.0, 50.0, 75.0, 100.0]:
        sp = CoreSpec(L_m=2.0, D_m=2.0, p0_bar=p_bar, T0_K=293.0, u0_m_s=1.0)
        st = find_critical_power(sp, ndata)
        sweeps.setdefault("pressure_bar", []).append(
            {"p0_bar": p_bar, "E_dep_MJ_kg": st.E_dep_MJ_kg if st else None, "power_GW": st.power_W * 1e-9 if st else None}
        )
    for L_m in [1.5, 2.0, 2.5, 3.0]:
        sp = CoreSpec(L_m=L_m, D_m=L_m, p0_bar=100.0, T0_K=293.0, u0_m_s=1.0)
        st = find_critical_power(sp, ndata)
        sweeps.setdefault("length_m", []).append(
            {"L_m": L_m, "E_dep_MJ_kg": st.E_dep_MJ_kg if st else None, "power_GW": st.power_W * 1e-9 if st else None}
        )
    for dl in [0.5, 1.0, 1.5, 2.0]:
        sp = CoreSpec(L_m=2.0, D_m=2.0 * dl, p0_bar=100.0, T0_K=293.0, u0_m_s=1.0)
        st = find_critical_power(sp, ndata)
        sweeps.setdefault("D_over_L", []).append(
            {
                "D_over_L": dl,
                "E_dep_MJ_kg": st.E_dep_MJ_kg if st else None,
                "max_steam_pct": float(np.max(st.x_steam) * 100.0) if st else None,
            }
        )
    for u_ms in [0.1, 1.0, 5.0, 10.0, 20.0]:
        sp = CoreSpec(L_m=2.0, D_m=2.0, p0_bar=100.0, T0_K=293.0, u0_m_s=u_ms)
        st = find_critical_power(sp, ndata)
        sweeps.setdefault("velocity_m_s", []).append(
            {"u0_m_s": u_ms, "E_dep_MJ_kg": st.E_dep_MJ_kg if st else None, "power_GW": st.power_W * 1e-9 if st else None}
        )
    out["parametric_sweeps"] = sweeps

    # 5. Section III.D: Steam conditions at inlet (p0=100 bar, T0=623 K, u0=1 m/s, P=1 MW)
    stm_2m = solve_coupled_core(CoreSpec(L_m=2.0, D_m=2.0, p0_bar=100.0, T0_K=623.0, u0_m_s=1.0), ndata, power_W=1.0e6)
    stm_10m = solve_coupled_core(CoreSpec(L_m=10.0, D_m=10.0, p0_bar=100.0, T0_K=623.0, u0_m_s=1.0), ndata, power_W=1.0e6)
    out["steam_inlet_20pct"] = {
        "L_D_2m": {"keff": stm_2m.keff, "paper_keff": 0.0597},
        "L_D_10m": {"keff": stm_10m.keff, "paper_keff": 0.5839},
    }

    return out


if __name__ == "__main__":
    res = run_all_cambridge_cases()
    out_path = Path("cambridge1d_reproduction.json")
    out_path.write_text(json.dumps(res, indent=2))
    # Print concise summary without the 100-cell arrays
    summary = {k: v for k, v in res.items() if k != "selected_3m_profile"}
    print(json.dumps(summary, indent=2))
