"""Linearized space-time dynamic stability spectrum of the coupled 1D boiling fissile channel.

Forms and solves the generalized eigenvalue problem A v = lambda M v around the washout-compensated
stationary boiling state of the 3 m core across three physical regimes:
1. ``clamped_power_density_wave``: Thermal power fixed at P = P* (neutronic feedback clamped off).
2. ``coupled_constant_exit_pressure``: N_z axial enthalpy cells + inlet mass flux G_0 + prompt
   neutron amplitude n + 6 advected delayed-neutron precursor groups C_1..C_6 under constant
   chamber exit pressure.
3. ``coupled_compressible_choked_nozzle``: Adds the chamber pressure state p_ch(t) coupled via
   simultaneous two-pass superposition of first-law pressure work (+dp_ch/dt / rho) and acoustic
   compressibility to the choked equilibrium flashing nozzle mass-flux law G_noz(p_ch, h_N).

Key physical closures enforced after cross-check:
- **Washout-compensated equilibrium base state**: Stationary operation with precursor washout rate
  w = 1 / tau_res requires static multiplication k_0 = 1 / (1 - (beta_tot - beta_eff_flow)) > 1
  (~1.00556 at u_0 = 2 m/s); the reference profile is converged directly to k_eff = k_0 so the
  nonlinear neutron balance vanishes at the linearization point.
- **Exact channel-average momentum inertia**: Integrates axial momentum d/dt int_0^L G(z, t) dz
  using trapezoidal face-flux quadrature in row N_z of the mass matrix M (solving A v = lambda M v),
  alongside reporting the inlet-only inertia approximation for comparison.
- **Direct velocity sensitivity in moving-fuel FEM**: Includes both density/enthalpy feedback and
  direct mass-flux perturbation dG/rho in the advective neutronics streaming term.
"""

from __future__ import annotations

from dataclasses import replace
import json
import math

import CoolProp.CoolProp as CP
import numpy as np
from scipy.linalg import eig
from scipy.optimize import brentq

from .model import CoreSpec, NuclearData1G, solve_coupled_core, solve_hem_nozzle, solve_neutronics_fem


U235_LAMBDA_6G = np.array([0.013336, 0.032739, 0.120780, 0.302780, 0.849490, 2.853000], dtype=np.float64)
U235_ALPHA_6G = np.array([0.035008, 0.180698, 0.172510, 0.386782, 0.158575, 0.066427], dtype=np.float64)


def _eos_partials_ph(if97: CP.AbstractState, p_Pa: float, h_J_kg: float) -> tuple[float, float, float]:
    dh = 300.0
    dp = 2000.0
    if97.update(CP.HmassP_INPUTS, h_J_kg, p_Pa)
    rho0 = float(if97.rhomass())
    if97.update(CP.HmassP_INPUTS, h_J_kg + dh, p_Pa)
    rhop_h = float(if97.rhomass())
    if97.update(CP.HmassP_INPUTS, h_J_kg - dh, p_Pa)
    rhom_h = float(if97.rhomass())
    if97.update(CP.HmassP_INPUTS, h_J_kg, p_Pa + dp)
    rhop_p = float(if97.rhomass())
    if97.update(CP.HmassP_INPUTS, h_J_kg, p_Pa - dp)
    rhom_p = float(if97.rhomass())
    return rho0, (rhop_h - rhom_h) / (2.0 * dh), (rhop_p - rhom_p) / (2.0 * dp)


def _find_washout_compensated_state(spec: CoreSpec, ndata: NuclearData1G, beta_total: float):
    """Find steady power P where static k_eff compensates precursor outflow: 1 - 1/k = beta - beta_f(P)."""
    dz = spec.L_m / spec.n_cells

    def _residual(power_W: float) -> float:
        st = solve_coupled_core(spec, ndata, power_W=power_W)
        if not st.converged:
            raise RuntimeError(f"Steady core failed to converge at P={power_W:.3e} W")
        tau = float(np.sum(dz / st.u_m_s))
        w = 1.0 / tau
        beta_f = float(np.sum(beta_total * U235_ALPHA_6G * (U235_LAMBDA_6G / (U235_LAMBDA_6G + w))))
        r_req = beta_total - beta_f
        k_req = 1.0 / (1.0 - r_req)
        return st.keff - k_req

    # Bracket around [15 GW, 30 GW] for the 3 m core (or scale by area * u0)
    p_est = 1.68e6 * (1002.7 * spec.u0_m_s * spec.area_m2)
    p_star = brentq(_residual, 0.5 * p_est, 1.35 * p_est, xtol=1.0e3, rtol=1.0e-6)
    st_star = solve_coupled_core(spec, ndata, power_W=p_star)
    assert st_star.converged
    return st_star


def compute_linear_stability_spectrum(
    N_z: int = 50,
    p0_bar: float = 100.0,
    T0_K: float = 293.0,
    u0_m_s: float = 2.0,
    L_m: float = 3.0,
    D_m: float = 3.0,
    beta_total: float = 0.0065,
    K_in_values: list[float] | None = None,
) -> dict:
    """Build generalized Jacobians (A, M) around the washout-compensated state and compute eigenspectra."""
    if K_in_values is None:
        K_in_values = [0.0, 5.0, 10.0, 25.0, 50.0, 100.0, 200.0]

    ndata = NuclearData1G.kraus_table_ii()
    spec = CoreSpec(L_m=L_m, D_m=D_m, p0_bar=p0_bar, T0_K=T0_K, u0_m_s=u0_m_s, n_cells=N_z, include_radial_leakage=True)
    st = _find_washout_compensated_state(spec, ndata, beta_total=beta_total)

    if97 = CP.AbstractState("IF97", "Water")
    p0_Pa = p0_bar * 1.0e5
    if97.update(CP.PT_INPUTS, p0_Pa, T0_K)
    rho_in = float(if97.rhomass())
    h_in = float(if97.hmass())
    G0_bar = rho_in * u0_m_s
    dz = L_m / N_z

    h_bar = st.h_J_kg.copy()
    p_bar = st.p_Pa.copy()
    q_bar = st.q_vol_W_m3.copy()
    u_bar = st.u_m_s.copy()

    rho_bar = np.empty(N_z, dtype=np.float64)
    drho_dh = np.empty(N_z, dtype=np.float64)
    drho_dp = np.empty(N_z, dtype=np.float64)
    for i in range(N_z):
        rho_bar[i], drho_dh[i], drho_dp[i] = _eos_partials_ph(if97, float(p_bar[i]), float(h_bar[i]))

    L_cm = 100.0 * L_m

    def _fem_at_hpg(h_vec: np.ndarray, dp_uniform: float, G_vec: np.ndarray) -> tuple[float, np.ndarray]:
        rho_v = np.empty(N_z, dtype=np.float64)
        T_v = np.empty(N_z, dtype=np.float64)
        for idx in range(N_z):
            if97.update(CP.HmassP_INPUTS, float(h_vec[idx]), float(p_bar[idx]) + dp_uniform)
            rho_v[idx] = float(if97.rhomass())
            T_v[idx] = float(if97.T())
        Sa_corr, Sf, D_v, _ = ndata.evaluate_region(rho_v, T_v, spec.R_cm)
        u_cm_s = (G_vec / rho_v) * 100.0
        keff_v, _, phi_c = solve_neutronics_fem(L_cm, u_cm_s, Sa_corr, Sf, D_v, ndata.nu, ndata.v_cm_s)
        fiss_src = Sf * phi_c
        return 1.0 - 1.0 / keff_v, fiss_src / np.sum(fiss_src)

    G_bar_vec = np.full(N_z, G0_bar, dtype=np.float64)
    dr_dh = np.zeros(N_z, dtype=np.float64)
    dq_dh_shape = np.zeros((N_z, N_z), dtype=np.float64)
    dh_step = 500.0
    P_tot_per_cell_sum = float(np.sum(q_bar))

    for j in range(N_z):
        hp = h_bar.copy()
        hp[j] += dh_step
        rp, wp = _fem_at_hpg(hp, 0.0, G_bar_vec)
        hm = h_bar.copy()
        hm[j] -= dh_step
        rm, wm = _fem_at_hpg(hm, 0.0, G_bar_vec)
        dr_dh[j] = (rp - rm) / (2.0 * dh_step)
        dq_dh_shape[:, j] = P_tot_per_cell_sum * (wp - wm) / (2.0 * dh_step)

    rp_p, wp_p = _fem_at_hpg(h_bar, +5000.0, G_bar_vec)
    rm_p, wm_p = _fem_at_hpg(h_bar, -5000.0, G_bar_vec)
    dr_dp_ch = (rp_p - rm_p) / 10000.0
    dq_dp_shape = P_tot_per_cell_sum * (wp_p - wm_p) / 10000.0

    # Direct streaming sensitivity to uniform mass-flux shift dG:
    rp_g, wp_g = _fem_at_hpg(h_bar, 0.0, G_bar_vec + 20.0)
    rm_g, wm_g = _fem_at_hpg(h_bar, 0.0, G_bar_vec - 20.0)
    dr_dG = (rp_g - rm_g) / 40.0

    Lambda_s = 1.0 / (ndata.v_cm_s * ndata.nu * ndata.Sigma_f0_cm)
    tau_res = float(np.sum(dz / u_bar))
    lam_outflow = 1.0 / tau_res
    beta_eff_flow = float(np.sum(beta_total * U235_ALPHA_6G * (U235_LAMBDA_6G / (U235_LAMBDA_6G + lam_outflow))))

    noz0 = solve_hem_nozzle(st, A_core_m2=spec.area_m2, sound_speed_mode="hem_landau")
    A_throat_ratio = noz0.throat.A_m2 / spec.area_m2
    p_ex0 = st.outlet_p_Pa if st.outlet_p_Pa > 0 else float(p_bar[-1])
    h_ex0 = st.outlet_h_J_kg if st.outlet_h_J_kg > 0 else float(h_bar[-1])

    noz_pp = solve_hem_nozzle(replace(st, outlet_p_Pa=p_ex0 + 5000.0, outlet_h_J_kg=h_ex0), A_core_m2=spec.area_m2, sound_speed_mode="hem_landau")
    noz_pm = solve_hem_nozzle(replace(st, outlet_p_Pa=p_ex0 - 5000.0, outlet_h_J_kg=h_ex0), A_core_m2=spec.area_m2, sound_speed_mode="hem_landau")
    dGnoz_dp = A_throat_ratio * (noz_pp.throat.rho_kg_m3 * noz_pp.throat.u_m_s - noz_pm.throat.rho_kg_m3 * noz_pm.throat.u_m_s) / 10000.0

    noz_hp = solve_hem_nozzle(replace(st, outlet_p_Pa=p_ex0, outlet_h_J_kg=h_ex0 + 2000.0), A_core_m2=spec.area_m2, sound_speed_mode="hem_landau")
    noz_hm = solve_hem_nozzle(replace(st, outlet_p_Pa=p_ex0, outlet_h_J_kg=h_ex0 - 2000.0), A_core_m2=spec.area_m2, sound_speed_mode="hem_landau")
    dGnoz_dhN = A_throat_ratio * (noz_hp.throat.rho_kg_m3 * noz_hp.throat.u_m_s - noz_hm.throat.rho_kg_m3 * noz_hm.throat.u_m_s) / 4000.0

    def _run_mode(mode: str, K_in: float) -> dict:
        if mode == "clamped_power_density_wave":
            dim = N_z + 1
        elif mode == "coupled_constant_exit_pressure":
            dim = N_z + 8
        elif mode == "coupled_compressible_choked_nozzle":
            dim = N_z + 9
        else:
            raise ValueError(mode)

        def _rhs_and_gavg(x: np.ndarray) -> tuple[np.ndarray, float]:
            dh = x[:N_z]
            dG0 = x[N_z]
            dn = 0.0 if mode == "clamped_power_density_wave" else x[N_z + 1]
            dC = np.zeros(6) if mode == "clamped_power_density_wave" else x[N_z + 2 : N_z + 8]
            dp_ch = x[N_z + 8] if mode == "coupled_compressible_choked_nozzle" else 0.0

            # Outgoing face enthalpies reconstructed from cell centers (staggered FVM: h_face[i] = h_center[i] + 0.5*dq*dz/G0):
            # Using consistent upwind face difference (h_out_i - h_in_i)/dz where steady dq_bar = G0_bar * (h_out - h_in)/dz:
            h0_dot = np.empty(N_z, dtype=np.float64)
            dG0_vec = np.empty(N_z, dtype=np.float64)
            dG_prev = dG0
            for i in range(N_z):
                dh_im1 = 0.0 if i == 0 else dh[i - 1]
                if mode == "clamped_power_density_wave":
                    dq_i = 0.0
                else:
                    dq_i = q_bar[i] * dn + float(np.dot(dq_dh_shape[i, :], dh)) + dq_dp_shape[i] * dp_ch
                # Steady enthalpy gradient in cell i is identically q_bar[i] / G0_bar!
                adv_pert = dG_prev * (q_bar[i] / G0_bar) + G0_bar * (dh[i] - dh_im1) / dz
                h0_dot[i] = (dq_i - adv_pert) / rho_bar[i]
                dG0_vec[i] = dG_prev - dz * drho_dh[i] * h0_dot[i]
                dG_prev = dG0_vec[i]

            if mode == "coupled_compressible_choked_nozzle":
                h1_dot = np.empty(N_z, dtype=np.float64)
                dG1_vec = np.empty(N_z, dtype=np.float64)
                dG1_prev = 0.0
                for i in range(N_z):
                    adv_1 = dG1_prev * (q_bar[i] / G0_bar)
                    h1_dot[i] = (1.0 - adv_1) / rho_bar[i]
                    dG1_vec[i] = dG1_prev - dz * (drho_dh[i] * h1_dot[i] + drho_dp[i])
                    dG1_prev = dG1_vec[i]

                if abs(dG1_vec[-1]) < 1.0e-12:
                    raise RuntimeError(f"Singular exit acoustic response dG1[-1]={dG1_vec[-1]}")
                dG_noz = dGnoz_dp * dp_ch + dGnoz_dhN * dh[-1]
                dp_ch_dot = (dG_noz - dG0_vec[-1]) / dG1_vec[-1]
                dh_dot = h0_dot + dp_ch_dot * h1_dot
                dG = dG0_vec + dp_ch_dot * dG1_vec
            else:
                dp_ch_dot = 0.0
                dh_dot = h0_dot
                dG = dG0_vec

            # Trapezoidal channel-average mass flux <dG> = (0.5*dG0 + sum_{0..N_z-2} dG[i] + 0.5*dG[-1]) / N_z
            g_avg = (0.5 * dG0 + float(np.sum(dG[:-1])) + 0.5 * dG[-1]) / N_z

            ddp_in = K_in * (G0_bar / rho_in) * dG0
            rho_N = rho_bar[-1]
            drho_N = drho_dh[-1] * dh[-1] + drho_dp[-1] * dp_ch
            ddp_accel = (2.0 * G0_bar / rho_N) * dG[-1] - (G0_bar**2 / rho_N**2) * drho_N - (2.0 * G0_bar / rho_in) * dG0
            ddp_fric = 0.0
            for i in range(N_z):
                f_coef = 0.015 * dz / (2.0 * D_m)
                g_mid = 0.5 * ((dG0 if i == 0 else dG[i - 1]) + dG[i])
                drho_i = drho_dh[i] * dh[i] + drho_dp[i] * dp_ch
                ddp_fric += f_coef * ((2.0 * G0_bar / rho_bar[i]) * g_mid - (G0_bar**2 / rho_bar[i] ** 2) * drho_i)

            mom_rhs_over_L = -(ddp_in + ddp_accel + ddp_fric + dp_ch) / L_m

            if mode == "clamped_power_density_wave":
                out = np.empty(dim, dtype=np.float64)
                out[:N_z] = dh_dot
                out[N_z] = mom_rhs_over_L
                return out, g_avg

            dr_pert = float(np.dot(dr_dh, dh)) + dr_dp_ch * dp_ch + dr_dG * g_avg
            dn_dot = (dr_pert / Lambda_s) - (beta_eff_flow / Lambda_s) * dn + float(np.sum(U235_LAMBDA_6G * dC))

            # Exact differentiated transit-time washout perturbation dw = w^2 * sum_i (dz / u_i) * (du_i / u_i)
            du_over_u = np.empty(N_z, dtype=np.float64)
            for i in range(N_z):
                g_mid = 0.5 * ((dG0 if i == 0 else dG[i - 1]) + dG[i])
                drho_i = drho_dh[i] * dh[i] + drho_dp[i] * dp_ch
                du_over_u[i] = (g_mid / G0_bar) - (drho_i / rho_bar[i])
            dw = (lam_outflow**2) * float(np.sum((dz / u_bar) * du_over_u))

            dC_dot = np.empty(6, dtype=np.float64)
            for m in range(6):
                beta_m = beta_total * U235_ALPHA_6G[m]
                C_m_bar = beta_m / ((U235_LAMBDA_6G[m] + lam_outflow) * Lambda_s)
                dC_dot[m] = (beta_m / Lambda_s) * dn - (U235_LAMBDA_6G[m] + lam_outflow) * dC[m] - C_m_bar * dw

            out = np.empty(dim, dtype=np.float64)
            out[:N_z] = dh_dot
            out[N_z] = mom_rhs_over_L
            out[N_z + 1] = dn_dot
            out[N_z + 2 : N_z + 8] = dC_dot
            if mode == "coupled_compressible_choked_nozzle":
                out[N_z + 8] = dp_ch_dot
            return out, g_avg

        A_mat = np.zeros((dim, dim), dtype=np.float64)
        g_row = np.zeros(dim, dtype=np.float64)
        for col in range(dim):
            e_vec = np.zeros(dim, dtype=np.float64)
            scale_c = 100.0 if col < N_z else (100.0 if col == N_z + 8 else 1.0e-4)
            e_vec[col] = scale_c
            rp, gp = _rhs_and_gavg(e_vec)
            rm, gm = _rhs_and_gavg(-e_vec)
            A_mat[:, col] = (rp - rm) / (2.0 * scale_c)
            g_row[col] = (gp - gm) / (2.0 * scale_c)

        # Generalized mass matrix M where row N_z enforces d<G>/dt = mom_rhs_over_L:
        M_mat = np.eye(dim, dtype=np.float64)
        M_mat[N_z, :] = g_row

        evals_trap, _ = eig(A_mat, M_mat)
        evals_inlet, _ = eig(A_mat)  # Comparison with inlet-only inertia L * dG0/dt

        finite_trap = evals_trap[np.isfinite(evals_trap) & (np.abs(evals_trap) < 1.0e7)]
        order = np.argsort(-np.real(finite_trap))
        dom = finite_trap[order[:4]]
        osc_candidates = [ev for ev in finite_trap if abs(np.imag(ev)) > 0.05 and np.real(ev) > -25.0]
        osc_candidates.sort(key=lambda z: -np.real(z))
        top_osc = osc_candidates[0] if osc_candidates else None

        max_re = float(np.max(np.real(finite_trap)))
        max_re_inlet = float(np.max(np.real(evals_inlet)))
        return {
            "K_in": K_in,
            "dp_inlet_orifice_bar": K_in * (0.5 * rho_in * u0_m_s**2) * 1.0e-5,
            "stable": bool(max_re < 0.0),
            "max_growth_rate_s_inv": max_re,
            "inlet_inertia_approx_max_growth_s_inv": max_re_inlet,
            "dominant_oscillatory_re_s_inv": float(np.real(top_osc)) if top_osc is not None else None,
            "dominant_oscillatory_freq_Hz": float(abs(np.imag(top_osc)) / (2.0 * math.pi)) if top_osc is not None else None,
            "top_eigenvalues": [{"re": float(np.real(z)), "im": float(np.imag(z))} for z in dom],
        }

    sweeps = {}
    for m_name in ["clamped_power_density_wave", "coupled_constant_exit_pressure", "coupled_compressible_choked_nozzle"]:
        sweeps[m_name] = [_run_mode(m_name, K_in) for K_in in K_in_values]

    return {
        "steady_reference": {
            "N_z": N_z,
            "keff_static_compensated": st.keff,
            "E_dep_MJ_kg": st.E_dep_MJ_kg,
            "power_GW": st.power_W * 1.0e-9,
            "Lambda_prompt_s": Lambda_s,
            "tau_residence_s": tau_res,
            "beta_static": beta_total,
            "beta_eff_flow": beta_eff_flow,
            "dr_dp_chamber_pcm_per_bar": dr_dp_ch * 1.0e5 * 1.0e5,
            "dGnoz_dp_s_m": dGnoz_dp,
            "dGnoz_dhN_kg_m2_s_per_J_kg": dGnoz_dhN,
        },
        "mode_sweeps": sweeps,
    }
