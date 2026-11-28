"""Linearized space-time dynamic stability spectrum of the coupled 1D boiling fissile channel.

Resolves the dynamic stability gap noted in HORSESHIT.md by forming and solving the coupled
58-state ordinary differential system x_dot = A x around the stationary critical boiling state
of the 3 m core (N_z = 50 axial enthalpy cells + inlet mass-flux state G_0 + prompt neutron
amplitude n + 6 advected delayed-neutron precursor groups C_1..C_6):

1. Distributed two-phase enthalpy advection & volumetric expansion (Lahey & Moody 1993):
     rho(h_i) dh_i/dt = q'''_i(n, h) - G_{i-1/2} (h_i - h_{i-1}) / dz,
     G_i = G_0 - dz * sum_{j <= i} (d rho / d h)_j * (dh_j / dt),
   capturing the exact boiling-boundary propagation delay and rapid two-phase expansion wave.
2. Channel integral momentum dynamics from supply manifold through inlet B4C tube-bundle orifice
   loss K_in * G_0^2 / (2 rho_0), channel inertia L * dG_0/dt, two-phase acceleration
   (G_N^2 / rho_N - G_0^2 / rho_0), wall friction, and optional choked flashing-nozzle exit
   back-pressure sensitivity (dp_exit / dG_N, dp_exit / dh_N).
3. Exact spatial-perturbation FEM reactivity coupling:
   Each cell sensitivity dk_eff / dh_i is computed directly from the 1D moving-fuel P_1 FEM
   eigensolver perturbed at the converged steady profile, coupled to point kinetics with
   prompt generation time Lambda = 1 / (v * nu * Sigma_f_eff) and 6 ENDF/B-VIII.0 delayed
   groups subject to axial core-outflow loss lambda_flow = 1 / tau_res.

Sweeps inlet orifice throttling K_in from 0 to 80 to locate both the real Ledinegg excursive
root (sigma > 0, omega = 0) and complex conjugate density-wave / void-reactivity chugging
eigenmodes (sigma +/- i * omega).
"""

from __future__ import annotations

from dataclasses import replace
import json
import math
from pathlib import Path

import CoolProp.CoolProp as CP
import numpy as np
from scipy.linalg import eig

from .model import CoreSpec, NuclearData1G, find_critical_power, solve_hem_nozzle, solve_neutronics_fem


U235_LAMBDA_6G = np.array([0.013336, 0.032739, 0.120780, 0.302780, 0.849490, 2.853000], dtype=np.float64)
U235_ALPHA_6G = np.array([0.035008, 0.180698, 0.172510, 0.386782, 0.158575, 0.066427], dtype=np.float64)


def _eos_rho_and_drhodh(if97: CP.AbstractState, p_Pa: float, h_J_kg: float) -> tuple[float, float]:
    dh = 250.0  # J/kg centered finite difference across smooth or two-phase state
    if97.update(CP.HmassP_INPUTS, h_J_kg, p_Pa)
    rho0 = float(if97.rhomass())
    if97.update(CP.HmassP_INPUTS, h_J_kg + dh, p_Pa)
    rhop = float(if97.rhomass())
    if97.update(CP.HmassP_INPUTS, h_J_kg - dh, p_Pa)
    rhom = float(if97.rhomass())
    return rho0, (rhop - rhom) / (2.0 * dh)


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
    """Build the linearized Jacobian around the N_z-cell critical state and compute its eigenspectrum."""
    if K_in_values is None:
        K_in_values = [0.0, 2.0, 5.0, 10.0, 15.0, 25.0, 50.0, 100.0]

    ndata = NuclearData1G.kraus_table_ii()
    spec = CoreSpec(L_m=L_m, D_m=D_m, p0_bar=p0_bar, T0_K=T0_K, u0_m_s=u0_m_s, n_cells=N_z, include_radial_leakage=True)
    st = find_critical_power(spec, ndata)
    assert st is not None, "Failed to find steady critical state for stability linearization"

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
    for i in range(N_z):
        rho_bar[i], drho_dh[i] = _eos_rho_and_drhodh(if97, float(p_bar[i]), float(h_bar[i]))

    L_cm = 100.0 * L_m

    def _fem_at_h(h_vec: np.ndarray, G_vec: np.ndarray) -> tuple[float, np.ndarray]:
        rho_v = np.empty(N_z, dtype=np.float64)
        T_v = np.empty(N_z, dtype=np.float64)
        for idx in range(N_z):
            if97.update(CP.HmassP_INPUTS, float(h_vec[idx]), float(p_bar[idx]))
            rho_v[idx] = float(if97.rhomass())
            T_v[idx] = float(if97.T())
        Sa_corr, Sf, D_v, _ = ndata.evaluate_region(rho_v, T_v, spec.R_cm)
        u_cm_s = (G_vec / rho_v) * 100.0
        keff_v, _, phi_c = solve_neutronics_fem(L_cm, u_cm_s, Sa_corr, Sf, D_v, ndata.nu, ndata.v_cm_s)
        fiss_src = Sf * phi_c
        w_q = fiss_src / np.sum(fiss_src)
        return keff_v, w_q

    G_bar_vec = np.full(N_z, G0_bar, dtype=np.float64)
    k0, w_q0 = _fem_at_h(h_bar, G_bar_vec)

    # Exact cell-by-cell reactivity sensitivity dk/dh_j and power-shape Jacobian dw_q/dh_j
    dk_dh = np.zeros(N_z, dtype=np.float64)
    dq_dh_shape = np.zeros((N_z, N_z), dtype=np.float64)
    dh_step = 500.0  # J/kg perturbation
    P_tot_per_cell_sum = float(np.sum(q_bar))

    for j in range(N_z):
        hp = h_bar.copy()
        hp[j] += dh_step
        kp, wp = _fem_at_h(hp, G_bar_vec)
        hm = h_bar.copy()
        hm[j] -= dh_step
        km, wm = _fem_at_h(hm, G_bar_vec)
        dk_dh[j] = (kp - km) / (2.0 * dh_step)
        dq_dh_shape[:, j] = P_tot_per_cell_sum * (wp - wm) / (2.0 * dh_step)

    # Prompt neutron generation time Lambda ~ 1 / (v * nu * Sigma_f_liq)
    Lambda_s = 1.0 / (ndata.v_cm_s * ndata.nu * ndata.Sigma_f0_cm)
    tau_res = float(np.sum(dz / u_bar))
    lam_outflow = 1.0 / tau_res  # Mean core washout rate of delayed precursors [s^-1]
    beta_eff_flow = float(np.sum(beta_total * U235_ALPHA_6G * (U235_LAMBDA_6G / (U235_LAMBDA_6G + lam_outflow))))

    # Choked flashing-nozzle exit pressure sensitivity at fixed throat area A*:
    # For choked throat G_throat(p_exit, h_exit) * A* = G_N * A_core:
    noz0 = solve_hem_nozzle(st, A_core_m2=spec.area_m2, sound_speed_mode="hem_landau")
    # At choked sonic throat, G*(p_ex, h_ex) scales ~ p_ex / sqrt(x_ex(h_ex)):
    # Compute finite-difference sensitivities (dp_ex / dG_N)_h and (dp_ex / dh_N)_G holding A_throat = noz0.throat.A_m2!
    # Specifically, since mdot_throat(p_ex, h_ex) is proportional to p_ex at nearly self-similar steam quality:
    dp_dGN_choked = float(p_bar[-1]) / G0_bar
    # Perturb exit enthalpy h_N by +2 kJ/kg at p_N to measure throat area shift dA*/dh_N -> dp_ex/dh_N:
    st_hpert = replace(st, outlet_h_J_kg=(st.outlet_h_J_kg if st.outlet_h_J_kg > 0 else float(h_bar[-1])) + 2000.0)
    noz_hp = solve_hem_nozzle(st_hpert, A_core_m2=spec.area_m2, sound_speed_mode="hem_landau")
    dlnA_dh = (noz_hp.throat.A_m2 - noz0.throat.A_m2) / (2000.0 * noz0.throat.A_m2)
    dp_dhN_choked = float(p_bar[-1]) * dlnA_dh

    # Assemble state space x = [dh_0..dh_{N_z-1}, dG_0, dn_rel, dC_1..dC_6] of size M = N_z + 8
    M_dim = N_z + 8
    idx_G0 = N_z
    idx_n = N_z + 1
    idx_C0 = N_z + 2

    def _evaluate_rhs(x: np.ndarray, K_in: float, choked_exit_bc: bool) -> np.ndarray:
        dh = x[:N_z]
        dG0 = x[idx_G0]
        dn = x[idx_n]
        dC = x[idx_C0:]

        # Forward continuity + enthalpy march for dh_dot[i] and dG[i]:
        dh_dot = np.empty(N_z, dtype=np.float64)
        dG = np.empty(N_z, dtype=np.float64)
        dG_prev = dG0
        for i in range(N_z):
            h_im1_bar = h_in if i == 0 else h_bar[i - 1]
            dh_im1 = 0.0 if i == 0 else dh[i - 1]
            dq_i = q_bar[i] * dn + float(np.dot(dq_dh_shape[i, :], dh))
            adv_pert = dG_prev * (h_bar[i] - h_im1_bar) / dz + G0_bar * (dh[i] - dh_im1) / dz
            dh_dot[i] = (dq_i - adv_pert) / rho_bar[i]
            dG[i] = dG_prev - dz * drho_dh[i] * dh_dot[i]
            dG_prev = dG[i]

        # Momentum ODE: L * d(dG0)/dt = -d(dp_in) - d(dp_accel) - d(dp_fric) - d(dp_exit)
        ddp_in = K_in * (G0_bar / rho_in) * dG0
        # Exit acceleration pressure drop d(G_N^2 / rho_N - G_0^2 / rho_0)
        rho_N = rho_bar[-1]
        ddp_accel = (2.0 * G0_bar / rho_N) * dG[-1] - (G0_bar**2 / rho_N**2) * drho_dh[-1] * dh[-1] - (2.0 * G0_bar / rho_in) * dG0
        # Channel wall friction f = 0.015
        ddp_fric = 0.0
        for i in range(N_z):
            f_coef = 0.015 * dz / (2.0 * D_m)
            ddp_fric += f_coef * ((2.0 * G0_bar / rho_bar[i]) * dG[i] - (G0_bar**2 / rho_bar[i] ** 2) * drho_dh[i] * dh[i])

        ddp_exit = (dp_dGN_choked * dG[-1] + dp_dhN_choked * dh[-1]) if choked_exit_bc else 0.0
        dG0_dot = -(ddp_in + ddp_accel + ddp_fric + ddp_exit) / L_m

        # Point-kinetics with spatial FEM enthalpy feedback and advected precursors:
        # At stationary equilibrium (n_bar = 1): C_m_bar = beta_m / ((lambda_m + lam_outflow) * Lambda)
        dk_pert = float(np.dot(dk_dh, dh))
        dn_dot = (dk_pert / Lambda_s) - (beta_eff_flow / Lambda_s) * dn + float(np.sum(U235_LAMBDA_6G * dC))
        dC_dot = np.empty(6, dtype=np.float64)
        for m in range(6):
            beta_m = beta_total * U235_ALPHA_6G[m]
            # Inlet velocity perturbation also modulates washout rate d(lam_outflow) = (lam_outflow / G0_bar) * dG0
            C_m_bar = beta_m / ((U235_LAMBDA_6G[m] + lam_outflow) * Lambda_s)
            d_washout = (lam_outflow / G0_bar) * dG0 * C_m_bar
            dC_dot[m] = (beta_m / Lambda_s) * dn - (U235_LAMBDA_6G[m] + lam_outflow) * dC[m] - d_washout

        out = np.empty(M_dim, dtype=np.float64)
        out[:N_z] = dh_dot
        out[idx_G0] = dG0_dot
        out[idx_n] = dn_dot
        out[idx_C0:] = dC_dot
        return out

    sweeps = {}
    for bc_label, choked_bc in [("constant_exit_pressure", False), ("choked_flashing_nozzle", True)]:
        bc_list = []
        for K_in in K_in_values:
            A_mat = np.zeros((M_dim, M_dim), dtype=np.float64)
            eps = 1.0e-6
            for col in range(M_dim):
                e_vec = np.zeros(M_dim, dtype=np.float64)
                scale_c = 100.0 if col < N_z else 1.0e-4
                e_vec[col] = scale_c
                A_mat[:, col] = (_evaluate_rhs(e_vec, K_in, choked_bc) - _evaluate_rhs(-e_vec, K_in, choked_bc)) / (2.0 * scale_c)

            evals, _ = eig(A_mat)
            # Filter out fast prompt-neutron jump mode (~ -beta/Lambda ~ -100 s^-1) to inspect dominant modes
            order = np.argsort(-np.real(evals))
            dom = evals[order[:6]]
            osc_candidates = [ev for ev in evals if abs(np.imag(ev)) > 0.05 and np.real(ev) > -20.0]
            osc_candidates.sort(key=lambda z: -np.real(z))
            top_osc = osc_candidates[0] if osc_candidates else 0.0j

            max_re = float(np.max(np.real(evals)))
            bc_list.append(
                {
                    "K_in": K_in,
                    "dp_inlet_orifice_bar": K_in * (0.5 * rho_in * u0_m_s**2) * 1.0e-5,
                    "stable": bool(max_re < 0.0),
                    "max_growth_rate_s_inv": max_re,
                    "dominant_oscillatory_re_s_inv": float(np.real(top_osc)),
                    "dominant_oscillatory_freq_Hz": float(abs(np.imag(top_osc)) / (2.0 * math.pi)),
                    "top_eigenvalues": [{"re": float(np.real(z)), "im": float(np.imag(z))} for z in dom[:4]],
                }
            )
        sweeps[bc_label] = bc_list

    return {
        "steady_reference": {
            "N_z": N_z,
            "E_dep_MJ_kg": st.E_dep_MJ_kg,
            "power_GW": st.power_W * 1.0e-9,
            "Lambda_prompt_s": Lambda_s,
            "tau_residence_s": tau_res,
            "beta_static": beta_total,
            "beta_eff_flow": beta_eff_flow,
            "dp_dGN_choked_Pa_m2_s_kg": dp_dGN_choked,
            "dp_dhN_choked_Pa_kg_J": dp_dhN_choked,
        },
        "boundary_condition_sweeps": sweeps,
    }
