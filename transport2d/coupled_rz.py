"""Coupled 2D axisymmetric (r, z) OpenMC continuous-energy transport + compressible flow solver.

Solves steady-state coupled neutronics and compressible subcritical/supercritical thermal
hydraulics on an (N_r x N_z) axisymmetric streamtube mesh, including:
- Continuous-energy ENDF/B-VIII.0 transport with temperature interpolation and phase-weighted
  bound thermal scattering S(alpha, beta) on liquid hydrogen;
- IAPWS-95 (CoolProp HEOS::Water) equation of state from subcritical boiling (5-200 bar)
  through supercritical fluid expansion (250-500 bar) up to 2000 K;
- Unified separated-flow / homogeneous mixture closure conserving water and non-volatile
  uranium salt mass fluxes across both momentum/energy hydraulics and OpenMC atomic densities;
- Steady-state 6-group delayed-neutron precursor advection along each axial streamtube at the
  local uranium carrier velocity from a zero-precursor inlet, reporting both flat particle
  balance and fission-importance-weighted effective delayed-neutron retention.

Concrete data structures and costs:
- ``RZMeshSpec``: (N_r equal-area radial rings x N_z axial cells, typically 5 x 25 = 125
  distinct OpenMC material cells).
- ``CoupledRZState``: self-consistent (N_r, N_z) float64 arrays for rho, T, p, u, u_U, x_vap,
  q_vol, plus keff_static, beta_static, beta_retained_flat, beta_retained_imp, keff_flow,
  picard_max_rel_drho, E_dep_MJ_kg, and post_expansion_energy_fraction evaluated by a
  dedicated verification transport pass on the converged flow state.
"""

from __future__ import annotations

from dataclasses import dataclass
import json
import math
import os
import shutil
from pathlib import Path

import CoolProp.CoolProp as CP
import numpy as np
import openmc

from .density_sweep import (
    M_H2O_G_MOL,
    make_reflector_material,
    make_salt_solution,
    make_two_phase_salt_material,
    salt_molar_mass,
    two_phase_salt_state,
)


# Exact ENDF/B-VIII.0 thermal U-235 6-group decay constants [s^-1] (MF1/MT455)
# and fractional group shares at 0.0253 eV (MF5/MT455, verified against U235.h5):
U235_LAMBDA_6G = np.array([0.013336, 0.032739, 0.120780, 0.302780, 0.849490, 2.853000], dtype=np.float64)
U235_ALPHA_6G = np.array([0.035008, 0.180698, 0.172510, 0.386782, 0.158575, 0.066427], dtype=np.float64)


class FlowChokingError(RuntimeError):
    """Raised when heat addition exceeds the compressible Rayleigh choking / EOS limit."""


@dataclass(frozen=True)
class RZMeshSpec:
    R_cm: float
    L_cm: float
    p0_bar: float
    T0_K: float
    u0_m_s: float
    n_r: int = 5
    n_z: int = 25
    salt: str = "UBr4"
    mol_salt: float = 0.02
    enrichment_wt: float = 0.20
    liquid_density_scale: float = 1.0  # Ratio rho_solution(T0) / rho_water(T0)
    reflector_kind: str | None = None
    reflector_thick_cm: float = 30.0
    two_phase_slip_zivi: bool = False
    radial_mixing: bool = False  # True = cross-sectionally mixed 1D flow; False = N_r parallel streamtubes

    @property
    def area_m2(self) -> float:
        r_m = self.R_cm * 0.01
        return math.pi * r_m * r_m

    @property
    def salt_mass_fraction(self) -> float:
        M_s = salt_molar_mass(self.salt, self.enrichment_wt)
        return (self.mol_salt * M_s) / ((1.0 - self.mol_salt) * M_H2O_G_MOL + self.mol_salt * M_s)


@dataclass
class CoupledRZState:
    keff_static: float
    keff_static_std: float
    beta_static: float
    beta_retained_flat: float
    beta_retained_imp: float
    keff_flow: float
    picard_max_rel_drho: float
    power_W: float
    mdot_kg_s: float
    E_dep_MJ_kg: float
    mean_residence_time_s: float
    post_expansion_energy_fraction: float
    exit_T_mean_K: float
    exit_rho_mean_kg_m3: float
    exit_u_mean_m_s: float
    rho_rz_kg_m3: np.ndarray
    p_rz_bar: np.ndarray
    T_rz_K: np.ndarray
    u_rz_m_s: np.ndarray
    u_U_rz_m_s: np.ndarray
    x_rz_vap: np.ndarray
    q_rz_MW_m3: np.ndarray


class WaterEOS95:
    """IAPWS-95 evaluator (CoolProp HEOS::Water) up to CoolProp's 2000 K water ceiling."""

    def __init__(self) -> None:
        self._st = CP.AbstractState("HEOS", "Water")
        self._p_crit = 22.064e6

    def state_pt(self, p_Pa: float, T_K: float) -> tuple[float, float]:
        self._st.update(CP.PT_INPUTS, p_Pa, T_K)
        return float(self._st.rhomass()), float(self._st.hmass())

    def sat_densities_kg_m3(self, p_Pa: float) -> tuple[float, float]:
        p_clamped = min(self._p_crit * 0.999, max(5.0e3, p_Pa))
        self._st.update(CP.PQ_INPUTS, p_clamped, 0.0)
        rho_L = float(self._st.rhomass())
        self._st.update(CP.PQ_INPUTS, p_clamped, 1.0)
        rho_V = float(self._st.rhomass())
        return rho_L, rho_V

    def state_ph(self, p_Pa: float, h_water_J_kg: float) -> tuple[float, float, float, bool]:
        """Evaluate pure-water state at (p_Pa, h_water_J_kg).

        Returns (rho_water_kg_m3, T_K, x_water_vap_in_0_1, is_two_phase).
        Raises FlowChokingError if outside [5 kPa, 2000 K] undissociated IAPWS-95 range.
        """
        if p_Pa <= 2.5e4:
            raise FlowChokingError(f"Pressure {p_Pa:.0f} Pa dropped below Rayleigh subsonic branch.")
        try:
            self._st.update(CP.HmassP_INPUTS, h_water_J_kg, p_Pa)
        except Exception as exc:
            raise FlowChokingError(f"EOS evaluation exceeded IAPWS-95 range at p={p_Pa:.0f} Pa, h={h_water_J_kg:.0f} J/kg") from exc

        T_val = float(self._st.T())
        if T_val > 2000.0:
            raise FlowChokingError(f"Temperature {T_val:.1f} K exceeds 2000 K CoolProp IAPWS-95 limit.")
        rho_w = float(self._st.rhomass())
        q_val = float(self._st.Q())
        if p_Pa < self._p_crit and 0.0 <= q_val <= 1.0:
            return rho_w, T_val, q_val, True
        # Single-phase liquid, superheated vapor, or supercritical fluid:
        if p_Pa < self._p_crit:
            # Subcritical single-phase: liquid below T_sat, superheated dry steam above T_sat
            self._st.update(CP.PQ_INPUTS, p_Pa, 0.5)
            T_sat = float(self._st.T())
            x_v = 1.0 if T_val > T_sat else 0.0
        else:
            x_v = 0.0
        return rho_w, T_val, x_v, False


def _single_phase_solution_density_kg_m3(
    rho_water_kg_m3: float,
    rho0_water_kg_m3: float,
    scale0: float,
    w_s0: float = 0.0,
) -> float:
    """Smooth partial-specific-volume mixture density across single-phase / supercritical expansion.

    Preserves exact inlet solution density ``scale0 * rho0_water`` at inlet water density ``rho0_water``
    and approaches ``rho_water / (1 - w_s0)`` smoothly as ``rho_water -> 0`` without any threshold jump,
    conserving non-volatile salt mass flux in single-phase superheated vapor and supercritical fluid.
    """
    if abs(scale0 - 1.0) <= 1.0e-9 or w_s0 <= 0.0:
        return rho_water_kg_m3 * scale0
    w_w0 = 1.0 - w_s0
    ws_vs_eff = max(w_s0 / 10000.0, 1.0 / (scale0 * rho0_water_kg_m3) - w_w0 / rho0_water_kg_m3)
    return 1.0 / (w_w0 / max(1.0e-6, rho_water_kg_m3) + ws_vs_eff)


def solve_streamtube_th(
    spec: RZMeshSpec,
    q_rz_W_m3: np.ndarray,
    eos: WaterEOS95,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """Solve steady compressible conservation equations along (n_r, n_z) streamtubes.

    Returns (rho_rz, p_rz_bar, T_rz, u_bulk_rz, u_U_rz, x_vap_rz, mdot_kg_s).
    """
    n_r, n_z = spec.n_r, spec.n_z
    dz_m = (spec.L_cm * 0.01) / n_z
    p0_Pa = spec.p0_bar * 1.0e5
    rho0_w, h0_w = eos.state_pt(p0_Pa, spec.T0_K)

    # Specific enthalpy of mixture: when liquid_density_scale == 1.0, reproduces exact Cambridge pure-water enthalpy;
    # when physical salt mass fraction w_s0 > 0 is used with liquid_density_scale > 1.0, heat capacity is dominated
    # by the (1 - w_s0) water fraction plus heavy salt (~0.26 kJ/kg-K).
    w_s0 = 0.0 if abs(spec.liquid_density_scale - 1.0) <= 1.0e-6 else spec.salt_mass_fraction
    rho0 = _single_phase_solution_density_kg_m3(rho0_w, rho0_w, spec.liquid_density_scale, w_s0)
    cp_salt = 260.0  # J/(kg K) representative anhydrous uranium halide/uranyl heat capacity
    w_w_eff = 1.0 - w_s0

    G0 = rho0 * spec.u0_m_s
    mdot = G0 * spec.area_m2
    P_mom = p0_Pa + G0 * spec.u0_m_s
    H0_mix = w_w_eff * h0_w + w_s0 * cp_salt * spec.T0_K + 0.5 * spec.u0_m_s * spec.u0_m_s

    if spec.radial_mixing:
        q_work = np.broadcast_to(np.mean(q_rz_W_m3, axis=0, keepdims=True), (n_r, n_z))
    else:
        q_work = q_rz_W_m3

    rho_out = np.empty((n_r, n_z), dtype=np.float64)
    p_out = np.empty((n_r, n_z), dtype=np.float64)
    T_out = np.empty((n_r, n_z), dtype=np.float64)
    u_out = np.empty((n_r, n_z), dtype=np.float64)
    uU_out = np.empty((n_r, n_z), dtype=np.float64)
    x_out = np.empty((n_r, n_z), dtype=np.float64)

    for ir in range(n_r):
        q_cum = 0.0
        p_cur = p0_Pa
        u_mom_cur = spec.u0_m_s
        ke_cur = 0.5 * spec.u0_m_s * spec.u0_m_s
        T_est = spec.T0_K

        for iz in range(n_z):
            dq = float(q_work[ir, iz]) * dz_m
            H_mid = H0_mix + (q_cum + 0.5 * dq) / G0
            q_cum += dq

            for _ in range(35):
                p_try = P_mom - G0 * u_mom_cur
                h_w_try = (H_mid - ke_cur - w_s0 * cp_salt * T_est) / w_w_eff
                rho_w, T_c, x_v, is_2ph = eos.state_ph(p_try, h_w_try)

                if is_2ph:
                    rho_L_w, rho_V_w = eos.sat_densities_kg_m3(p_try)
                    slip = ((rho_L_w * spec.liquid_density_scale) / rho_V_w) ** (1.0 / 3.0) if spec.two_phase_slip_zivi else 1.0
                    st = two_phase_salt_state(
                        rho_liq_water_g_cm3=rho_L_w * 1.0e-3,
                        rho_vap_water_g_cm3=rho_V_w * 1.0e-3,
                        x_water_vap=x_v,
                        salt=spec.salt,
                        mol_salt=spec.mol_salt,
                        enrichment_wt=spec.enrichment_wt,
                        liquid_density_scale=spec.liquid_density_scale,
                        slip_ratio=slip,
                    )
                    rho_c = st["rho_mix_g_cm3"] * 1000.0
                    u_L = G0 * (st["v_L_cm3_g"] * 1.0e-3)
                    u_V = G0 * (st["v_V_cm3_g"] * 1.0e-3)
                    u_U = G0 * (st["v_U_cm3_g"] * 1.0e-3)
                    u_mom_new = st["w_L_total"] * u_L + st["w_V_total"] * u_V
                    ke_new = 0.5 * (st["w_L_total"] * u_L * u_L + st["w_V_total"] * u_V * u_V)
                    u_bulk = G0 / rho_c
                else:
                    rho_c = _single_phase_solution_density_kg_m3(rho_w, rho0_w, spec.liquid_density_scale, w_s0)
                    u_bulk = G0 / rho_c
                    u_U = u_bulk
                    u_mom_new = u_bulk
                    ke_new = 0.5 * u_bulk * u_bulk

                rel_du = abs(u_mom_new - u_mom_cur) / max(1.0, u_mom_new)
                rel_dT = abs(T_c - T_est) / max(300.0, T_c)
                u_mom_cur = 0.6 * u_mom_new + 0.4 * u_mom_cur
                ke_cur = 0.6 * ke_new + 0.4 * ke_cur
                T_est = 0.6 * T_c + 0.4 * T_est
                if rel_du <= 1.0e-7 and rel_dT <= 1.0e-7:
                    p_cur = P_mom - G0 * u_mom_cur
                    break
            else:
                raise FlowChokingError(f"Streamtube Rayleigh iteration failed to converge at ring {ir}, cell {iz}.")

            rho_out[ir, iz] = rho_c
            p_out[ir, iz] = p_cur * 1.0e-5
            T_out[ir, iz] = T_c
            u_out[ir, iz] = u_bulk
            uU_out[ir, iz] = u_U
            # For supercritical fluid (p >= p_crit), record continuous density expansion below critical 322 kg/m^3
            x_out[ir, iz] = x_v if (p_cur < 22.064e6) else (1.0 if rho_w < 322.0 else 0.0)

    return rho_out, p_out, T_out, u_out, uU_out, x_out, mdot


def compute_precursor_retention(
    nufiss_rz: np.ndarray,
    u_U_rz_m_s: np.ndarray,
    L_m: float,
    beta_static: float,
) -> tuple[float, float, float]:
    """Integrate 1D axial 6-group precursor advection along each streamtube from C_m(z=0) = 0.

    Along equal-area streamtube r with uniform axial cell width dz:
      dF_m/dz + (lambda_m / u_U) F_m = s_m(r, z),   F_m(r, 0) = 0,
    where F_m = u_U * C_m and s_m is proportional to cell delayed-neutron birth rate.

    Returns (beta_retained_flat, beta_retained_importance_weighted, mean_uranium_residence_time_s).
    """
    n_r, n_z = nufiss_rz.shape
    dz = L_m / n_z
    tot_fiss = float(np.sum(nufiss_rz))
    if tot_fiss <= 0.0:
        return 0.0, 0.0, 0.0

    # Self-adjoint one-group importance proxy w(r, z) proportional to local fission density
    imp_w = nufiss_rz / max(1.0e-30, np.mean(nufiss_rz))
    total_born = beta_static * tot_fiss * dz
    total_born_imp = beta_static * float(np.sum(nufiss_rz * imp_w)) * dz

    decays_flat = 0.0
    decays_imp = 0.0
    for m_idx in range(6):
        lam = float(U235_LAMBDA_6G[m_idx])
        beta_m = beta_static * float(U235_ALPHA_6G[m_idx])
        for ir in range(n_r):
            flux_C = 0.0
            for iz in range(n_z):
                u_val = float(u_U_rz_m_s[ir, iz])
                if u_val <= 0.0:
                    raise ValueError(f"Non-positive uranium velocity {u_val} at ({ir}, {iz})")
                src = beta_m * float(nufiss_rz[ir, iz])
                tau_cell = lam * dz / u_val
                # Exact numerically stable exponential step via expm1:
                # 1 - exp(-tau) = -expm1(-tau);  tau - (1 - exp(-tau)) = tau + expm1(-tau)
                one_minus_exp = -math.expm1(-tau_cell)
                flux_out = flux_C * math.exp(-tau_cell) + src * (u_val / lam) * one_minus_exp
                dec_cell = flux_C * one_minus_exp + src * (u_val / lam) * (tau_cell + math.expm1(-tau_cell))
                decays_flat += dec_cell
                decays_imp += dec_cell * float(imp_w[ir, iz])
                flux_C = flux_out

    ret_flat = min(1.0, max(0.0, decays_flat / max(1.0e-30, total_born)))
    ret_imp = min(1.0, max(0.0, decays_imp / max(1.0e-30, total_born_imp)))
    mean_tau = float(np.mean(np.sum(dz / u_U_rz_m_s, axis=1)))
    return beta_static * ret_flat, beta_static * ret_imp, mean_tau


def run_openmc_rz_step(
    work_dir: Path,
    spec: RZMeshSpec,
    eos: WaterEOS95,
    rho_rz_kg_m3: np.ndarray,
    p_rz_bar: np.ndarray,
    T_rz_K: np.ndarray,
    x_rz_vap: np.ndarray,
    particles: int,
    batches: int,
    inactive: int,
    threads: int = 20,
) -> tuple[float, float, float, np.ndarray, np.ndarray]:
    """Run one 2D (r, z) OpenMC transport pass on the exact hydraulic state."""
    n_r, n_z = spec.n_r, spec.n_z
    dz_cm = spec.L_cm / n_z
    r_edges = [spec.R_cm * math.sqrt(k / n_r) for k in range(n_r + 1)]
    r_cyls = [openmc.ZCylinder(r=r_edges[k]) for k in range(1, n_r + 1)]
    if spec.reflector_kind is None:
        r_cyls[-1].boundary_type = "vacuum"

    z_planes = [openmc.ZPlane(z0=i * dz_cm) for i in range(n_z + 1)]
    z_planes[0].boundary_type = "vacuum"
    z_planes[-1].boundary_type = "vacuum"

    mats = []
    cells = []
    fuel_cells = []
    for ir in range(n_r):
        for iz in range(n_z):
            rho_g = float(rho_rz_kg_m3[ir, iz]) * 1.0e-3
            p_Pa = float(p_rz_bar[ir, iz]) * 1.0e5
            T_val = float(T_rz_K[ir, iz])
            x_val = float(x_rz_vap[ir, iz])

            if (p_Pa < 22.064e6) and (1.0e-5 < x_val < 0.99999):
                rho_L_w, rho_V_w = eos.sat_densities_kg_m3(p_Pa)
                slip = ((rho_L_w * spec.liquid_density_scale) / rho_V_w) ** (1.0 / 3.0) if spec.two_phase_slip_zivi else 1.0
                m, _ = make_two_phase_salt_material(
                    rho_liq_water_g_cm3=rho_L_w * 1.0e-3,
                    rho_vap_water_g_cm3=rho_V_w * 1.0e-3,
                    x_water_vap=x_val,
                    temp_K=T_val,
                    salt=spec.salt,
                    mol_salt=spec.mol_salt,
                    enrichment_wt=spec.enrichment_wt,
                    liquid_density_scale=spec.liquid_density_scale,
                    slip_ratio=slip,
                    use_sab=True,
                )
            else:
                # Smooth bound-scattering fraction in subcritical liquid / dense supercritical water (<780 K)
                w_s_local = 0.0 if abs(spec.liquid_density_scale - 1.0) <= 1.0e-6 else spec.salt_mass_fraction
                rho_w_eq = rho_g * (1.0 - w_s_local)
                if p_Pa < 22.064e6:
                    sab_f = 1.0 if (x_val <= 1.0e-5 and T_val < 647.1) else 0.0
                else:
                    sab_f = min(1.0, max(0.0, (rho_w_eq - 0.12) / 0.40)) if T_val <= 780.0 else 0.0
                m = make_salt_solution(
                    rho_g,
                    temp_K=T_val,
                    salt=spec.salt,
                    mol_salt=spec.mol_salt,
                    enrichment_wt=spec.enrichment_wt,
                    use_sab=(sab_f > 1.0e-4),
                    sab_fraction=sab_f,
                )

            mats.append(m)
            rad_reg = -r_cyls[0] if ir == 0 else (+r_cyls[ir - 1] & -r_cyls[ir])
            c = openmc.Cell(fill=m, region=rad_reg & +z_planes[iz] & -z_planes[iz + 1])
            cells.append(c)
            fuel_cells.append(c)

    if spec.reflector_kind is not None:
        r_ref = openmc.ZCylinder(r=spec.R_cm + spec.reflector_thick_cm, boundary_type="vacuum")
        ref_mat = make_reflector_material(spec.reflector_kind, temp_K=300.0)
        mats.append(ref_mat)
        cells.append(openmc.Cell(fill=ref_mat, region=+r_cyls[-1] & -r_ref & +z_planes[0] & -z_planes[-1]))

    geom = openmc.Geometry(cells)
    tallies = openmc.Tallies()
    t_cells = openmc.Tally(name="fuel_cells_heating")
    t_cells.filters = [openmc.CellFilter(fuel_cells)]
    t_cells.scores = ["kappa-fission", "nu-fission", "delayed-nu-fission"]
    tallies.append(t_cells)

    settings = openmc.Settings()
    settings.batches = batches
    settings.inactive = inactive
    settings.particles = particles
    settings.temperature = {"method": "interpolation"}
    settings.source = openmc.IndependentSource(
        space=openmc.stats.CylindricalIndependent(
            r=openmc.stats.PowerLaw(0.0, 0.9 * spec.R_cm, 1.0),
            phi=openmc.stats.Uniform(0.0, 2.0 * math.pi),
            z=openmc.stats.Uniform(1.0, 0.6 * spec.L_cm),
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

    arr = sp.get_tally(name="fuel_cells_heating").mean[:, 0, :].reshape((n_r, n_z, 3))
    kfiss_eV = arr[:, :, 0]
    nufiss = arr[:, :, 1]
    dnufiss = arr[:, :, 2]
    beta_stat = float(np.sum(dnufiss) / max(1.0e-30, np.sum(nufiss)))
    return (
        float(sp.keff.nominal_value),
        float(sp.keff.std_dev),
        beta_stat,
        kfiss_eV * 1.602176634e-19,
        nufiss,
    )


def evaluate_coupled_rz_power(
    work_dir: Path,
    spec: RZMeshSpec,
    power_W: float,
    n_picard: int = 5,
    relax: float = 0.55,
    threads: int = 20,
) -> CoupledRZState:
    """Converge coupled 2D (r, z) transport and streamtube flow, followed by a self-consistent verification pass."""
    eos = WaterEOS95()
    cell_vol_m3 = (spec.area_m2 / spec.n_r) * ((spec.L_cm * 0.01) / spec.n_z)

    # Zero-heating hydraulic baseline ensures inlet/zero-power consistency
    q_rz = np.zeros((spec.n_r, spec.n_z), dtype=np.float64)
    rho_rz, p_rz, T_rz, u_rz, uU_rz, x_rz, mdot = solve_streamtube_th(spec, q_rz, eos)

    max_rel_drho = 0.0
    if power_W > 0.0:
        for it in range(n_picard):
            _, _, _, kfiss_J, _ = run_openmc_rz_step(
                work_dir / f"picard_{it}",
                spec,
                eos,
                rho_rz,
                p_rz,
                T_rz,
                x_rz,
                particles=5000,
                batches=50,
                inactive=15,
                threads=threads,
            )
            tot_J = float(np.sum(kfiss_J))
            if tot_J > 0.0:
                q_new = (kfiss_J / tot_J) * (power_W / cell_vol_m3)
                q_rz = q_new if it == 0 else (relax * q_new + (1.0 - relax) * q_rz)
                rho_prev = rho_rz.copy()
                rho_rz, p_rz, T_rz, u_rz, uU_rz, x_rz, mdot = solve_streamtube_th(spec, q_rz, eos)
                max_rel_drho = float(np.max(np.abs(rho_rz - rho_prev) / np.maximum(1.0e-3, rho_prev)))

    # Final high-statistics verification transport pass on the FIXED converged flow field (rho_rz, T_rz, x_rz)
    keff, keff_std, beta_stat, kfiss_final_J, nufiss_rz = run_openmc_rz_step(
        work_dir / "verify_final",
        spec,
        eos,
        rho_rz,
        p_rz,
        T_rz,
        x_rz,
        particles=10000,
        batches=95,
        inactive=20,
        threads=threads,
    )
    if power_W > 0.0 and np.sum(kfiss_final_J) > 0.0:
        q_eval = (kfiss_final_J / float(np.sum(kfiss_final_J))) * (power_W / cell_vol_m3)
    else:
        q_eval = np.zeros_like(q_rz)

    beta_flat, beta_imp, mean_tau = compute_precursor_retention(nufiss_rz, uU_rz, spec.L_cm * 0.01, beta_stat)
    keff_flow = keff * (1.0 - beta_stat + beta_imp)

    exp_mask = x_rz > 0.01
    post_exp_frac = (
        float(np.sum(q_eval[exp_mask]) / np.sum(q_eval))
        if (power_W > 0.0 and np.sum(q_eval) > 0.0 and np.any(exp_mask))
        else 0.0
    )

    return CoupledRZState(
        keff_static=keff,
        keff_static_std=keff_std,
        beta_static=beta_stat,
        beta_retained_flat=beta_flat,
        beta_retained_imp=beta_imp,
        keff_flow=keff_flow,
        picard_max_rel_drho=max_rel_drho,
        power_W=power_W,
        mdot_kg_s=mdot,
        E_dep_MJ_kg=(power_W / mdot) * 1.0e-6,
        mean_residence_time_s=mean_tau,
        post_expansion_energy_fraction=post_exp_frac,
        exit_T_mean_K=float(np.mean(T_rz[:, -1])),
        exit_rho_mean_kg_m3=float(np.mean(rho_rz[:, -1])),
        exit_u_mean_m_s=float(np.mean(u_rz[:, -1])),
        rho_rz_kg_m3=rho_rz,
        p_rz_bar=p_rz,
        T_rz_K=T_rz,
        u_rz_m_s=u_rz,
        u_U_rz_m_s=uU_rz,
        x_rz_vap=x_rz,
        q_rz_MW_m3=q_eval * 1.0e-6,
    )


def _record_step(st: CoupledRZState) -> dict:
    return {
        "power_MW": st.power_W * 1.0e-6,
        "keff_static": st.keff_static,
        "keff_static_std": st.keff_static_std,
        "beta_static": st.beta_static,
        "beta_retained_imp": st.beta_retained_imp,
        "keff_flow": st.keff_flow,
        "picard_max_rel_drho": st.picard_max_rel_drho,
        "E_dep_MJ_kg": st.E_dep_MJ_kg,
        "post_expansion_energy_fraction": st.post_expansion_energy_fraction,
        "exit_T_K": st.exit_T_mean_K,
        "exit_rho_kg_m3": st.exit_rho_mean_kg_m3,
    }


def search_critical_rz_power(
    work_dir: Path,
    spec: RZMeshSpec,
    P_guess_MW: float,
    tol_k: float = 0.0035,
    threads: int = 20,
) -> dict:
    """Find stationary power P where keff_flow(P) = 1.000, guarding against choking and false roots."""
    s0 = evaluate_coupled_rz_power(work_dir / "p0", spec, power_W=0.0, threads=threads)
    history = [_record_step(s0)]
    if s0.keff_flow < 1.0 - tol_k:
        return {
            "critical": False,
            "status": "subcritical_at_zero_power",
            "zero_power_keff_flow": s0.keff_flow,
            "zero_power_keff_static": s0.keff_static,
            "history": history,
        }
    if abs(s0.keff_flow - 1.0) <= tol_k:
        res = _record_step(s0)
        res.update({"critical": True, "status": "critical_at_zero_power", "history": history})
        return res

    p_lo, f_lo, s_lo = 0.0, s0.keff_flow - 1.0, s0
    p_hi = P_guess_MW * 1.0e6
    p_choke_ceil: float | None = None

    s_hi: CoupledRZState | None = None
    f_hi = 1.0

    for step_idx in range(1, 9):
        try:
            st = evaluate_coupled_rz_power(work_dir / f"br_{step_idx}", spec, power_W=p_hi, threads=threads)
            history.append(_record_step(st))
            f_val = st.keff_flow - 1.0
            if f_val <= 0.0:
                s_hi, f_hi = st, f_val
                break
            p_lo, f_lo, s_lo = p_hi, f_val, st
            if p_choke_ceil is not None:
                p_hi = 0.5 * (p_lo + p_choke_ceil)
                if abs(p_choke_ceil - p_lo) <= 0.02 * max(1.0, p_lo):
                    break
            else:
                p_hi *= 1.8
        except FlowChokingError as exc:
            p_choke_ceil = p_hi
            history.append({"power_MW": p_hi * 1.0e-6, "choked": True, "reason": str(exc)})
            p_hi = 0.5 * (p_lo + p_choke_ceil)
            if abs(p_choke_ceil - p_lo) <= 0.02 * max(1.0, p_lo):
                break

    if s_hi is None:
        return {
            "critical": False,
            "status": "choked_or_unbracketed_above_unity",
            "max_un_choked_power_MW": s_lo.power_W * 1.0e-6,
            "max_un_choked_E_dep_MJ_kg": s_lo.E_dep_MJ_kg,
            "max_un_choked_keff_flow": s_lo.keff_flow,
            "history": history,
        }

    best = s_hi if abs(f_hi) < abs(f_lo) else s_lo
    for k in range(5):
        if abs(best.keff_flow - 1.0) <= max(tol_k, 2.5 * best.keff_static_std):
            break
        if abs(f_hi - f_lo) > 1.0e-6:
            p_mid = p_hi - f_hi * (p_hi - p_lo) / (f_hi - f_lo)
        else:
            p_mid = 0.5 * (p_lo + p_hi)
        p_mid = float(np.clip(p_mid, p_lo + 0.12 * (p_hi - p_lo), p_hi - 0.12 * (p_hi - p_lo)))
        s_mid = evaluate_coupled_rz_power(work_dir / f"sec_{k}", spec, power_W=p_mid, threads=threads)
        history.append(_record_step(s_mid))
        f_mid = s_mid.keff_flow - 1.0
        if abs(f_mid) < abs(best.keff_flow - 1.0):
            best = s_mid
        if f_mid > 0.0:
            p_lo, f_lo, s_lo = p_mid, f_mid, s_mid
        else:
            p_hi, f_hi, s_hi = p_mid, f_mid, s_mid

    converged = abs(best.keff_flow - 1.0) <= max(tol_k, 3.0 * best.keff_static_std)
    out = _record_step(best)
    out.update(
        {
            "critical": converged,
            "status": "converged" if converged else "bracketed_not_within_tol",
            "mdot_kg_s": best.mdot_kg_s,
            "mean_residence_time_s": best.mean_residence_time_s,
            "beta_retained_flat": best.beta_retained_flat,
            "exit_u_mean_m_s": best.exit_u_mean_m_s,
            "history": history,
        }
    )
    return out


def run_coupled_rz_suite(out_json: Path, work_root: Path, threads: int = 20) -> dict:
    """Execute the coupled 2D (r, z) subcritical boiling and supercritical fluid suite."""
    cases = [
        # 1. Direct 2D continuous-energy + IAPWS-95 check on Cambridge's selected 3 m bare core (pure-water rho scale vs physical rho=1.46)
        (
            "1_cambridge_3m_bare_UBr4_rho100",
            RZMeshSpec(R_cm=150.0, L_cm=300.0, p0_bar=100.0, T0_K=293.6, u0_m_s=2.0, salt="UBr4", liquid_density_scale=1.0),
            24000.0,
        ),
        (
            "2_cambridge_3m_bare_UBr4_rho146",
            RZMeshSpec(R_cm=150.0, L_cm=300.0, p0_bar=100.0, T0_K=293.6, u0_m_s=2.0, salt="UBr4", liquid_density_scale=1.456),
            35000.0,
        ),
        # 2. Externally moderated 30 cm BeO reflector + Zivi slip + UO2F2 at 100 bar (subcritical boiling)
        (
            "3_compact_R35cm_BeO30cm_UBr4_100bar",
            RZMeshSpec(
                R_cm=35.0,
                L_cm=150.0,
                p0_bar=100.0,
                T0_K=293.6,
                u0_m_s=2.0,
                salt="UBr4",
                liquid_density_scale=1.456,
                reflector_kind="BeO",
                reflector_thick_cm=30.0,
                two_phase_slip_zivi=True,
            ),
            1600.0,
        ),
        (
            "4_compact_R35cm_BeO30cm_UO2F2_100bar",
            RZMeshSpec(
                R_cm=35.0,
                L_cm=150.0,
                p0_bar=100.0,
                T0_K=293.6,
                u0_m_s=2.0,
                salt="UO2F2",
                liquid_density_scale=1.294,
                reflector_kind="BeO",
                reflector_thick_cm=30.0,
                two_phase_slip_zivi=True,
            ),
            2200.0,
        ),
        # 3. Supercritical water regime (p0 = 300 bar > 220.64 bar): continuous density drop without boiling interface
        (
            "5_compact_R35cm_BeO30cm_UO2F2_300bar_supercritical",
            RZMeshSpec(
                R_cm=35.0,
                L_cm=150.0,
                p0_bar=300.0,
                T0_K=293.6,
                u0_m_s=2.0,
                salt="UO2F2",
                liquid_density_scale=1.294,
                reflector_kind="BeO",
                reflector_thick_cm=30.0,
            ),
            2800.0,
        ),
    ]

    results: dict = {"cases": {}}
    for name, spec, p_guess_mw in cases:
        res = search_critical_rz_power(work_root / name, spec, P_guess_MW=p_guess_mw, threads=threads)
        res["spec"] = spec.__dict__
        results["cases"][name] = res
        out_json.write_text(json.dumps(results, indent=2))

    return results


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="Run coupled 2D (r, z) OpenMC + IAPWS-95 streamtube flow suite.")
    ap.add_argument("--work-dir", type=Path, default=Path("runs/coupled_rz"))
    ap.add_argument("--out", type=Path, default=Path("runs/coupled_rz_results.json"))
    ap.add_argument("--threads", type=int, default=20)
    args = ap.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    run_coupled_rz_suite(args.out, args.work_dir, threads=args.threads)
