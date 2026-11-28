"""Coupled 1D moving-fuel neutron diffusion, compressible water/steam FVM, and nozzle solver.

Implements the baseline model of Kraus, Read, and Shwageraus (NETS 2024, pp. 351-358)
and allows replacing its Table II constants and EOS assumptions one item at a time.

Concrete data structures and computational costs:
- ``NuclearData1G``: immutable 1-group macroscopic constants and logarithmic Doppler slopes.
- ``CoreSpec``: cylindrical core geometry, inlet thermodynamic state, and axial mesh size ``N``.
- ``AxialField``: contiguous ``float64`` NumPy arrays of length ``N`` (cell-centered fluid and
  cross-section fields) plus ``N + 1`` nodal scalar-flux values ``phi_node``.
  * Neutronics cost per Picard step: ``O(N)`` assembly of a tridiagonal ``(N+1)x(N+1)`` sparse
    matrix (CSC) + ``O(N)`` SuperLU factorization and ~15-40 inverse-power back-substitutions.
  * Thermal-hydraulics cost per Picard step: ``N`` sequential 1D Rayleigh-momentum + stagnation-
    enthalpy cell updates with ``IAPWS-IF97`` (or ``CoolProp`` ``HEOS::Water``) ``(p, h)`` state
    evaluations (~2-5 fixed-point sub-iterations per cell for kinetic-energy/pressure coupling).
- ``NozzleResult``: entry, sonic-throat, and exit ``NozzleState`` records found by bracketed
  Brent root-finding on isentropic stagnation-enthalpy balance.

Explicit failure modes:
- ``CrossSectionPositivityError``: raised if logarithmic Doppler extrapolation drives any
  macroscopic cross section non-positive at extreme temperatures.
- ``RayleighChokingError``: raised if volumetric heating exceeds the subsonic Rayleigh-line
  thermal-choking limit (sonic point reached inside the constant-area plenum).
- ``EOSOutOfRangeError``: raised when enthalpy or pressure leaves the valid ``IAPWS-IF97``
  domain (e.g., Zubrin's 427 GW specification at 3.4 GJ/kg).
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Literal

import numpy as np
from scipy import sparse
from scipy.sparse import linalg as spla
from scipy.optimize import brentq

try:
    import CoolProp.CoolProp as CP
except ImportError:  # pragma: no cover
    CP = None

try:
    from iapws import IAPWS97
except ImportError:  # pragma: no cover
    IAPWS97 = None


MEV_TO_J = 1.602176634e-13
AVOGADRO = 6.02214076e23
G0 = 9.80665


class CrossSectionPositivityError(RuntimeError):
    """Macroscopic cross section became non-positive under feedback extrapolation."""


class RayleighChokingError(RuntimeError):
    """Volumetric heat addition exceeded the subsonic constant-area Rayleigh choking limit."""


class EOSOutOfRangeError(RuntimeError):
    """Thermodynamic state (p, h) exceeded the equation-of-state validity domain."""


@dataclass(frozen=True)
class NuclearData1G:
    """One-group macroscopic constants and feedback coefficients at (rho_ref, T_ref).

    Attributes
    ----------
    Sigma_a0_cm : float
        Reference macroscopic absorption cross section [cm^-1].
    Sigma_f0_cm : float
        Reference macroscopic fission cross section [cm^-1].
    D0_cm : float
        Reference diffusion coefficient [cm].
    Sigma_tr0_cm : float
        Reference transport cross section [cm^-1] used in Eq. (17) for D(rho, T) = 1/(3*Sigma_tr).
    Sigma_t_re0_cm : float
        Reference cross section [cm^-1] used in Eq. (13) extrapolation distance Re = R + 2/(3*Sigma_t).
        In Kraus et al. Table II, D0_cm = 1.3386 while Re uses 1.3386 cm^-1; physically consistent
        OpenMC data sets Sigma_tr0_cm = Sigma_t_re0_cm = 1/(3*D0_cm).
    nu : float
        Mean neutrons per fission [-].
    E_fiss_MeV : float
        Recoverable energy per fission [MeV].
    v_cm_s : float
        One-group neutron speed [cm/s].
    dSigma_a_cm : float
        Doppler slope d(Sigma_a)/d(ln T) at rho_ref [cm^-1].
    dSigma_f_cm : float
        Doppler slope d(Sigma_f)/d(ln T) at rho_ref [cm^-1].
    dSigma_tr_cm : float
        Doppler slope d(Sigma_tr)/d(ln T) at rho_ref [cm^-1].
    rho_ref_kg_m3 : float
        Reference fluid density [kg/m^3].
    T_ref_K : float
        Reference temperature [K].
    u235_atoms_per_kg : float
        Number of U-235 atoms per kg of propellant mixture [kg^-1], for burnup fraction eta.
    """

    Sigma_a0_cm: float
    Sigma_f0_cm: float
    D0_cm: float
    Sigma_tr0_cm: float
    Sigma_t_re0_cm: float
    nu: float
    E_fiss_MeV: float
    v_cm_s: float
    dSigma_a_cm: float
    dSigma_f_cm: float
    dSigma_tr_cm: float
    rho_ref_kg_m3: float
    T_ref_K: float
    u235_atoms_per_kg: float

    @staticmethod
    def default_u235_per_kg(mol_ubr4: float = 0.02, enrichment_at: float = 0.20) -> float:
        """Compute U-235 atoms per kg of H2O(1-x)-UBr4(x) mixture."""
        m_u = enrichment_at * 235.04393 + (1.0 - enrichment_at) * 238.05079
        m_ubr4 = m_u + 4.0 * 79.904
        m_h2o = 18.01528
        m_mix_g_mol = (1.0 - mol_ubr4) * m_h2o + mol_ubr4 * m_ubr4
        return (mol_ubr4 * enrichment_at / (m_mix_g_mol * 1.0e-3)) * AVOGADRO

    @classmethod
    def kraus_table_ii(cls, rho_ref_kg_m3: float = 1002.7223, T_ref_K: float = 293.0) -> "NuclearData1G":
        """Return the exact Table II constants as implemented in Kraus, Read, & Shwageraus (2024)."""
        D0 = 1.3386
        return cls(
            Sigma_a0_cm=2.2534e-2,
            Sigma_f0_cm=1.0615e-2,
            D0_cm=D0,
            Sigma_tr0_cm=1.0 / (3.0 * D0),
            Sigma_t_re0_cm=1.3386,
            nu=2.44,
            E_fiss_MeV=202.28,
            v_cm_s=7.0113e5,
            dSigma_a_cm=-3.7021e-3,
            dSigma_f_cm=-1.9475e-3,
            dSigma_tr_cm=3.1680e-2,
            rho_ref_kg_m3=rho_ref_kg_m3,
            T_ref_K=T_ref_K,
            u235_atoms_per_kg=cls.default_u235_per_kg(0.02, 0.20),
        )

    @classmethod
    def kraus_corrected_d(cls, rho_ref_kg_m3: float = 1002.7223, T_ref_K: float = 293.0) -> "NuclearData1G":
        """Variant treating 1.3386 in Table II as Sigma_tr [cm^-1] so D0 = 1/(3*1.3386) = 0.2490 cm."""
        Str0 = 1.3386
        return cls(
            Sigma_a0_cm=2.2534e-2,
            Sigma_f0_cm=1.0615e-2,
            D0_cm=1.0 / (3.0 * Str0),
            Sigma_tr0_cm=Str0,
            Sigma_t_re0_cm=Str0,
            nu=2.44,
            E_fiss_MeV=202.28,
            v_cm_s=7.0113e5,
            dSigma_a_cm=-3.7021e-3,
            dSigma_f_cm=-1.9475e-3,
            dSigma_tr_cm=3.1680e-2,
            rho_ref_kg_m3=rho_ref_kg_m3,
            T_ref_K=T_ref_K,
            u235_atoms_per_kg=cls.default_u235_per_kg(0.02, 0.20),
        )

    def evaluate_region(
        self,
        rho_kg_m3: np.ndarray,
        T_K: np.ndarray,
        R_cm: float | None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Evaluate (Sigma_a_corr, Sigma_f, D, alpha) in CGS units [cm^-1, cm] across cells."""
        ln_ratio = np.log(T_K / self.T_ref_K)
        rho_ratio = rho_kg_m3 / self.rho_ref_kg_m3

        Sa = (self.Sigma_a0_cm + self.dSigma_a_cm * ln_ratio) * rho_ratio
        Sf = (self.Sigma_f0_cm + self.dSigma_f_cm * ln_ratio) * rho_ratio
        Str = (self.Sigma_tr0_cm + self.dSigma_tr_cm * ln_ratio) * rho_ratio
        if np.any(Sa <= 0.0) or np.any(Sf < 0.0) or np.any(Str <= 0.0):
            raise CrossSectionPositivityError(
                f"Non-positive macroscopic cross section: min(Sa)={Sa.min():.3e}, "
                f"min(Sf)={Sf.min():.3e}, min(Str)={Str.min():.3e}"
            )
        D = 1.0 / (3.0 * Str)

        if R_cm is not None:
            St_re = (self.Sigma_t_re0_cm + self.dSigma_tr_cm * ln_ratio) * rho_ratio
            if np.any(St_re <= 0.0):
                raise CrossSectionPositivityError("Non-positive Sigma_t in radial extrapolation.")
            Re = R_cm + (2.0 / 3.0) / St_re
            alpha = (D / Sa) * (2.405 / Re) ** 2
            Sa_corr = (1.0 + alpha) * Sa
        else:
            alpha = np.zeros_like(Sa)
            Sa_corr = Sa
        return Sa_corr, Sf, D, alpha


@dataclass(frozen=True)
class CoreSpec:
    """Geometric and inlet specification of a cylindrical 1D core."""

    L_m: float
    D_m: float
    p0_bar: float
    T0_K: float
    u0_m_s: float
    n_cells: int = 100
    include_radial_leakage: bool = True

    @property
    def R_cm(self) -> float | None:
        return 50.0 * self.D_m if self.include_radial_leakage else None

    @property
    def area_m2(self) -> float:
        return 0.25 * math.pi * self.D_m * self.D_m


@dataclass
class AxialField:
    """Converged or single-pass 1D neutronic and thermal-hydraulic state."""

    x_m: np.ndarray
    dx_m: float
    u_m_s: np.ndarray
    p_Pa: np.ndarray
    h_J_kg: np.ndarray
    T_K: np.ndarray
    rho_kg_m3: np.ndarray
    x_steam: np.ndarray
    phi_node_cm2_s: np.ndarray
    phi_cell_cm2_s: np.ndarray
    q_vol_W_m3: np.ndarray
    Sigma_a_corr_cm: np.ndarray
    Sigma_f_cm: np.ndarray
    D_cm: np.ndarray
    keff: float
    power_W: float
    mdot_kg_s: float
    E_dep_MJ_kg: float
    fission_yield_pct: float
    boiling_onset_region: int | None
    converged: bool
    outer_iters: int
    outlet_u_m_s: float = 0.0
    outlet_p_Pa: float = 0.0
    outlet_h_J_kg: float = 0.0


@dataclass(frozen=True)
class NozzleState:
    """Thermodynamic and kinematic state at one nozzle station."""

    u_m_s: float
    h_kJ_kg: float
    T_K: float
    p_bar: float
    A_m2: float
    x_steam_pct: float
    rho_kg_m3: float
    c_m_s: float


@dataclass(frozen=True)
class NozzleResult:
    """Steady de Laval nozzle expansion result."""

    entry: NozzleState
    throat: NozzleState
    exit: NozzleState
    F_thrust_MN: float
    Isp_s: float
    sound_speed_model: str


_IF97_STATE = CP.AbstractState("IF97", "Water") if CP is not None else None


def water_state_pt(p_Pa: float, T_K: float) -> tuple[float, float]:
    """Return (rho_kg_m3, h_J_kg) at inlet (p, T) from IAPWS-IF97."""
    if _IF97_STATE is not None:
        try:
            _IF97_STATE.update(CP.PT_INPUTS, p_Pa, T_K)
            return float(_IF97_STATE.rhomass()), float(_IF97_STATE.hmass())
        except Exception as exc:
            raise EOSOutOfRangeError(f"IF97(P={p_Pa*1e-6:.3f} MPa, T={T_K:.1f} K) failed: {exc}") from exc
    if IAPWS97 is None:
        raise RuntimeError("CoolProp or iapws package is required for IAPWS-IF97 evaluations.")
    try:
        st = IAPWS97(P=p_Pa * 1.0e-6, T=T_K)
    except Exception as exc:
        raise EOSOutOfRangeError(f"IAPWS97(P={p_Pa*1e-6} MPa, T={T_K} K) failed: {exc}") from exc
    if st.rho is None or st.h is None:
        raise EOSOutOfRangeError(f"IAPWS97 out of range at P={p_Pa*1e-6} MPa, T={T_K} K")
    return float(st.rho), float(st.h) * 1.0e3


def water_state_ph(p_Pa: float, h_J_kg: float) -> tuple[float, float, float]:
    """Return (rho_kg_m3, T_K, steam_mass_fraction) at (p, h) from IAPWS-IF97."""
    p_MPa = p_Pa * 1.0e-6
    h_kJ_kg = h_J_kg * 1.0e-3
    if p_MPa <= 0.0 or p_MPa > 100.0 or h_kJ_kg > 9000.0:
        raise EOSOutOfRangeError(f"State (p={p_MPa:.3f} MPa, h={h_kJ_kg:.1f} kJ/kg) outside IF97.")
    if _IF97_STATE is not None:
        try:
            _IF97_STATE.update(CP.HmassP_INPUTS, h_J_kg, p_Pa)
            T_val = float(_IF97_STATE.T())
            if T_val > 2273.15:
                raise EOSOutOfRangeError(
                    f"State (p={p_MPa:.3f} MPa, h={h_kJ_kg:.1f} kJ/kg) exceeds IF97 T<=2273.15 K limit."
                )
            rho_val = float(_IF97_STATE.rhomass())
            q_val = float(_IF97_STATE.Q())
            if 0.0 <= q_val <= 1.0:
                x_val = q_val
            elif p_MPa < 22.064:
                # Single-phase below P_c: compare T against T_sat(p) rather than a fixed enthalpy cutoff
                _IF97_STATE.update(CP.PQ_INPUTS, p_Pa, 0.0)
                t_sat = float(_IF97_STATE.T())
                x_val = 1.0 if T_val > t_sat else 0.0
            else:
                x_val = 0.0
            return rho_val, T_val, x_val
        except EOSOutOfRangeError:
            raise
        except Exception as exc:
            raise EOSOutOfRangeError(
                f"IF97(P={p_MPa:.3f} MPa, h={h_kJ_kg:.1f} kJ/kg) failed: {exc}"
            ) from exc
    if IAPWS97 is None:
        raise RuntimeError("CoolProp or iapws package is required for IAPWS-IF97 evaluations.")
    try:
        st = IAPWS97(P=p_MPa, h=h_kJ_kg)
    except Exception as exc:
        raise EOSOutOfRangeError(
            f"IAPWS97(P={p_MPa:.3f} MPa, h={h_kJ_kg:.1f} kJ/kg) failed: {exc}"
        ) from exc
    if st.rho is None or st.T is None or st.T > 2273.15:
        raise EOSOutOfRangeError(
            f"State (p={p_MPa:.3f} MPa, h={h_kJ_kg:.1f} kJ/kg) exceeds IF97 T<=2273.15 K limit."
        )
    x_val = float(st.x) if st.x is not None else 0.0
    return float(st.rho), float(st.T), x_val


def relative_neutron_speed_cm_s(v_cm_s: float, u_cm_s: np.ndarray) -> np.ndarray:
    """Zeroth Legendre moment q = |v - u| from Wienke (2005) p. 19 / Kraus Eqs. (3)-(4)."""
    u_safe = np.maximum(np.abs(u_cm_s), 1.0e-30)
    v_safe = max(abs(v_cm_s), 1.0e-30)
    return np.where(
        v_cm_s >= np.abs(u_cm_s),
        v_cm_s + (u_cm_s * u_cm_s) / (3.0 * v_safe),
        np.abs(u_cm_s) + (v_cm_s * v_cm_s) / (3.0 * u_safe),
    )


def solve_neutronics_fem(
    L_cm: float,
    u_cm_s: np.ndarray,
    Sigma_a_corr_cm: np.ndarray,
    Sigma_f_cm: np.ndarray,
    D_cm: np.ndarray,
    nu: float,
    v_cm_s: float,
    tol_power: float = 1.0e-6,
    max_iter: int = 5000,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Solve 1D moving-fuel diffusion Eq. (2) with P1 finite elements and Marshak BCs.

    Returns (keff, phi_node, phi_cell) with unnormalized positive fundamental eigenmode.
    """
    N = len(u_cm_s)
    dx = L_cm / N
    n_nodes = N + 1
    q_cm_s = relative_neutron_speed_cm_s(v_cm_s, u_cm_s)

    # Nodal velocity gradient du/dx inside each element (central reconstruction on cells)
    u_edges = np.empty(n_nodes, dtype=np.float64)
    u_edges[0] = u_cm_s[0]
    u_edges[-1] = u_cm_s[-1]
    if N > 1:
        u_edges[1:-1] = 0.5 * (u_cm_s[:-1] + u_cm_s[1:])
    du_dx_elem = (u_edges[1:] - u_edges[:-1]) / dx

    # 2-point Gauss-Legendre quadrature on [0, 1]
    g_pts = (0.5 - 0.5 / math.sqrt(3.0), 0.5 + 0.5 / math.sqrt(3.0))
    g_wts = (0.5, 0.5)

    diag_A = np.zeros(n_nodes, dtype=np.float64)
    upper_A = np.zeros(n_nodes - 1, dtype=np.float64)
    lower_A = np.zeros(n_nodes - 1, dtype=np.float64)

    diag_B = np.zeros(n_nodes, dtype=np.float64)
    upper_B = np.zeros(n_nodes - 1, dtype=np.float64)
    lower_B = np.zeros(n_nodes - 1, dtype=np.float64)

    # Element matrices vectorized across all N elements simultaneously: O(N) with zero Python loop
    D = D_cm
    Sa = Sigma_a_corr_cm
    nuSf = nu * Sigma_f_cm
    uq = u_cm_s / q_cm_s
    D_du_q = D * du_dx_elem / q_cm_s

    for xi, wt in zip(g_pts, g_wts):
        N0 = 1.0 - xi
        N1 = xi
        dN0 = -1.0 / dx
        dN1 = 1.0 / dx
        w_dx = wt * dx

        # Weak form of: (u/q) dphi/dx - d/dx [ D (dphi/dx - (phi/q) du/dx) ] + Sa * phi
        # Integration by parts with J_net = -D (dphi/dx - (phi/q) du/dx) and Marshak J_in = 0:
        #   int [ w (u/q) dphi/dx + (dw/dx) D dphi/dx - (dw/dx) (D/q du/dx) phi + w Sa phi ] dx
        #   + 0.5*w(0)*phi(0) + 0.5*w(L)*phi(L)
        k00 = (D * dN0 * dN0 - D_du_q * dN0 * N0 + uq * N0 * dN0 + Sa * N0 * N0) * w_dx
        k01 = (D * dN0 * dN1 - D_du_q * dN0 * N1 + uq * N0 * dN1 + Sa * N0 * N1) * w_dx
        k10 = (D * dN1 * dN0 - D_du_q * dN1 * N0 + uq * N1 * dN0 + Sa * N1 * N0) * w_dx
        k11 = (D * dN1 * dN1 - D_du_q * dN1 * N1 + uq * N1 * dN1 + Sa * N1 * N1) * w_dx

        m00 = nuSf * N0 * N0 * w_dx
        m01 = nuSf * N0 * N1 * w_dx
        m11 = nuSf * N1 * N1 * w_dx

        diag_A[:-1] += k00
        diag_A[1:] += k11
        upper_A += k01
        lower_A += k10

        diag_B[:-1] += m00
        diag_B[1:] += m11
        upper_B += m01
        lower_B += m01

    # Marshak zero-incoming-current boundary terms at x = 0 and x = L
    diag_A[0] += 0.5
    diag_A[-1] += 0.5

    A_mat = sparse.diags([lower_A, diag_A, upper_A], offsets=[-1, 0, 1], format="csc")
    B_mat = sparse.diags([lower_B, diag_B, upper_B], offsets=[-1, 0, 1], format="csr")
    lu = spla.splu(A_mat)

    phi = np.sin(np.linspace(0.1, math.pi - 0.1, n_nodes))
    phi /= np.linalg.norm(phi)
    keff = 1.0

    for _ in range(max_iter):
        rhs = B_mat.dot(phi)
        phi_next = lu.solve(rhs)
        if np.sum(phi_next) < 0.0:
            phi_next = -phi_next
        keff_next = float(np.dot(phi_next, rhs) / np.dot(phi, rhs))
        norm = np.linalg.norm(phi_next)
        if norm == 0.0:
            raise RuntimeError("Flux collapsed to zero during power iteration.")
        phi_next /= norm
        rel_err = max(abs(keff_next - keff) / max(keff_next, 1e-12), float(np.max(np.abs(phi_next - phi))))
        phi = phi_next
        keff = keff_next
        if rel_err < tol_power:
            break

    phi = np.maximum(phi, 0.0)
    phi_cell = 0.5 * (phi[:-1] + phi[1:])
    return keff, phi, phi_cell


def solve_th_fvm(
    spec: CoreSpec,
    q_vol_W_m3: np.ndarray,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    float,
    tuple[float, float, float],
]:
    """Integrate 1D steady mass, momentum, and energy balances (Eqs. 14-16) across N cells.

    Exact integral of Eqs. (14)-(16) across cell interfaces:
      rho * u = G = rho0 * u0
      p + G * u = p0 + G * u0                  (Rayleigh line)
      h + 0.5 * u^2 = h0 + 0.5 * u0^2 + Q_cum / G
    Cell-center state is evaluated at the midpoint cumulative enthalpy of cell i, while the
    exact core-exit state at x = L is returned separately for the downstream nozzle.
    """
    N = spec.n_cells
    dx_m = spec.L_m / N
    p0_Pa = spec.p0_bar * 1.0e5
    rho0, h0 = water_state_pt(p0_Pa, spec.T0_K)
    G = rho0 * spec.u0_m_s
    mdot = G * spec.area_m2
    P_mom = p0_Pa + G * spec.u0_m_s
    H0 = h0 + 0.5 * spec.u0_m_s * spec.u0_m_s

    def _solve_rayleigh_point(H_target: float, u_init: float, label: str) -> tuple[float, float, float, float, float, float]:
        u_c = u_init
        for _ in range(35):
            p_c = P_mom - G * u_c
            h_c = H_target - 0.5 * u_c * u_c
            if p_c <= 1.0e4:
                raise RayleighChokingError(
                    f"Rayleigh pressure vanished at {label} (u={u_c:.1f} m/s): flow thermally choked."
                )
            rho_c, T_c, x_c = water_state_ph(p_c, h_c)
            u_next = G / rho_c
            if abs(u_next - u_c) <= 1.0e-9 * max(1.0, u_next):
                u_c = u_next
                break
            u_c = 0.7 * u_next + 0.3 * u_c
        else:
            raise RayleighChokingError(
                f"Subsonic Rayleigh iteration failed to converge at {label} (likely near sonic choking)."
            )
        p_c = P_mom - G * u_c
        h_c = H_target - 0.5 * u_c * u_c
        rho_c, T_c, x_c = water_state_ph(p_c, h_c)
        return u_c, p_c, h_c, rho_c, T_c, x_c

    u_arr = np.empty(N, dtype=np.float64)
    p_arr = np.empty(N, dtype=np.float64)
    h_arr = np.empty(N, dtype=np.float64)
    T_arr = np.empty(N, dtype=np.float64)
    rho_arr = np.empty(N, dtype=np.float64)
    x_arr = np.empty(N, dtype=np.float64)

    q_cum_prev = 0.0
    u_guess = spec.u0_m_s

    for i in range(N):
        dq = float(q_vol_W_m3[i]) * dx_m
        q_mid = q_cum_prev + 0.5 * dq
        q_cum_prev += dq
        u_c, p_c, h_c, rho_c, T_c, x_c = _solve_rayleigh_point(H0 + q_mid / G, u_guess, f"cell {i}")
        u_arr[i] = u_c
        p_arr[i] = p_c
        h_arr[i] = h_c
        T_arr[i] = T_c
        rho_arr[i] = rho_c
        x_arr[i] = x_c
        u_guess = u_c

    u_out, p_out, h_out, _, _, _ = _solve_rayleigh_point(H0 + q_cum_prev / G, u_guess, "core outlet")
    return u_arr, p_arr, h_arr, T_arr, rho_arr, x_arr, mdot, (u_out, p_out, h_out)


def solve_coupled_core(
    spec: CoreSpec,
    ndata: NuclearData1G,
    power_W: float,
    tol_outer: float = 1.0e-10,
    tol_power: float = 1.0e-6,
    max_outer: int = 400,
    relax: float = 0.6,
) -> AxialField:
    """Iterate between 1D FEM neutronics and 1D FVM thermal hydraulics at fixed power_W."""
    N = spec.n_cells
    dx_m = spec.L_m / N
    x_m = (np.arange(N, dtype=np.float64) + 0.5) * dx_m
    L_cm = spec.L_m * 100.0
    dV_cm3 = (spec.area_m2 * 1.0e4) * (dx_m * 100.0)
    E_fiss_J = ndata.E_fiss_MeV * MEV_TO_J

    p0_Pa = spec.p0_bar * 1.0e5
    rho0, h0 = water_state_pt(p0_Pa, spec.T0_K)

    u = np.full(N, spec.u0_m_s, dtype=np.float64)
    p = np.full(N, p0_Pa, dtype=np.float64)
    h = np.full(N, h0, dtype=np.float64)
    T = np.full(N, spec.T0_K, dtype=np.float64)
    rho = np.full(N, rho0, dtype=np.float64)
    x_st = np.zeros(N, dtype=np.float64)
    phi_cell = np.ones(N, dtype=np.float64)
    phi_node = np.ones(N + 1, dtype=np.float64)
    keff = 1.0
    mdot = rho0 * spec.u0_m_s * spec.area_m2

    converged = False
    it = 0
    for it in range(1, max_outer + 1):
        Sa_corr, Sf, D, _ = ndata.evaluate_region(rho, T, spec.R_cm)
        keff_new, phi_node_raw, phi_cell_raw = solve_neutronics_fem(
            L_cm=L_cm,
            u_cm_s=u * 100.0,
            Sigma_a_corr_cm=Sa_corr,
            Sigma_f_cm=Sf,
            D_cm=D,
            nu=ndata.nu,
            v_cm_s=ndata.v_cm_s,
            tol_power=tol_power,
        )

        # Normalize scalar flux to specified total fission power_W
        fiss_rate_raw = float(np.sum(phi_cell_raw * Sf) * dV_cm3)
        if power_W > 0.0:
            scale = (power_W / E_fiss_J) / fiss_rate_raw
        else:
            scale = 1.0
        phi_node_new = phi_node_raw * scale
        phi_cell_new = phi_cell_raw * scale

        # Volumetric heat source [W/m^3]: 1 W/cm^3 = 1e6 W/m^3
        q_vol = phi_cell_new * Sf * E_fiss_J * 1.0e6

        if power_W == 0.0:
            _, _, x0 = water_state_ph(p0_Pa, h0)
            x_st = np.full(N, x0, dtype=np.float64)
            phi_node, phi_cell, keff = phi_node_new, phi_cell_new, keff_new
            outlet_state = (spec.u0_m_s, p0_Pa, h0)
            converged = True
            break

        u_th, p_th, h_th, T_th, rho_th, x_th, mdot, outlet_state = solve_th_fvm(spec, q_vol)

        # Adaptive under-relaxation when boiling front moves
        w = relax if it > 2 else 1.0
        u_next = w * u_th + (1.0 - w) * u
        p_next = w * p_th + (1.0 - w) * p
        h_next = w * h_th + (1.0 - w) * h
        T_next = w * T_th + (1.0 - w) * T
        rho_next = w * rho_th + (1.0 - w) * rho

        def _rel(a: np.ndarray, b: np.ndarray) -> float:
            return float(np.max(np.abs(a - b) / np.maximum(np.abs(a), 1.0e-12)))

        err = max(
            _rel(u_next, u),
            _rel(p_next, p),
            _rel(h_next, h),
            _rel(rho_next, rho),
            _rel(phi_cell_new, phi_cell),
            abs(keff_new - keff) / max(keff_new, 1.0e-12),
        )

        u, p, h, T, rho, x_st = u_next, p_next, h_next, T_next, rho_next, x_th
        phi_node, phi_cell, keff = phi_node_new, phi_cell_new, keff_new

        if err < tol_outer:
            converged = True
            break
        if it == 80:
            relax = min(relax, 0.3)

    Sa_corr, Sf, D, _ = ndata.evaluate_region(rho, T, spec.R_cm)
    q_vol = phi_cell * Sf * E_fiss_J * 1.0e6 if power_W > 0.0 else np.zeros(N)
    E_dep_MJ_kg = (power_W / mdot) * 1.0e-6

    # Check Eq. (19) of Kraus et al.: total fission rate divided by U-235 flow rate (or core inventory)
    # Wait: let's check both U-235 mass flow rate mdot * n_U235_per_kg and static inventory!
    total_fissions_per_s = power_W / E_fiss_J
    u235_flow_per_s = mdot * ndata.u235_atoms_per_kg
    fission_yield_pct = 100.0 * (total_fissions_per_s / u235_flow_per_s) if u235_flow_per_s > 0 else 0.0

    # Boiling onset: first 1-based region index with wet two-phase steam quality 0 < x_st < 1
    boil_idx = np.where((x_st > 1.0e-6) & (x_st < 1.0 - 1.0e-6) & (T < 647.096))[0]
    boiling_onset = int(boil_idx[0] + 1) if len(boil_idx) > 0 else None

    return AxialField(
        x_m=x_m,
        dx_m=dx_m,
        u_m_s=u,
        p_Pa=p,
        h_J_kg=h,
        T_K=T,
        rho_kg_m3=rho,
        x_steam=x_st,
        phi_node_cm2_s=phi_node,
        phi_cell_cm2_s=phi_cell,
        q_vol_W_m3=q_vol,
        Sigma_a_corr_cm=Sa_corr,
        Sigma_f_cm=Sf,
        D_cm=D,
        keff=keff,
        power_W=power_W,
        mdot_kg_s=mdot,
        E_dep_MJ_kg=E_dep_MJ_kg,
        fission_yield_pct=fission_yield_pct,
        boiling_onset_region=boiling_onset,
        converged=converged,
        outer_iters=it,
        outlet_u_m_s=outlet_state[0],
        outlet_p_Pa=outlet_state[1],
        outlet_h_J_kg=outlet_state[2],
    )


def find_critical_power(
    spec: CoreSpec,
    ndata: NuclearData1G,
    tol_keff: float = 1.0e-4,
    tol_outer: float = 1.0e-10,
    max_secant: int = 40,
) -> AxialField | None:
    """Find steady-state power P > 0 where keff(P) = 1 within tol_keff, or return None if subcritical."""
    zero_field = solve_coupled_core(spec, ndata, power_W=0.0, tol_outer=tol_outer)
    if zero_field.keff < 1.0 - tol_keff:
        return None
    if abs(zero_field.keff - 1.0) <= tol_keff:
        return zero_field

    # Bracket [P_low, P_high] using sensible liquid-heating scale mdot * dh_subcooled
    p0_MPa = spec.p0_bar * 1.0e-1
    Tsat = IAPWS97(P=p0_MPa, x=0.0).T if p0_MPa < 22.064 else 650.0
    h_sat_L = IAPWS97(P=p0_MPa, x=0.0).h * 1.0e3 if p0_MPa < 22.064 else 1.8e6
    _, h0 = water_state_pt(spec.p0_bar * 1.0e5, spec.T0_K)
    P_scale = max(1.0e5, zero_field.mdot_kg_s * max(1.0e5, h_sat_L - h0))

    p0 = 0.0
    f0 = zero_field.keff - 1.0
    p1 = 0.5 * P_scale

    def _safe_eval(pw: float) -> AxialField | None:
        try:
            return solve_coupled_core(spec, ndata, power_W=pw, tol_outer=tol_outer)
        except (RayleighChokingError, EOSOutOfRangeError):
            return None

    # Find an upper power p1 that is subsonic/in-range and has keff(p1) <= 1
    state1 = _safe_eval(p1)
    while state1 is None:
        p1 *= 0.5
        if p1 < 1.0:
            raise RayleighChokingError("Inlet flow is already choked at zero power.")
        state1 = _safe_eval(p1)

    f1 = state1.keff - 1.0
    for _ in range(30):
        if f1 <= 0.0:
            break
        p_try = p1 * 1.5
        st_try = _safe_eval(p_try)
        if st_try is not None:
            p0, f0 = p1, f1
            p1, state1, f1 = p_try, st_try, st_try.keff - 1.0
            if abs(f1) <= tol_keff:
                return state1
        else:
            # Choking lies between p1 (unchoked, f1 > 0) and p_try (choked): bisect toward choking wall
            lo, hi = p1, p_try
            for _ in range(20):
                mid = 0.5 * (lo + hi)
                st_mid = _safe_eval(mid)
                if st_mid is None:
                    hi = mid
                else:
                    lo, state1, f1 = mid, st_mid, st_mid.keff - 1.0
                    if f1 <= 0.0:
                        p1 = mid
                        break
            else:
                # Reached Rayleigh choking ceiling with keff still > 1!
                raise RayleighChokingError(
                    f"Flow thermally chokes at P={lo*1e-6:.2f} MW with keff={state1.keff:.4f} > 1."
                )
            break

    # Guarded secant / Brent root search on [p0, p1] where f(p0) > 0 > f(p1)
    best_state = state1
    a, fa = p0, f0
    b, fb = p1, f1
    for _ in range(max_secant):
        if abs(fb) <= tol_keff:
            return best_state
        # Secant step guarded inside [a, b]
        if abs(fb - fa) > 1.0e-14:
            p_next = b - fb * (b - a) / (fb - fa)
        else:
            p_next = 0.5 * (a + b)
        margin = 0.05 * (b - a)
        if not (a + margin < p_next < b - margin):
            p_next = 0.5 * (a + b)

        st = solve_coupled_core(spec, ndata, power_W=p_next, tol_outer=tol_outer)
        fn = st.keff - 1.0
        best_state = st
        if abs(fn) <= tol_keff:
            return st
        if fn > 0.0:
            a, fa = p_next, fn
        else:
            b, fb = p_next, fn
    return best_state


def _mixture_sound_speed(
    p_MPa: float,
    x_st: float,
    mode: Literal["hem_landau", "wood_frozen"] = "hem_landau",
) -> tuple[float, float, float, float]:
    """Compute (c_m_s, rho_kg_m3, Tsat_K, h_J_kg) for wet steam at pressure p_MPa and quality x_st."""
    satL = IAPWS97(P=p_MPa, x=0.0)
    satV = IAPWS97(P=p_MPa, x=1.0)
    Tsat = float(satL.T)
    rhoL, rhoV = float(satL.rho), float(satV.rho)
    cL, cV = float(satL.w), float(satV.w)
    v = x_st / rhoV + (1.0 - x_st) / rhoL
    rho = 1.0 / v
    h_J = (x_st * float(satV.h) + (1.0 - x_st) * float(satL.h)) * 1.0e3

    inv_rc2 = x_st / (rhoV * cV) ** 2 + (1.0 - x_st) / (rhoL * cL) ** 2
    if mode == "hem_landau":
        eps = 1.0e-4 * p_MPa
        sL_p = IAPWS97(P=p_MPa + eps, x=0.0).s * 1.0e3
        sL_m = IAPWS97(P=p_MPa - eps, x=0.0).s * 1.0e3
        sV_p = IAPWS97(P=p_MPa + eps, x=1.0).s * 1.0e3
        sV_m = IAPWS97(P=p_MPa - eps, x=1.0).s * 1.0e3
        dSL_dp = (sL_p - sL_m) / (2.0 * eps * 1.0e6)
        dSV_dp = (sV_p - sV_m) / (2.0 * eps * 1.0e6)
        cpL = float(satL.cp) * 1.0e3
        cpV = float(satV.cp) * 1.0e3
        inv_rc2 += Tsat * (x_st / cpV * dSV_dp**2 + (1.0 - x_st) / cpL * dSL_dp**2)

    c = 1.0 / (rho * math.sqrt(inv_rc2))
    return c, rho, Tsat, h_J


def solve_hem_nozzle(
    field: AxialField,
    A_core_m2: float,
    A_out_m2: float | None = None,
    p_ambient_Pa: float = 0.0,
    g_m_s2: float = 9.81,
    sound_speed_mode: Literal["hem_landau", "wood_frozen"] = "hem_landau",
) -> NozzleResult:
    """Expand plenum-exit wet steam isentropically through a choked de Laval nozzle (Eqs. 20-22)."""
    if A_out_m2 is None:
        A_out_m2 = A_core_m2

    p_in_MPa = (field.outlet_p_Pa if field.outlet_p_Pa > 0.0 else float(field.p_Pa[-1])) * 1.0e-6
    h_in_kJ = (field.outlet_h_J_kg if field.outlet_h_J_kg > 0.0 else float(field.h_J_kg[-1])) * 1.0e-3
    u_in = field.outlet_u_m_s if field.outlet_u_m_s > 0.0 else float(field.u_m_s[-1])
    mdot = field.mdot_kg_s

    st_in = IAPWS97(P=p_in_MPa, h=h_in_kJ)
    S0_kJ = float(st_in.s)
    x_in = float(st_in.x)
    c_in, rho_in, T_in, _ = _mixture_sound_speed(p_in_MPa, x_in, mode=sound_speed_mode)
    H0_J = h_in_kJ * 1.0e3 + 0.5 * u_in * u_in

    entry = NozzleState(
        u_m_s=u_in,
        h_kJ_kg=h_in_kJ,
        T_K=T_in,
        p_bar=p_in_MPa * 10.0,
        A_m2=A_core_m2,
        x_steam_pct=100.0 * x_in,
        rho_kg_m3=rho_in,
        c_m_s=c_in,
    )

    def _eval(p_MPa: float) -> tuple[float, float, float, float, float, float]:
        satL = IAPWS97(P=p_MPa, x=0.0)
        satV = IAPWS97(P=p_MPa, x=1.0)
        x = (S0_kJ - float(satL.s)) / (float(satV.s) - float(satL.s))
        c, rho, T, h_J = _mixture_sound_speed(p_MPa, x, mode=sound_speed_mode)
        u = math.sqrt(max(0.0, 2.0 * (H0_J - h_J)))
        return u, c, rho, T, h_J * 1.0e-3, x

    p_throat_MPa = brentq(lambda P: _eval(P)[0] - _eval(P)[1], 0.05 * p_in_MPa, 0.995 * p_in_MPa)
    u_t, c_t, rho_t, T_t, h_t, x_t = _eval(p_throat_MPa)
    A_t = mdot / (rho_t * u_t)
    throat = NozzleState(
        u_m_s=u_t,
        h_kJ_kg=h_t,
        T_K=T_t,
        p_bar=p_throat_MPa * 10.0,
        A_m2=A_t,
        x_steam_pct=100.0 * x_t,
        rho_kg_m3=rho_t,
        c_m_s=c_t,
    )

    p_exit_MPa = brentq(
        lambda P: mdot / (_eval(P)[2] * _eval(P)[0]) - A_out_m2,
        1.0e-3,
        0.99 * p_throat_MPa,
    )
    u_e, c_e, rho_e, T_e, h_e, x_e = _eval(p_exit_MPa)
    exit_st = NozzleState(
        u_m_s=u_e,
        h_kJ_kg=h_e,
        T_K=T_e,
        p_bar=p_exit_MPa * 10.0,
        A_m2=A_out_m2,
        x_steam_pct=100.0 * x_e,
        rho_kg_m3=rho_e,
        c_m_s=c_e,
    )

    F_N = mdot * u_e + (p_exit_MPa * 1.0e6 - p_ambient_Pa) * A_out_m2
    Isp = F_N / (mdot * g_m_s2)
    return NozzleResult(
        entry=entry,
        throat=throat,
        exit=exit_st,
        F_thrust_MN=F_N * 1.0e-6,
        Isp_s=Isp,
        sound_speed_model=sound_speed_mode,
    )
