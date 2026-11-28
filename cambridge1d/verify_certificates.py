"""Independent conservation-law, EOS-realizability, 3-station nozzle, and root-bracket auditor.

Implements an independent verification gate (#tooth style) over exported 1D steady states:
- Rejects non-finite values (NaN/Inf), non-1D or mismatched-length arrays, and non-positive flows
  up front so NaN comparisons or NumPy singleton broadcasting can never mask a violation.
- Verifies independent physical invariants cell-by-cell:
    1. Mass flux: rho_i * u_i == G_0
    2. True momentum flux: p_i + rho_i * u_i^2 == p_0 + rho_0 * u_0^2
    3. Midpoint stagnation enthalpy: h_i + 0.5 * u_i^2 == H_0 + (sum_{j<i} q_j + 0.5 * q_i) * dz / G_0
    4. Thermodynamic EOS realizability: rho_i == rho_IF97(p_i, h_i)
- Verifies all three nozzle stations (entry, throat, exit) simultaneously for positive velocity
  and area, mass-flow continuity (rho * u * A), stagnation enthalpy (h + 0.5 * u^2), entropy
  differences (s - s_entry), declared sonic throat Mach == 1, thrust balance, and U-235 burnup.
- Verifies root-search traces for both a genuine sign-changing power bracket (P_pos != P_neg with
  f(P_pos) > 0 and f(P_neg) < 0, unless already at an exact root) AND convergence of the final
  returned state (|f_final| <= tol_k).
"""

from __future__ import annotations

from dataclasses import dataclass
import json
import math
from pathlib import Path

import CoolProp.CoolProp as CP
import numpy as np

from .model import IAPWS97, NuclearData1G, _mixture_sound_speed


MEV_TO_J = 1.602176634e-13


@dataclass(frozen=True)
class AuditVerdict:
    ok: bool
    refusal_clauses: tuple[str, ...]
    diagnostics: dict[str, float]


def _require_1d_finite(arrays: dict[str, np.ndarray]) -> list[str]:
    clauses: list[str] = []
    lengths: set[int] = set()
    for name, arr in arrays.items():
        if arr.ndim != 1 or arr.size == 0:
            clauses.append(f"invalidArrayShape({name}:shape={arr.shape})")
            continue
        lengths.add(int(arr.size))
        if not np.all(np.isfinite(arr)):
            clauses.append(f"nonFiniteDataViolated({name})")
    if len(lengths) > 1:
        clauses.append(f"mismatchedArrayLengths({sorted(lengths)})")
    return clauses


def audit_1d_core_profile(
    profile: dict,
    p0_bar: float = 100.0,
    T0_K: float = 293.0,
    u0_m_s: float = 2.0,
    L_m: float = 3.0,
    tol_mass_rel: float = 1.0e-5,
    tol_mom_Pa: float = 5.0,
    tol_enth_J_kg: float = 20.0,
    tol_eos_rel: float = 1.0e-4,
) -> AuditVerdict:
    """Verify mass, true momentum, stagnation enthalpy, and IF97 EOS realizability on a 1D profile."""
    if not (math.isfinite(p0_bar) and math.isfinite(T0_K) and math.isfinite(u0_m_s) and math.isfinite(L_m)):
        return AuditVerdict(ok=False, refusal_clauses=("nonFiniteInletSpec",), diagnostics={})
    if p0_bar <= 0.0 or T0_K <= 0.0 or u0_m_s <= 0.0 or L_m <= 0.0:
        return AuditVerdict(ok=False, refusal_clauses=("nonPositiveInletSpec",), diagnostics={})

    rho = np.asarray(profile["rho_kg_m3"], dtype=np.float64)
    u = np.asarray(profile["u_m_s"], dtype=np.float64)
    p_Pa = np.asarray(profile["p_bar"], dtype=np.float64) * 1.0e5
    h_J = np.asarray(profile["h_kJ_kg"], dtype=np.float64) * 1.0e3
    q_W = np.asarray(profile["q_vol_MW_m3"], dtype=np.float64) * 1.0e6

    shape_clauses = _require_1d_finite({"rho": rho, "u": u, "p": p_Pa, "h": h_J, "q": q_W})
    if shape_clauses:
        return AuditVerdict(ok=False, refusal_clauses=tuple(shape_clauses), diagnostics={})
    if np.any(rho <= 0.0) or np.any(u <= 0.0) or np.any(p_Pa <= 0.0):
        return AuditVerdict(ok=False, refusal_clauses=("nonPhysicalPositiveStateViolated",), diagnostics={})

    if97 = CP.AbstractState("IF97", "Water")
    p0_Pa = p0_bar * 1.0e5
    if97.update(CP.PT_INPUTS, p0_Pa, T0_K)
    rho0 = float(if97.rhomass())
    h0 = float(if97.hmass())

    G0 = rho0 * u0_m_s
    P_mom0 = p0_Pa + rho0 * u0_m_s * u0_m_s
    H0 = h0 + 0.5 * u0_m_s * u0_m_s

    N = int(rho.size)
    dz = L_m / N

    mass_res = float(np.max(np.abs(rho * u - G0) / G0))
    # Independent momentum flux p + rho * u^2 (does not substitute G0 * u)
    mom_err_Pa = float(np.max(np.abs((p_Pa + rho * u * u) - P_mom0)))

    q_cum = np.cumsum(q_W) * dz
    q_mid = q_cum - 0.5 * q_W * dz
    H_expected = H0 + q_mid / G0
    H_actual = h_J + 0.5 * u * u
    enth_err_J_kg = float(np.max(np.abs(H_actual - H_expected)))

    # Independent EOS realizability check at every cell (p_i, h_i)
    rho_eos = np.empty(N, dtype=np.float64)
    clauses: list[str] = []
    for i in range(N):
        try:
            if97.update(CP.HmassP_INPUTS, float(h_J[i]), float(p_Pa[i]))
            rho_eos[i] = float(if97.rhomass())
        except Exception:
            clauses.append(f"eosOutOfDomainViolated(cell={i})")
            break

    eos_rel_err = float(np.max(np.abs(rho - rho_eos) / rho_eos)) if not clauses else float("inf")

    if not math.isfinite(mass_res) or mass_res > tol_mass_rel:
        clauses.append(f"massConservationViolated(max_rel={mass_res:.3e})")
    if not math.isfinite(mom_err_Pa) or mom_err_Pa > tol_mom_Pa:
        clauses.append(f"momentumConservationViolated(max_Pa={mom_err_Pa:.3e})")
    if not math.isfinite(enth_err_J_kg) or enth_err_J_kg > tol_enth_J_kg:
        clauses.append(f"enthalpyBalanceViolated(max_J_kg={enth_err_J_kg:.3e})")
    if not math.isfinite(eos_rel_err) or eos_rel_err > tol_eos_rel:
        clauses.append(f"eosRealizabilityViolated(max_rel={eos_rel_err:.3e})")

    return AuditVerdict(
        ok=(len(clauses) == 0),
        refusal_clauses=tuple(clauses),
        diagnostics={
            "max_rel_mass_residual": mass_res,
            "max_momentum_error_Pa": mom_err_Pa,
            "max_enthalpy_error_J_kg": enth_err_J_kg,
            "max_eos_density_rel_error": eos_rel_err,
        },
    )


def audit_nozzle_and_table_consistency(
    p0_bar: float,
    T0_K: float,
    u0_m_s: float,
    E_dep_MJ_kg: float,
    fission_yield_pct: float,
    entry: dict,
    throat: dict,
    exit_st: dict,
    declared_sound_speed_mode: str = "hem_landau",
    tol_enth_rel: float = 0.01,
    tol_mach: float = 0.015,
    tol_station_H_J_kg: float = 500.0,
    tol_entropy_J_kg_K: float = 10.0,
    tol_mdot_rel: float = 0.06,
    tol_burnup_rel: float = 0.05,
) -> AuditVerdict:
    """Verify core-to-nozzle enthalpy, 3-station mass/energy/entropy invariants, throat Mach=1, and burnup."""
    if declared_sound_speed_mode not in ("hem_landau", "wood_frozen"):
        raise ValueError(f"Unsupported declared_sound_speed_mode: {declared_sound_speed_mode}")

    clauses: list[str] = []
    stations = [("entry", entry), ("throat", throat), ("exit", exit_st)]
    H_stations: list[float] = []
    s_stations: list[float] = []
    mdot_stations: list[float] = []

    for sname, st in stations:
        u_s = float(st["u_m_s"])
        p_b = float(st["p_bar"])
        h_kJ = float(st["h_kJ_kg"])
        A_s = float(st["A_m2"])
        x_pct = float(st["x_steam_pct"])
        vals = [u_s, p_b, h_kJ, A_s, x_pct]
        if not all(math.isfinite(v) for v in vals):
            return AuditVerdict(ok=False, refusal_clauses=(f"nonFiniteStationData({sname})",), diagnostics={})
        if u_s <= 0.0 or p_b <= 0.0 or A_s <= 0.0 or not (0.0 <= x_pct <= 100.0):
            clauses.append(f"stationPhysicalBoundsViolated({sname})")
            continue
        st_iapws = IAPWS97(P=p_b * 0.1, h=h_kJ)
        rho_s = float(st.get("rho_kg_m3", st_iapws.rho))
        if not math.isfinite(rho_s) or rho_s <= 0.0:
            clauses.append(f"stationDensityViolated({sname})")
            continue
        H_stations.append(h_kJ * 1.0e3 + 0.5 * u_s * u_s)
        s_stations.append(float(st_iapws.s) * 1.0e3)
        mdot_stations.append(rho_s * u_s * A_s)

    if clauses:
        return AuditVerdict(ok=False, refusal_clauses=tuple(clauses), diagnostics={})

    if97 = CP.AbstractState("IF97", "Water")
    if97.update(CP.PT_INPUTS, p0_bar * 1.0e5, T0_K)
    H0_in = float(if97.hmass()) + 0.5 * u0_m_s * u0_m_s

    dH_actual_MJ = (H_stations[0] - H0_in) * 1.0e-6
    if E_dep_MJ_kg <= 0.0:
        return AuditVerdict(ok=False, refusal_clauses=("nonPositiveDepositedEnergy",), diagnostics={})
    enth_rel_err = abs(dH_actual_MJ - E_dep_MJ_kg) / E_dep_MJ_kg

    max_nozzle_dH = max(abs(H_stations[1] - H_stations[0]), abs(H_stations[2] - H_stations[0]))
    max_nozzle_ds = max(abs(s_stations[1] - s_stations[0]), abs(s_stations[2] - s_stations[0]))
    max_mdot_rel = max(abs(mdot_stations[1] - mdot_stations[0]), abs(mdot_stations[2] - mdot_stations[0])) / mdot_stations[0]

    c_decl, _, _, _ = _mixture_sound_speed(
        float(throat["p_bar"]) * 0.1,
        float(throat["x_steam_pct"]) * 0.01,
        mode=declared_sound_speed_mode,  # type: ignore[arg-type]
    )
    mach_throat = float(throat["u_m_s"]) / c_decl
    mach_err = abs(mach_throat - 1.0)

    ndata = NuclearData1G.kraus_table_ii()
    fissions_per_kg = (E_dep_MJ_kg * 1.0e6) / (ndata.E_fiss_MeV * MEV_TO_J)
    true_yield_pct = 100.0 * fissions_per_kg / ndata.u235_atoms_per_kg
    burnup_rel_err = abs(fission_yield_pct - true_yield_pct) / true_yield_pct

    if enth_rel_err > tol_enth_rel:
        clauses.append(f"enthalpyBalanceViolated(rel_err={enth_rel_err:.4f})")
    if max_nozzle_dH > tol_station_H_J_kg:
        clauses.append(f"nozzleStagnationEnthalpyViolated(max_dH={max_nozzle_dH:.1f})")
    if max_nozzle_ds > tol_entropy_J_kg_K:
        clauses.append(f"isentropicNozzleViolated(max_ds={max_nozzle_ds:.2f})")
    if max_mdot_rel > tol_mdot_rel:
        clauses.append(f"nozzleMassContinuityViolated(max_rel={max_mdot_rel:.4f})")
    if mach_err > tol_mach:
        clauses.append(f"sonicThroatViolated(M_declared={mach_throat:.4f})")
    if burnup_rel_err > tol_burnup_rel:
        clauses.append(f"burnupInventoryViolated(ratio={fission_yield_pct / true_yield_pct:.2f}x)")

    return AuditVerdict(
        ok=(len(clauses) == 0),
        refusal_clauses=tuple(clauses),
        diagnostics={
            "dH_entry_minus_inlet_MJ_kg": dH_actual_MJ,
            "reported_E_dep_MJ_kg": E_dep_MJ_kg,
            "enthalpy_rel_error": enth_rel_err,
            "max_nozzle_stagnation_drift_J_kg": max_nozzle_dH,
            "max_nozzle_entropy_drift_J_kg_K": max_nozzle_ds,
            "max_nozzle_mdot_rel_drift": max_mdot_rel,
            "declared_throat_sound_speed_m_s": c_decl,
            "throat_mach_under_declared_law": mach_throat,
            "true_single_pass_burnup_pct": true_yield_pct,
            "reported_burnup_pct": fission_yield_pct,
        },
    )


def audit_critical_power_search_trace(
    history: list[dict],
    returned_power_MW: float | None = None,
    returned_keff: float | None = None,
    tol_k: float = 0.0035,
) -> AuditVerdict:
    """Verify strict two-sided power bracketing (or exact zero-power hit) AND final-state convergence."""
    if not history:
        return AuditVerdict(ok=False, refusal_clauses=("emptySearchHistory",), diagnostics={})

    valid: list[tuple[float, float]] = []
    for idx, pt in enumerate(history):
        if pt.get("choked"):
            continue
        if "power_MW" not in pt or "keff_flow" not in pt:
            return AuditVerdict(ok=False, refusal_clauses=(f"missingHistoryFields(step={idx})",), diagnostics={})
        p_mw = float(pt["power_MW"])
        k_val = float(pt["keff_flow"])
        if not (math.isfinite(p_mw) and math.isfinite(k_val)) or p_mw < 0.0:
            return AuditVerdict(ok=False, refusal_clauses=(f"nonFiniteHistoryEntry(step={idx})",), diagnostics={})
        valid.append((p_mw, k_val - 1.0))

    if not valid:
        return AuditVerdict(ok=False, refusal_clauses=("noUnchokedEvaluations",), diagnostics={})

    final_p, final_f = (
        (float(returned_power_MW), float(returned_keff) - 1.0)
        if (returned_power_MW is not None and returned_keff is not None)
        else valid[-1]
    )
    if not (math.isfinite(final_p) and math.isfinite(final_f)):
        return AuditVerdict(ok=False, refusal_clauses=("nonFiniteReturnedState",), diagnostics={})

    pos_powers = {p for p, f in valid if f > 0.0}
    neg_powers = {p for p, f in valid if f < 0.0}
    exact_hit = any(abs(f) == 0.0 for _, f in valid)
    has_distinct_bracket = any(pp != pn for pp in pos_powers for pn in neg_powers)

    clauses: list[str] = []
    if not (has_distinct_bracket or exact_hit):
        clauses.append("unbracketedRootViolated")
    if abs(final_f) > tol_k:
        clauses.append(f"returnedStateExceedsTolerance(final_dk={abs(final_f):.4f})")

    return AuditVerdict(
        ok=(len(clauses) == 0),
        refusal_clauses=tuple(clauses),
        diagnostics={
            "final_power_MW": final_p,
            "final_abs_keff_minus_1": abs(final_f),
            "has_distinct_sign_bracket": float(has_distinct_bracket),
        },
    )


def run_tooth_verification_suite(repro_json: Path) -> dict:
    """Run positive acceptance checks and #tooth falsifiability checks against planted violations."""
    data = json.loads(repro_json.read_text())
    sel = data["selected_3m_core"]
    prof = data["selected_3m_profile"]

    v_core = audit_1d_core_profile(prof, p0_bar=100.0, T0_K=293.0, u0_m_s=2.0, L_m=3.0)
    if not v_core.ok:
        raise RuntimeError(f"Expected cambridge1d core profile to pass audit: {v_core.refusal_clauses}")

    v_noz_ours = audit_nozzle_and_table_consistency(
        p0_bar=100.0,
        T0_K=293.0,
        u0_m_s=2.0,
        E_dep_MJ_kg=sel["E_dep_MJ_kg"],
        fission_yield_pct=sel["fission_yield_pct_flow"],
        entry=sel["nozzle_hem_landau"]["entry"],
        throat=sel["nozzle_hem_landau"]["throat"],
        exit_st=sel["nozzle_hem_landau"]["exit"],
        declared_sound_speed_mode="hem_landau",
    )
    if not v_noz_ours.ok:
        raise RuntimeError(f"Expected cambridge1d nozzle to pass audit: {v_noz_ours.refusal_clauses}")

    # #tooth 1: Published Kraus et al. Tables V-VI under declared Eq. (22) equilibrium acoustics
    pub = sel["paper_table_V_VI"]
    v_kraus = audit_nozzle_and_table_consistency(
        p0_bar=100.0,
        T0_K=293.0,
        u0_m_s=2.0,
        E_dep_MJ_kg=sel["paper_E_dep_MJ_kg"],
        fission_yield_pct=sel["paper_fission_yield_pct"],
        entry=pub["entry"],
        throat=pub["throat"],
        exit_st=pub["exit"],
        declared_sound_speed_mode="hem_landau",
    )
    req_kraus = ("enthalpyBalanceViolated", "sonicThroatViolated", "burnupInventoryViolated")
    if v_kraus.ok or not all(any(tag in c for c in v_kraus.refusal_clauses) for tag in req_kraus):
        raise RuntimeError(f"Expected Kraus Table V-VI refusal on {req_kraus}, got {v_kraus.refusal_clauses}")

    # #tooth 2: Wood frozen sound speed clears sonicThroatViolated on Table V
    v_kraus_wood = audit_nozzle_and_table_consistency(
        p0_bar=100.0,
        T0_K=293.0,
        u0_m_s=2.0,
        E_dep_MJ_kg=sel["paper_E_dep_MJ_kg"],
        fission_yield_pct=sel["paper_fission_yield_pct"],
        entry=pub["entry"],
        throat=pub["throat"],
        exit_st=pub["exit"],
        declared_sound_speed_mode="wood_frozen",
    )
    if any("sonicThroatViolated" in c for c in v_kraus_wood.refusal_clauses):
        raise RuntimeError("Wood frozen law failed to clear sonicThroatViolated on Table V")

    # #tooth 3: Planted NaN + violation must NOT mask failure
    nan_prof = {k: list(v) for k, v in prof.items()}
    nan_prof["h_kJ_kg"][3] *= 2.0
    nan_prof["h_kJ_kg"][7] = float("nan")
    v_nan = audit_1d_core_profile(nan_prof)
    if v_nan.ok or not any("nonFiniteDataViolated" in c for c in v_nan.refusal_clauses):
        raise RuntimeError(f"NaN injection bypassed core audit: {v_nan}")

    # #tooth 4: Fake EOS density with algebraically balanced conservation must be refused by EOS realizability
    fake_eos_prof = {
        "rho_kg_m3": [501.36, 501.36],
        "u_m_s": [4.0, 4.0],
        "p_bar": [100.0 + 1002.72 * 2.0 * (2.0 - 4.0) * 1e-5] * 2,
        "h_kJ_kg": [(92660.0 + 2.0 - 8.0) * 1e-3] * 2,
        "q_vol_MW_m3": [0.0, 0.0],
    }
    v_fake_eos = audit_1d_core_profile(fake_eos_prof, p0_bar=100.0, T0_K=293.0, u0_m_s=2.0, L_m=3.0)
    if v_fake_eos.ok or not any("eosRealizabilityViolated" in c for c in v_fake_eos.refusal_clauses):
        raise RuntimeError(f"Fake EOS profile bypassed realizability check: {v_fake_eos}")

    # #tooth 5: Unreversed sign `[1.002]` and un-converged final state `[1.002, 1.20]` must both be refused
    v_one_sided = audit_critical_power_search_trace([{"power_MW": 1000.0, "keff_flow": 1.002}])
    v_bad_final = audit_critical_power_search_trace(
        [{"power_MW": 1000.0, "keff_flow": 1.002}, {"power_MW": 2000.0, "keff_flow": 0.95}],
        returned_power_MW=2000.0,
        returned_keff=0.95,
    )
    if v_one_sided.ok or v_bad_final.ok:
        raise RuntimeError("Root trace auditor failed to reject one-sided or unconverged returned state")

    return {
        "cambridge1d_core_audit": {"ok": v_core.ok, "clauses": list(v_core.refusal_clauses), **v_core.diagnostics},
        "cambridge1d_nozzle_audit": {"ok": v_noz_ours.ok, "clauses": list(v_noz_ours.refusal_clauses), **v_noz_ours.diagnostics},
        "tooth_kraus_tables_under_eq22": {"ok": v_kraus.ok, "clauses": list(v_kraus.refusal_clauses), **v_kraus.diagnostics},
        "tooth_kraus_tables_under_wood_frozen": {"ok": v_kraus_wood.ok, "clauses": list(v_kraus_wood.refusal_clauses)},
        "tooth_nan_injection_refused": {"ok": v_nan.ok, "clauses": list(v_nan.refusal_clauses)},
        "tooth_fake_eos_refused": {"ok": v_fake_eos.ok, "clauses": list(v_fake_eos.refusal_clauses)},
        "tooth_one_sided_root_refused": {"ok": v_one_sided.ok, "clauses": list(v_one_sided.refusal_clauses)},
        "tooth_bad_returned_root_refused": {"ok": v_bad_final.ok, "clauses": list(v_bad_final.refusal_clauses)},
    }
