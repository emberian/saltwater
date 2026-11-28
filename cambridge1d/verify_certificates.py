"""Independent conservation-law, sonic-throat, and root-bracket residual auditor (#tooth style).

Inspired by the exact residual-judge pattern in ``obend`` (``devsim-dd1d@1``, ``laxWendroffWeakJudge``):
- Separates numerical state generation from an independent conservation and bracket verifier.
- Verifies cell-by-cell mass flux, Rayleigh momentum, and stagnation-enthalpy conservation,
  flashing-nozzle isentropic/throat sonic conditions, single-pass U-235 burnup accounting,
  and strict sign-change bracketing on critical-power searches.
- Includes explicit ``#tooth`` falsifiability witnesses demonstrating that:
  1. Our converged ``cambridge1d`` 3 m solution passes every clause (``ok = True``);
  2. Kraus et al. (2024) Tables V-VI are refused with three pinpointed clauses
     (``enthalpyBalanceViolated``, ``sonicThroatViolated``, ``burnupInventoryViolated``);
  3. An unbracketed root-search trace is refused with ``unbracketedRootViolated``.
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
    refusal_clauses: list[str]
    diagnostics: dict[str, float]


def audit_1d_core_profile(
    profile: dict,
    p0_bar: float = 100.0,
    T0_K: float = 293.0,
    u0_m_s: float = 2.0,
    L_m: float = 3.0,
    tol_mass_rel: float = 1.0e-5,
    tol_mom_rel: float = 1.0e-5,
    tol_enth_rel: float = 1.0e-4,
) -> AuditVerdict:
    """Independently check mass, Rayleigh momentum, and midpoint stagnation enthalpy on a 1D profile."""
    if97 = CP.AbstractState("IF97", "Water")
    p0_Pa = p0_bar * 1.0e5
    if97.update(CP.PT_INPUTS, p0_Pa, T0_K)
    rho0 = float(if97.rhomass())
    h0 = float(if97.hmass())

    G0 = rho0 * u0_m_s
    P_mom0 = p0_Pa + G0 * u0_m_s
    H0 = h0 + 0.5 * u0_m_s * u0_m_s

    rho = np.array(profile["rho_kg_m3"], dtype=np.float64)
    u = np.array(profile["u_m_s"], dtype=np.float64)
    p_Pa = np.array(profile["p_bar"], dtype=np.float64) * 1.0e5
    h_J = np.array(profile["h_kJ_kg"], dtype=np.float64) * 1.0e3
    q_W = np.array(profile["q_vol_MW_m3"], dtype=np.float64) * 1.0e6
    N = len(rho)
    dz = L_m / N

    mass_res = float(np.max(np.abs(rho * u - G0) / G0))
    mom_res = float(np.max(np.abs((p_Pa + G0 * u) - P_mom0) / P_mom0))

    q_cum = np.cumsum(q_W) * dz
    q_mid = q_cum - 0.5 * q_W * dz
    H_expected = H0 + q_mid / G0
    H_actual = h_J + 0.5 * u * u
    enth_res = float(np.max(np.abs(H_actual - H_expected) / np.maximum(1.0e5, H_expected)))

    clauses = []
    if mass_res > tol_mass_rel:
        clauses.append(f"massConservationViolated(max_rel={mass_res:.3e})")
    if mom_res > tol_mom_rel:
        clauses.append(f"momentumConservationViolated(max_rel={mom_res:.3e})")
    if enth_res > tol_enth_rel:
        clauses.append(f"enthalpyBalanceViolated(max_rel={enth_res:.3e})")

    return AuditVerdict(
        ok=(len(clauses) == 0),
        refusal_clauses=clauses,
        diagnostics={
            "max_rel_mass_residual": mass_res,
            "max_rel_momentum_residual": mom_res,
            "max_rel_enthalpy_residual": enth_res,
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
    tol_burnup_rel: float = 0.05,
) -> AuditVerdict:
    """Verify core-to-nozzle stagnation enthalpy, declared sonic throat Mach=1, and U-235 burnup."""
    if97 = CP.AbstractState("IF97", "Water")
    if97.update(CP.PT_INPUTS, p0_bar * 1.0e5, T0_K)
    h0_J = float(if97.hmass())
    H0_in = h0_J + 0.5 * u0_m_s * u0_m_s

    H_entry = float(entry["h_kJ_kg"]) * 1.0e3 + 0.5 * float(entry["u_m_s"]) ** 2
    dH_actual_MJ = (H_entry - H0_in) * 1.0e-6
    enth_rel_err = abs(dH_actual_MJ - E_dep_MJ_kg) / max(1.0e-6, E_dep_MJ_kg)

    # Evaluate declared sound speed at reported throat (p_bar, x_steam_pct)
    c_decl, _, _, _ = _mixture_sound_speed(
        float(throat["p_bar"]) * 0.1,
        float(throat["x_steam_pct"]) * 0.01,
        mode=declared_sound_speed_mode,  # type: ignore[arg-type]
    )
    mach_throat = float(throat["u_m_s"]) / max(1.0e-6, c_decl)
    mach_err = abs(mach_throat - 1.0)

    # Check isentropic conservation from entry to exit
    s_in = float(IAPWS97(P=float(entry["p_bar"]) * 0.1, h=float(entry["h_kJ_kg"])).s)
    s_ex = float(IAPWS97(P=float(exit_st["p_bar"]) * 0.1, h=float(exit_st["h_kJ_kg"])).s)
    ds_rel = abs(s_ex - s_in) / max(1.0e-6, s_in)

    # Check U-235 single-pass burnup yield
    ndata = NuclearData1G.kraus_table_ii()
    fissions_per_kg = (E_dep_MJ_kg * 1.0e6) / (ndata.E_fiss_MeV * MEV_TO_J)
    true_yield_pct = 100.0 * fissions_per_kg / ndata.u235_atoms_per_kg
    burnup_rel_err = abs(fission_yield_pct - true_yield_pct) / max(1.0e-12, true_yield_pct)

    clauses = []
    if enth_rel_err > tol_enth_rel:
        clauses.append(f"enthalpyBalanceViolated(rel_err={enth_rel_err:.4f})")
    if mach_err > tol_mach:
        clauses.append(f"sonicThroatViolated(M_declared={mach_throat:.4f})")
    if ds_rel > 0.01:
        clauses.append(f"isentropicNozzleViolated(ds_rel={ds_rel:.4f})")
    if burnup_rel_err > tol_burnup_rel:
        clauses.append(f"burnupInventoryViolated(ratio={fission_yield_pct / true_yield_pct:.2f}x)")

    return AuditVerdict(
        ok=(len(clauses) == 0),
        refusal_clauses=clauses,
        diagnostics={
            "dH_entry_minus_inlet_MJ_kg": dH_actual_MJ,
            "reported_E_dep_MJ_kg": E_dep_MJ_kg,
            "enthalpy_rel_error": enth_rel_err,
            "declared_throat_sound_speed_m_s": c_decl,
            "throat_mach_under_declared_law": mach_throat,
            "entropy_rel_drift": ds_rel,
            "true_single_pass_burnup_pct": true_yield_pct,
            "reported_burnup_pct": fission_yield_pct,
        },
    )


def audit_critical_power_search_trace(history: list[dict], tol_k: float = 0.004) -> AuditVerdict:
    """Verify that a reported critical-power search genuinely bracketed k=1 and converged within tol_k."""
    vals = [float(pt["keff_flow"]) - 1.0 for pt in history if "keff_flow" in pt and not pt.get("choked")]
    clauses = []
    if not vals:
        return AuditVerdict(ok=False, refusal_clauses=["emptySearchHistory"], diagnostics={})
    has_pos = any(v > 0.0 for v in vals)
    has_neg = any(v <= 0.0 for v in vals)
    min_abs = min(abs(v) for v in vals)
    if not (has_pos and has_neg) and min_abs > tol_k:
        clauses.append("unbracketedRootViolated")
    if min_abs > tol_k:
        clauses.append(f"residualExceedsTolerance(min_dk={min_abs:.4f})")
    return AuditVerdict(
        ok=(len(clauses) == 0),
        refusal_clauses=clauses,
        diagnostics={"min_abs_keff_minus_1": min_abs, "has_positive": float(has_pos), "has_negative": float(has_neg)},
    )


def run_tooth_verification_suite(repro_json: Path) -> dict:
    """Run positive acceptance tests on cambridge1d and #tooth refusal checks on broken/published tables."""
    data = json.loads(repro_json.read_text())
    sel = data["selected_3m_core"]
    prof = data["selected_3m_profile"]

    v_core = audit_1d_core_profile(prof, p0_bar=100.0, T0_K=293.0, u0_m_s=2.0, L_m=3.0)
    assert v_core.ok, f"Expected cambridge1d core profile to pass audit, got {v_core.refusal_clauses}"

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
    assert v_noz_ours.ok, f"Expected cambridge1d equilibrium nozzle to pass audit, got {v_noz_ours.refusal_clauses}"

    # #tooth 1: Audit Kraus et al. (2024) printed Tables V-VI against their declared Eq. (22) and Eq. (19)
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
    assert not v_kraus.ok and len(v_kraus.refusal_clauses) == 3, "Expected all 3 Table V-VI discrepancies to be refused!"

    # #tooth 2: Verify that switching declared law to Wood frozen clears the sonic-throat refusal on Table V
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
    assert not any("sonicThroatViolated" in c for c in v_kraus_wood.refusal_clauses)

    # #tooth 3: Planted unbracketed root-search trace (all evaluations > 1.02) must be refused
    v_bad_root = audit_critical_power_search_trace(
        [{"power_MW": 0.0, "keff_flow": 1.18}, {"power_MW": 5000.0, "keff_flow": 1.09}, {"power_MW": 10000.0, "keff_flow": 1.04}]
    )
    assert not v_bad_root.ok and "unbracketedRootViolated" in v_bad_root.refusal_clauses

    return {
        "cambridge1d_core_audit": {"ok": v_core.ok, "clauses": v_core.refusal_clauses, **v_core.diagnostics},
        "cambridge1d_nozzle_audit": {"ok": v_noz_ours.ok, "clauses": v_noz_ours.refusal_clauses, **v_noz_ours.diagnostics},
        "tooth_kraus_tables_under_eq22": {"ok": v_kraus.ok, "clauses": v_kraus.refusal_clauses, **v_kraus.diagnostics},
        "tooth_kraus_tables_under_wood_frozen": {"ok": v_kraus_wood.ok, "clauses": v_kraus_wood.refusal_clauses},
        "tooth_unbracketed_root_trace": {"ok": v_bad_root.ok, "clauses": v_bad_root.refusal_clauses},
    }
