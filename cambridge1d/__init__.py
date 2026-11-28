"""One-dimensional coupled moving-fuel diffusion, thermal-hydraulics, nozzle, residual-audit, and dynamic stability model."""

from .dynamic_stability import compute_linear_stability_spectrum
from .model import (
    AxialField,
    CoreSpec,
    NozzleResult,
    NozzleState,
    NuclearData1G,
    RayleighChokingError,
    find_critical_power,
    solve_coupled_core,
    solve_hem_nozzle,
    solve_neutronics_fem,
    solve_th_fvm,
)
from .verify_certificates import (
    AuditVerdict,
    audit_1d_core_profile,
    audit_critical_power_search_trace,
    audit_nozzle_and_table_consistency,
    run_tooth_verification_suite,
)

__all__ = [
    "AuditVerdict",
    "AxialField",
    "CoreSpec",
    "NozzleResult",
    "NozzleState",
    "NuclearData1G",
    "RayleighChokingError",
    "audit_1d_core_profile",
    "audit_critical_power_search_trace",
    "audit_nozzle_and_table_consistency",
    "compute_linear_stability_spectrum",
    "find_critical_power",
    "run_tooth_verification_suite",
    "solve_coupled_core",
    "solve_hem_nozzle",
    "solve_neutronics_fem",
    "solve_th_fvm",
]
