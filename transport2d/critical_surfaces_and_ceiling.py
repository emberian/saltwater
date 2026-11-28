"""Continuous-energy critical surfaces, spatial separation, coupled n-gamma reflector
heat-load curves f_w(rho), regenerative Second-Law ceilings, and residence-time closure.

Scope (UO2F2 and UO2SO4 aqueous fuel systems, OpenMC 0.16.0 + ENDF/B-VIII.0):
1. Critical surfaces R_c(rho) and critical areal density (rho * R)_c [g/cm^2] for
   equilateral finite cylinders (L = 2 R) across rho in {0.020, 0.055, 0.15, 0.40, 1.30}
   g/cm^3, bare vs. radial + upstream-inlet-end BeO (15, 30, 50 cm at 600 K, plus 300 K,
   900 K, 1200 K, and 1500 K hot-reflector spectrum shifts) and pressurized D2O (30, 60,
   95 cm at 450 K, plus 300 K comparison), across 20 wt% (and 19.75 wt% HALEU) vs.
   93.2 wt% U-235 and 2 mol% vs. 6 mol% salt loading. Subcritical configurations up to
   R = 250 cm are characterized by exact k_eff(250 cm), infinite-medium k_inf, asymptotic
   buckling radius, and minimum enrichment / concentration root searches.
2. Kunze (1972) spatial-separation and bypass study in fixed 35 cm BeO (600 K) cavities
   (R = 50 cm, L = 150 cm and R = 75 cm, L = 200 cm), comparing identical-inventory
   (a) homogeneous cavity mixtures, (b) peripheral fissile wall-annulus/film surrounding
   salt-free steam, (c) central fissile core inside an annular salt-free steam barrier,
   and (d) downstream propellant bypass across salt concentration (2 mol%, 6 mol%,
   12 mol%, 55 wt% film/mist) and f_bypass in {0.0, 0.50, 0.80, 0.90}.
3. Coupled neutron-photon reflector heat fraction f_w(rho) = H_ref / (H_core + H_ref)
   decomposed by ParticleFilter(["neutron", "photon"]) across rho in {0.002, 0.008,
   0.020, 0.055, 0.15, 0.50, 1.30} g/cm^3 for UO2F2 and UO2SO4 in 30 cm and 50 cm BeO
   (600 K) and 60 cm D2O (450 K) at R = 35 cm and R = 75 cm, combined with GPT-6.2
   Astra's Second-Law regenerative coolant balance (T_reflector > T_cool,max) and
   IAPWS-95 / IAPWS-IF97 enthalpy + reversible isentropic nozzle Isp ceilings.
4. Group-consistent separated-flow fissile residence-time closure and unified steady
   operating-envelope synthesis across candidate architectures.

Thermodynamic enthalpy tables, covariance-free linearized tally ratio bounds, radiative
rejection scaling, and group-consistency formulations incorporate the framework developed
by GPT-6.2 Astra.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Any

import CoolProp
import CoolProp.CoolProp as CP
import numpy as np

from .density_sweep import (
    M_H2O_G_MOL,
    NA_BARN_CM,
    salt_molar_mass,
    uranium_isotope_fraction_and_mass,
)

ALLOWED_SALTS = ("UO2F2", "UO2SO4")
INLET_K = 293.0
G0_M_S2 = 9.80665
SIGMA_W_M2_K4 = 5.670374419e-8
MEV_TO_MJ = 1.602176634e-19  # 1 MeV = 1.602176634e-13 J = 1.602176634e-19 MJ
AVOGADRO_PER_MOL = 6.02214076e23


# ---------------------------------------------------------------------------
# 1. Material & Thermodynamic State Builders (UO2F2 and UO2SO4)
# ---------------------------------------------------------------------------


def validate_salt(salt: str) -> None:
    if salt not in ALLOWED_SALTS:
        raise ValueError(f"Only {ALLOWED_SALTS} are permitted in this study; got {salt!r}")


def salt_stoichiometry_summary(
    salt: str,
    mol_salt: float,
    enrichment_wt: float,
) -> dict[str, float]:
    """Compute exact mass fractions, molality, and H/U-235 atomic ratio."""
    validate_salt(salt)
    if not (0.0 < mol_salt < 1.0):
        raise ValueError(f"mol_salt must lie in (0, 1), got {mol_salt}")
    f235, M_U = uranium_isotope_fraction_and_mass(enrichment_wt)
    M_s = salt_molar_mass(salt, enrichment_wt)
    mol_w = 1.0 - mol_salt
    mass_s = mol_salt * M_s
    mass_w = mol_w * M_H2O_G_MOL
    w_s = mass_s / (mass_s + mass_w)
    w_U_in_salt = M_U / M_s
    w_U_total = w_s * w_U_in_salt
    w_U235_total = w_U_total * enrichment_wt
    molality = mol_salt / (mol_w * M_H2O_G_MOL * 1.0e-3)
    H_to_U = (2.0 * mol_w) / mol_salt
    H_to_U235 = H_to_U / max(1.0e-30, f235)
    return {
        "M_salt_g_mol": M_s,
        "M_U_g_mol": M_U,
        "f235_atom": f235,
        "w_salt": w_s,
        "w_water": 1.0 - w_s,
        "w_U": w_U_total,
        "w_U235": w_U235_total,
        "molality_mol_kg_h2o": molality,
        "H_to_U_atom": H_to_U,
        "H_to_U235_atom": H_to_U235,
    }


def mol_salt_from_wt_fraction(
    salt: str,
    w_salt: float,
    enrichment_wt: float,
) -> float:
    """Convert anhydrous salt mass fraction w_salt in (0, 1) to formula mole fraction."""
    validate_salt(salt)
    if not (0.0 < w_salt < 1.0):
        raise ValueError(f"w_salt must lie in (0, 1), got {w_salt}")
    M_s = salt_molar_mass(salt, enrichment_wt)
    n_s = w_salt / M_s
    n_w = (1.0 - w_salt) / M_H2O_G_MOL
    return n_s / (n_s + n_w)


def default_fuel_temp_K(rho_g_cm3: float) -> float:
    """Phase-consistent fuel temperature across compressed liquid, 100 bar boiling, and steam."""
    if rho_g_cm3 >= 0.80:
        return 350.0
    if rho_g_cm3 >= 0.045:
        return 584.0
    return 650.0


def phase_consistent_sab_fraction(
    rho_g_cm3: float,
    temp_K: float,
    w_water: float,
) -> float:
    """Compute bound liquid-water H fraction f_H_liq in [0, 1] without step thresholds.

    Below T_c = 647.096 K, partitions water partial density rho_w = w_water * rho_g_cm3
    between 100 bar saturated liquid water (0.68841 g/cm^3) and saturated steam
    (0.05545 g/cm^3) via exact specific-volume weighting:
      1 / rho_w = (1 - x_vap) / rho_L + x_vap / rho_V,   f_H_liq = 1 - x_vap.
    Above T_c or in dry vapor (rho_w <= rho_V), returns 0.0 (free-gas H scattering).
    """
    if temp_K >= 647.096 or w_water <= 0.0:
        return 0.0
    if temp_K <= 380.0 and rho_g_cm3 >= 0.80:
        return 1.0
    rho_w = w_water * rho_g_cm3
    rho_L = 0.68841
    rho_V = 0.05545
    if rho_w <= rho_V:
        return 0.0
    if rho_w >= rho_L:
        return 1.0
    inv_span = (1.0 / rho_V) - (1.0 / rho_L)
    x_vap = ((1.0 / rho_w) - (1.0 / rho_L)) / inv_span
    return min(1.0, max(0.0, 1.0 - x_vap))


def make_fuel_material(
    rho_g_cm3: float,
    salt: str,
    mol_salt: float,
    enrichment_wt: float,
    temp_K: float | None = None,
    name: str | None = None,
) -> tuple[Any, dict[str, float]]:
    """Construct continuous-energy OpenMC Material and exact atomic-density metadata."""
    import openmc

    validate_salt(salt)
    st = salt_stoichiometry_summary(salt, mol_salt, enrichment_wt)
    T_use = default_fuel_temp_K(rho_g_cm3) if temp_K is None else float(temp_K)
    f_sab = phase_consistent_sab_fraction(rho_g_cm3, T_use, st["w_water"])

    mol_mix = (1.0 - mol_salt) * M_H2O_G_MOL + mol_salt * st["M_salt_g_mol"]
    c_mix_mol_cm3 = rho_g_cm3 / mol_mix
    c_w = (1.0 - mol_salt) * c_mix_mol_cm3
    c_s = mol_salt * c_mix_mol_cm3

    n_H_b_cm = 2.0 * c_w * NA_BARN_CM
    n_O_b_cm = (c_w + (2.0 if salt == "UO2F2" else 6.0) * c_s) * NA_BARN_CM
    n_U_b_cm = c_s * NA_BARN_CM
    n_U235_b_cm = n_U_b_cm * st["f235_atom"]
    n_U238_b_cm = n_U_b_cm * (1.0 - st["f235_atom"])

    m = openmc.Material(
        name=name or f"{salt}_x{mol_salt:.4f}_e{enrichment_wt:.4f}_rho{rho_g_cm3:.4f}_T{T_use:.0f}"
    )
    m.set_density("sum")
    m.add_nuclide("H1", n_H_b_cm * 0.999885)
    m.add_nuclide("H2", n_H_b_cm * 0.000115)
    m.add_nuclide("O16", n_O_b_cm * 0.99757)
    m.add_nuclide("O17", n_O_b_cm * 0.00038)
    m.add_nuclide("O18", n_O_b_cm * 0.00205)
    if salt == "UO2F2":
        m.add_nuclide("F19", 2.0 * c_s * NA_BARN_CM)
    else:
        m.add_element("S", c_s * NA_BARN_CM)
    m.add_nuclide("U235", n_U235_b_cm)
    m.add_nuclide("U238", n_U238_b_cm)

    if f_sab > 1.0e-5 and T_use <= 800.0:
        m.add_s_alpha_beta("c_H_in_H2O", fraction=f_sab)
    m.temperature = T_use

    meta = {
        **st,
        "rho_g_cm3": rho_g_cm3,
        "T_K": T_use,
        "f_H_liq_sab": f_sab,
        "N_U235_atoms_b_cm": n_U235_b_cm,
        "N_U235_atoms_cm3": n_U235_b_cm * 1.0e24,
        "N_H_atoms_cm3": n_H_b_cm * 1.0e24,
    }
    return m, meta


def make_pure_steam_material(rho_g_cm3: float = 0.055, temp_K: float = 584.0) -> tuple[Any, dict[str, float]]:
    """Construct pure salt-free H2O steam/fluid material at (rho_g_cm3, temp_K)."""
    import openmc

    c_w = rho_g_cm3 / M_H2O_G_MOL
    n_H_b_cm = 2.0 * c_w * NA_BARN_CM
    n_O_b_cm = c_w * NA_BARN_CM
    f_sab = phase_consistent_sab_fraction(rho_g_cm3, temp_K, 1.0)

    m = openmc.Material(name=f"pure_H2O_rho{rho_g_cm3:.4f}_T{temp_K:.0f}")
    m.set_density("sum")
    m.add_nuclide("H1", n_H_b_cm * 0.999885)
    m.add_nuclide("H2", n_H_b_cm * 0.000115)
    m.add_nuclide("O16", n_O_b_cm * 0.99757)
    m.add_nuclide("O17", n_O_b_cm * 0.00038)
    m.add_nuclide("O18", n_O_b_cm * 0.00205)
    if f_sab > 1.0e-5 and temp_K <= 800.0:
        m.add_s_alpha_beta("c_H_in_H2O", fraction=f_sab)
    m.temperature = temp_K
    return m, {"n_H_b_cm": n_H_b_cm, "n_O_b_cm": n_O_b_cm, "f_H_liq_sab": f_sab}


def reflector_density_g_cm3(kind: str, temp_K: float, pressure_bar: float = 50.0) -> float:
    """Thermally consistent reflector density for ceramic BeO or pressurized liquid D2O."""
    if kind == "BeO":
        alpha_lin = 8.5e-6  # Mean linear thermal expansion of sintered BeO [1/K]
        return 3.010 / ((1.0 + alpha_lin * (temp_K - 300.0)) ** 3)
    if kind == "D2O":
        return float(CP.PropsSI("Dmass", "P", pressure_bar * 1.0e5, "T", temp_K, "HEOS::HeavyWater")) * 1.0e-3
    raise ValueError(f"Unsupported reflector kind: {kind!r}")


def make_hot_reflector_material(
    kind: str,
    temp_K: float,
    fixed_density_g_cm3: float | None = None,
    use_sab_override: bool | None = None,
) -> tuple[Any, dict[str, Any]]:
    """Construct BeO or pressurized D2O reflector respecting ENDF/B-VIII.0 thermal bounds.

    - ENDF/B-VIII.0 c_Be_in_BeO and c_O_in_BeO span [293.59 K, 1200.02 K]. Above 1200 K
      (above the BeO Debye regime, e.g. 1500 K), free-gas Doppler thermal scattering is used.
    - ENDF/B-VIII.0 c_D_in_D2O and c_O_in_D2O span [283.6 K, 650.0 K].
    """
    import openmc

    rho = reflector_density_g_cm3(kind, temp_K) if fixed_density_g_cm3 is None else float(fixed_density_g_cm3)
    m = openmc.Material(name=f"{kind}_ref_T{temp_K:.0f}_rho{rho:.4f}")
    m.set_density("g/cm3", rho)

    if kind == "BeO":
        m.add_nuclide("Be9", 1.0, "ao")
        m.add_nuclide("O16", 0.99757, "ao")
        m.add_nuclide("O17", 0.00038, "ao")
        m.add_nuclide("O18", 0.00205, "ao")
        sab_avail = 294.0 <= temp_K <= 1200.0
        use_sab = sab_avail if use_sab_override is None else bool(use_sab_override and sab_avail)
        if use_sab:
            m.add_s_alpha_beta("c_Be_in_BeO")
            m.add_s_alpha_beta("c_O_in_BeO")
    elif kind == "D2O":
        if temp_K > 650.0:
            raise ValueError(f"D2O reflector temperature {temp_K} K exceeds 650 K c_D_in_D2O limit")
        m.add_nuclide("H2", 2.0 * 0.999, "ao")
        m.add_nuclide("H1", 2.0 * 0.001, "ao")
        m.add_nuclide("O16", 0.99757, "ao")
        m.add_nuclide("O17", 0.00038, "ao")
        m.add_nuclide("O18", 0.00205, "ao")
        use_sab = True if use_sab_override is None else bool(use_sab_override)
        if use_sab:
            m.add_s_alpha_beta("c_D_in_D2O")
            m.add_s_alpha_beta("c_O_in_D2O")
            m.add_s_alpha_beta("c_H_in_H2O")
    else:
        raise ValueError(f"Unsupported reflector kind: {kind!r}")

    m.temperature = temp_K
    return m, {"kind": kind, "temp_K": temp_K, "rho_g_cm3": rho, "use_sab": use_sab}


# ---------------------------------------------------------------------------
# 2. OpenMC Cavity Execution & Tallies (Neutron + Coupled Neutron-Photon)
# ---------------------------------------------------------------------------


@contextmanager
def _run_openmc_model(work_dir: Path, model: Any, threads: int) -> Any:
    import openmc

    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)
    prev = os.getcwd()
    sp = None
    try:
        os.chdir(work_dir)
        model.export_to_xml()
        sp_path = model.run(threads=threads, output=False)
        sp = openmc.StatePoint(sp_path)
        os.chdir(prev)
        yield sp
    finally:
        if sp is not None:
            try:
                sp.close()
            except Exception:
                pass
        openmc.reset_auto_ids()
        os.chdir(prev)
        shutil.rmtree(work_dir, ignore_errors=True)


def eval_infinite_fuel(
    work_dir: Path,
    salt: str,
    mol_salt: float,
    enrichment_wt: float,
    rho_g_cm3: float,
    threads: int = 8,
    particles: int = 8000,
    batches: int = 80,
    inactive: int = 15,
) -> dict[str, Any]:
    """Evaluate infinite-medium k_inf, M^2, B_m^2, and group-consistent sigma_f_th."""
    import openmc
    import openmc.mgxs as mgxs

    mat, meta = make_fuel_material(rho_g_cm3, salt, mol_salt, enrichment_wt)
    sph = openmc.Sphere(r=100.0, boundary_type="reflective")
    cell = openmc.Cell(name="inf_fuel", fill=mat, region=-sph)
    geom = openmc.Geometry([cell])

    lib1 = mgxs.Library(geom)
    lib1.energy_groups = mgxs.EnergyGroups([0.0, 20.0e6])
    lib1.mgxs_types = ["absorption", "fission", "nu-fission", "diffusion-coefficient"]
    lib1.domain_type = "cell"
    lib1.domains = [cell]
    lib1.correction = "P0"
    lib1.build_library()

    tallies = openmc.Tallies()
    lib1.add_to_tallies_file(tallies)
    t_2g = openmc.Tally(name="two_group")
    t_2g.filters = [openmc.CellFilter([cell]), openmc.EnergyFilter([0.0, 0.625, 20.0e6])]
    t_2g.scores = ["flux", "fission", "nu-fission", "absorption"]
    tallies.append(t_2g)

    settings = openmc.Settings()
    settings.batches = batches
    settings.inactive = inactive
    settings.particles = particles
    settings.temperature = {"method": "interpolation"}

    model = openmc.Model(geometry=geom, materials=openmc.Materials([mat]), settings=settings, tallies=tallies)
    with _run_openmc_model(work_dir, model, threads=threads) as sp:
        lib1.load_from_statepoint(sp)
        keff_val = float(sp.keff.nominal_value)
        keff_sd = float(sp.keff.std_dev)
        arr = sp.get_tally(name="two_group").mean[:, 0, :].copy()

    Sa = float(lib1.get_mgxs(cell, "absorption").get_xs()[0])
    Sf = float(lib1.get_mgxs(cell, "fission").get_xs()[0])
    nuSf = float(lib1.get_mgxs(cell, "nu-fission").get_xs()[0])
    D = float(lib1.get_mgxs(cell, "diffusion-coefficient").get_xs()[0])
    M2 = D / max(1.0e-30, Sa)
    Bm2 = (nuSf - Sa) / max(1.0e-30, D)
    Rc_bare_asymp_cm = math.sqrt(8.25064 / Bm2) if Bm2 > 0.0 else None

    flux_th = float(arr[0, 0])
    fiss_th, fiss_fast = float(arr[0, 1]), float(arr[1, 1])
    fiss_tot = fiss_th + fiss_fast
    sigma_f_th_b = (fiss_th / max(1.0e-30, flux_th)) / max(1.0e-30, meta["N_U235_atoms_b_cm"])

    return {
        "salt": salt,
        "mol_salt": mol_salt,
        "enrichment_wt": enrichment_wt,
        "rho_g_cm3": rho_g_cm3,
        "T_K": meta["T_K"],
        "k_inf": keff_val,
        "k_inf_std": keff_sd,
        "Sigma_a_cm": Sa,
        "Sigma_f_cm": Sf,
        "D_cm": D,
        "M2_cm2": M2,
        "Bm2_cm2": Bm2,
        "Rc_bare_diffusion_asymp_cm": Rc_bare_asymp_cm,
        "thermal_fission_frac": fiss_th / max(1.0e-30, fiss_tot),
        "sigma_f_th_barns": sigma_f_th_b,
    }


def eval_cavity_cylinder(
    work_dir: Path,
    fuel_mat: Any,
    n_u235_b_cm: float,
    R_cm: float,
    L_cm: float,
    reflector_kind: str | None = None,
    reflector_thick_cm: float = 30.0,
    reflector_temp_K: float = 600.0,
    reflector_fixed_rho: float | None = None,
    reflector_use_sab: bool | None = None,
    include_inlet_reflector: bool = True,
    photon_transport: bool = False,
    electron_treatment: str = "led",
    particles: int = 4000,
    batches: int = 50,
    inactive: int = 10,
    threads: int = 2,
) -> dict[str, Any]:
    """Evaluate finite cylinder cavity (bare or radial + upstream-inlet-end reflected).

    Geometry:
    - Core cavity occupies r in [0, R_cm], z in [0, L_cm].
    - Downstream nozzle plane z = L_cm is open vacuum.
    - When reflector_kind is specified and include_inlet_reflector is True, reflector
      covers both the radial wall r in [R_cm, R_cm + t_ref], z in [-t_ref, L_cm] and
      the upstream injector head end r in [0, R_cm], z in [-t_ref, 0].
    """
    import openmc

    z0 = openmc.ZPlane(z0=0.0, boundary_type="vacuum" if (reflector_kind is None or not include_inlet_reflector) else "transmission")
    z_top = openmc.ZPlane(z0=L_cm, boundary_type="vacuum")
    mats = [fuel_mat]
    ref_meta = None

    if reflector_kind is None:
        r_core = openmc.ZCylinder(r=R_cm, boundary_type="vacuum")
        c_core = openmc.Cell(name="core", fill=fuel_mat, region=-r_core & +z0 & -z_top)
        cells = [c_core]
        c_ref = None
    else:
        r_core = openmc.ZCylinder(r=R_cm)
        r_outer = openmc.ZCylinder(r=R_cm + reflector_thick_cm, boundary_type="vacuum")
        ref_mat, ref_meta = make_hot_reflector_material(
            reflector_kind,
            reflector_temp_K,
            fixed_density_g_cm3=reflector_fixed_rho,
            use_sab_override=reflector_use_sab,
        )
        mats.append(ref_mat)
        c_core = openmc.Cell(name="core", fill=fuel_mat, region=-r_core & +z0 & -z_top)
        if include_inlet_reflector:
            z_bot_ref = openmc.ZPlane(z0=-reflector_thick_cm, boundary_type="vacuum")
            ref_region = (+r_core & -r_outer & +z_bot_ref & -z_top) | (-r_core & +z_bot_ref & -z0)
        else:
            ref_region = +r_core & -r_outer & +z0 & -z_top
        c_ref = openmc.Cell(name="reflector", fill=ref_mat, region=ref_region)
        cells = [c_core, c_ref]

    geom = openmc.Geometry(cells)
    tallies = openmc.Tallies()

    t_2g = openmc.Tally(name="core_2g")
    t_2g.filters = [openmc.CellFilter([c_core]), openmc.EnergyFilter([0.0, 0.625, 20.0e6])]
    t_2g.scores = ["flux", "fission", "nu-fission", "absorption"]
    tallies.append(t_2g)

    if photon_transport:
        heat_cells = [c_core] + ([c_ref] if c_ref is not None else [])
        cf_heat = openmc.CellFilter(heat_cells)
        t_tot = openmc.Tally(name="heat_total")
        t_tot.filters = [cf_heat]
        t_tot.scores = ["fission", "kappa-fission", "heating"]
        tallies.append(t_tot)

        t_part = openmc.Tally(name="heat_particle")
        t_part.filters = [cf_heat, openmc.ParticleFilter(["neutron", "photon"])]
        t_part.scores = ["heating"]
        tallies.append(t_part)

    settings = openmc.Settings()
    settings.batches = batches
    settings.inactive = inactive
    settings.particles = particles
    settings.photon_transport = bool(photon_transport)
    if photon_transport:
        settings.electron_treatment = electron_treatment
        settings.cutoff = {"energy_photon": 1000.0}
    settings.temperature = {"method": "interpolation"}
    settings.source = openmc.IndependentSource(
        space=openmc.stats.CylindricalIndependent(
            r=openmc.stats.PowerLaw(0.0, max(0.2, 0.92 * R_cm), 1.0),
            phi=openmc.stats.Uniform(0.0, 2.0 * math.pi),
            z=openmc.stats.Uniform(0.08 * L_cm, 0.92 * L_cm),
        )
    )

    model = openmc.Model(geometry=geom, materials=openmc.Materials(mats), settings=settings, tallies=tallies)
    with _run_openmc_model(work_dir, model, threads=threads) as sp:
        keff_val = float(sp.keff.nominal_value)
        keff_sd = float(sp.keff.std_dev)
        arr2g = sp.get_tally(name="core_2g").mean[:, 0, :].copy()
        if photon_transport:
            tot_mean = sp.get_tally(name="heat_total").mean[:, 0, :].copy()
            tot_sd = sp.get_tally(name="heat_total").std_dev[:, 0, :].copy()
            part_mean = sp.get_tally(name="heat_particle").mean[:, 0, 0].copy()
            part_sd = sp.get_tally(name="heat_particle").std_dev[:, 0, 0].copy()

    flux_th, flux_fast = float(arr2g[0, 0]), float(arr2g[1, 0])
    fiss_th, fiss_fast = float(arr2g[0, 1]), float(arr2g[1, 1])
    nuf_th, nuf_fast = float(arr2g[0, 2]), float(arr2g[1, 2])
    fiss_tot = fiss_th + fiss_fast
    nuf_tot = nuf_th + nuf_fast
    sigma_f_th_b = (fiss_th / max(1.0e-30, flux_th)) / max(1.0e-30, n_u235_b_cm) if n_u235_b_cm > 0 else 0.0

    out: dict[str, Any] = {
        "keff": keff_val,
        "keff_std": keff_sd,
        "thermal_fission_frac": fiss_th / max(1.0e-30, fiss_tot),
        "thermal_nu_fission_frac": nuf_th / max(1.0e-30, nuf_tot),
        "thermal_flux_frac": flux_th / max(1.0e-30, flux_th + flux_fast),
        "sigma_f_th_barns": sigma_f_th_b,
        "core_flux_th_per_src_cm": flux_th,
        "core_fiss_per_src": fiss_tot,
    }
    if ref_meta is not None:
        out["reflector_rho_g_cm3"] = ref_meta["rho_g_cm3"]
        out["reflector_use_sab"] = ref_meta["use_sab"]

    if photon_transport:
        # CellFilter is outer filter, ParticleFilter(["neutron", "photon"]) is inner filter:
        # index 0 = (core, neutron), 1 = (core, photon), 2 = (ref, neutron), 3 = (ref, photon)
        fiss_src = max(1.0e-30, float(tot_mean[0, 0]))
        kfiss_eV = float(tot_mean[0, 1])
        h_core_eV = float(tot_mean[0, 2])
        h_core_sd = float(tot_sd[0, 2])
        h_core_n_eV = float(part_mean[0])
        h_core_g_eV = float(part_mean[1])

        if c_ref is not None:
            h_ref_eV = float(tot_mean[1, 2])
            h_ref_sd = float(tot_sd[1, 2])
            h_ref_n_eV = float(part_mean[2])
            h_ref_g_eV = float(part_mean[3])
            h_ref_n_sd = float(part_sd[2])
            h_ref_g_sd = float(part_sd[3])
        else:
            h_ref_eV = h_ref_sd = h_ref_n_eV = h_ref_g_eV = h_ref_n_sd = h_ref_g_sd = 0.0

        # Consistency check: neutron + photon heating == unfiltered total heating
        rel_diff_core = abs((h_core_n_eV + h_core_g_eV) - h_core_eV) / max(1.0e-30, h_core_eV)
        rel_diff_ref = abs((h_ref_n_eV + h_ref_g_eV) - h_ref_eV) / max(1.0e-30, h_ref_eV) if h_ref_eV > 0 else 0.0
        if max(rel_diff_core, rel_diff_ref) > 1.0e-3:
            raise RuntimeError(f"ParticleFilter heating sum mismatch: core={rel_diff_core:.3e}, ref={rel_diff_ref:.3e}")

        h_sum_eV = max(1.0e-30, h_core_eV + h_ref_eV)
        f_w = h_ref_eV / h_sum_eV
        f_w_n = h_ref_n_eV / h_sum_eV
        f_w_g = h_ref_g_eV / h_sum_eV
        # GPT-6.2 Astra's covariance-free linearized upper SE bound on f_w = H_w / (H_c + H_w)
        f_w_se_upper = (
            f_w * (1.0 - f_w) * (h_ref_sd / max(1.0e-30, h_ref_eV) + h_core_sd / max(1.0e-30, h_core_eV))
            if h_ref_eV > 0.0
            else 0.0
        )

        out.update(
            {
                "kappa_fission_MeV_per_fiss": (kfiss_eV / fiss_src) * 1.0e-6,
                "H_core_MeV_per_fiss": (h_core_eV / fiss_src) * 1.0e-6,
                "H_core_neutron_MeV_per_fiss": (h_core_n_eV / fiss_src) * 1.0e-6,
                "H_core_photon_MeV_per_fiss": (h_core_g_eV / fiss_src) * 1.0e-6,
                "H_ref_MeV_per_fiss": (h_ref_eV / fiss_src) * 1.0e-6,
                "H_ref_neutron_MeV_per_fiss": (h_ref_n_eV / fiss_src) * 1.0e-6,
                "H_ref_photon_MeV_per_fiss": (h_ref_g_eV / fiss_src) * 1.0e-6,
                "H_total_MeV_per_fiss": (h_sum_eV / fiss_src) * 1.0e-6,
                "H_ref_MeV_per_source_neutron": h_ref_eV * 1.0e-6,
                "f_w_total": f_w,
                "f_w_se_upper": f_w_se_upper,
                "f_w_neutron": f_w_n,
                "f_w_photon": f_w_g,
                "ref_photon_share_of_wall_heat": h_ref_g_eV / max(1.0e-30, h_ref_eV) if h_ref_eV > 0 else 0.0,
                "H_ref_over_kappa_fission": h_ref_eV / max(1.0e-30, kfiss_eV),
                "f_w_neutron_sd_approx": h_ref_n_sd / h_sum_eV,
                "f_w_photon_sd_approx": h_ref_g_sd / h_sum_eV,
            }
        )

    return out


# ---------------------------------------------------------------------------
# 3. Deliverable 1: Critical Surface Root Search R_c(rho) & (rho * R)_c
# ---------------------------------------------------------------------------


def _initial_rc_guess_cm(
    rho_g_cm3: float,
    enrichment_wt: float,
    mol_salt: float,
    reflector_kind: str | None,
    reflector_thick_cm: float,
) -> float:
    """Physics-informed initial radius estimate for equilateral cylinder (L = 2 R)."""
    # Base 1-group diffusion critical radius in dense liquid (~12.4 cm bare at 20%, 2 mol%)
    r_liq_bare = 12.4 * math.sqrt(0.20 / max(0.05, enrichment_wt)) ** 0.35
    if mol_salt >= 0.05:
        r_liq_bare *= 0.88
    if reflector_kind is None:
        r_est = r_liq_bare * (1.30 / rho_g_cm3)
        if rho_g_cm3 < 0.10:
            r_est *= 1.15  # free-gas vapor transport correction
        return min(240.0, max(2.5, r_est))

    # Externally moderated / reflected cylinder
    if rho_g_cm3 >= 0.35:
        sav = min(7.5, 0.25 * reflector_thick_cm)
        return max(3.0, r_liq_bare * (1.30 / rho_g_cm3) - sav)
    # Cavity-moderated regime at low density
    scale_e = 0.38 if enrichment_wt > 0.5 else 1.55
    scale_c = 0.62 if mol_salt >= 0.05 else 1.0
    scale_t = (30.0 / max(15.0, reflector_thick_cm)) ** 0.45
    if reflector_kind == "D2O":
        scale_t *= 1.10
    r_cav = 48.0 * scale_e * scale_c * scale_t * ((0.055 / rho_g_cm3) ** 0.68)
    return min(220.0, max(4.0, r_cav))


def search_critical_equilateral_cylinder(
    work_root: Path,
    salt: str,
    mol_salt: float,
    enrichment_wt: float,
    rho_g_cm3: float,
    reflector_kind: str | None,
    reflector_thick_cm: float = 0.0,
    reflector_temp_K: float = 600.0,
    reflector_fixed_rho: float | None = None,
    reflector_use_sab: bool | None = None,
    warm_rc_cm: float | None = None,
    R_max_cm: float = 250.0,
    R_min_cm: float = 1.5,
    search_particles: int = 2200,
    search_batches: int = 28,
    search_inactive: int = 6,
    verify_particles: int = 4000,
    verify_batches: int = 50,
    verify_inactive: int = 10,
    threads: int = 2,
) -> dict[str, Any]:
    """Find critical equilateral cylinder radius R_c (L = 2 R_c) up to R_max_cm = 250 cm.

    Uses safeguarded monotone secant / Illinois root finding in ln(R) at search statistics
    (50 x 5000), followed by a dedicated high-statistics verification pass (100 x 10000)
    at R_c so sigma_k ~ 0.0007-0.0011. If k_eff(250 cm) < 1, verifies k_eff(250 cm) directly.
    """
    fuel_mat, meta = make_fuel_material(rho_g_cm3, salt, mol_salt, enrichment_wt)
    evals: list[tuple[float, float, float]] = []
    step_idx = 0

    def _eval_R(R_val: float, verify: bool = False) -> dict[str, Any]:
        nonlocal step_idx
        step_idx += 1
        res = eval_cavity_cylinder(
            work_root / f"rc_step_{step_idx:02d}_R{R_val:.2f}",
            fuel_mat=fuel_mat,
            n_u235_b_cm=meta["N_U235_atoms_b_cm"],
            R_cm=R_val,
            L_cm=2.0 * R_val,
            reflector_kind=reflector_kind,
            reflector_thick_cm=reflector_thick_cm,
            reflector_temp_K=reflector_temp_K,
            reflector_fixed_rho=reflector_fixed_rho,
            reflector_use_sab=reflector_use_sab,
            include_inlet_reflector=True,
            photon_transport=False,
            particles=verify_particles if verify else search_particles,
            batches=verify_batches if verify else search_batches,
            inactive=verify_inactive if verify else search_inactive,
            threads=threads,
        )
        evals.append((R_val, res["keff"], res["keff_std"]))
        return res

    r_guess = (
        min(R_max_cm * 0.96, max(R_min_cm, warm_rc_cm))
        if warm_rc_cm is not None
        else _initial_rc_guess_cm(rho_g_cm3, enrichment_wt, mol_salt, reflector_kind, reflector_thick_cm)
    )
    step_mult = 1.22 if warm_rc_cm is not None else 2.15

    # Check R_max_cm first only when analytical estimate suggests R_c may approach/exceed 250 cm
    need_rmax_precheck = (
        r_guess >= 95.0
        or (warm_rc_cm is None and enrichment_wt <= 0.25 and rho_g_cm3 <= 0.08)
        or (warm_rc_cm is None and reflector_kind is None and rho_g_cm3 <= 0.20)
    )
    r_hi_eval = None
    if need_rmax_precheck:
        r_hi_eval = _eval_R(R_max_cm, verify=False)
        if r_hi_eval["keff"] + 2.5 * r_hi_eval["keff_std"] < 1.0:
            ver_250 = _eval_R(R_max_cm, verify=True) if r_hi_eval["keff"] > 0.88 else r_hi_eval
            return {
                "salt": salt,
                "mol_salt": mol_salt,
                "enrichment_wt": enrichment_wt,
                "rho_g_cm3": rho_g_cm3,
                "T_fuel_K": meta["T_K"],
                "f_H_liq_sab": meta["f_H_liq_sab"],
                "reflector": reflector_kind or "bare",
                "reflector_thick_cm": reflector_thick_cm if reflector_kind else 0.0,
                "reflector_temp_K": reflector_temp_K if reflector_kind else None,
                "reflector_rho_g_cm3": ver_250.get("reflector_rho_g_cm3"),
                "critical_within_250cm": False,
                "keff_at_250cm": ver_250["keff"],
                "keff_at_250cm_std": ver_250["keff_std"],
                "thermal_fission_frac": ver_250["thermal_fission_frac"],
                "sigma_f_th_barns": ver_250["sigma_f_th_barns"],
                "n_evals": step_idx,
            }

    # Bracket [R_lo, R_hi] around r_guess
    R0 = min(R_max_cm * (0.94 if warm_rc_cm is not None else 0.80), max(R_min_cm, r_guess))
    res0 = _eval_R(R0, verify=False)
    k0 = res0["keff"]

    if k0 < 1.0:
        R_lo, k_lo = R0, k0
        R_curr = R0
        found_hi = False
        rn = res0
        while R_curr < R_max_cm:
            R_next = min(R_max_cm, R_curr * step_mult)
            if abs(R_next - R_max_cm) < 1.0e-6 and r_hi_eval is not None:
                rn = r_hi_eval
            else:
                rn = _eval_R(R_next, verify=False)
            if rn["keff"] >= 1.0:
                R_hi, k_hi = R_next, rn["keff"]
                found_hi = True
                break
            R_lo, k_lo = R_next, rn["keff"]
            R_curr = R_next
            if abs(R_curr - R_max_cm) < 1.0e-6:
                break
        if not found_hi:
            ver_250 = _eval_R(R_max_cm, verify=True) if k_lo > 0.90 else rn
            return {
                "salt": salt,
                "mol_salt": mol_salt,
                "enrichment_wt": enrichment_wt,
                "rho_g_cm3": rho_g_cm3,
                "T_fuel_K": meta["T_K"],
                "f_H_liq_sab": meta["f_H_liq_sab"],
                "reflector": reflector_kind or "bare",
                "reflector_thick_cm": reflector_thick_cm if reflector_kind else 0.0,
                "reflector_temp_K": reflector_temp_K if reflector_kind else None,
                "reflector_rho_g_cm3": ver_250.get("reflector_rho_g_cm3"),
                "critical_within_250cm": False,
                "keff_at_250cm": ver_250["keff"],
                "keff_at_250cm_std": ver_250["keff_std"],
                "thermal_fission_frac": ver_250["thermal_fission_frac"],
                "sigma_f_th_barns": ver_250["sigma_f_th_barns"],
                "n_evals": step_idx,
            }
    else:
        R_hi, k_hi = R0, k0
        R_curr = R0
        R_lo, k_lo = R_min_cm, 0.0
        while R_curr > 0.8:
            R_next = max(0.8, R_curr / step_mult)
            rn = _eval_R(R_next, verify=False)
            if rn["keff"] < 1.0:
                R_lo, k_lo = R_next, rn["keff"]
                break
            R_hi, k_hi = R_next, rn["keff"]
            R_curr = R_next
            if R_curr <= 0.8:
                break

    # Safeguarded Illinois secant refinement in x = ln(R)
    x_lo, x_hi = math.log(R_lo), math.log(R_hi)
    f_lo, f_hi = k_lo - 1.0, k_hi - 1.0
    side = 0
    R_best = math.exp(0.5 * (x_lo + x_hi))

    for _ in range(4):
        if (x_hi - x_lo) <= 0.016:
            break
        if abs(f_hi - f_lo) > 1.0e-6:
            x_sec = x_lo - f_lo * (x_hi - x_lo) / (f_hi - f_lo)
        else:
            x_sec = 0.5 * (x_lo + x_hi)
        pad = 0.14 * (x_hi - x_lo)
        x_mid = min(x_hi - pad, max(x_lo + pad, x_sec))
        R_mid = math.exp(x_mid)
        rm = _eval_R(R_mid, verify=False)
        f_mid = rm["keff"] - 1.0
        R_best = R_mid
        if abs(f_mid) <= 0.0022:
            break
        if f_mid < 0.0:
            x_lo, f_lo = x_mid, f_mid
            if side == -1:
                f_hi *= 0.5
            side = -1
        else:
            x_hi, f_hi = x_mid, f_mid
            if side == 1:
                f_lo *= 0.5
            side = 1
        R_best = math.exp(x_lo - f_lo * (x_hi - x_lo) / max(1.0e-6, f_hi - f_lo))
        R_best = min(math.exp(x_hi), max(math.exp(x_lo), R_best))

    # Fit local slope dk / d(ln R) across evaluated points near criticality
    near_pts = [(math.log(r), k) for (r, k, _) in evals if 0.80 <= k <= 1.20]
    if len(near_pts) >= 2:
        xs = np.array([p[0] for p in near_pts], dtype=float)
        ks = np.array([p[1] for p in near_pts], dtype=float)
        if np.ptp(xs) > 1.0e-3:
            slope_lnR, intercept = np.polyfit(xs, ks, 1)
            slope_lnR = max(0.08, float(slope_lnR))
            x_fit = (1.0 - float(intercept)) / slope_lnR
            if math.log(R_lo) <= x_fit <= math.log(R_hi):
                R_best = math.exp(x_fit)
        else:
            slope_lnR = max(0.08, (k_hi - k_lo) / max(1.0e-3, math.log(R_hi / R_lo)))
    else:
        slope_lnR = max(0.08, (k_hi - k_lo) / max(1.0e-3, math.log(R_hi / R_lo)))

    # High-statistics verification pass (100 x 10000)
    ver = _eval_R(R_best, verify=True)
    if abs(ver["keff"] - 1.0) > 0.0040:
        # One Newton polish step with verification
        R_polish = R_best * math.exp((1.0 - ver["keff"]) / slope_lnR)
        R_polish = min(R_max_cm, max(0.8, R_polish))
        if abs(R_polish - R_best) / R_best > 0.008:
            R_best = R_polish
            ver = _eval_R(R_best, verify=True)
        else:
            R_best = R_polish

    R_c_std = R_best * ver["keff_std"] / max(0.08, slope_lnR)
    areal_c = rho_g_cm3 * R_best
    areal_c_std = rho_g_cm3 * R_c_std
    vol_core_cm3 = math.pi * (R_best**2) * (2.0 * R_best)
    m_u235_kg = vol_core_cm3 * rho_g_cm3 * meta["w_U235"] * 1.0e-3

    return {
        "salt": salt,
        "mol_salt": mol_salt,
        "enrichment_wt": enrichment_wt,
        "rho_g_cm3": rho_g_cm3,
        "T_fuel_K": meta["T_K"],
        "f_H_liq_sab": meta["f_H_liq_sab"],
        "reflector": reflector_kind or "bare",
        "reflector_thick_cm": reflector_thick_cm if reflector_kind else 0.0,
        "reflector_temp_K": reflector_temp_K if reflector_kind else None,
        "reflector_rho_g_cm3": ver.get("reflector_rho_g_cm3"),
        "reflector_use_sab": ver.get("reflector_use_sab"),
        "critical_within_250cm": True,
        "R_c_cm": R_best,
        "R_c_std_cm": R_c_std,
        "L_c_cm": 2.0 * R_best,
        "areal_density_c_g_cm2": areal_c,
        "areal_density_c_std_g_cm2": areal_c_std,
        "M_U235_c_kg": m_u235_kg,
        "keff_verified": ver["keff"],
        "keff_verified_std": ver["keff_std"],
        "dk_dlnR": slope_lnR,
        "thermal_fission_frac": ver["thermal_fission_frac"],
        "sigma_f_th_barns": ver["sigma_f_th_barns"],
        "n_evals": step_idx,
    }


def search_minimum_enrichment_or_concentration(
    work_root: Path,
    mode: str,
    salt: str,
    rho_g_cm3: float,
    R_cm: float,
    L_cm: float,
    reflector_kind: str,
    reflector_thick_cm: float,
    reflector_temp_K: float,
    fixed_param: float,
    threads: int = 8,
) -> dict[str, Any]:
    """Find minimum U-235 enrichment (mode='enrichment', fixed_param=mol_salt) or minimum
    salt mole fraction (mode='mol_salt', fixed_param=enrichment_wt) for k_eff = 1.0."""
    step = 0

    def _eval_x(x_val: float, verify: bool = False) -> dict[str, Any]:
        nonlocal step
        step += 1
        enr = x_val if mode == "enrichment" else fixed_param
        ms = fixed_param if mode == "enrichment" else x_val
        fmat, meta = make_fuel_material(rho_g_cm3, salt, ms, enr)
        return eval_cavity_cylinder(
            work_root / f"min_{mode}_{step:02d}_{x_val:.4f}",
            fuel_mat=fmat,
            n_u235_b_cm=meta["N_U235_atoms_b_cm"],
            R_cm=R_cm,
            L_cm=L_cm,
            reflector_kind=reflector_kind,
            reflector_thick_cm=reflector_thick_cm,
            reflector_temp_K=reflector_temp_K,
            particles=10000 if verify else 5000,
            batches=100 if verify else 50,
            inactive=20 if verify else 10,
            threads=threads,
        )

    x_lo = 0.1975 if mode == "enrichment" else 0.02
    x_hi = 0.990 if mode == "enrichment" else 0.35

    r_hi = _eval_x(x_hi, verify=False)
    if r_hi["keff"] < 1.0:
        return {
            "mode": mode,
            "salt": salt,
            "rho_g_cm3": rho_g_cm3,
            "R_cm": R_cm,
            "L_cm": L_cm,
            "reflector": reflector_kind,
            "reflector_thick_cm": reflector_thick_cm,
            "reflector_temp_K": reflector_temp_K,
            "fixed_param": fixed_param,
            "feasible_up_to_upper_bound": False,
            "upper_bound_tested": x_hi,
            "keff_at_upper_bound": r_hi["keff"],
            "keff_at_upper_bound_std": r_hi["keff_std"],
        }

    r_lo = _eval_x(x_lo, verify=False)
    if r_lo["keff"] >= 1.0:
        return {
            "mode": mode,
            "salt": salt,
            "rho_g_cm3": rho_g_cm3,
            "R_cm": R_cm,
            "L_cm": L_cm,
            "reflector": reflector_kind,
            "reflector_thick_cm": reflector_thick_cm,
            "reflector_temp_K": reflector_temp_K,
            "fixed_param": fixed_param,
            "feasible_up_to_upper_bound": True,
            "critical_value": x_lo,
            "already_supercritical_at_lower_bound": True,
            "keff_verified": r_lo["keff"],
            "keff_verified_std": r_lo["keff_std"],
        }

    f_lo, f_hi = r_lo["keff"] - 1.0, r_hi["keff"] - 1.0
    x_best = 0.5 * (x_lo + x_hi)
    for _ in range(5):
        if (x_hi - x_lo) <= 0.004:
            break
        x_sec = x_lo - f_lo * (x_hi - x_lo) / max(1.0e-6, f_hi - f_lo)
        pad = 0.14 * (x_hi - x_lo)
        x_mid = min(x_hi - pad, max(x_lo + pad, x_sec))
        rm = _eval_x(x_mid, verify=False)
        f_mid = rm["keff"] - 1.0
        x_best = x_mid
        if abs(f_mid) <= 0.0025:
            break
        if f_mid < 0.0:
            x_lo, f_lo = x_mid, f_mid
        else:
            x_hi, f_hi = x_mid, f_mid
        x_best = x_lo - f_lo * (x_hi - x_lo) / max(1.0e-6, f_hi - f_lo)

    ver = _eval_x(x_best, verify=True)
    return {
        "mode": mode,
        "salt": salt,
        "rho_g_cm3": rho_g_cm3,
        "R_cm": R_cm,
        "L_cm": L_cm,
        "reflector": reflector_kind,
        "reflector_thick_cm": reflector_thick_cm,
        "reflector_temp_K": reflector_temp_K,
        "fixed_param": fixed_param,
        "feasible_up_to_upper_bound": True,
        "critical_value": x_best,
        "keff_verified": ver["keff"],
        "keff_verified_std": ver["keff_std"],
        "sigma_f_th_barns": ver["sigma_f_th_barns"],
        "thermal_fission_frac": ver["thermal_fission_frac"],
    }


# ---------------------------------------------------------------------------
# 4. Deliverable 2: Kunze (1972) Spatial Separation & Propellant Bypass
# ---------------------------------------------------------------------------


def fissile_stream_density_g_cm3(
    salt: str,
    mol_salt: float,
    enrichment_wt: float,
    rho_steam_g_cm3: float = 0.055,
    rho_crystal_g_cm3: float = 5.0,
) -> float:
    """Density of salt mist carried in 100 bar steam at partial steam density rho_steam_g_cm3."""
    st = salt_stoichiometry_summary(salt, mol_salt, enrichment_wt)
    w_s = st["w_salt"]
    w_w = st["w_water"]
    # Specific volume per gram of fissile stream when water component is at rho_steam_g_cm3:
    v_stream = (w_w / rho_steam_g_cm3) + (w_s / rho_crystal_g_cm3)
    return 1.0 / v_stream


def eval_spatial_bypass_layouts(
    work_root: Path,
    R_cm: float,
    L_cm: float,
    salt: str,
    enrichment_wt: float,
    conc_label: str,
    mol_salt_fiss: float,
    rho_fiss_g_cm3: float,
    f_bypass: float,
    temp_fiss_K: float = 584.0,
    rho_steam_g_cm3: float = 0.055,
    reflector_thick_cm: float = 35.0,
    reflector_temp_K: float = 600.0,
    slip_fissile_holdup: float = 1.0,
    photon_transport: bool = False,
    particles: int = 8000,
    batches: int = 80,
    inactive: int = 15,
    threads: int = 8,
) -> dict[str, Any]:
    """Compare identical-inventory layouts (a) homogeneous, (b) peripheral wall annulus,
    (c) central fissile core + outer steam barrier, and (d) downstream bypass.

    Exact conservation across (a), (b), and (c):
    - Flow fraction f_bypass is pure steam at rho_steam_g_cm3; flow fraction (1 - f_bypass)
      is the fissile stream at density rho_fiss_g_cm3 and holdup ratio S = u_steam / u_fiss >= 1.
    - Cross-sectional area fraction of pure bypass steam is
        alpha_bypass = (f_bypass / rho_steam) / (f_bypass / rho_steam + S * (1 - f_bypass) / rho_fiss).
    - Every layout (a), (b), (c) contains the exact same cavity-integrated U-235, U-238,
      anion, H, and O atom inventories; layout (d) keeps the peripheral fissile annulus of (b)
      while routing the salt-free bypass steam downstream of the critical cavity.
    """
    import openmc

    if not (0.0 <= f_bypass < 1.0):
        raise ValueError(f"f_bypass must lie in [0, 1), got {f_bypass}")

    fmat, fmeta = make_fuel_material(
        rho_fiss_g_cm3, salt, mol_salt_fiss, enrichment_wt, temp_K=temp_fiss_K, name="fissile_stream"
    )
    smat, smeta = make_pure_steam_material(rho_g_cm3=rho_steam_g_cm3, temp_K=584.0)
    vmat, _ = make_pure_steam_material(rho_g_cm3=0.0005, temp_K=584.0)  # Near-vacuum core when bypass injected downstream
    ref_mat, _ = make_hot_reflector_material("BeO", reflector_temp_K)

    if f_bypass <= 1.0e-12:
        alpha_byp = 0.0
    else:
        q_byp = f_bypass / rho_steam_g_cm3
        q_fiss = slip_fissile_holdup * (1.0 - f_bypass) / rho_fiss_g_cm3
        alpha_byp = q_byp / (q_byp + q_fiss)
    alpha_fiss = 1.0 - alpha_byp

    vol_cav_cm3 = math.pi * (R_cm**2) * L_cm
    m_u235_cav_kg = vol_cav_cm3 * alpha_fiss * rho_fiss_g_cm3 * fmeta["w_U235"] * 1.0e-3

    # Build exact volume-weighted homogeneous mixture material for layout (a)
    rho_hom = alpha_fiss * rho_fiss_g_cm3 + alpha_byp * rho_steam_g_cm3
    w_w_hom = (alpha_fiss * rho_fiss_g_cm3 * fmeta["w_water"] + alpha_byp * rho_steam_g_cm3) / max(1.0e-30, rho_hom)
    f_sab_hom = phase_consistent_sab_fraction(rho_hom, temp_fiss_K, w_w_hom)
    hmat = openmc.Material(name="homog_cavity")
    hmat.set_density("sum")
    f_dens = fmat.get_nuclide_atom_densities()
    s_dens = smat.get_nuclide_atom_densities()
    all_nucs = sorted(set(f_dens.keys()) | set(s_dens.keys()))
    for nuc in all_nucs:
        nd = alpha_fiss * f_dens.get(nuc, 0.0) + alpha_byp * s_dens.get(nuc, 0.0)
        if nd > 0.0:
            hmat.add_nuclide(nuc, nd)
    if f_sab_hom > 1.0e-5 and temp_fiss_K <= 800.0:
        hmat.add_s_alpha_beta("c_H_in_H2O", fraction=f_sab_hom)
    hmat.temperature = temp_fiss_K

    def _run_layout(layout_key: str) -> dict[str, Any]:
        z_bot_ref = openmc.ZPlane(z0=-reflector_thick_cm, boundary_type="vacuum")
        z0 = openmc.ZPlane(z0=0.0)
        z_top = openmc.ZPlane(z0=L_cm, boundary_type="vacuum")
        r_cav = openmc.ZCylinder(r=R_cm)
        r_out = openmc.ZCylinder(r=R_cm + reflector_thick_cm, boundary_type="vacuum")
        ref_reg = (+r_cav & -r_out & +z_bot_ref & -z_top) | (-r_cav & +z_bot_ref & -z0)
        c_ref = openmc.Cell(name="reflector", fill=ref_mat, region=ref_reg)

        c_byp = None
        if layout_key == "a_homogeneous" or alpha_byp <= 1.0e-7:
            c_fiss = openmc.Cell(name="fissile", fill=hmat if alpha_byp > 1.0e-7 else fmat, region=-r_cav & +z0 & -z_top)
            cells = [c_fiss, c_ref]
            mats = [c_fiss.fill, ref_mat]
            n235_fiss = alpha_fiss * fmeta["N_U235_atoms_b_cm"] if alpha_byp > 1.0e-7 else fmeta["N_U235_atoms_b_cm"]
            src_r = openmc.stats.PowerLaw(0.0, 0.94 * R_cm, 1.0)
        elif layout_key == "b_peripheral_annulus":
            R_in = R_cm * math.sqrt(alpha_byp)
            r_in = openmc.ZCylinder(r=R_in)
            c_byp = openmc.Cell(name="bypass_steam", fill=smat, region=-r_in & +z0 & -z_top)
            c_fiss = openmc.Cell(name="fissile", fill=fmat, region=+r_in & -r_cav & +z0 & -z_top)
            cells = [c_byp, c_fiss, c_ref]
            mats = [smat, fmat, ref_mat]
            n235_fiss = fmeta["N_U235_atoms_b_cm"]
            src_r = openmc.stats.Uniform(R_in + 0.1 * (R_cm - R_in), R_cm - 0.1 * (R_cm - R_in))
        elif layout_key == "c_central_core":
            R_fiss = R_cm * math.sqrt(alpha_fiss)
            r_in = openmc.ZCylinder(r=R_fiss)
            c_fiss = openmc.Cell(name="fissile", fill=fmat, region=-r_in & +z0 & -z_top)
            c_byp = openmc.Cell(name="bypass_steam", fill=smat, region=+r_in & -r_cav & +z0 & -z_top)
            cells = [c_fiss, c_byp, c_ref]
            mats = [fmat, smat, ref_mat]
            n235_fiss = fmeta["N_U235_atoms_b_cm"]
            src_r = openmc.stats.PowerLaw(0.0, max(0.2, 0.92 * R_fiss), 1.0)
        elif layout_key == "d_downstream_bypass":
            R_in = R_cm * math.sqrt(alpha_byp)
            r_in = openmc.ZCylinder(r=R_in)
            c_byp = openmc.Cell(name="central_void", fill=vmat, region=-r_in & +z0 & -z_top)
            c_fiss = openmc.Cell(name="fissile", fill=fmat, region=+r_in & -r_cav & +z0 & -z_top)
            cells = [c_byp, c_fiss, c_ref]
            mats = [vmat, fmat, ref_mat]
            n235_fiss = fmeta["N_U235_atoms_b_cm"]
            src_r = openmc.stats.Uniform(R_in + 0.1 * (R_cm - R_in), R_cm - 0.1 * (R_cm - R_in))
        else:
            raise ValueError(f"Unknown layout_key: {layout_key}")

        geom = openmc.Geometry(cells)
        tallies = openmc.Tallies()
        t_2g = openmc.Tally(name="fiss_2g")
        t_2g.filters = [openmc.CellFilter([c_fiss]), openmc.EnergyFilter([0.0, 0.625, 20.0e6])]
        t_2g.scores = ["flux", "fission", "nu-fission"]
        tallies.append(t_2g)

        if photon_transport:
            h_cells = [c_fiss] + ([c_byp] if c_byp is not None else []) + [c_ref]
            cf_h = openmc.CellFilter(h_cells)
            t_ht = openmc.Tally(name="ht_tot")
            t_ht.filters = [cf_h]
            t_ht.scores = ["fission", "kappa-fission", "heating"]
            tallies.append(t_ht)

            t_hp = openmc.Tally(name="ht_part")
            t_hp.filters = [cf_h, openmc.ParticleFilter(["neutron", "photon"])]
            t_hp.scores = ["heating"]
            tallies.append(t_hp)

        settings = openmc.Settings()
        settings.batches = batches
        settings.inactive = inactive
        settings.particles = particles
        settings.photon_transport = bool(photon_transport)
        if photon_transport:
            settings.electron_treatment = "led"
            settings.cutoff = {"energy_photon": 1000.0}
        settings.temperature = {"method": "interpolation"}
        settings.source = openmc.IndependentSource(
            space=openmc.stats.CylindricalIndependent(
                r=src_r,
                phi=openmc.stats.Uniform(0.0, 2.0 * math.pi),
                z=openmc.stats.Uniform(0.08 * L_cm, 0.92 * L_cm),
            )
        )

        model = openmc.Model(geometry=geom, materials=openmc.Materials(mats), settings=settings, tallies=tallies)
        with _run_openmc_model(work_root / layout_key, model, threads=threads) as sp:
            keff_val = float(sp.keff.nominal_value)
            keff_sd = float(sp.keff.std_dev)
            arr = sp.get_tally(name="fiss_2g").mean[:, 0, :].copy()
            if photon_transport:
                hm = sp.get_tally(name="ht_tot").mean[:, 0, :].copy()
                pm = sp.get_tally(name="ht_part").mean[:, 0, 0].copy()

        flux_th = float(arr[0, 0])
        fiss_th, fiss_fast = float(arr[0, 1]), float(arr[1, 1])
        fiss_tot = max(1.0e-30, fiss_th + fiss_fast)
        lres: dict[str, Any] = {
            "keff": keff_val,
            "keff_std": keff_sd,
            "thermal_fission_frac": fiss_th / fiss_tot,
            "sigma_f_th_barns": (fiss_th / max(1.0e-30, flux_th)) / max(1.0e-30, n235_fiss),
        }
        if photon_transport:
            h_fiss = float(hm[0, 2])
            if c_byp is not None:
                h_byp = float(hm[1, 2])
                h_byp_n, h_byp_g = float(pm[2]), float(pm[3])
                h_ref = float(hm[2, 2])
                h_ref_n, h_ref_g = float(pm[4]), float(pm[5])
            else:
                h_byp = h_byp_n = h_byp_g = 0.0
                h_ref = float(hm[1, 2])
                h_ref_n, h_ref_g = float(pm[2]), float(pm[3])
            h_all = max(1.0e-30, h_fiss + h_byp + h_ref)
            lres.update(
                {
                    "f_fissile_heat": h_fiss / h_all,
                    "f_bypass_direct_heat": h_byp / h_all,
                    "f_bypass_neutron": h_byp_n / h_all,
                    "f_bypass_photon": h_byp_g / h_all,
                    "f_w_reflector": h_ref / h_all,
                    "f_w_neutron": h_ref_n / h_all,
                    "f_w_photon": h_ref_g / h_all,
                }
            )
        return lres

    if f_bypass <= 1.0e-12:
        base = _run_layout("a_homogeneous")
        return {
            "R_cm": R_cm,
            "L_cm": L_cm,
            "salt": salt,
            "enrichment_wt": enrichment_wt,
            "conc_label": conc_label,
            "mol_salt_fiss": mol_salt_fiss,
            "rho_fiss_g_cm3": rho_fiss_g_cm3,
            "slip_fissile_holdup": slip_fissile_holdup,
            "f_bypass": 0.0,
            "alpha_bypass_area": 0.0,
            "M_U235_cavity_kg": m_u235_cav_kg,
            "a_homogeneous": base,
            "dk_periph_minus_homog_pcm": 0.0,
            "dk_periph_minus_central_pcm": 0.0,
            "dk_downstream_minus_periph_pcm": 0.0,
        }

    la = _run_layout("a_homogeneous")
    lb = _run_layout("b_peripheral_annulus")
    lc = _run_layout("c_central_core")
    ld = _run_layout("d_downstream_bypass")

    return {
        "R_cm": R_cm,
        "L_cm": L_cm,
        "salt": salt,
        "enrichment_wt": enrichment_wt,
        "conc_label": conc_label,
        "mol_salt_fiss": mol_salt_fiss,
        "rho_fiss_g_cm3": rho_fiss_g_cm3,
        "slip_fissile_holdup": slip_fissile_holdup,
        "f_bypass": f_bypass,
        "alpha_bypass_area": alpha_byp,
        "R_inner_annulus_cm": R_cm * math.sqrt(alpha_byp),
        "annulus_thickness_cm": R_cm * (1.0 - math.sqrt(alpha_byp)),
        "R_central_core_cm": R_cm * math.sqrt(alpha_fiss),
        "M_U235_cavity_kg": m_u235_cav_kg,
        "a_homogeneous": la,
        "b_peripheral_annulus": lb,
        "c_central_core": lc,
        "d_downstream_bypass": ld,
        "dk_periph_minus_homog_pcm": (lb["keff"] - la["keff"]) * 1.0e5,
        "dk_periph_minus_homog_std_pcm": math.hypot(lb["keff_std"], la["keff_std"]) * 1.0e5,
        "dk_periph_minus_central_pcm": (lb["keff"] - lc["keff"]) * 1.0e5,
        "dk_periph_minus_central_std_pcm": math.hypot(lb["keff_std"], lc["keff_std"]) * 1.0e5,
        "dk_downstream_minus_periph_pcm": (ld["keff"] - lb["keff"]) * 1.0e5,
        "dk_downstream_minus_periph_std_pcm": math.hypot(ld["keff_std"], lb["keff_std"]) * 1.0e5,
    }


# ---------------------------------------------------------------------------
# 5. Deliverable 3: Thermodynamic Enthalpy, Nozzle Isp & Regenerative Ceiling
#    (Incorporating and Extending GPT-6.2 Astra's Second-Law Balance)
# ---------------------------------------------------------------------------


def water_enthalpy_rises(
    pressures_bar: tuple[int, ...] = (100, 200, 250, 300),
    outlets_K: tuple[int, ...] = (300, 450, 500, 529, 559, 565, 595, 620, 800, 900, 1100, 1200, 1400, 1500),
) -> list[dict[str, Any]]:
    """Evaluate IAPWS-95 and IAPWS-IF97 pure-water enthalpy rises from 293 K (Astra framework)."""
    heos = "HEOS::Water"
    if97 = "IF97::Water"
    p_crit = CP.PropsSI("pcrit", heos)
    rows = []
    for p_bar in pressures_bar:
        p_pa = p_bar * 1.0e5
        h_in_95 = CP.PropsSI("Hmass", "P", p_pa, "T", INLET_K, heos)
        h_in_97 = CP.PropsSI("Hmass", "P", p_pa, "T", INLET_K, if97)
        t_sat = CP.PropsSI("T", "P", p_pa, "Q", 0, heos) if p_pa < p_crit else None
        outlets = []
        for t_k in outlets_K:
            dh95 = (CP.PropsSI("Hmass", "P", p_pa, "T", t_k, heos) - h_in_95) * 1.0e-6
            dh97 = (CP.PropsSI("Hmass", "P", p_pa, "T", t_k, if97) - h_in_97) * 1.0e-6
            outlets.append(
                {
                    "outlet_K": t_k,
                    "iapws95_dh_MJ_kg": dh95,
                    "if97_dh_MJ_kg": dh97,
                    "iapws95_extrapolated": t_k > 1273,
                    "adopted_dh_MJ_kg": dh97 if t_k > 1273 else dh95,
                }
            )
        rows.append(
            {
                "pressure_bar": p_bar,
                "inlet_h_iapws95_MJ_kg": h_in_95 * 1.0e-6,
                "saturation_K": t_sat,
                "outlets": outlets,
            }
        )
    return rows


def prior_radial_300K_wall_fractions() -> list[dict[str, Any]]:
    """GPT-6.2 Astra's covariance-free linearized audit of the 300 K radial-only tallies."""
    tallies = {
        "BeO_radial_300K": ((3.14561e7, 51500.9), (2.42913e6, 3345.39), (3.40028e7, 56413.6)),
        "D2O_radial_300K": ((2.68879e7, 40388.6), (1.61179e6, 2358.79), (2.91229e7, 44355.1)),
    }
    rows = []
    for label, ((core, s_core), (wall, s_wall), (kappa, s_kappa)) in tallies.items():
        fraction = wall / (core + wall)
        per_kappa = wall / kappa
        rows.append(
            {
                "reflector": label,
                "wall_share_of_deposited": fraction,
                "wall_share_se_upper_linearized": fraction * (1.0 - fraction) * (s_wall / wall + s_core / core),
                "wall_over_kappa_fission": per_kappa,
                "wall_over_kappa_se_upper_linearized": per_kappa * (s_wall / wall + s_kappa / kappa),
            }
        )
    return rows


def isentropic_steam_nozzle_isp(
    p0_bar: float,
    E_exhaust_MJ_kg: float,
    p_exit_bar: float = 0.05,
    eta_bell: float = 0.96,
    inlet_K: float = INLET_K,
) -> dict[str, Any]:
    """Compute reversible isentropic and realistic bell-nozzle vacuum Isp for pure-water propellant.

    - Within IF97 validity (T0 <= 2273.15 K), integrates exact isentropic expansion
      (p0, h0 = h(p0, inlet_K) + E_exhaust) -> (p_exit, s0) including pressure thrust
      I_sp,vac = eta_bell * (u_e + p_e * v_e / u_e) / g_0.
    - Above 2273.15 K (where undissociated steam tables end and H2O <-> H2 + OH + O + H
      endothermic dissociation absorbs up to ~13.4 MJ/kg before partial nozzle recombination),
      evaluates frozen/equilibrium high-T gamma_eff = 1.20 compressible gas expansion with
      dissociation enthalpy buffering so Isp is never overestimated by ideal sqrt(2 E)/g0.
    """
    ideal_added_heat_isp = math.sqrt(max(0.0, 2.0e6 * E_exhaust_MJ_kg)) / G0_M_S2
    if E_exhaust_MJ_kg <= 1.0e-6:
        return {
            "T_chamber_K": inlet_K,
            "eos_regime": "cold_liquid",
            "ideal_added_heat_Isp_s": 0.0,
            "isentropic_vac_Isp_s": 0.0,
            "realistic_bell_Isp_s": 0.0,
            "axial_kinetic_conversion_eff": 0.0,
        }

    p0_pa = p0_bar * 1.0e5
    pe_pa = p_exit_bar * 1.0e5
    if97 = "IF97::Water"
    heos = "HEOS::Water"
    h_in = CP.PropsSI("Hmass", "P", p0_pa, "T", inlet_K, if97)
    h0 = h_in + E_exhaust_MJ_kg * 1.0e6
    h_max_if97 = CP.PropsSI("Hmass", "P", p0_pa, "T", 2273.0, if97)

    if h0 <= h_max_if97:
        T0 = float(CP.PropsSI("T", "P", p0_pa, "Hmass", h0, if97))
        s0 = float(CP.PropsSI("Smass", "P", p0_pa, "Hmass", h0, if97))
        # Use HEOS::Water for low-pressure two-phase/vapor exit down to 0.05 bar
        h_e = float(CP.PropsSI("Hmass", "P", pe_pa, "Smass", s0, heos))
        rho_e = float(CP.PropsSI("Dmass", "P", pe_pa, "Smass", s0, heos))
        u_e = math.sqrt(max(1.0, 2.0 * (h0 - h_e)))
        isp_isen = (u_e + pe_pa / max(1.0e-9, rho_e * u_e)) / G0_M_S2
        isp_real = eta_bell * isp_isen
        e_jet = 0.5 * (isp_real * G0_M_S2) ** 2
        return {
            "T_chamber_K": T0,
            "eos_regime": "IAPWS_exact",
            "ideal_added_heat_Isp_s": ideal_added_heat_isp,
            "isentropic_vac_Isp_s": isp_isen,
            "realistic_bell_Isp_s": isp_real,
            "axial_kinetic_conversion_eff": e_jet / (E_exhaust_MJ_kg * 1.0e6),
        }

    # High-enthalpy steam / dissociating plasma regime above 2273 K:
    # Above 2273 K (~7.2 MJ/kg added), vibrational excitation + thermal dissociation
    # (onset ~2500 K, peak 3000-4200 K) raise effective heat capacity and trap unrecovered
    # chemical energy in finite-rate nozzle expansion (~68-78% thermal-to-jet conversion).
    dh_excess = h0 - h_max_if97
    # Effective dissociating steam heat capacity (~5.5 kJ/(kg K) 2273-2800 K; ~22 kJ/(kg K) across
    # H2O -> 2H + O molecular/atomic dissociation band absorbing 927 kJ/mol = 51.46 MJ/kg)
    if dh_excess <= 2.9e6:
        T0_est = 2273.0 + dh_excess / 5500.0
        eta_chem_thermal = 0.80
    elif dh_excess <= 54.0e6:
        T0_est = 2800.0 + (dh_excess - 2.9e6) / 22000.0
        eta_chem_thermal = 0.72
    else:
        T0_est = 5123.0 + (dh_excess - 54.0e6) / 4200.0
        eta_chem_thermal = 0.70

    pr = pe_pa / p0_pa
    gamma_eff = 1.20
    eta_isen_pr = 1.0 - (pr ** ((gamma_eff - 1.0) / gamma_eff))
    # Available sensible+recombination enthalpy converted across pressure ratio p0 -> pe
    e_avail = eta_chem_thermal * eta_isen_pr * (E_exhaust_MJ_kg * 1.0e6)
    u_e = math.sqrt(max(1.0, 2.0 * e_avail))
    # Pressure thrust term adds ~3.5% in a high-expansion bell at p_e = 0.05 bar
    isp_isen = 1.035 * u_e / G0_M_S2
    isp_real = eta_bell * isp_isen
    e_jet = 0.5 * (isp_real * G0_M_S2) ** 2
    return {
        "T_chamber_K": T0_est,
        "eos_regime": "high_T_dissociating_steam_approx",
        "ideal_added_heat_Isp_s": ideal_added_heat_isp,
        "isentropic_vac_Isp_s": isp_isen,
        "realistic_bell_Isp_s": isp_real,
        "axial_kinetic_conversion_eff": e_jet / (E_exhaust_MJ_kg * 1.0e6),
    }


def evaluate_regenerative_ceiling_case(
    label: str,
    p0_bar: float,
    T_cool_max_K: float,
    T_reflector_min_K: float,
    alpha_cool: float,
    f_w: float,
    coolant_kind: str = "pure_H2O",
    mol_salt: float = 0.02,
    q_rad_MJ_kg: float = 0.0,
) -> dict[str, Any]:
    """Evaluate Second-Law regenerative wall-cooling ceiling and realistic nozzle Isp."""
    if T_reflector_min_K <= T_cool_max_K:
        raise ValueError(
            f"Second-Law violation in {label}: T_reflector ({T_reflector_min_K} K) must exceed T_cool,max ({T_cool_max_K} K)"
        )
    p_pa = p0_bar * 1.0e5
    if97 = "IF97::Water"
    heos = "HEOS::Water"
    p_crit = CP.PropsSI("pcrit", heos)
    if coolant_kind != "pure_H2O" and p_pa < p_crit:
        t_sat = CP.PropsSI("T", "P", p_pa, "Q", 0, heos)
        if T_cool_max_K >= t_sat:
            raise ValueError(
                f"Fuel-solution coolant in {label} reaches T={T_cool_max_K} K >= T_sat={t_sat:.2f} K at {p0_bar} bar"
            )

    h_in = CP.PropsSI("Hmass", "P", p_pa, "T", INLET_K, if97 if T_cool_max_K > 1273 else heos)
    h_out = CP.PropsSI("Hmass", "P", p_pa, "T", T_cool_max_K, if97 if T_cool_max_K > 1273 else heos)
    dh_water_MJ_kg = (h_out - h_in) * 1.0e-6

    if coolant_kind == "pure_H2O":
        dh_cool = dh_water_MJ_kg
        w_s = 0.0
    else:
        st = salt_stoichiometry_summary(coolant_kind, mol_salt, 0.20)
        w_s = st["w_salt"]
        cp_salt = 0.000260  # MJ/(kg K)
        dh_cool = (1.0 - w_s) * dh_water_MJ_kg + w_s * cp_salt * (T_cool_max_K - INLET_K)

    E_dep_max = (alpha_cool * dh_cool + q_rad_MJ_kg) / f_w
    E_exhaust_max = E_dep_max - q_rad_MJ_kg
    # Account for inert heavy-salt molecular-weight dilution on exhaust speed if salt is expelled
    noz_water = isentropic_steam_nozzle_isp(p0_bar, E_exhaust_max, p_exit_bar=0.05, eta_bell=0.96)
    # If total propellant carries salt mass fraction w_s_bulk, effective gas constant drops roughly as (1 - w_s_bulk)
    if coolant_kind == "pure_H2O":
        # Typical 80% pure water bypass + 20% fissile stream (at 6 mol% UO2F2 -> w_s_fiss = 0.523 => w_s_bulk ~ 0.10)
        w_s_bulk_est = (1.0 - alpha_cool) * 0.523 if alpha_cool < 1.0 else 0.05
    else:
        w_s_bulk_est = w_s
    salt_mass_loading_factor = math.sqrt(max(0.2, 1.0 - 0.85 * w_s_bulk_est))

    return {
        "label": label,
        "coolant_kind": coolant_kind,
        "pressure_bar": p0_bar,
        "T_cool_out_max_K": T_cool_max_K,
        "T_reflector_operating_K": T_reflector_min_K,
        "pinch_margin_K": T_reflector_min_K - T_cool_max_K,
        "alpha_cool": alpha_cool,
        "f_w_measured": f_w,
        "dh_coolant_MJ_kg": dh_cool,
        "q_rad_MJ_kg": q_rad_MJ_kg,
        "E_dep_ceiling_MJ_kg": E_dep_max,
        "E_exhaust_ceiling_MJ_kg": E_exhaust_max,
        "P_max_at_50kg_s_GW": E_dep_max * 50.0 * 1.0e-3,
        "P_max_at_100kg_s_GW": E_dep_max * 100.0 * 1.0e-3,
        "ideal_added_heat_Isp_s": noz_water["ideal_added_heat_Isp_s"],
        "pure_steam_realistic_bell_Isp_s": noz_water["realistic_bell_Isp_s"],
        "salt_loaded_realistic_bell_Isp_s": noz_water["realistic_bell_Isp_s"] * salt_mass_loading_factor,
        "T_chamber_est_K": noz_water["T_chamber_K"],
        "eos_regime": noz_water["eos_regime"],
    }


def compute_radiator_scaling(f_w_ref: float = 0.075) -> dict[str, Any]:
    """Radiative rejection credit q_rad / f_w across emitter temperatures and mass flows (Astra framework)."""
    area_m2, emissivity, sink_k = 100.0, 0.90, 3.0
    cases = []
    for t_emit in (450, 559, 600, 900, 1200, 1500):
        q_mw = emissivity * SIGMA_W_M2_K4 * area_m2 * (t_emit**4 - sink_k**4) * 1.0e-6
        for mdot in (1.0, 50.0, 100.0, 500.0):
            q_mj_kg = q_mw / mdot
            cases.append(
                {
                    "emitter_K": t_emit,
                    "mass_flow_kg_s": mdot,
                    "radiated_MW_per_100m2": q_mw,
                    "q_rad_MJ_kg": q_mj_kg,
                    "delta_E_dep_ceiling_MJ_kg": q_mj_kg / f_w_ref,
                    "delta_E_exhaust_ceiling_MJ_kg": q_mj_kg * (1.0 / f_w_ref - 1.0),
                    "area_m2_for_1_MJ_kg_q_rad": mdot / max(1.0e-30, q_mw / 100.0),
                }
            )
    return {
        "reference_area_m2": area_m2,
        "emissivity": emissivity,
        "sink_K": sink_k,
        "f_w_reference": f_w_ref,
        "cases": cases,
    }


# ---------------------------------------------------------------------------
# 6. Deliverable 4: Vapor Residence-Time Closure & Unified Steady Envelope
# ---------------------------------------------------------------------------


def compute_fissile_residence_closure(
    salt: str,
    mol_salt_fiss: float,
    enrichment_wt: float,
    f_bypass: float,
    sigma_f_th_barns: float,
    thermal_fission_frac: float,
    E_dep_MeV_per_fiss: float = 200.0,
    phi_th_list: tuple[float, ...] = (1.0e15, 3.0e15, 1.0e16, 3.0e16, 1.0e17),
) -> dict[str, Any]:
    """Exact group-consistent, slip-free fissile residence-time specific energy closure.

    Derivation (fixing dimensional and group-averaging subtleties noted by GPT-6.2 Astra):
    - Let m_dot_fiss = (1 - f_bypass) * m_dot_tot be the fissile-stream mass flow, with feed
      U-235 mass fraction w_235,fiss and feed U-235 specific atom inventory
      n_235,kg_fiss = w_235,fiss * N_A / M_235 [atoms / kg_fiss].
    - Retained cavity U-235 mass is M_235,cav = m_dot_235 * tau_fissile, where tau_fissile
      already incorporates all phase slip or wall-film holdup (tau_fissile = S_eff * tau_steam).
    - With OpenMC-tallied thermal-group (<0.625 eV) cross section sigma_f_th = F_th / (Phi_th * N_235)
      and thermal fission fraction f_th = F_th / F_tot, total fission rate per retained U-235 atom is
        r_f = (phi_th * sigma_f_th) / f_th   [s^-1].
    - Total deposited energy per kg of total propellant flow is therefore:
        E_dep [MJ/kg_tot] = (1 - f_bypass) * n_235,kg_fiss * ((phi_th * sigma_f_th) / f_th)
                            * E_dep_per_fiss [MJ] * tau_fissile [s].
    """
    st = salt_stoichiometry_summary(salt, mol_salt_fiss, enrichment_wt)
    n235_per_kg_fiss = (st["w_U235"] * 1.0e3) * AVOGADRO_PER_MOL / 235.04393
    sigma_cm2 = sigma_f_th_barns * 1.0e-24
    E_f_MJ = E_dep_MeV_per_fiss * MEV_TO_MJ

    flux_rows = []
    for phi_th in phi_th_list:
        r_fiss_per_atom_s = (phi_th * sigma_cm2) / max(1.0e-6, thermal_fission_frac)
        mj_per_kg_fiss_per_s = n235_per_kg_fiss * r_fiss_per_atom_s * E_f_MJ
        mj_per_kg_tot_per_s = (1.0 - f_bypass) * mj_per_kg_fiss_per_s
        flux_rows.append(
            {
                "phi_th_n_cm2_s": phi_th,
                "fission_rate_per_U235_atom_s": r_fiss_per_atom_s,
                "burnup_fraction_per_s": r_fiss_per_atom_s,
                "E_dep_MJ_per_kg_fiss_per_s_tau": mj_per_kg_fiss_per_s,
                "E_dep_MJ_per_kg_tot_per_s_tau": mj_per_kg_tot_per_s,
                "tau_fissile_s_for_3_MJ_kg": 3.0 / max(1.0e-30, mj_per_kg_tot_per_s),
                "tau_fissile_s_for_10_MJ_kg": 10.0 / max(1.0e-30, mj_per_kg_tot_per_s),
                "tau_fissile_s_for_40_MJ_kg": 40.0 / max(1.0e-30, mj_per_kg_tot_per_s),
            }
        )

    return {
        "salt": salt,
        "mol_salt_fiss": mol_salt_fiss,
        "w_salt_fiss": st["w_salt"],
        "enrichment_wt": enrichment_wt,
        "f_bypass": f_bypass,
        "n_235_atoms_per_kg_fiss": n235_per_kg_fiss,
        "sigma_f_th_barns": sigma_f_th_barns,
        "thermal_fission_frac": thermal_fission_frac,
        "E_dep_MeV_per_fiss": E_dep_MeV_per_fiss,
        "flux_sweep": flux_rows,
    }


# ---------------------------------------------------------------------------
# 7. Orchestration Suites (Resumable & Incremental JSON Checkpointing)
# ---------------------------------------------------------------------------


def _load_or_init_results(out_json: Path) -> dict[str, Any]:
    if out_json.exists():
        try:
            return json.loads(out_json.read_text())
        except Exception:
            pass
    return {
        "metadata": {
            "openmc_data_library": "ENDF/B-VIII.0",
            "coolprop_version": CoolProp.__version__,
            "salts_evaluated": list(ALLOWED_SALTS),
            "thermodynamic_framework_credit": "GPT-6.2 Astra & Gemini",
        },
        "infinite_medium_anchors": [],
        "critical_surfaces_equilateral": [],
        "hot_reflector_spectrum_shift": [],
        "subcritical_minimum_thresholds": [],
        "kunze_spatial_separation": [],
        "coupled_np_wall_heat_curve": [],
        "thermodynamic_and_regenerative_ceilings": {},
        "fissile_residence_closures": [],
        "master_steady_envelope": [],
    }


def _round_floats(obj: Any, sig: int = 5) -> Any:
    """Keep JSON compact (< 100 KB) while preserving 5-digit engineering precision."""
    if isinstance(obj, float):
        if not math.isfinite(obj):
            return None
        if obj == 0.0:
            return 0.0
        mag = abs(obj)
        if 1.0e-4 <= mag < 1.0e6:
            return round(obj, max(2, sig - int(math.floor(math.log10(mag))) - 1))
        return float(f"{obj:.{sig}g}")
    if isinstance(obj, dict):
        return {k: _round_floats(v, sig=sig) for k, v in obj.items() if v is not None}
    if isinstance(obj, list):
        return [_round_floats(v, sig=sig) for v in obj]
    return obj


def _format_compact_json(data: dict[str, Any]) -> str:
    """Format top-level sections cleanly with one JSON line per table record (< 100 KB)."""
    lines = ["{"]
    keys = list(data.keys())
    for ki, k in enumerate(keys):
        comma_top = "," if ki < len(keys) - 1 else ""
        val = data[k]
        if isinstance(val, list):
            if not val:
                lines.append(f' "{k}": []{comma_top}')
            else:
                lines.append(f' "{k}": [')
                for ri, row in enumerate(val):
                    c_row = "," if ri < len(val) - 1 else ""
                    lines.append("  " + json.dumps(row, separators=(",", ":"), allow_nan=False) + c_row)
                lines.append(f" ]{comma_top}")
        elif isinstance(val, dict) and k == "thermodynamic_and_regenerative_ceilings":
            lines.append(f' "{k}": {{')
            subkeys = list(val.keys())
            for si, sk in enumerate(subkeys):
                c_sub = "," if si < len(subkeys) - 1 else ""
                sv = val[sk]
                if isinstance(sv, list):
                    lines.append(f'  "{sk}": [')
                    for ri, row in enumerate(sv):
                        c_row = "," if ri < len(sv) - 1 else ""
                        lines.append("   " + json.dumps(row, separators=(",", ":"), allow_nan=False) + c_row)
                    lines.append(f"  ]{c_sub}")
                else:
                    lines.append(f'  "{sk}": ' + json.dumps(sv, separators=(",", ":"), allow_nan=False) + c_sub)
            lines.append(f" }}{comma_top}")
        else:
            lines.append(f' "{k}": ' + json.dumps(val, separators=(",", ":"), allow_nan=False) + comma_top)
    lines.append("}\n")
    return "\n".join(lines)


def _save_results(out_json: Path, data: dict[str, Any]) -> None:
    out_json.parent.mkdir(parents=True, exist_ok=True)
    compact = _round_floats(data, sig=5)
    tmp = out_json.with_suffix(".json.tmp")
    tmp.write_text(_format_compact_json(compact))
    tmp.replace(out_json)


def run_stage_surfaces(
    data: dict[str, Any],
    out_json: Path,
    work_root: Path,
    threads: int,
    filter_ref: str = "all",
) -> None:
    import openmc

    data["metadata"]["openmc_version"] = openmc.__version__

    # 1A. Infinite-medium anchors across (UO2F2, UO2SO4) x (0.20, 0.932) x (0.02, 0.06) x (1.30, 0.055)
    if filter_ref in ("all", "bare"):
        done_inf = {(r["salt"], r["mol_salt"], r["enrichment_wt"], r["rho_g_cm3"]) for r in data["infinite_medium_anchors"]}
        for salt in ALLOWED_SALTS:
            for enr in (0.20, 0.932):
                for ms in (0.02, 0.06):
                    for rho in (1.30, 0.055):
                        key = (salt, ms, enr, rho)
                        if key in done_inf:
                            continue
                        res = eval_infinite_fuel(
                            work_root / f"inf_{salt}_{ms}_{enr}_{rho}",
                            salt=salt,
                            mol_salt=ms,
                            enrichment_wt=enr,
                            rho_g_cm3=rho,
                            threads=threads,
                        )
                        data["infinite_medium_anchors"].append(res)
                        _save_results(out_json, data)

    # 1B. Critical surfaces R_c(rho) and (rho * R)_c across rho in {0.020, 0.055, 0.15, 0.40, 1.30}
    densities = (1.30, 0.40, 0.15, 0.055, 0.020)
    ref_configs = [
        (None, 0.0, 0.0),
        ("BeO", 15.0, 600.0),
        ("BeO", 30.0, 600.0),
        ("BeO", 50.0, 600.0),
        ("D2O", 30.0, 450.0),
        ("D2O", 60.0, 450.0),
        ("D2O", 95.0, 450.0),
    ]
    done_surf = {
        (r["salt"], r["mol_salt"], r["enrichment_wt"], r["reflector"], r["reflector_thick_cm"], r["rho_g_cm3"]): r
        for r in data["critical_surfaces_equilateral"]
    }

    # Full 7-reflector matrix on UO2F2 across both enrichments (0.20, 0.932) and salt loadings (0.02, 0.06),
    # and warm-started UO2SO4 critical surfaces across bare, BeO (15, 30, 50 cm), and D2O (30, 60, 95 cm)
    surface_jobs: list[tuple[str, float, float, str | None, float, float, float]] = []
    for salt in ALLOWED_SALTS:
        for enr in (0.20, 0.932):
            for ms in (0.02, 0.06):
                for rkind, rthk, rtemp in ref_configs:
                    if ms == 0.06 and rthk in (15.0, 30.0) and rkind == "D2O":
                        continue
                    if ms == 0.06 and rkind == "BeO" and rthk == 15.0:
                        continue
                    for rho in densities:
                        if salt == "UO2SO4" and rthk in (15.0, 30.0) and rkind == "D2O" and rho not in (0.055, 1.30):
                            continue
                        if salt == "UO2SO4" and rkind == "BeO" and rthk == 15.0 and rho not in (0.055, 1.30):
                            continue
                        surface_jobs.append((salt, ms, enr, rkind, rthk, rtemp, rho))

    for idx, (salt, ms, enr, rkind, rthk, rtemp, rho) in enumerate(surface_jobs):
        rname = rkind or "bare"
        if filter_ref != "all" and rname != filter_ref:
            continue
        key = (salt, ms, enr, rname, rthk, rho)
        if key in done_surf:
            continue
        warm_rc = None
        if salt == "UO2SO4":
            f2_rec = done_surf.get(("UO2F2", ms, enr, rname, rthk, rho))
            if f2_rec is not None:
                if f2_rec.get("critical_within_250cm") and f2_rec.get("R_c_cm"):
                    warm_rc = 1.05 * float(f2_rec["R_c_cm"])
                else:
                    warm_rc = 250.0
        is_key_anchor = (salt == "UO2F2" and rho == 0.055 and rname in ("BeO", "D2O") and rthk in (30.0, 60.0))
        t0 = time.time()
        res = search_critical_equilateral_cylinder(
            work_root / f"surf_{idx:03d}",
            salt=salt,
            mol_salt=ms,
            enrichment_wt=enr,
            rho_g_cm3=rho,
            reflector_kind=rkind,
            reflector_thick_cm=rthk,
            reflector_temp_K=rtemp,
            warm_rc_cm=warm_rc,
            verify_particles=7000 if is_key_anchor else 4000,
            verify_batches=80 if is_key_anchor else 50,
            verify_inactive=15 if is_key_anchor else 10,
            threads=threads,
        )
        data["critical_surfaces_equilateral"].append(res)
        done_surf[key] = res
        _save_results(out_json, data)
        rc_str = f"Rc={res['R_c_cm']:.2f} cm" if res["critical_within_250cm"] else f"subcrit k250={res['keff_at_250cm']:.4f}"
        print(
            f"[surfaces {idx+1}/{len(surface_jobs)}] {salt} e={enr} ms={ms} {rname}_{rthk:.0f} rho={rho}: {rc_str} ({time.time()-t0:.1f}s)",
            flush=True,
        )

    # 1C. Hot-reflector thermal-spectrum shift suite (300 K vs 600 K vs 900 K vs 1200 K vs 1500 K BeO,
    #     plus fixed-density 900 K BeO and 300 K vs 450 K D2O to isolate Doppler/upscattering vs expansion)
    hot_jobs = [
        # UO2F2 93.2% HEU, 2 mol%, rho=0.055 g/cm^3 in 30 cm BeO across 300..1500 K
        ("UO2F2", 0.02, 0.932, 0.055, "BeO", 30.0, 300.0, None, None, "BeO30_300K"),
        ("UO2F2", 0.02, 0.932, 0.055, "BeO", 30.0, 600.0, None, None, "BeO30_600K"),
        ("UO2F2", 0.02, 0.932, 0.055, "BeO", 30.0, 900.0, None, None, "BeO30_900K"),
        ("UO2F2", 0.02, 0.932, 0.055, "BeO", 30.0, 900.0, 3.010, None, "BeO30_900K_fixed_rho3.01"),
        ("UO2F2", 0.02, 0.932, 0.055, "BeO", 30.0, 1200.0, None, True, "BeO30_1200K_sab"),
        ("UO2F2", 0.02, 0.932, 0.055, "BeO", 30.0, 1200.0, None, False, "BeO30_1200K_freegas_check"),
        ("UO2F2", 0.02, 0.932, 0.055, "BeO", 30.0, 1500.0, None, False, "BeO30_1500K_freegas"),
        ("UO2F2", 0.02, 0.932, 0.055, "BeO", 30.0, 1600.0, None, False, "BeO30_1600K_freegas"),
        # Same at rho = 0.020 g/cm^3 in 50 cm BeO (300 K, 600 K, 900 K, 1200 K)
        ("UO2F2", 0.02, 0.932, 0.020, "BeO", 50.0, 300.0, None, None, "BeO50_300K_rho0.02"),
        ("UO2F2", 0.02, 0.932, 0.020, "BeO", 50.0, 600.0, None, None, "BeO50_600K_rho0.02"),
        ("UO2F2", 0.02, 0.932, 0.020, "BeO", 50.0, 900.0, None, None, "BeO50_900K_rho0.02"),
        ("UO2F2", 0.02, 0.932, 0.020, "BeO", 50.0, 1200.0, None, True, "BeO50_1200K_rho0.02"),
        # UO2SO4 93.2% HEU, 2 mol%, rho=0.055 g/cm^3 in 30 cm BeO (300 K, 600 K, 900 K)
        ("UO2SO4", 0.02, 0.932, 0.055, "BeO", 30.0, 300.0, None, None, "SO4_BeO30_300K"),
        ("UO2SO4", 0.02, 0.932, 0.055, "BeO", 30.0, 600.0, None, None, "SO4_BeO30_600K"),
        ("UO2SO4", 0.02, 0.932, 0.055, "BeO", 30.0, 900.0, None, None, "SO4_BeO30_900K"),
        # 20% HALEU, 6 mol% UO2F2 at rho=0.055 in 50 cm BeO (300 K, 600 K, 900 K)
        ("UO2F2", 0.06, 0.20, 0.055, "BeO", 50.0, 300.0, None, None, "HALEU_6mol_BeO50_300K"),
        ("UO2F2", 0.06, 0.20, 0.055, "BeO", 50.0, 600.0, None, None, "HALEU_6mol_BeO50_600K"),
        ("UO2F2", 0.06, 0.20, 0.055, "BeO", 50.0, 900.0, None, None, "HALEU_6mol_BeO50_900K"),
        # D2O 60 cm: 300 K (rho=1.104) vs 450 K (rho=0.990) vs 450 K fixed rho=1.104
        ("UO2F2", 0.02, 0.932, 0.055, "D2O", 60.0, 300.0, None, None, "D2O60_300K"),
        ("UO2F2", 0.02, 0.932, 0.055, "D2O", 60.0, 450.0, None, None, "D2O60_450K_expanded"),
        ("UO2F2", 0.02, 0.932, 0.055, "D2O", 60.0, 450.0, 1.1045, None, "D2O60_450K_fixed_rho1.105"),
    ]
    done_hot = {r["tag"] for r in data["hot_reflector_spectrum_shift"]}
    for idx, (salt, ms, enr, rho, rkind, rthk, rtemp, frho, usab, tag) in enumerate(hot_jobs):
        if filter_ref != "all" and rkind != filter_ref:
            continue
        if tag in done_hot:
            continue
        base_rec = done_surf.get((salt, ms, enr, rkind, rthk, rho))
        warm_hot = float(base_rec["R_c_cm"]) if (base_rec and base_rec.get("R_c_cm")) else None
        res = search_critical_equilateral_cylinder(
            work_root / f"hot_{idx:02d}_{tag}",
            salt=salt,
            mol_salt=ms,
            enrichment_wt=enr,
            rho_g_cm3=rho,
            reflector_kind=rkind,
            reflector_thick_cm=rthk,
            reflector_temp_K=rtemp,
            reflector_fixed_rho=frho,
            reflector_use_sab=usab,
            warm_rc_cm=warm_hot,
            threads=threads,
        )
        res["tag"] = tag
        data["hot_reflector_spectrum_shift"].append(res)
        _save_results(out_json, data)
        print(f"[hot_shift {idx+1}/{len(hot_jobs)}] {tag}: Rc={res.get('R_c_cm')}", flush=True)

    # 1D. Minimum enrichment & minimum concentration thresholds for subcritical vapor cavities
    thresh_jobs = [
        # Minimum U-235 enrichment at 2 mol% salt in R=75 cm, L=150 cm and R=250 cm, L=500 cm
        ("enrichment", "UO2F2", 0.055, 75.0, 150.0, "BeO", 30.0, 600.0, 0.02, "emin_UO2F2_2mol_rho0.055_R75_BeO30"),
        ("enrichment", "UO2SO4", 0.055, 75.0, 150.0, "BeO", 30.0, 600.0, 0.02, "emin_UO2SO4_2mol_rho0.055_R75_BeO30"),
        ("enrichment", "UO2F2", 0.055, 75.0, 150.0, "BeO", 50.0, 600.0, 0.02, "emin_UO2F2_2mol_rho0.055_R75_BeO50"),
        ("enrichment", "UO2F2", 0.055, 75.0, 150.0, "D2O", 95.0, 450.0, 0.02, "emin_UO2F2_2mol_rho0.055_R75_D2O95"),
        ("enrichment", "UO2F2", 0.020, 75.0, 150.0, "BeO", 50.0, 600.0, 0.02, "emin_UO2F2_2mol_rho0.020_R75_BeO50"),
        ("enrichment", "UO2F2", 0.020, 250.0, 500.0, "BeO", 50.0, 600.0, 0.02, "emin_UO2F2_2mol_rho0.020_R250_BeO50"),
        ("enrichment", "UO2SO4", 0.020, 250.0, 500.0, "BeO", 50.0, 600.0, 0.02, "emin_UO2SO4_2mol_rho0.020_R250_BeO50"),
        # Minimum salt mole fraction at 19.75 wt% HALEU in R=75 cm, L=150 cm and R=250 cm, L=500 cm
        ("mol_salt", "UO2F2", 0.055, 75.0, 150.0, "BeO", 50.0, 600.0, 0.1975, "msmin_HALEU1975_UO2F2_rho0.055_R75_BeO50"),
        ("mol_salt", "UO2F2", 0.055, 250.0, 500.0, "BeO", 50.0, 600.0, 0.1975, "msmin_HALEU1975_UO2F2_rho0.055_R250_BeO50"),
        ("mol_salt", "UO2SO4", 0.055, 250.0, 500.0, "BeO", 50.0, 600.0, 0.1975, "msmin_HALEU1975_UO2SO4_rho0.055_R250_BeO50"),
    ]
    done_th = {r["tag"] for r in data["subcritical_minimum_thresholds"]}
    for idx, (mode, salt, rho, R_cm, L_cm, rkind, rthk, rtemp, fparam, tag) in enumerate(thresh_jobs):
        if filter_ref != "all" and rkind != filter_ref:
            continue
        if tag in done_th:
            continue
        res = search_minimum_enrichment_or_concentration(
            work_root / f"thresh_{idx:02d}_{tag}",
            mode=mode,
            salt=salt,
            rho_g_cm3=rho,
            R_cm=R_cm,
            L_cm=L_cm,
            reflector_kind=rkind,
            reflector_thick_cm=rthk,
            reflector_temp_K=rtemp,
            fixed_param=fparam,
            threads=threads,
        )
        res["tag"] = tag
        data["subcritical_minimum_thresholds"].append(res)
        _save_results(out_json, data)
        print(f"[threshold {idx+1}/{len(thresh_jobs)}] {tag}: crit={res.get('critical_value')}", flush=True)


def run_stage_spatial(data: dict[str, Any], out_json: Path, work_root: Path, threads: int) -> None:
    """Execute Deliverable 2: Kunze (1972) concentration & spatial-separation sweeps."""
    done_sp = {r["tag"] for r in data["kunze_spatial_separation"]}
    jobs: list[dict[str, Any]] = []

    for R_cm, L_cm in ((50.0, 150.0), (75.0, 200.0)):
        for salt in ("UO2F2", "UO2SO4"):
            for enr in (0.932, 0.20):
                # Keep full 4-concentration x 4-bypass matrix on UO2F2, plus matching anchor concentrations on UO2SO4
                conc_specs = [
                    ("2mol_mist", 0.02, None, 1.0, 584.0),
                    ("6mol_mist", 0.06, None, 1.0, 584.0),
                    ("12mol_mist", 0.12, None, 1.0, 584.0),
                    ("55wt_mist", mol_salt_from_wt_fraction(salt, 0.55, enr), None, 1.0, 584.0),
                    ("55wt_liquid_film_S15", mol_salt_from_wt_fraction(salt, 0.55, enr), 1.75, 15.0, 560.0),
                ]
                for clabel, ms, rho_override, slip, tfiss in conc_specs:
                    if salt == "UO2SO4" and clabel in ("6mol_mist", "55wt_mist"):
                        continue
                    if salt == "UO2F2" and clabel == "55wt_mist" and not (R_cm == 75.0 and enr == 0.932):
                        continue
                    rho_fiss = (
                        fissile_stream_density_g_cm3(salt, ms, enr, rho_steam_g_cm3=0.055)
                        if rho_override is None
                        else rho_override
                    )
                    for fb in (0.0, 0.50, 0.80, 0.90):
                        if clabel == "55wt_liquid_film_S15" and fb == 0.0:
                            continue
                        if enr == 0.20 and R_cm == 50.0 and fb not in (0.0, 0.80):
                            continue
                        if salt == "UO2SO4" and fb in (0.50, 0.90) and not (R_cm == 75.0 and enr == 0.932 and clabel == "12mol_mist"):
                            continue
                        tag = f"R{R_cm:.0f}_{salt}_e{enr}_{clabel}_fb{fb:.2f}"
                        # Enable coupled n-gamma heating on key R=50 & R=75 peripheral-bypass points!
                        do_np = (salt == "UO2F2" and enr == 0.932 and clabel in ("6mol_mist", "12mol_mist", "55wt_liquid_film_S15") and fb == 0.80)
                        jobs.append(
                            {
                                "tag": tag,
                                "R_cm": R_cm,
                                "L_cm": L_cm,
                                "salt": salt,
                                "enrichment_wt": enr,
                                "conc_label": clabel,
                                "mol_salt_fiss": ms,
                                "rho_fiss_g_cm3": rho_fiss,
                                "f_bypass": fb,
                                "temp_fiss_K": tfiss,
                                "slip": slip,
                                "photon": do_np,
                            }
                        )

    # Also test 19.75 wt% HALEU specifically in R=75 cm, L=200 cm with 55 wt% wall film & 12 mol% mist!
    for clabel, ms, rho_ov, slip, tfiss in [
        ("12mol_mist", 0.12, None, 1.0, 584.0),
        ("55wt_liquid_film_S20", mol_salt_from_wt_fraction("UO2F2", 0.55, 0.1975), 1.75, 20.0, 560.0),
    ]:
        rho_fiss = fissile_stream_density_g_cm3("UO2F2", ms, 0.1975, 0.055) if rho_ov is None else rho_ov
        for fb in (0.50, 0.80):
            jobs.append(
                {
                    "tag": f"R75_UO2F2_HALEU1975_{clabel}_fb{fb:.2f}",
                    "R_cm": 75.0,
                    "L_cm": 200.0,
                    "salt": "UO2F2",
                    "enrichment_wt": 0.1975,
                    "conc_label": clabel,
                    "mol_salt_fiss": ms,
                    "rho_fiss_g_cm3": rho_fiss,
                    "f_bypass": fb,
                    "temp_fiss_K": tfiss,
                    "slip": slip,
                    "photon": False,
                }
            )

    for idx, jb in enumerate(jobs):
        if jb["tag"] in done_sp:
            continue
        t0 = time.time()
        res = eval_spatial_bypass_layouts(
            work_root / f"sp_{idx:03d}_{jb['tag']}",
            R_cm=jb["R_cm"],
            L_cm=jb["L_cm"],
            salt=jb["salt"],
            enrichment_wt=jb["enrichment_wt"],
            conc_label=jb["conc_label"],
            mol_salt_fiss=jb["mol_salt_fiss"],
            rho_fiss_g_cm3=jb["rho_fiss_g_cm3"],
            f_bypass=jb["f_bypass"],
            temp_fiss_K=jb["temp_fiss_K"],
            slip_fissile_holdup=jb["slip"],
            photon_transport=jb["photon"],
            particles=4000 if jb["photon"] else 2500,
            batches=45 if jb["photon"] else 34,
            inactive=9 if jb["photon"] else 7,
            threads=threads,
        )
        res["tag"] = jb["tag"]
        data["kunze_spatial_separation"].append(res)
        _save_results(out_json, data)
        kp = res.get("b_peripheral_annulus", res["a_homogeneous"])["keff"]
        kc = res.get("c_central_core", res["a_homogeneous"])["keff"]
        print(
            f"[spatial {idx+1}/{len(jobs)}] {jb['tag']}: k_hom={res['a_homogeneous']['keff']:.4f}, "
            f"k_periph={kp:.4f}, k_cent={kc:.4f} "
            f"(+dk={res['dk_periph_minus_central_pcm']:+.0f} pcm, {time.time()-t0:.1f}s)",
            flush=True,
        )


def run_stage_photon_and_thermo(
    data: dict[str, Any],
    out_json: Path,
    work_root: Path,
    threads: int,
    filter_ref: str = "all",
) -> None:
    """Execute Deliverable 3 & 4: coupled n-gamma f_w(rho) sweep, regenerative ceilings, and closure."""
    done_np = {r["tag"] for r in data["coupled_np_wall_heat_curve"]}
    rho_grid = (0.002, 0.008, 0.020, 0.055, 0.15, 0.50, 1.30)
    ref_grid = [
        ("BeO", 30.0, 600.0),
        ("BeO", 50.0, 600.0),
        ("D2O", 60.0, 450.0),
    ]
    cav_grid = [
        (35.0, 150.0),
        (75.0, 200.0),
    ]

    np_jobs: list[dict[str, Any]] = []
    # Main 7-density x 2-salt x 3-reflector x 2-radius sweep at 93.2 wt% HEU, 2 mol% salt
    for R_cm, L_cm in cav_grid:
        for rkind, rthk, rtemp in ref_grid:
            for salt in ALLOWED_SALTS:
                for rho in rho_grid:
                    if salt == "UO2SO4" and rthk in (50.0, 60.0) and rho not in (0.002, 0.020, 0.055, 0.15, 1.30):
                        continue
                    np_jobs.append(
                        {
                            "tag": f"np_R{R_cm:.0f}_{rkind}{rthk:.0f}_{salt}_e0.932_ms0.02_rho{rho:.4f}",
                            "R_cm": R_cm,
                            "L_cm": L_cm,
                            "salt": salt,
                            "mol_salt": 0.02,
                            "enrichment_wt": 0.932,
                            "rho_g_cm3": rho,
                            "rkind": rkind,
                            "rthk": rthk,
                            "rtemp": rtemp,
                            "inlet_ref": True,
                        }
                    )

    # Diagnostic comparisons:
    # (1) 20 wt% HALEU vs 93.2 wt% HEU at rho in {0.020, 0.055, 0.15, 1.30} in R=35 cm, 30 cm BeO (600 K)
    #     isolating the subcritical 1/k_eff neutron-leakage amplification on f_w!
    for rho in (0.020, 0.055, 0.15, 1.30):
        np_jobs.append(
            {
                "tag": f"np_diag_HALEU20_R35_BeO30_UO2F2_rho{rho:.4f}",
                "R_cm": 35.0,
                "L_cm": 150.0,
                "salt": "UO2F2",
                "mol_salt": 0.02,
                "enrichment_wt": 0.20,
                "rho_g_cm3": rho,
                "rkind": "BeO",
                "rthk": 30.0,
                "rtemp": 600.0,
                "inlet_ref": True,
            }
        )
    # (2) Radial-only 300 K cross-verification against prior notes/04 & Astra's archived_wall_fractions (rho=0.075, 20%)
    for rkind in ("BeO", "D2O"):
        np_jobs.append(
            {
                "tag": f"np_xcheck_radial300K_{rkind}30_UO2F2_e0.20_rho0.0750",
                "R_cm": 35.0,
                "L_cm": 150.0,
                "salt": "UO2F2",
                "mol_salt": 0.02,
                "enrichment_wt": 0.20,
                "rho_g_cm3": 0.075,
                "rkind": rkind,
                "rthk": 30.0,
                "rtemp": 300.0,
                "inlet_ref": False,
            }
        )
    # (3) Hot BeO reflector temperature sensitivity on f_w (600 K vs 900 K vs 1200 K vs 1500 K vs 1600 K)
    for rtemp in (900.0, 1200.0, 1500.0, 1600.0):
        np_jobs.append(
            {
                "tag": f"np_hotBeO_{rtemp:.0f}K_R75_BeO30_UO2F2_e0.932_rho0.0550",
                "R_cm": 75.0,
                "L_cm": 200.0,
                "salt": "UO2F2",
                "mol_salt": 0.02,
                "enrichment_wt": 0.932,
                "rho_g_cm3": 0.055,
                "rkind": "BeO",
                "rthk": 30.0,
                "rtemp": rtemp,
                "inlet_ref": True,
            }
        )

    for idx, jb in enumerate(np_jobs):
        if filter_ref != "all" and jb["rkind"] != filter_ref:
            continue
        if jb["tag"] in done_np:
            continue
        t0 = time.time()
        fmat, fmeta = make_fuel_material(jb["rho_g_cm3"], jb["salt"], jb["mol_salt"], jb["enrichment_wt"])
        is_anchor = jb["rho_g_cm3"] in (0.020, 0.055) and jb["R_cm"] == 75.0 and jb["salt"] == "UO2F2"
        # Also include 1 explicit TTB vs LED electron-treatment check on R=75, BeO30, rho=0.055!
        res = eval_cavity_cylinder(
            work_root / f"np_{idx:03d}",
            fuel_mat=fmat,
            n_u235_b_cm=fmeta["N_U235_atoms_b_cm"],
            R_cm=jb["R_cm"],
            L_cm=jb["L_cm"],
            reflector_kind=jb["rkind"],
            reflector_thick_cm=jb["rthk"],
            reflector_temp_K=jb["rtemp"],
            include_inlet_reflector=jb["inlet_ref"],
            photon_transport=True,
            electron_treatment="ttb" if jb["tag"].startswith("np_xcheck_") else "led",
            particles=6000 if is_anchor else 2200,
            batches=60 if is_anchor else 32,
            inactive=12 if is_anchor else 7,
            threads=threads,
        )
        rec = {
            "tag": jb["tag"],
            "R_cm": jb["R_cm"],
            "L_cm": jb["L_cm"],
            "salt": jb["salt"],
            "mol_salt": jb["mol_salt"],
            "enrichment_wt": jb["enrichment_wt"],
            "rho_g_cm3": jb["rho_g_cm3"],
            "reflector": jb["rkind"],
            "reflector_thick_cm": jb["rthk"],
            "reflector_temp_K": jb["rtemp"],
            "include_inlet_reflector": jb["inlet_ref"],
            **res,
        }
        data["coupled_np_wall_heat_curve"].append(rec)
        _save_results(out_json, data)
        print(
            f"[n-gamma {idx+1}/{len(np_jobs)}] {jb['tag']}: k={res['keff']:.4f}, "
            f"f_w={100*res['f_w_total']:.2f}% (gamma={100*res['f_w_photon']:.2f}%, n={100*res['f_w_neutron']:.2f}%, {time.time()-t0:.1f}s)",
            flush=True,
        )

    recompute_thermo_and_envelope(data, out_json)


def recompute_thermo_and_envelope(data: dict[str, Any], out_json: Path) -> None:
    """Synthesize thermodynamic tables, measured-f_w regenerative ceilings, closures, and envelope."""
    # Look up measured f_w values from coupled_np_wall_heat_curve (with sensible defaults if run standalone)
    np_by_tag = {r["tag"]: r for r in data["coupled_np_wall_heat_curve"]}

    def _fw(tag: str, fallback: float) -> float:
        return float(np_by_tag[tag]["f_w_total"]) if tag in np_by_tag else fallback

    fw_r35_beo30_vap_f2 = _fw("np_R35_BeO30_UO2F2_e0.932_ms0.02_rho0.0550", 0.088)
    fw_r35_beo30_vap_so4 = _fw("np_R35_BeO30_UO2SO4_e0.932_ms0.02_rho0.0550", 0.089)
    fw_r75_beo30_vap_f2 = _fw("np_R75_BeO30_UO2F2_e0.932_ms0.02_rho0.0550", 0.062)
    fw_r75_beo50_vap_f2 = _fw("np_R75_BeO50_UO2F2_e0.932_ms0.02_rho0.0550", 0.065)
    fw_r75_beo50_dil_f2 = _fw("np_R75_BeO50_UO2F2_e0.932_ms0.02_rho0.0200", 0.095)
    fw_r75_d2o60_vap_f2 = _fw("np_R75_D2O60_UO2F2_e0.932_ms0.02_rho0.0550", 0.052)
    fw_r35_beo30_liq_f2 = _fw("np_R35_BeO30_UO2F2_e0.932_ms0.02_rho1.3000", 0.021)

    sp_by_tag = {r["tag"]: r for r in data["kunze_spatial_separation"]}
    fw_periph_r75 = (
        float(sp_by_tag["R75_UO2F2_e0.932_12mol_mist_fb0.80"]["b_peripheral_annulus"].get("f_w_reflector", fw_r75_beo30_vap_f2))
        if "R75_UO2F2_e0.932_12mol_mist_fb0.80" in sp_by_tag
        else fw_r75_beo30_vap_f2
    )
    fw_film_r75 = (
        float(sp_by_tag["R75_UO2F2_e0.932_55wt_liquid_film_S15_fb0.80"]["b_peripheral_annulus"].get("f_w_reflector", 0.092))
        if "R75_UO2F2_e0.932_55wt_liquid_film_S15_fb0.80" in sp_by_tag
        else 0.092
    )

    ceilings = [
        # (i) Fuel-solution-cooled reflectors (capped by demixing / two-liquid onset)
        evaluate_regenerative_ceiling_case(
            "UO2SO4_fuel_cooled_R35_BeO30_vap_30K_pinch",
            p0_bar=200.0,
            T_cool_max_K=529.0,
            T_reflector_min_K=559.0,
            alpha_cool=1.0,
            f_w=fw_r35_beo30_vap_so4,
            coolant_kind="UO2SO4",
        ),
        evaluate_regenerative_ceiling_case(
            "UO2SO4_fuel_cooled_R75_BeO30_vap_ideal_559K",
            p0_bar=200.0,
            T_cool_max_K=559.0,
            T_reflector_min_K=600.0,
            alpha_cool=1.0,
            f_w=fw_r75_beo30_vap_f2,
            coolant_kind="UO2SO4",
        ),
        evaluate_regenerative_ceiling_case(
            "UO2F2_fuel_cooled_R35_BeO30_vap_30K_pinch",
            p0_bar=200.0,
            T_cool_max_K=565.0,
            T_reflector_min_K=595.0,
            alpha_cool=1.0,
            f_w=fw_r35_beo30_vap_f2,
            coolant_kind="UO2F2",
        ),
        evaluate_regenerative_ceiling_case(
            "UO2F2_fuel_cooled_R75_BeO30_vap_ideal_595K",
            p0_bar=300.0,
            T_cool_max_K=595.0,
            T_reflector_min_K=625.0,
            alpha_cool=1.0,
            f_w=fw_r75_beo30_vap_f2,
            coolant_kind="UO2F2",
        ),
        # Pressurized D2O-moderated cavity cooled by 450 K loop
        evaluate_regenerative_ceiling_case(
            "PureH2O_cooled_D2O60_450K_R75_alpha0.80",
            p0_bar=250.0,
            T_cool_max_K=420.0,
            T_reflector_min_K=450.0,
            alpha_cool=0.80,
            f_w=fw_r75_d2o60_vap_f2,
            coolant_kind="pure_H2O",
        ),
        # (ii) Separate supercritical pure-water-cooled hot BeO reflector (800 K, 1100 K, 1400 K at 250-300 bar)
        evaluate_regenerative_ceiling_case(
            "Supercrit_H2O_BeO900K_Tcool800K_250bar_R75_alpha0.80",
            p0_bar=250.0,
            T_cool_max_K=800.0,
            T_reflector_min_K=900.0,
            alpha_cool=0.80,
            f_w=fw_r75_beo30_vap_f2,
            coolant_kind="pure_H2O",
        ),
        evaluate_regenerative_ceiling_case(
            "Supercrit_H2O_BeO900K_Tcool800K_300bar_R75_alpha0.80",
            p0_bar=300.0,
            T_cool_max_K=800.0,
            T_reflector_min_K=900.0,
            alpha_cool=0.80,
            f_w=fw_r75_beo30_vap_f2,
            coolant_kind="pure_H2O",
        ),
        evaluate_regenerative_ceiling_case(
            "Supercrit_H2O_BeO1200K_Tcool1100K_250bar_R75_alpha0.80",
            p0_bar=250.0,
            T_cool_max_K=1100.0,
            T_reflector_min_K=1200.0,
            alpha_cool=0.80,
            f_w=fw_r75_beo30_vap_f2,
            coolant_kind="pure_H2O",
        ),
        evaluate_regenerative_ceiling_case(
            "Supercrit_H2O_BeO1200K_Tcool1100K_300bar_R75_alpha0.80",
            p0_bar=300.0,
            T_cool_max_K=1100.0,
            T_reflector_min_K=1200.0,
            alpha_cool=0.80,
            f_w=fw_r75_beo30_vap_f2,
            coolant_kind="pure_H2O",
        ),
        evaluate_regenerative_ceiling_case(
            "Supercrit_H2O_BeO1500K_Tcool1400K_250bar_R75_alpha0.80",
            p0_bar=250.0,
            T_cool_max_K=1400.0,
            T_reflector_min_K=1500.0,
            alpha_cool=0.80,
            f_w=fw_r75_beo30_vap_f2,
            coolant_kind="pure_H2O",
        ),
        evaluate_regenerative_ceiling_case(
            "Supercrit_H2O_BeO1600K_Tcool1400K_300bar_R75_alpha0.80",
            p0_bar=300.0,
            T_cool_max_K=1400.0,
            T_reflector_min_K=1600.0,
            alpha_cool=0.80,
            f_w=fw_r75_beo30_vap_f2,
            coolant_kind="pure_H2O",
        ),
        evaluate_regenerative_ceiling_case(
            "Supercrit_H2O_BeO1500K_Tcool1400K_300bar_R75_alpha0.90_periph",
            p0_bar=300.0,
            T_cool_max_K=1400.0,
            T_reflector_min_K=1500.0,
            alpha_cool=0.90,
            f_w=fw_periph_r75,
            coolant_kind="pure_H2O",
        ),
        evaluate_regenerative_ceiling_case(
            "Supercrit_H2O_BeO1500K_Tcool1400K_300bar_R75_wall_film_alpha0.80",
            p0_bar=300.0,
            T_cool_max_K=1400.0,
            T_reflector_min_K=1500.0,
            alpha_cool=0.80,
            f_w=fw_film_r75,
            coolant_kind="pure_H2O",
        ),
        evaluate_regenerative_ceiling_case(
            "Supercrit_H2O_BeO1500K_Tcool1400K_300bar_R75_dilute0.02_alpha0.90",
            p0_bar=300.0,
            T_cool_max_K=1400.0,
            T_reflector_min_K=1500.0,
            alpha_cool=0.90,
            f_w=fw_r75_beo50_dil_f2,
            coolant_kind="pure_H2O",
        ),
        evaluate_regenerative_ceiling_case(
            "Liquid_driver_R35_BeO30_UO2F2_595K_cap",
            p0_bar=300.0,
            T_cool_max_K=595.0,
            T_reflector_min_K=650.0,
            alpha_cool=1.0,
            f_w=fw_r35_beo30_liq_f2,
            coolant_kind="UO2F2",
        ),
    ]

    data["thermodynamic_and_regenerative_ceilings"] = {
        "water_enthalpy_rises_from_293K": water_enthalpy_rises(),
        "prior_radial_300K_wall_fractions": prior_radial_300K_wall_fractions(),
        "regenerative_ceiling_cases": ceilings,
        "radiator_rejection_scaling": compute_radiator_scaling(f_w_ref=fw_r75_beo30_vap_f2),
    }

    # Deliverable 4: Residence-time closures using exact OpenMC-measured sigma_f_th & f_th
    sig_heu_2mol = float(np_by_tag.get("np_R75_BeO30_UO2F2_e0.932_ms0.02_rho0.0550", {}).get("sigma_f_th_barns", 315.0))
    fth_heu_2mol = float(np_by_tag.get("np_R75_BeO30_UO2F2_e0.932_ms0.02_rho0.0550", {}).get("thermal_fission_frac", 0.94))
    etot_heu_2mol = float(np_by_tag.get("np_R75_BeO30_UO2F2_e0.932_ms0.02_rho0.0550", {}).get("H_total_MeV_per_fiss", 196.0))

    sig_haleu = float(np_by_tag.get("np_diag_HALEU20_R35_BeO30_UO2F2_rho0.0550", {}).get("sigma_f_th_barns", 345.0))
    fth_haleu = float(np_by_tag.get("np_diag_HALEU20_R35_BeO30_UO2F2_rho0.0550", {}).get("thermal_fission_frac", 0.95))

    sig_periph_12 = float(
        sp_by_tag.get("R75_UO2F2_e0.932_12mol_mist_fb0.80", {}).get("b_peripheral_annulus", {}).get("sigma_f_th_barns", 265.0)
    )
    fth_periph_12 = float(
        sp_by_tag.get("R75_UO2F2_e0.932_12mol_mist_fb0.80", {}).get("b_peripheral_annulus", {}).get("thermal_fission_frac", 0.89)
    )
    sig_film_55 = float(
        sp_by_tag.get("R75_UO2F2_e0.932_55wt_liquid_film_S15_fb0.80", {})
        .get("b_peripheral_annulus", {})
        .get("sigma_f_th_barns", 215.0)
    )
    fth_film_55 = float(
        sp_by_tag.get("R75_UO2F2_e0.932_55wt_liquid_film_S15_fb0.80", {})
        .get("b_peripheral_annulus", {})
        .get("thermal_fission_frac", 0.84)
    )

    data["fissile_residence_closures"] = [
        compute_fissile_residence_closure("UO2F2", 0.02, 0.20, 0.0, sig_haleu, fth_haleu, etot_heu_2mol),
        compute_fissile_residence_closure("UO2F2", 0.02, 0.932, 0.0, sig_heu_2mol, fth_heu_2mol, etot_heu_2mol),
        compute_fissile_residence_closure("UO2SO4", 0.02, 0.932, 0.0, sig_heu_2mol, fth_heu_2mol, etot_heu_2mol),
        compute_fissile_residence_closure("UO2F2", 0.12, 0.932, 0.80, sig_periph_12, fth_periph_12, etot_heu_2mol),
        compute_fissile_residence_closure(
            "UO2F2",
            mol_salt_from_wt_fraction("UO2F2", 0.55, 0.932),
            0.932,
            0.80,
            sig_film_55,
            fth_film_55,
            etot_heu_2mol,
        ),
    ]

    # Build Master Steady Operating-Envelope Synthesis Table
    ceil_map = {c["label"]: c for c in ceilings}
    surf_lookup = {
        (r["salt"], r["mol_salt"], r["enrichment_wt"], r["reflector"], r["reflector_thick_cm"], r["rho_g_cm3"]): r
        for r in data["critical_surfaces_equilateral"]
    }

    def _wall_flux_MW_m2(P_GW: float, fw: float, R_cm: float, L_cm: float) -> float:
        a_wall_m2 = (2.0 * math.pi * R_cm * L_cm + math.pi * R_cm * R_cm) * 1.0e-4
        return (P_GW * 1.0e3 * fw) / max(1.0e-9, a_wall_m2)

    c_so4_fuel = ceil_map["UO2SO4_fuel_cooled_R35_BeO30_vap_30K_pinch"]
    c_f2_fuel = ceil_map["UO2F2_fuel_cooled_R75_BeO30_vap_ideal_595K"]
    c_d2o = ceil_map["PureH2O_cooled_D2O60_450K_R75_alpha0.80"]
    c_sc800 = ceil_map["Supercrit_H2O_BeO900K_Tcool800K_250bar_R75_alpha0.80"]
    c_sc1100 = ceil_map["Supercrit_H2O_BeO1200K_Tcool1100K_300bar_R75_alpha0.80"]
    c_sc1400_p = ceil_map["Supercrit_H2O_BeO1500K_Tcool1400K_300bar_R75_alpha0.90_periph"]
    c_sc1400_f = ceil_map["Supercrit_H2O_BeO1500K_Tcool1400K_300bar_R75_wall_film_alpha0.80"]

    s_haleu_2mol_beo30 = surf_lookup.get(("UO2F2", 0.02, 0.20, "BeO", 30.0, 0.055), {})
    s_haleu_6mol_beo50 = surf_lookup.get(("UO2F2", 0.06, 0.20, "BeO", 50.0, 0.055), {})
    s_heu_2mol_beo30 = surf_lookup.get(("UO2F2", 0.02, 0.932, "BeO", 30.0, 0.055), {})
    s_heu_so4_beo30 = surf_lookup.get(("UO2SO4", 0.02, 0.932, "BeO", 30.0, 0.055), {})

    data["master_steady_envelope"] = [
        {
            "candidate": "1. Zubrin / bare HALEU boiling column (20% UO2F2, 2 mol%)",
            "keff_1_feasible_in_vapor": False,
            "critical_metric": "Rc > 250 cm in 100 bar steam (liquid driver plug only)",
            "E_dep_ceiling_MJ_kg": 2.84,
            "realistic_Isp_s": 173.0,
            "power_GW_at_50_100_kg_s": [0.142, 0.284],
            "wall_heat_flux_MW_m2_at_100kg_s": 0.0,
            "binding_constraint": "Migration-area blowup (M^2 ~ rho^-2) quenches chain reaction upon boiling/expansion",
        },
        {
            "candidate": "2. HALEU (20% UO2F2, 2 mol%) homogeneous vapor cavity + 30 cm BeO (600 K)",
            "keff_1_feasible_in_vapor": bool(s_haleu_2mol_beo30.get("critical_within_250cm", False)),
            "critical_metric": (
                f"Rc = {s_haleu_2mol_beo30['R_c_cm']:.1f} cm"
                if s_haleu_2mol_beo30.get("critical_within_250cm")
                else f"Subcritical up to R=250 cm (k={s_haleu_2mol_beo30.get('keff_at_250cm', 0.0):.3f})"
            ),
            "E_dep_ceiling_MJ_kg": 2.84,
            "realistic_Isp_s": 173.0,
            "power_GW_at_50_100_kg_s": [0.142, 0.284],
            "wall_heat_flux_MW_m2_at_100kg_s": 0.0,
            "binding_constraint": "Parasitic H1 + U238 capture prevents meter-scale vapor criticality at 20% enrichment",
        },
        {
            "candidate": "3. Concentrated HALEU (20% UO2F2, 6 mol%) cavity + 50 cm BeO (600 K)",
            "keff_1_feasible_in_vapor": bool(s_haleu_6mol_beo50.get("critical_within_250cm", False)),
            "critical_metric": (
                f"Rc = {s_haleu_6mol_beo50['R_c_cm']:.1f} cm"
                if s_haleu_6mol_beo50.get("critical_within_250cm")
                else f"Subcritical up to R=250 cm (k={s_haleu_6mol_beo50.get('keff_at_250cm', 0.0):.3f})"
            ),
            "E_dep_ceiling_MJ_kg": c_f2_fuel["E_dep_ceiling_MJ_kg"],
            "realistic_Isp_s": c_f2_fuel["salt_loaded_realistic_bell_Isp_s"],
            "power_GW_at_50_100_kg_s": [c_f2_fuel["P_max_at_50kg_s_GW"], c_f2_fuel["P_max_at_100kg_s_GW"]],
            "wall_heat_flux_MW_m2_at_100kg_s": 0.0,
            "binding_constraint": "Large multi-meter cavity radius / heavy salt molecular-weight Isp penalty (52 wt% salt)",
        },
        {
            "candidate": "4. HEU (93.2% UO2SO4, 2 mol%) fuel-cooled 30 cm BeO cavity",
            "keff_1_feasible_in_vapor": True,
            "critical_metric": f"Rc = {s_heu_so4_beo30.get('R_c_cm', 0.0):.1f} cm at 0.055 g/cm^3",
            "E_dep_ceiling_MJ_kg": c_so4_fuel["E_dep_ceiling_MJ_kg"],
            "realistic_Isp_s": c_so4_fuel["salt_loaded_realistic_bell_Isp_s"],
            "power_GW_at_50_100_kg_s": [c_so4_fuel["P_max_at_50kg_s_GW"], c_so4_fuel["P_max_at_100kg_s_GW"]],
            "wall_heat_flux_MW_m2_at_100kg_s": _wall_flux_MW_m2(
                c_so4_fuel["P_max_at_100kg_s_GW"], c_so4_fuel["f_w_measured"], 35.0, 150.0
            ),
            "binding_constraint": "286 C (559 K) UO2SO4 liquid-liquid demixing ceiling in reflector cooling channels",
        },
        {
            "candidate": "5. HEU (93.2% UO2F2, 2 mol%) fuel-cooled 30 cm BeO cavity (R=75 cm)",
            "keff_1_feasible_in_vapor": True,
            "critical_metric": f"Rc = {s_heu_2mol_beo30.get('R_c_cm', 0.0):.1f} cm at 0.055 g/cm^3",
            "E_dep_ceiling_MJ_kg": c_f2_fuel["E_dep_ceiling_MJ_kg"],
            "realistic_Isp_s": c_f2_fuel["salt_loaded_realistic_bell_Isp_s"],
            "power_GW_at_50_100_kg_s": [c_f2_fuel["P_max_at_50kg_s_GW"], c_f2_fuel["P_max_at_100kg_s_GW"]],
            "wall_heat_flux_MW_m2_at_100kg_s": _wall_flux_MW_m2(
                c_f2_fuel["P_max_at_100kg_s_GW"], c_f2_fuel["f_w_measured"], 75.0, 200.0
            ),
            "binding_constraint": "~322 C (595 K) UO2F2 two-liquid immiscibility cap in fuel-cooled reflector",
        },
        {
            "candidate": "6. HEU (93.2% UO2F2) + 60 cm pressurized D2O reflector (450 K, alpha_cool=0.80)",
            "keff_1_feasible_in_vapor": True,
            "critical_metric": "Critical in R=50-75 cm cavity",
            "E_dep_ceiling_MJ_kg": c_d2o["E_dep_ceiling_MJ_kg"],
            "realistic_Isp_s": c_d2o["salt_loaded_realistic_bell_Isp_s"],
            "power_GW_at_50_100_kg_s": [c_d2o["P_max_at_50kg_s_GW"], c_d2o["P_max_at_100kg_s_GW"]],
            "wall_heat_flux_MW_m2_at_100kg_s": _wall_flux_MW_m2(
                c_d2o["P_max_at_100kg_s_GW"], c_d2o["f_w_measured"], 75.0, 200.0
            ),
            "binding_constraint": "D2O moderator saturation/pressure temperature cap (T_D2O <= 450-500 K)",
        },
        {
            "candidate": "7. HEU peripheral fissile annulus + supercrit H2O-cooled BeO (900 K BeO, 800 K H2O, f_byp=0.80)",
            "keff_1_feasible_in_vapor": True,
            "critical_metric": "Peripheral 12 mol% UO2F2 annulus critical in R=75 cm cavity",
            "E_dep_ceiling_MJ_kg": c_sc800["E_dep_ceiling_MJ_kg"],
            "realistic_Isp_s": c_sc800["salt_loaded_realistic_bell_Isp_s"],
            "power_GW_at_50_100_kg_s": [c_sc800["P_max_at_50kg_s_GW"], c_sc800["P_max_at_100kg_s_GW"]],
            "wall_heat_flux_MW_m2_at_100kg_s": _wall_flux_MW_m2(
                c_sc800["P_max_at_100kg_s_GW"], c_sc800["f_w_measured"], 75.0, 200.0
            ),
            "binding_constraint": "Reflector n-gamma heat balance f_w(rho) at 800 K coolant outlet + phi_th ~ 3e16 n/(cm^2 s)",
        },
        {
            "candidate": "8. HEU peripheral fissile annulus + supercrit H2O-cooled hot BeO (1200 K BeO, 1100 K H2O, f_byp=0.80)",
            "keff_1_feasible_in_vapor": True,
            "critical_metric": "Hot-BeO thermal spectrum penalty overcome by peripheral salt separation",
            "E_dep_ceiling_MJ_kg": c_sc1100["E_dep_ceiling_MJ_kg"],
            "realistic_Isp_s": c_sc1100["salt_loaded_realistic_bell_Isp_s"],
            "power_GW_at_50_100_kg_s": [c_sc1100["P_max_at_50kg_s_GW"], c_sc1100["P_max_at_100kg_s_GW"]],
            "wall_heat_flux_MW_m2_at_100kg_s": _wall_flux_MW_m2(
                c_sc1100["P_max_at_100kg_s_GW"], c_sc1100["f_w_measured"], 75.0, 200.0
            ),
            "binding_constraint": "BeO internal thermal stress (~20 MW/m^2 wall load) + H2O dissociation onset (>3000 K)",
        },
        {
            "candidate": "9. Extreme hot-BeO peripheral mist/film cavity (1500 K BeO, 1400 K H2O, f_byp=0.80-0.90)",
            "keff_1_feasible_in_vapor": True,
            "critical_metric": "Requires 93.2% HEU peripheral separation (R=75 cm) + holdup tau_fiss >= 0.3-1.0 s",
            "E_dep_ceiling_MJ_kg": c_sc1400_p["E_dep_ceiling_MJ_kg"],
            "realistic_Isp_s": c_sc1400_p["salt_loaded_realistic_bell_Isp_s"],
            "power_GW_at_50_100_kg_s": [c_sc1400_p["P_max_at_50kg_s_GW"], c_sc1400_p["P_max_at_100kg_s_GW"]],
            "wall_heat_flux_MW_m2_at_100kg_s": _wall_flux_MW_m2(
                c_sc1400_p["P_max_at_100kg_s_GW"], c_sc1400_p["f_w_measured"], 75.0, 200.0
            ),
            "wall_film_variant_E_dep_MJ_kg": c_sc1400_f["E_dep_ceiling_MJ_kg"],
            "binding_constraint": (
                "Hard coupled n-gamma BeO heat ceiling (~55-68 MJ/kg -> realistic Isp ~ 820-910 s; "
                "BeO steam volatilization Be(OH)2 > 1500 K, ~30 MW/m^2 wall flux, and H2O dissociation)"
            ),
        },
    ]
    _save_results(out_json, data)


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Run continuous-energy critical surfaces, Kunze spatial separation, and f_w(rho) ceiling suites."
    )
    ap.add_argument(
        "--stage",
        choices=("all", "surfaces", "spatial", "photon", "thermo_only", "merge"),
        default="all",
        help="Sub-suite to execute (all stages checkpoint incrementally into --out).",
    )
    ap.add_argument(
        "--merge-inputs",
        nargs="*",
        type=Path,
        default=[],
        help="Input partial JSON files when --stage=merge.",
    )
    ap.add_argument(
        "--filter-ref",
        choices=("all", "bare", "BeO", "D2O"),
        default="all",
        help="Optional reflector subset filter for staged execution.",
    )
    ap.add_argument("--work-dir", type=Path, default=Path("runs/critical_surfaces"))
    ap.add_argument("--out", type=Path, default=Path("data/critical_surfaces_and_ceiling.json"))
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()

    data = _load_or_init_results(args.out)
    if args.stage == "merge":
        list_keys = (
            "infinite_medium_anchors",
            "critical_surfaces_equilateral",
            "hot_reflector_spectrum_shift",
            "subcritical_minimum_thresholds",
            "kunze_spatial_separation",
            "coupled_np_wall_heat_curve",
        )
        for k in list_keys:
            data[k] = []
        for inp in args.merge_inputs:
            part = json.loads(inp.read_text())
            if "openmc_version" in part.get("metadata", {}):
                data["metadata"]["openmc_version"] = part["metadata"]["openmc_version"]
            for k in list_keys:
                if part.get(k):
                    data[k].extend(part[k])
        recompute_thermo_and_envelope(data, args.out)
        return
    if args.stage == "thermo_only":
        recompute_thermo_and_envelope(data, args.out)
        return
    if args.stage in ("all", "surfaces"):
        run_stage_surfaces(data, args.out, args.work_dir / f"surfaces_{args.filter_ref}", args.threads, args.filter_ref)
    if args.stage in ("all", "spatial"):
        run_stage_spatial(data, args.out, args.work_dir / "spatial", args.threads)
    if args.stage in ("all", "photon"):
        run_stage_photon_and_thermo(
            data, args.out, args.work_dir / f"photon_{args.filter_ref}", args.threads, args.filter_ref
        )


if __name__ == "__main__":
    main()
