"""Static continuous-energy Monte Carlo sweep vs. solution density, salt anion, and reflector.

Addresses the first static calculation in START.md:
1. Infinite-medium k_inf, one-group constants (Sigma_a, Sigma_f, Sigma_tr, D, M^2), and
   two-group thermal/epithermal fission split across solution density from 1.46 g/cm^3
   liquid down to 0.001 g/cm^3 low-pressure steam, including sensitivity to bound liquid
   S(alpha, beta) vs. free-gas thermal scattering in 584 K vapor.
2. Comparison of Zubrin's UBr4 against benchmarked uranyl salts (UO2SO4, UO2F2, UO2(NO3)2)
   at primary measured 25 C densities to isolate bromine resonance and thermal capture.
3. Finite-cylinder criticality k_eff(rho, R) for bare cylinders versus externally moderated
   cylinders (30 cm BeO, 30 cm graphite, 30 cm D2O, 20 cm H2O) at cooled reflector
   temperature (300 K).

Concrete data structures and costs:
- Each OpenMC point runs continuous-energy ENDF/B-VIII.0 with S(alpha, beta) thermal
  scattering (c_H_in_H2O, c_Be_in_BeO + c_O_in_BeO, c_Graphite, c_D_in_D2O + c_O_in_D2O)
  at 130 active batches x 20,000 particles (2.6e6 active histories, sigma_k ~ 0.0004-0.0007,
  ~3-6 s on 20 CPU threads).
- Failure modes: below ~0.005 g/cm^3 in small bare cylinders, leakage exceeds 99.9% and
  fission bank starvation can occur if particles/batch < 5,000; 20,000 particles/batch keeps
  expected fission progeny per batch well above 50 even at k_eff ~ 0.003.
"""

from __future__ import annotations

import json
import math
import os
import shutil
from pathlib import Path

import openmc
import openmc.mgxs as mgxs


NA_BARN_CM = 0.602214076  # Avogadro constant * 1e-24 [atoms/(b*cm) per mol/cm^3]
M_H2O_G_MOL = 18.01528


def uranium_isotope_fraction_and_mass(enrichment_wt: float) -> tuple[float, float]:
    """Convert U-235 weight fraction in [0, 1] to (U-235 atom fraction, mean U molar mass)."""
    if not (0.0 <= enrichment_wt <= 1.0):
        raise ValueError(f"enrichment_wt must be in [0.0, 1.0], got {enrichment_wt}")
    inv_M = enrichment_wt / 235.04393 + (1.0 - enrichment_wt) / 238.05079
    M_U = 1.0 / inv_M
    f235 = (enrichment_wt / 235.04393) * M_U
    return f235, M_U


def salt_molar_mass(salt: str, enrichment_wt: float = 0.20) -> float:
    """Molar mass [g/mol] of anhydrous salt formula unit."""
    _, M_U = uranium_isotope_fraction_and_mass(enrichment_wt)
    if salt == "UBr4":
        return M_U + 4.0 * 79.904
    if salt == "UO2SO4":
        return M_U + 6.0 * 15.999 + 32.06
    if salt == "UO2F2":
        return M_U + 2.0 * 15.999 + 2.0 * 18.998403
    if salt == "UO2(NO3)2":
        return M_U + 8.0 * 15.999 + 2.0 * 14.007
    raise ValueError(f"Unsupported salt formula: {salt}")


def _populate_salt_water_nuclides(
    m: openmc.Material,
    mol_h2o: float,
    mol_salt: float,
    salt: str,
    enrichment_wt: float,
    unit: str = "ao",
) -> None:
    """Add exact H, O, U, and anion nuclide amounts on a common molar/atom basis."""
    f235, _ = uranium_isotope_fraction_and_mass(enrichment_wt)
    n_H = 2.0 * mol_h2o
    n_O = mol_h2o

    if salt == "UBr4":
        m.add_nuclide("Br79", 4.0 * mol_salt * 0.5069, unit)
        m.add_nuclide("Br81", 4.0 * mol_salt * 0.4931, unit)
    elif salt == "UO2SO4":
        n_O += 6.0 * mol_salt
        m.add_element("S", mol_salt, unit)
    elif salt == "UO2F2":
        n_O += 2.0 * mol_salt
        m.add_nuclide("F19", 2.0 * mol_salt, unit)
    elif salt == "UO2(NO3)2":
        n_O += 8.0 * mol_salt
        m.add_nuclide("N14", 2.0 * mol_salt * 0.99636, unit)
        m.add_nuclide("N15", 2.0 * mol_salt * 0.00364, unit)
    else:
        raise ValueError(f"Unsupported salt formula: {salt}")

    m.add_nuclide("H1", n_H * 0.999885, unit)
    m.add_nuclide("H2", n_H * 0.000115, unit)
    m.add_nuclide("O16", n_O * 0.99757, unit)
    m.add_nuclide("O17", n_O * 0.00038, unit)
    m.add_nuclide("O18", n_O * 0.00205, unit)
    m.add_nuclide("U235", mol_salt * f235, unit)
    m.add_nuclide("U238", mol_salt * (1.0 - f235), unit)


def make_salt_solution(
    rho_g_cm3: float,
    temp_K: float = 293.6,
    salt: str = "UBr4",
    mol_salt: float = 0.02,
    enrichment_wt: float = 0.20,
    use_sab: bool = True,
    sab_fraction: float | None = None,
) -> openmc.Material:
    """Construct a homogeneous aqueous uranium-salt mixture at specified total density.

    Stoichiometry is ``(1 - mol_salt) H2O + mol_salt Salt``, where ``Salt`` is one of
    ``UBr4``, ``UO2SO4``, ``UO2F2``, or ``UO2(NO3)2``.
    """
    if not (0.0 < mol_salt < 1.0):
        raise ValueError(f"mol_salt must be in (0, 1), got {mol_salt}")
    m = openmc.Material(name=f"{salt}_{mol_salt:.4f}_rho{rho_g_cm3:.5f}_T{temp_K:.1f}")
    m.set_density("g/cm3", rho_g_cm3)
    _populate_salt_water_nuclides(m, 1.0 - mol_salt, mol_salt, salt, enrichment_wt, unit="ao")

    frac = (1.0 if use_sab else 0.0) if sab_fraction is None else float(sab_fraction)
    if use_sab and frac > 1.0e-6 and temp_K <= 800.0:
        m.add_s_alpha_beta("c_H_in_H2O", fraction=min(1.0, frac))
    m.temperature = temp_K
    return m


def two_phase_salt_state(
    rho_liq_water_g_cm3: float,
    rho_vap_water_g_cm3: float,
    x_water_vap: float,
    salt: str = "UBr4",
    mol_salt: float = 0.02,
    enrichment_wt: float = 0.20,
    liquid_density_scale: float = 1.0,
    slip_ratio: float = 1.0,
    max_solubility_mol_frac: float = 0.12,
) -> dict[str, float]:
    """Exact separated-flow mass and molar inventory for boiling aqueous uranium salt.

    Conserves separate H2O and non-volatile salt mass fluxes across slip ratio S = u_V / u_L >= 1:
    - Inlet mixture has formula mole fraction ``mol_salt`` and mass fraction ``w_s0``.
    - Fraction ``x_water_vap`` in [0, 1] of the water mass flux is steam at density ``rho_vap_water_g_cm3``;
      fraction ``1 - x_water_vap`` is liquid water, forming liquid solution of density
      ``liquid_density_scale * rho_liq_water_g_cm3``.
    - Dissolved salt rides in the liquid film at ``u_L`` up to solubility ``max_solubility_mol_frac``;
      beyond solubility near dryout (x_water_vap -> 1), precipitated salt rides as fine mist at ``u_V``.

    Returns molar concentrations [mol/cm^3], mixture density [g/cm^3], bound liquid-H fraction,
    and phase velocities per unit mass flux [1e-3 m^3/kg = cm^3/g].
    """
    x_v = min(1.0, max(0.0, float(x_water_vap)))
    S = max(1.0, float(slip_ratio))
    M_s = salt_molar_mass(salt, enrichment_wt)
    w_s0 = (mol_salt * M_s) / ((1.0 - mol_salt) * M_H2O_G_MOL + mol_salt * M_s)
    w_w0 = 1.0 - w_s0

    w_w_L = (1.0 - x_v) * w_w0
    w_w_V = x_v * w_w0

    # Solubility-bounded salt mass flux in liquid vs entrained aerosol in vapor
    n_s_max_L = (max_solubility_mol_frac / (1.0 - max_solubility_mol_frac)) * (w_w_L / M_H2O_G_MOL)
    w_s_L = min(w_s0, M_s * n_s_max_L)
    w_s_V = max(0.0, w_s0 - w_s_L)

    rho_L_sol = max(1.0e-5, liquid_density_scale * rho_liq_water_g_cm3)
    rho_V = max(1.0e-6, rho_vap_water_g_cm3)
    rho_crystal = 5.0  # g/cm^3 solid salt mist volume allowance

    q_L = (w_w_L + w_s_L) / rho_L_sol       # cm^3 / g_total
    q_V = (w_w_V / rho_V) + (w_s_V / rho_crystal)

    if q_L <= 1.0e-15:
        alpha_L = 0.0
        v_V_eff = max(1.0e-12, q_V)
        v_L_eff = v_V_eff / S
        c_w_L = 0.0
        c_w_V = (w_w_V / v_V_eff) / M_H2O_G_MOL
        c_s = (w_s0 / v_V_eff) / M_s
    elif q_V <= 1.0e-15:
        alpha_L = 1.0
        v_L_eff = max(1.0e-12, q_L)
        v_V_eff = S * v_L_eff
        c_w_L = (w_w_L / v_L_eff) / M_H2O_G_MOL
        c_w_V = 0.0
        c_s = (w_s0 / v_L_eff) / M_s
    else:
        alpha_L = q_L / (q_L + q_V / S)
        v_L_eff = q_L + q_V / S
        v_V_eff = S * v_L_eff
        c_w_L = (w_w_L / v_L_eff) / M_H2O_G_MOL
        c_w_V = (w_w_V / v_V_eff) / M_H2O_G_MOL
        c_s = (w_s_L / v_L_eff + w_s_V / v_V_eff) / M_s

    rho_mix = M_H2O_G_MOL * (c_w_L + c_w_V) + M_s * c_s
    f_H_liq = c_w_L / max(1.0e-30, c_w_L + c_w_V)
    v_U_eff = w_s0 / max(1.0e-30, M_s * c_s)  # u_U / G in cm^3/g

    return {
        "alpha_L": alpha_L,
        "rho_mix_g_cm3": rho_mix,
        "c_h2o_mol_cm3": c_w_L + c_w_V,
        "c_salt_mol_cm3": c_s,
        "f_H_liq": f_H_liq,
        "w_L_total": w_w_L + w_s_L,
        "w_V_total": w_w_V + w_s_V,
        "v_L_cm3_g": v_L_eff,
        "v_V_cm3_g": v_V_eff,
        "v_U_cm3_g": v_U_eff,
    }


def make_two_phase_salt_material(
    rho_liq_water_g_cm3: float,
    rho_vap_water_g_cm3: float,
    x_water_vap: float,
    temp_K: float,
    salt: str = "UBr4",
    mol_salt: float = 0.02,
    enrichment_wt: float = 0.20,
    liquid_density_scale: float = 1.0,
    slip_ratio: float = 1.0,
    use_sab: bool = True,
) -> tuple[openmc.Material, dict[str, float]]:
    """Build an OpenMC Material with exact two-phase / slip atomic densities [atoms/(b*cm)]."""
    st = two_phase_salt_state(
        rho_liq_water_g_cm3=rho_liq_water_g_cm3,
        rho_vap_water_g_cm3=rho_vap_water_g_cm3,
        x_water_vap=x_water_vap,
        salt=salt,
        mol_salt=mol_salt,
        enrichment_wt=enrichment_wt,
        liquid_density_scale=liquid_density_scale,
        slip_ratio=slip_ratio,
    )
    m = openmc.Material(name=f"{salt}_2ph_x{x_water_vap:.3f}_S{slip_ratio:.2f}_T{temp_K:.1f}")
    m.set_density("sum")
    _populate_salt_water_nuclides(
        m,
        mol_h2o=st["c_h2o_mol_cm3"] * NA_BARN_CM,
        mol_salt=st["c_salt_mol_cm3"] * NA_BARN_CM,
        salt=salt,
        enrichment_wt=enrichment_wt,
        unit="ao",
    )
    if use_sab and temp_K < 647.1 and st["f_H_liq"] > 1.0e-5:
        m.add_s_alpha_beta("c_H_in_H2O", fraction=min(1.0, st["f_H_liq"]))
    m.temperature = temp_K
    return m, st


def make_reflector_material(kind: str, temp_K: float = 300.0) -> openmc.Material:
    """Construct external radial reflector material (BeO, graphite, D2O, or H2O)."""
    if kind == "BeO":
        m = openmc.Material(name="BeO_reflector")
        m.set_density("g/cm3", 3.01)
        m.add_nuclide("Be9", 1.0, "ao")
        m.add_nuclide("O16", 0.99757, "ao")
        m.add_nuclide("O17", 0.00038, "ao")
        m.add_nuclide("O18", 0.00205, "ao")
        m.add_s_alpha_beta("c_Be_in_BeO")
        m.add_s_alpha_beta("c_O_in_BeO")
    elif kind == "Graphite":
        m = openmc.Material(name="Graphite_reflector")
        m.set_density("g/cm3", 1.70)
        m.add_element("C", 1.0, "ao")
        m.add_s_alpha_beta("c_Graphite")
    elif kind == "D2O":
        m = openmc.Material(name="D2O_reflector")
        m.set_density("g/cm3", 1.105)
        m.add_nuclide("H2", 2.0 * 0.999, "ao")
        m.add_nuclide("H1", 2.0 * 0.001, "ao")
        m.add_nuclide("O16", 0.99757, "ao")
        m.add_nuclide("O17", 0.00038, "ao")
        m.add_nuclide("O18", 0.00205, "ao")
        m.add_s_alpha_beta("c_D_in_D2O")
        m.add_s_alpha_beta("c_O_in_D2O")
        m.add_s_alpha_beta("c_H_in_H2O")
    elif kind == "H2O":
        m = openmc.Material(name="H2O_reflector")
        m.set_density("g/cm3", 1.00)
        m.add_nuclide("H1", 2.0 * 0.999885, "ao")
        m.add_nuclide("H2", 2.0 * 0.000115, "ao")
        m.add_nuclide("O16", 0.99757, "ao")
        m.add_nuclide("O17", 0.00038, "ao")
        m.add_nuclide("O18", 0.00205, "ao")
        m.add_s_alpha_beta("c_H_in_H2O")
    else:
        raise ValueError(f"Unknown reflector kind: {kind}")
    m.temperature = temp_K
    return m


def _run_model(work_dir: Path, model: openmc.Model, threads: int = 20) -> openmc.StatePoint:
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)
    prev = os.getcwd()
    try:
        os.chdir(work_dir)
        model.export_to_xml()
        sp_path = model.run(threads=threads, output=False)
        return openmc.StatePoint(sp_path)
    finally:
        os.chdir(prev)


def eval_infinite_medium(
    work_dir: Path,
    mat: openmc.Material,
    particles: int = 20000,
    batches: int = 160,
    inactive: int = 30,
    threads: int = 20,
) -> dict:
    """Compute k_inf, 1-group constants, and 2-group thermal (<0.625 eV) fission split."""
    sph = openmc.Sphere(r=100.0, boundary_type="reflective")
    cell = openmc.Cell(fill=mat, region=-sph)
    geom = openmc.Geometry([cell])

    lib1 = mgxs.Library(geom)
    lib1.energy_groups = mgxs.EnergyGroups([0.0, 20.0e6])
    lib1.mgxs_types = [
        "total",
        "absorption",
        "fission",
        "nu-fission",
        "kappa-fission",
        "transport",
        "diffusion-coefficient",
        "inverse-velocity",
    ]
    lib1.domain_type = "cell"
    lib1.domains = [cell]
    lib1.correction = "P0"
    lib1.build_library()

    tallies = openmc.Tallies()
    lib1.add_to_tallies_file(tallies)

    efilt = openmc.EnergyFilter([0.0, 0.625, 20.0e6])
    t_2g = openmc.Tally(name="two_group_split")
    t_2g.filters = [openmc.CellFilter([cell]), efilt]
    t_2g.scores = ["flux", "fission", "nu-fission", "absorption"]
    tallies.append(t_2g)

    settings = openmc.Settings()
    settings.batches = batches
    settings.inactive = inactive
    settings.particles = particles
    settings.temperature = {"method": "interpolation"}

    model = openmc.Model(
        geometry=geom,
        materials=openmc.Materials([mat]),
        settings=settings,
        tallies=tallies,
    )
    sp = _run_model(work_dir, model, threads=threads)
    lib1.load_from_statepoint(sp)

    Sa = float(lib1.get_mgxs(cell, "absorption").get_xs()[0])
    Sf = float(lib1.get_mgxs(cell, "fission").get_xs()[0])
    nuSf = float(lib1.get_mgxs(cell, "nu-fission").get_xs()[0])
    kSf = float(lib1.get_mgxs(cell, "kappa-fission").get_xs()[0])
    St = float(lib1.get_mgxs(cell, "total").get_xs()[0])
    Str = float(lib1.get_mgxs(cell, "transport").get_xs()[0])
    D = float(lib1.get_mgxs(cell, "diffusion-coefficient").get_xs()[0])
    inv_v = float(lib1.get_mgxs(cell, "inverse-velocity").get_xs()[0])

    t_res = sp.get_tally(name="two_group_split")
    mean = t_res.mean[:, 0, :]  # [thermal, fast] x [flux, fission, nu-fission, absorption]
    flux_th, flux_fast = float(mean[0, 0]), float(mean[1, 0])
    fiss_th, fiss_fast = float(mean[0, 1]), float(mean[1, 1])
    nuf_th, nuf_fast = float(mean[0, 2]), float(mean[1, 2])

    return {
        "k_inf": float(sp.keff.nominal_value),
        "k_inf_std": float(sp.keff.std_dev),
        "Sigma_a_cm": Sa,
        "Sigma_f_cm": Sf,
        "Sigma_t_cm": St,
        "Sigma_tr_cm": Str,
        "D_cm": D,
        "nu": nuSf / Sf,
        "Efiss_MeV": (kSf / Sf) / 1.0e6,
        "v_cm_s": 1.0 / inv_v,
        "M2_cm2": D / Sa,
        "Bm2_cm2": (nuSf - Sa) / D,
        "thermal_flux_frac": flux_th / (flux_th + flux_fast),
        "thermal_fission_event_frac": fiss_th / (fiss_th + fiss_fast),
        "thermal_nu_fission_frac": nuf_th / (nuf_th + nuf_fast),
    }


def eval_cylinder_keff(
    work_dir: Path,
    fuel_mat: openmc.Material,
    R_cm: float,
    L_cm: float,
    reflector_kind: str | None = None,
    reflector_thick_cm: float = 30.0,
    reflector_temp_K: float = 300.0,
    particles: int = 20000,
    batches: int = 160,
    inactive: int = 30,
    threads: int = 20,
) -> dict:
    """Compute continuous-energy k_eff of a bare or radially reflected finite cylinder."""
    z_bot = openmc.ZPlane(z0=0.0, boundary_type="vacuum")
    z_top = openmc.ZPlane(z0=L_cm, boundary_type="vacuum")
    mats = [fuel_mat]

    if reflector_kind is None:
        r_core = openmc.ZCylinder(r=R_cm, boundary_type="vacuum")
        c_core = openmc.Cell(fill=fuel_mat, region=-r_core & +z_bot & -z_top)
        cells = [c_core]
    else:
        r_core = openmc.ZCylinder(r=R_cm)
        r_outer = openmc.ZCylinder(r=R_cm + reflector_thick_cm, boundary_type="vacuum")
        ref_mat = make_reflector_material(reflector_kind, temp_K=reflector_temp_K)
        mats.append(ref_mat)
        c_core = openmc.Cell(fill=fuel_mat, region=-r_core & +z_bot & -z_top)
        c_ref = openmc.Cell(fill=ref_mat, region=+r_core & -r_outer & +z_bot & -z_top)
        cells = [c_core, c_ref]

    geom = openmc.Geometry(cells)
    tallies = openmc.Tallies()
    efilt = openmc.EnergyFilter([0.0, 0.625, 20.0e6])
    t_core = openmc.Tally(name="core_spectrum")
    t_core.filters = [openmc.CellFilter([c_core]), efilt]
    t_core.scores = ["flux", "fission", "nu-fission", "absorption"]
    tallies.append(t_core)

    settings = openmc.Settings()
    settings.batches = batches
    settings.inactive = inactive
    settings.particles = particles
    settings.temperature = {"method": "interpolation"}
    settings.source = openmc.IndependentSource(
        space=openmc.stats.CylindricalIndependent(
            r=openmc.stats.PowerLaw(0.0, max(0.5, 0.9 * R_cm), 1.0),
            phi=openmc.stats.Uniform(0.0, 2.0 * math.pi),
            z=openmc.stats.Uniform(0.1 * L_cm, 0.9 * L_cm),
        )
    )

    model = openmc.Model(
        geometry=geom,
        materials=openmc.Materials(mats),
        settings=settings,
        tallies=tallies,
    )
    sp = _run_model(work_dir, model, threads=threads)
    t_res = sp.get_tally(name="core_spectrum").mean[:, 0, :]
    fiss_tot = float(t_res[0, 1] + t_res[1, 1])
    nuf_tot = float(t_res[0, 2] + t_res[1, 2])
    return {
        "keff": float(sp.keff.nominal_value),
        "keff_std": float(sp.keff.std_dev),
        "thermal_fission_event_frac": float(t_res[0, 1] / fiss_tot) if fiss_tot > 0 else 0.0,
        "thermal_nu_fission_frac": float(t_res[0, 2] / nuf_tot) if nuf_tot > 0 else 0.0,
    }


def run_static_sweep(out_json: Path, work_root: Path, threads: int = 20) -> dict:
    """Execute the complete static density, salt-anion, and reflector criticality sweep."""
    results: dict = {
        "infinite_medium_density_sweep": [],
        "salt_anion_comparison": [],
        "cylinder_density_reflector_sweep": [],
    }

    # 1. Infinite-medium sweep on 2 mol% UBr4 (20 wt% U-235) across density.
    # Liquid/dense two-phase points (rho >= 0.20) use bound liquid c_H_in_H2O; dry steam points
    # (rho <= 0.055) use free-gas scattering, plus an explicit 0.055 g/cm^3 bound-kernel check.
    inf_points = [
        (1.46000, 293.6, True, "liquid_physical_density"),
        (1.00272, 293.6, True, "liquid_water_density"),
        (0.50000, 584.0, True, "two_phase_mid_density"),
        (0.20000, 584.0, True, "two_phase_low_density"),
        (0.05500, 584.0, False, "sat_steam_100bar_free_gas"),
        (0.05500, 584.0, True, "sat_steam_100bar_liquid_sab_sensitivity"),
        (0.01500, 623.0, False, "superheated_steam_free_gas"),
        (0.00100, 800.0, False, "dilute_vapor_free_gas"),
    ]
    for idx, (rho, temp, use_sab, tag) in enumerate(inf_points):
        mat = make_salt_solution(
            rho,
            temp_K=temp,
            salt="UBr4",
            mol_salt=0.02,
            enrichment_wt=0.20,
            use_sab=use_sab,
        )
        res = eval_infinite_medium(work_root / f"inf_{idx:02d}_{rho:.4f}", mat, threads=threads)
        res["rho_g_cm3"] = rho
        res["T_K"] = temp
        res["use_sab"] = use_sab
        res["regime"] = tag
        results["infinite_medium_density_sweep"].append(res)
        out_json.write_text(json.dumps(results, indent=2))

    # 2. Salt-anion comparison at 2 mol% salt (1.1328 mol/kg H2O), 20 wt% U-235, 293.6 K
    salt_rhos = [
        ("UBr4", 1.00272),
        ("UBr4", 1.46000),
        ("UO2SO4", 1.33560),
        ("UO2F2", 1.29730),
        ("UO2(NO3)2", 1.33450),
    ]
    for salt, rho in salt_rhos:
        mat = make_salt_solution(rho, temp_K=293.6, salt=salt, mol_salt=0.02, enrichment_wt=0.20)
        res = eval_infinite_medium(work_root / f"salt_{salt}_{rho:.3f}", mat, threads=threads)
        res["salt"] = salt
        res["rho_g_cm3"] = rho
        results["salt_anion_comparison"].append(res)
        out_json.write_text(json.dumps(results, indent=2))

    # 3. Finite-cylinder criticality vs density: bare vs externally cooled reflectors (300 K)
    cyl_cases = [
        # Cambridge 2 m reference cylinder (R = 100 cm, L = 200 cm)
        (100.0, 200.0, 1.00272, 293.6, True, None, 0.0, "UBr4", 0.20),
        (100.0, 200.0, 1.46000, 293.6, True, None, 0.0, "UBr4", 0.20),
        (100.0, 200.0, 0.20000, 584.0, True, None, 0.0, "UBr4", 0.20),
        (100.0, 200.0, 0.05500, 584.0, False, None, 0.0, "UBr4", 0.20),
        (100.0, 200.0, 0.05500, 584.0, False, "BeO", 30.0, "UBr4", 0.20),
        (100.0, 200.0, 0.05500, 584.0, False, "D2O", 30.0, "UBr4", 0.20),
        (100.0, 200.0, 0.05500, 584.0, False, "Graphite", 30.0, "UBr4", 0.20),
        (100.0, 200.0, 0.05500, 584.0, False, "H2O", 20.0, "UBr4", 0.20),
        (100.0, 200.0, 0.09030, 584.0, False, "BeO", 30.0, "UBr4", 0.20),
        (100.0, 200.0, 0.02000, 623.0, False, "BeO", 30.0, "UBr4", 0.20),
        (100.0, 200.0, 0.05500, 584.0, False, "BeO", 30.0, "UO2F2", 0.20),
        (100.0, 200.0, 0.07480, 584.0, False, "BeO", 30.0, "UO2F2", 0.20),
        (100.0, 200.0, 0.02000, 623.0, False, "BeO", 30.0, "UO2F2", 0.20),
        # Compact R = 35 cm, L = 150 cm core (liquid vs steam, bare vs 30 cm BeO)
        (35.0, 150.0, 1.00272, 293.6, True, None, 0.0, "UBr4", 0.20),
        (35.0, 150.0, 1.46000, 293.6, True, None, 0.0, "UBr4", 0.20),
        (35.0, 150.0, 1.46000, 293.6, True, "BeO", 30.0, "UBr4", 0.20),
        (35.0, 150.0, 0.05500, 584.0, False, "BeO", 30.0, "UBr4", 0.20),
        (35.0, 150.0, 0.07480, 584.0, False, "BeO", 30.0, "UO2F2", 0.20),
    ]
    for idx, (R_cm, L_cm, rho, T_K, use_sab, ref_kind, ref_thk, salt, enr) in enumerate(cyl_cases):
        mat = make_salt_solution(
            rho,
            temp_K=T_K,
            salt=salt,
            mol_salt=0.02,
            enrichment_wt=enr,
            use_sab=use_sab,
        )
        res = eval_cylinder_keff(
            work_root / f"cyl_{idx:02d}",
            mat,
            R_cm=R_cm,
            L_cm=L_cm,
            reflector_kind=ref_kind,
            reflector_thick_cm=ref_thk,
            reflector_temp_K=300.0,
            threads=threads,
        )
        res.update(
            {
                "R_cm": R_cm,
                "L_cm": L_cm,
                "rho_g_cm3": rho,
                "T_K": T_K,
                "use_sab": use_sab,
                "reflector": ref_kind or "bare",
                "reflector_thick_cm": ref_thk,
                "salt": salt,
                "enrichment_wt": enr,
            }
        )
        results["cylinder_density_reflector_sweep"].append(res)
        out_json.write_text(json.dumps(results, indent=2))

    return results


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="Run static OpenMC density, salt, and reflector sweeps.")
    ap.add_argument("--work-dir", type=Path, default=Path("runs/static_sweep"))
    ap.add_argument("--out", type=Path, default=Path("runs/static_sweep_results.json"))
    ap.add_argument("--threads", type=int, default=20)
    args = ap.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    run_static_sweep(args.out, args.work_dir, threads=args.threads)
