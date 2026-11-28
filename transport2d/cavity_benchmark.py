"""Validation against the NRTS spherical UF6 / D2O cavity-reactor benchmark (Kunze et al. 1972)
and controlled comparison with vaporized UBr4-H2O and UO2F2-H2O in the same cavity.

Primary source read in full:
- J. F. Kunze, J. H. Lofthouse, C. G. Cooper, and R. E. Hyland, "Benchmark Gas Core
  Critical Experiment," Nuclear Science and Engineering 47(1), 59-65 (1972),
  DOI: 10.13182/NSE72-A28420 (Tables I, II, and IV).

Physical benchmark summary:
- Concentric spherical gas-core assembly: R_core = 63.166 cm gaseous UF6 (93.2% U-235)
  at 366.15 K (93 C), surrounded by an Al-5052 core tank (63.773 cm), a low-density
  void/baffle or (CH)n+(CH2)n annulus out to 90.840 cm (with an optional 0.076 cm SS-321
  liner on Configuration 3), an Al-5052 cavity wall (91.555 cm), and 96.585 cm of D2O
  moderator (outer radius 188.140 cm) at 293.15 K (20 C).
- All three experimental loadings (8.43, 12.92, and 29.38 kg U) were delayed critical
  (k_measured = 1.0000); the experimentally measured net worth of omitted nonspherical
  support columns, flange bolts, and transfer line in D2O is -0.703% delta-k, giving a
  benchmark target k_eff = 1.00703 for the clean 1D spherical model (Table IV, note b).
"""

from __future__ import annotations

import json
import math
import os
import shutil
from pathlib import Path

import openmc

from .density_sweep import make_salt_solution


NA_BARN_CM = 0.602214076  # Avogadro constant * 1e-24 [atoms/(b*cm) per mol/cm^3]


def _sphere_shell_vol_cm3(r_in: float, r_out: float) -> float:
    return (4.0 / 3.0) * math.pi * (r_out**3 - r_in**3)


def _al5052_atom_densities(rho_g_cm3: float) -> dict[str, float]:
    """Nominal Type 5052 aluminum (96.9 wt% Al, 2.5 wt% Mg, 0.25 wt% Cr, 0.35 wt% Fe)."""
    wt = [("Al27", 0.969, 26.98154), ("Mg", 0.025, 24.305), ("Cr", 0.0025, 51.9961), ("Fe", 0.0035, 55.845)]
    return {name: rho_g_cm3 * w * NA_BARN_CM / M for name, w, M in wt}


def _ss301_atom_densities(rho_g_cm3: float) -> dict[str, float]:
    """Nominal Type 301 stainless steel (72.0 wt% Fe, 17.0 wt% Cr, 7.0 wt% Ni, 2.0 wt% Mn, 1.0 wt% Si)."""
    wt = [
        ("Fe", 0.720, 55.845),
        ("Cr", 0.170, 51.9961),
        ("Ni", 0.070, 58.6934),
        ("Mn55", 0.020, 54.93804),
        ("Si", 0.010, 28.085),
    ]
    return {name: rho_g_cm3 * w * NA_BARN_CM / M for name, w, M in wt}


def _ss321_atom_densities(rho_g_cm3: float) -> dict[str, float]:
    """Nominal Type 321 stainless steel (68.75 wt% Fe, 18.0 wt% Cr, 10.5 wt% Ni, 1.5 wt% Mn, 0.75 wt% Si, 0.5 wt% Ti)."""
    wt = [
        ("Fe", 0.6875, 55.845),
        ("Cr", 0.1800, 51.9961),
        ("Ni", 0.1050, 58.6934),
        ("Mn55", 0.0150, 54.93804),
        ("Si", 0.0075, 28.085),
        ("Ti", 0.0050, 47.867),
    ]
    return {name: rho_g_cm3 * w * NA_BARN_CM / M for name, w, M in wt}


def _add_entry(mat: openmc.Material, key: str, atom_dens: float) -> None:
    if any(ch.isdigit() for ch in key):
        mat.add_nuclide(key, atom_dens)
    else:
        mat.add_element(key, atom_dens)


def _dict_to_material(name: str, comp: dict[str, float], temp_K: float, sab_list: list[str] | None = None) -> openmc.Material:
    m = openmc.Material(name=name)
    m.set_density("sum")
    for k, val in comp.items():
        if val > 0.0:
            _add_entry(m, k, val)
    if sab_list:
        for sab in sab_list:
            m.add_s_alpha_beta(sab)
    m.temperature = temp_K
    return m


KUNZE_CONFIGS = {
    1: {
        "label": "S1_clean_void",
        "U_mass_kg": 8.43,
        "has_hydrogen": False,
        "has_ss_liner": False,
        "core_uf6": {
            "U235": 1.909e-5,
            "U234": 1.23e-7,
            "U236": 6.14e-8,
            "U238": 1.208e-6,
            "F19": 1.229e-4,
        },
    },
    2: {
        "label": "S2_hydrocarbon_annulus",
        "U_mass_kg": 12.92,
        "has_hydrogen": True,
        "has_ss_liner": False,
        "core_uf6": {
            "U235": 2.921e-5,
            "U234": 1.88e-7,
            "U236": 9.40e-8,
            "U238": 1.849e-6,
            "F19": 1.880e-4,
        },
    },
    3: {
        "label": "S3_hydrocarbon_plus_SS321_liner",
        "U_mass_kg": 29.38,
        "has_hydrogen": True,
        "has_ss_liner": True,
        "core_uf6": {
            "U235": 6.612e-5,
            "U234": 4.26e-7,
            "U236": 2.13e-7,
            "U238": 4.186e-6,
            "F19": 4.257e-4,
        },
    },
}


def build_kunze_1972_model(
    config_id: int,
    custom_core_material: openmc.Material | None = None,
    particles: int = 30000,
    batches: int = 180,
    inactive: int = 40,
) -> openmc.Model:
    """Build the clean spherical benchmark model of Kunze et al. (1972), Tables I and II."""
    cfg = KUNZE_CONFIGS[config_id]

    # Radii [cm] from Table I
    r_core = 63.166
    r_tank = 63.773
    r_liner_in = 90.765
    r_void_out = 90.840
    r_cav_wall = 91.555
    r_mod_a = 94.095
    r_mod_b = 122.035
    r_mod_c = 152.515
    r_mod_d = 188.140

    # 1. Core material (366.15 K = 93 C)
    if custom_core_material is None:
        v_core = _sphere_shell_vol_cm3(0.0, r_core)
        n_al_core = (546.0 * NA_BARN_CM / 26.98154) / v_core  # 0.546 kg Type 1100 Al in core
        core_comp = dict(cfg["core_uf6"])
        core_comp["Al27"] = n_al_core
        m_core = _dict_to_material(f"kunze_core_{config_id}", core_comp, temp_K=366.15)
    else:
        m_core = custom_core_material

    # 2. Core tank wall: 90.72 kg Type 5052 Al in 63.166..63.773 cm
    rho_core_tank = 90720.0 / _sphere_shell_vol_cm3(r_core, r_tank)
    m_core_tank = _dict_to_material("core_tank_al5052", _al5052_atom_densities(rho_core_tank), temp_K=366.15)

    # 3. "Void" / coolant region (Table II volume fractions + transfer-line UF6 + optional polymer)
    void_comp: dict[str, float] = {}
    if custom_core_material is None:
        for k, v in cfg["core_uf6"].items():
            void_comp[k] = 0.00089 * v
    # Al-1100 (vf 5.53e-3 at 2.70 g/cm^3), Al-5052 (vf 1.55e-3 at 2.70 g/cm^3), SS-301 (vf 4.16e-5 at 7.99 g/cm^3)
    void_comp["Al27"] = 5.53e-3 * 2.70 * NA_BARN_CM / 26.98154
    for k, v in _al5052_atom_densities(1.55e-3 * 2.70).items():
        void_comp[k] = void_comp.get(k, 0.0) + v
    for k, v in _ss301_atom_densities(4.16e-5 * 7.99).items():
        void_comp[k] = void_comp.get(k, 0.0) + v

    void_sab = None
    void_temp = 366.15
    if cfg["has_hydrogen"]:
        # Table II: 1.13e21 H atoms/cm^3, 8.25e20 C atoms/cm^3 at 60 C (333.15 K)
        void_comp["H1"] = 1.13e-3 * 0.999885
        void_comp["H2"] = 1.13e-3 * 0.000115
        void_comp["C"] = 8.25e-4
        void_sab = ["c_H_in_CH2"]
        void_temp = 333.15

    m_void = _dict_to_material(f"void_region_{config_id}", void_comp, temp_K=void_temp, sab_list=void_sab)

    # 4. Optional Type 321 SS liner (90.765..90.840 cm, 62.2 kg, ~7.99 g/cm^3)
    m_liner = None
    if cfg["has_ss_liner"]:
        rho_liner = 62200.0 / _sphere_shell_vol_cm3(r_liner_in, r_void_out)
        m_liner = _dict_to_material("ss321_liner", _ss321_atom_densities(rho_liner), temp_K=333.15)

    # 5. Cavity tank wall: 204.1 kg Type 5052 Al in 90.840..91.555 cm (293.15 K)
    rho_cav_wall = 204100.0 / _sphere_shell_vol_cm3(r_void_out, r_cav_wall)
    m_cav_wall = _dict_to_material("cavity_wall_al5052", _al5052_atom_densities(rho_cav_wall), temp_K=293.15)

    # 6. Heavy-water moderator regions A, B, C, D (293.15 K = 20 C, Table II)
    mod_specs = [
        ("mod_A", 0.065780, 0.032982, 0.000185, 0.00202, 0.00393),
        ("mod_B", 0.066128, 0.033157, 0.000186, 0.000691, 0.0),
        ("mod_C", 0.066157, 0.033171, 0.000186, 0.000259, 0.0),
        ("mod_D", 0.066165, 0.033171, 0.000186, 0.000144, 0.0),
    ]
    mod_mats = []
    for mname, n_D, n_O, n_H, vf_al, vf_ss in mod_specs:
        mc: dict[str, float] = {
            "H2": n_D,
            "H1": n_H,
            "O16": n_O * 0.999621,
            "O17": n_O * 0.000379,
        }
        for k, v in _al5052_atom_densities(vf_al * 2.70).items():
            mc[k] = mc.get(k, 0.0) + v
        if vf_ss > 0.0:
            for k, v in _ss301_atom_densities(vf_ss * 7.99).items():
                mc[k] = mc.get(k, 0.0) + v
        mod_mats.append(
            _dict_to_material(
                mname,
                mc,
                temp_K=293.15,
                sab_list=["c_D_in_D2O", "c_O_in_D2O", "c_H_in_H2O"],
            )
        )

    s_core = openmc.Sphere(r=r_core)
    s_tank = openmc.Sphere(r=r_tank)
    s_void_out = openmc.Sphere(r=r_void_out)
    s_cav = openmc.Sphere(r=r_cav_wall)
    s_a = openmc.Sphere(r=r_mod_a)
    s_b = openmc.Sphere(r=r_mod_b)
    s_c = openmc.Sphere(r=r_mod_c)
    s_d = openmc.Sphere(r=r_mod_d, boundary_type="vacuum")

    cells = [
        openmc.Cell(name="core", fill=m_core, region=-s_core),
        openmc.Cell(name="core_tank", fill=m_core_tank, region=+s_core & -s_tank),
    ]
    mats = [m_core, m_core_tank, m_void, m_cav_wall] + mod_mats

    if m_liner is not None:
        s_lin = openmc.Sphere(r=r_liner_in)
        cells.append(openmc.Cell(name="void_annulus", fill=m_void, region=+s_tank & -s_lin))
        cells.append(openmc.Cell(name="ss321_liner", fill=m_liner, region=+s_lin & -s_void_out))
        mats.append(m_liner)
    else:
        cells.append(openmc.Cell(name="void_annulus", fill=m_void, region=+s_tank & -s_void_out))

    cells.extend(
        [
            openmc.Cell(name="cavity_wall", fill=m_cav_wall, region=+s_void_out & -s_cav),
            openmc.Cell(name="mod_A", fill=mod_mats[0], region=+s_cav & -s_a),
            openmc.Cell(name="mod_B", fill=mod_mats[1], region=+s_a & -s_b),
            openmc.Cell(name="mod_C", fill=mod_mats[2], region=+s_b & -s_c),
            openmc.Cell(name="mod_D", fill=mod_mats[3], region=+s_c & -s_d),
        ]
    )

    geom = openmc.Geometry(cells)
    tallies = openmc.Tallies()
    t_core = openmc.Tally(name="core_fission_spectrum")
    t_core.filters = [openmc.CellFilter([cells[0]]), openmc.EnergyFilter([0.0, 0.625, 20.0e6])]
    t_core.scores = ["flux", "fission", "nu-fission", "absorption"]
    tallies.append(t_core)

    settings = openmc.Settings()
    settings.batches = batches
    settings.inactive = inactive
    settings.particles = particles
    settings.temperature = {"method": "interpolation"}
    settings.source = openmc.IndependentSource(
        space=openmc.stats.SphericalIndependent(
            r=openmc.stats.PowerLaw(0.0, 60.0, 2.0),
            cos_theta=openmc.stats.Uniform(-1.0, 1.0),
            phi=openmc.stats.Uniform(0.0, 2.0 * math.pi),
        )
    )

    return openmc.Model(geometry=geom, materials=openmc.Materials(mats), settings=settings, tallies=tallies)


def _eval_kunze(work_dir: Path, model: openmc.Model, threads: int = 20) -> dict:
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)
    prev = os.getcwd()
    try:
        os.chdir(work_dir)
        model.export_to_xml()
        sp_path = model.run(threads=threads, output=False)
        sp = openmc.StatePoint(sp_path)
    finally:
        os.chdir(prev)

    arr = sp.get_tally(name="core_fission_spectrum").mean[:, 0, :]
    nuf_tot = float(arr[0, 2] + arr[1, 2])
    return {
        "keff": float(sp.keff.nominal_value),
        "keff_std": float(sp.keff.std_dev),
        "thermal_fission_frac": float(arr[0, 2] / nuf_tot) if nuf_tot > 0 else 0.0,
    }


def run_cavity_benchmark_suite(out_json: Path, work_root: Path, threads: int = 20) -> dict:
    """Validate OpenMC on Kunze et al. (1972) S1-S3 and test NSWR vapor mixtures in S1's cavity."""
    results: dict = {
        "kunze_1972_validation": [],
        "nswr_steam_in_kunze_cavity": [],
    }

    for cid in (1, 2, 3):
        cfg = KUNZE_CONFIGS[cid]
        model = build_kunze_1972_model(cid)
        res = _eval_kunze(work_root / f"kunze_S{cid}", model, threads=threads)
        res.update(
            {
                "config_id": cid,
                "label": cfg["label"],
                "U_mass_kg": cfg["U_mass_kg"],
                "N_U235_atoms_cm3": cfg["core_uf6"]["U235"] * 1.0e24,
                "benchmark_target_keff": 1.00703,
                "C_minus_E_pcm": (res["keff"] - 1.00703) * 1.0e5,
            }
        )
        results["kunze_1972_validation"].append(res)
        out_json.write_text(json.dumps(results, indent=2))

    # Controlled fuel-replacement experiments inside the exact S1 D2O-moderated cavity (R_core = 63.166 cm):
    # At 100 bar saturation (584 K), pure steam density is 0.05545 g/cm^3.
    # For 2 mol% UBr4 (38.6 wt% salt), total mixture density if all salt stays suspended in 0.05545 g/cm^3 steam is 0.0903 g/cm^3.
    # For 2 mol% UO2F2 (25.9 wt% salt), total mixture density is 0.0748 g/cm^3.
    swap_cases = [
        ("UBr4_20pct_rho0.055_total", "UBr4", 0.05545, 0.20, 584.0),
        ("UBr4_20pct_rho0.090_suspended", "UBr4", 0.09030, 0.20, 584.0),
        ("UO2F2_20pct_rho0.075_suspended", "UO2F2", 0.07480, 0.20, 584.0),
        ("UBr4_93pct_rho0.090_suspended", "UBr4", 0.09030, 0.932, 584.0),
        ("UO2F2_93pct_rho0.075_suspended", "UO2F2", 0.07480, 0.932, 584.0),
    ]
    for label, salt, rho, enr, T_K in swap_cases:
        # Use free-gas scattering in 584 K vapor to isolate pure steam+salt composition in the cavity
        mat = make_salt_solution(rho, temp_K=T_K, salt=salt, mol_salt=0.02, enrichment_wt=enr, use_sab=False)
        model = build_kunze_1972_model(1, custom_core_material=mat)
        res = _eval_kunze(work_root / f"swap_{label}", model, threads=threads)
        res.update(
            {
                "label": label,
                "salt": salt,
                "rho_g_cm3": rho,
                "enrichment_wt": enr,
                "T_K": T_K,
            }
        )
        results["nswr_steam_in_kunze_cavity"].append(res)
        out_json.write_text(json.dumps(results, indent=2))

    return results


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="Validate OpenMC on Kunze (1972) UF6/D2O cavity benchmark.")
    ap.add_argument("--work-dir", type=Path, default=Path("runs/cavity_bench"))
    ap.add_argument("--out", type=Path, default=Path("runs/cavity_benchmark_results.json"))
    ap.add_argument("--threads", type=int, default=20)
    args = ap.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    run_cavity_benchmark_suite(args.out, args.work_dir, threads=args.threads)
