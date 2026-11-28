"""Calculate steady coolant and radiator limits from an imposed wall heat fraction.

Run as a module and redirect stdout to capture the JSON. The two archived
heating tallies are independent of the water-property calculations.
"""

from __future__ import annotations

import json
import math

import CoolProp
import CoolProp.CoolProp as CP

from .density_sweep import M_H2O_G_MOL, salt_molar_mass


INLET_K = 293.0
PRESSURES_BAR = (100, 200, 300)
OUTLETS_K = (300, 450, 500, 559, 590, 620, 900, 1200, 1500)
G0_M_S2 = 9.80665
SIGMA_W_M2_K4 = 5.670374419e-8


def water_rises(pressure_bar: int) -> dict:
    """Keep both EOS endpoints on the same enthalpy reference at each pressure."""
    p_pa = pressure_bar * 1e5
    heos = "HEOS::Water"
    if97 = "IF97::Water"
    inlet = CP.PropsSI("Hmass", "P", p_pa, "T", INLET_K, heos)
    inlet_if97 = CP.PropsSI("Hmass", "P", p_pa, "T", INLET_K, if97)
    saturation_k = None
    if p_pa < CP.PropsSI("pcrit", heos):
        saturation_k = CP.PropsSI("T", "P", p_pa, "Q", 0, heos)
    outlets = []
    for t_k in OUTLETS_K:
        dh95 = (CP.PropsSI("Hmass", "P", p_pa, "T", t_k, heos) - inlet) / 1e6
        dh97 = (CP.PropsSI("Hmass", "P", p_pa, "T", t_k, if97) - inlet_if97) / 1e6
        outlets.append({
            "outlet_K": t_k,
            "iapws95_dh_MJ_kg": dh95,
            "if97_dh_MJ_kg": dh97,
            "iapws95_extrapolated": t_k > 1273,
            "adopted_dh_MJ_kg": dh97 if t_k > 1273 else dh95,
        })
    return {"pressure_bar": pressure_bar, "saturation_K": saturation_k, "outlets": outlets}


def archived_wall_fractions() -> list[dict]:
    """Reprocess the printed Wave-1 tallies and their standard errors per source.

    Input columns are (core heating, wall heating, core kappa-fission),
    in eV per source particle. Each pair is (mean, standard error).
    The fission-rate normalization cancels in both ratios.
    """
    tallies = {
        "BeO": ((3.14561e7, 51500.9), (2.42913e6, 3345.39), (3.40028e7, 56413.6)),
        "D2O": ((2.68879e7, 40388.6), (1.61179e6, 2358.79), (2.91229e7, 44355.1)),
    }
    rows = []
    for material, ((core, s_core), (wall, s_wall), (kappa, s_kappa)) in tallies.items():
        fraction = wall / (core + wall)
        per_kappa = wall / kappa
        # Triangle bound for the linearized ratio error with unknown covariance.
        rows.append({
            "reflector": material,
            "wall_share_of_deposited": fraction,
            "wall_share_se_upper_linearized": fraction * (1 - fraction) * (s_wall / wall + s_core / core),
            "wall_over_kappa_fission": per_kappa,
            "wall_over_kappa_se_upper_linearized": per_kappa * (s_wall / wall + s_kappa / kappa),
        })
    return rows


def cooling_limit(dh_mj_kg: float, alpha: float, wall_fraction: float,
                  q_rad_mj_kg: float = 0.0) -> dict:
    """P is total deposited power. All wall coolant rejoins the exhaust."""
    if not (0 < wall_fraction <= 1 and 0 <= alpha <= 1):
        raise ValueError("Wall fraction must be in (0, 1] and coolant fraction in [0, 1]")
    if not all(math.isfinite(q) and q >= 0 for q in (dh_mj_kg, q_rad_mj_kg)):
        raise ValueError("Coolant enthalpy rise and radiated heat must be finite and nonnegative")
    energy = (alpha * dh_mj_kg + q_rad_mj_kg) / wall_fraction
    exhaust = energy - q_rad_mj_kg
    return {
        "alpha_cool": alpha,
        "f_wall_deposited": wall_fraction,
        "deposited_limit_MJ_kg": energy,
        "heat_to_exhaust_limit_MJ_kg": exhaust,
        "added_heat_ideal_Isp_s": math.sqrt(2e6 * exhaust) / G0_M_S2,
    }


def calculate() -> dict:
    water = [water_rises(p) for p in PRESSURES_BAR]
    archived = archived_wall_fractions()
    # The historical printed tallies apply to the 300 K radial-only cases.
    # Hot-wall examples use a separately specified fraction.
    f_hot = 0.07
    x_salt = 0.02
    cp_salt = 0.000260  # MJ/(kg K), mixture approximation in coupled_rz.py
    solution_rows = []
    water_rows = []
    for states in water:
        p = states["pressure_bar"]
        dh = {s["outlet_K"]: s["adopted_dh_MJ_kg"] for s in states["outlets"]}
        for point in archived:
            water_rows.append({
                "pressure_bar": p, "outlet_K": 300, "heat_fraction_source": point["reflector"] + " Wave-1",
                **cooling_limit(dh[300], 1, point["wall_share_of_deposited"]),
            })
        for t in (450, 500, 900, 1200, 1500):
            for alpha in (0, 0.5, 0.8, 0.9, 1):
                water_rows.append({
                    "pressure_bar": p, "outlet_K": t, "heat_fraction_source": "assumed",
                    **cooling_limit(dh[t], alpha, f_hot),
                })
        for salt, caps in (("UO2SO4", (559,)), ("UO2F2", (590, 620))):
            mass_salt = x_salt * salt_molar_mass(salt)
            w_s = mass_salt / (mass_salt + (1 - x_salt) * M_H2O_G_MOL)
            for t in (450, 500, *caps):
                # This single-liquid estimate would use a vapor enthalpy once
                # the pure solvent boils. A solution EOS is needed there.
                if states["saturation_K"] is not None and t >= states["saturation_K"]:
                    continue
                dh_mix = (1 - w_s) * dh[t] + w_s * cp_salt * (t - INLET_K)
                solution_rows.append({
                    "salt": salt, "pressure_bar": p, "outlet_K": t,
                    "salt_mass_fraction": w_s, "estimated_solution_dh_MJ_kg": dh_mix,
                    **cooling_limit(dh_mix, 1, f_hot),
                })
    area_m2, emissivity, space_k = 100, 0.9, 3
    radiators = []
    for t in (450, 500, 900):
        q_mw = emissivity * SIGMA_W_M2_K4 * area_m2 * (t**4 - space_k**4) / 1e6
        for flow in (1, 100, 1000):
            q_mj_kg = q_mw / flow
            radiators.append({
                "emitter_K": t, "mass_flow_kg_s": flow, "radiated_MW": q_mw,
                "radiated_MJ_kg": q_mj_kg,
                "increase_in_deposited_limit_MJ_kg": q_mj_kg / f_hot,
                "increase_in_exhaust_heat_limit_MJ_kg": q_mj_kg * (1 / f_hot - 1),
            })
    return {
        "coolprop_version": CoolProp.__version__,
        "water_inlet_K": INLET_K,
        "water_enthalpy": water,
        "wave1_UO2F2_at_0.075_g_cm3_and_300_K_reflector": archived,
        "assumed_hot_wall_share_of_deposited": f_hot,
        "pure_water_limits": water_rows,
        "solution_model": {"salt_mole_fraction": x_salt, "salt_cp_MJ_kg_K": cp_salt},
        "single_liquid_solution_estimates": solution_rows,
        "radiator": {"total_emitting_area_m2": area_m2, "emissivity": emissivity,
                     "sink_K": space_k, "view_factor": 1, "cases": radiators},
    }


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2, allow_nan=False))
