"""Measured sections through the sulfate and fluoride phase diagrams.

Concentrations refer to chemical formula units, irrespective of speciation.
A cloud point labels the starting solution in an experiment. It does not
identify the compositions or densities of the two phases at that point.
Run this file directly to write the compact results document to stdout.
"""

import json
import re
from bisect import bisect_left
from math import sqrt
from statistics import fmean

from scipy.interpolate import PchipInterpolator


# Secoy (1948), Table I. Includes the Helmholtz–Friedlander values at
# 30, 35, 40 C identified by footnote b. Temperatures are degrees Celsius.
SULFATE_TRIHYDRATE = (
    (-38.5, 3.82), (-27.0, 3.84), (30.0, 4.135), (35.0, 4.171),
    (40.0, 4.225), (46.8, 4.31), (57.3, 4.50), (71.7, 4.73),
    (80.8, 4.70), (90.1, 5.02), (93.5, 5.06), (106.2, 5.26),
    (116.8, 5.59), (118.4, 5.73), (119.9, 5.66), (125.2, 5.90),
    (134.9, 6.25), (139.0, 6.51), (140.7, 6.55), (145.1, 6.72),
    (149.6, 6.89), (153.6, 7.14), (168.6, 7.75), (181.0, 8.66),
)

# Secoy (1950), Table I. Column 1 is wt% in the whole tube.
SULFATE_CLOUD_1950 = (
    (0.77, 335.1), (3.15, 319.4), (5.86, 310.1), (12.30, 299.9),
    (20.40, 295.8), (31.65, 295.5), (40.72, 297.5), (48.06, 302.3),
    (55.45, 308.2), (58.64, 312.6), (60.60, 316.2), (62.32, 320.5),
    (67.43, 339.6), (71.00, 363.0),
)
SULFATE_MONOHYDRATE_1950 = ((311, 73.49), (347, 72.85), (365, 72.60))

# Marshall & Gill (1974), Tables 1 and 3A. Columns are mol/kg, reference
# T (C), estimated saturation pressure (bar), slope (C/bar), largest P (bar).
SULFATE_PRESSURE_FITS = (
    (0.071, 321, 114, 0.084, 848), (0.14, 302, 88, 0.084, 1268),
    (0.28, 295, 80, 0.075, 1323), (0.58, 286, 70, 0.076, 1096),
    (1.14, 286, 70, 0.075, 1586), (1.86, 288, 72, 0.072, 1768),
    (2.60, 290, 74, 0.075, 1430), (3.54, 293, 78, 0.076, 1516),
    (4.02, 295, 80, 0.076, 1344), (4.53, 299, 85, 0.075, 1435),
)
# Selected actual optical-cell readings from Table 1, excluding its estimated
# saturation anchors. These are in-sample residuals against the published fit.
SULFATE_OPTICAL = (
    (0.071, 386, 343), (0.071, 848, 380), (0.14, 372, 325),
    (0.14, 1268, 403), (0.28, 186, 303), (0.28, 1323, 388),
    (0.58, 186, 295), (0.58, 1096, 370), (1.14, 279, 303),
    (1.14, 1586, 404), (1.86, 213, 299), (1.86, 1768, 413),
    (2.60, 241, 302), (2.60, 1430, 393), (3.54, 179, 300),
    (3.54, 1516, 399), (4.02, 303, 310), (4.02, 1344, 392),
    (4.53, 293, 315), (4.53, 1435, 402),
)
SULFATE_WANG = (
    (0.18, 300.0, 0.5), (0.36, 287.0, 0.2), (0.54, 285.8, 0.5),
    (0.71, 286.0, 0.1), (0.88, 286.2, 0.1), (1.04, 287.2, 0.2),
)
# Orban et al. (1956), Table III. Columns are m and mN/m at the five T.
SULFATE_TENSION_T_C = (20, 30, 45, 60, 75)
SULFATE_TENSION = (
    (0.175, 73.47, 71.95, 69.59, 67.04, 64.65),
    (0.446, 74.00, 72.56, 69.98, 67.43, 64.83),
    (0.606, 74.43, 72.75, 69.91, 67.29, 64.60),
    (0.728, 74.18, 72.58, 70.23, 67.75, 65.06),
    (0.856, 74.74, 73.10, 70.20, 67.67, 65.13),
    (0.881, 74.12, 73.22, 70.68, 68.50, 65.87),
    (0.965, 75.14, 73.38, 70.90, 68.30, 65.64),
    (1.016, 74.60, 73.12, 70.76, 68.32, 65.56),
    (1.184, 75.83, 74.13, 71.44, 68.96, 66.26),
    (1.445, 76.08, 74.29, 71.76, 69.18, 66.55),
    (1.672, 76.09, 74.26, 72.18, 69.61, 66.68),
    (1.837, 76.70, 75.03, 72.81, 70.33, 67.70),
    (2.340, 77.43, 75.90, 73.41, 70.96, 68.24),
)

# Marshall, Gill & Secoy (1954), Fig. 1, via McDuffie (1958), Fig. 3-11.
# Selected ORNL markers read to about 0.5 wt% and 2-3 C. Hydrate transition
# temperatures at C and D and the invariant temperature come from the text.
# The solid boundary on the right and the basic-solid branch on the left are
# distinct. The latter is tabulated against the composition loaded at 25 C.
FLUORIDE_SOLID = {
    "alpha": ((-13, 64), (10, 64.5), (20, 66), (40, 67.5),
              (65, 69.5), (90, 73), (100, 74), (125, 77), (150, 81.5)),
    "beta": ((150, 81.5), (195, 81.5), (220, 83), (240, 82.5)),
    "gamma": ((240, 82.5), (250, 81.5), (280, 77.5), (320, 72.5),
              (333, 71)),
}
FLUORIDE_BASIC_SOLID = ((5, 232), (9.5, 257), (13.5, 274), (19, 297))
FLUORIDE_CLOUD = (
    (24.5, 316), (29, 316), (33.5, 316), (38.5, 317),
    (43.5, 317), (48, 319), (53, 319), (58.5, 321), (66.5, 327),
)
# Dean (1944), CC-2092, printed p. 6. Weights are read from the scan.
FLUORIDE_DEAN = ((25.0, 67.3), (75.0, 69.6), (99.9, 72.4))

# Day & Secoy, reported in McDuffie (1958), Table 3-11. The concentration
# coordinate is the published molarity label. Each row has its own T support.
SULFATE_VAPOR_RATIOS = {
    0.59166: ((25, 0.990), (50, 0.990), (80, 0.991), (100, 0.993)),
    1.14545: ((25, 0.979), (50, 0.981), (80, 0.984)),
    3.17433: ((25, 0.911), (50, 0.920), (80, 0.935)),
    4.1821: ((25, 0.863), (50, 0.881), (80, 0.900)),
}


def _interpolate(rows, coordinate):
    x, y = zip(*rows)
    if not x[0] <= coordinate <= x[-1]:
        raise ValueError(f"Coordinate must be in [{x[0]}, {x[-1]}]")
    return float(PchipInterpolator(x, y, extrapolate=False)(coordinate))


def sulfate_trihydrate_molality(t_c: float) -> float:
    """Secoy's empirical solubility correlation, mol per kg of liquid water."""
    if not -38.5 <= t_c <= 181:
        raise ValueError("Trihydrate fit covers -38.5 to 181 C")
    return 3.731 + 2.438e-16 * (273.15 + t_c) ** 6.134


def sulfate_saturation_mass_fraction(t_c: float) -> float:
    """Stable-hydrate liquidus estimate from Secoy (1948), mass fraction.

    Interpolate the measured trihydrate points up to the transition. Above
    181 C only two stable monohydrate points were reported. Use their
    straight chord in molality and stop at 287 C.
    """
    if t_c <= 181:
        m = _interpolate(SULFATE_TRIHYDRATE, t_c)
    elif t_c <= 287:
        m = 8.66 + (7.75 - 8.66) * (t_c - 181) / (287 - 181)
    else:
        raise ValueError("Secoy (1948) stable hydrate observations end at 287 C")
    salt_kg_per_kg_water = 0.36609 * m
    return salt_kg_per_kg_water / (1.0 + salt_kg_per_kg_water)


def sulfate_surface_tension_mn_per_m(molality: float, t_c: float) -> float:
    """Orban's air/solution surface-tension fit in millinewtons per metre."""
    if not 0.175 <= molality <= 2.340 or not 20 <= t_c <= 75:
        raise ValueError("Orban Table III covers 0.175–2.340 mol/kg and 20–75 C")
    return 72.75 + 2.02 * molality - 0.168 * (t_c - 20)


def fluoride_hydrate_wt_pct(t_c: float) -> float:
    """Figure-based estimate on the concentrated BCDE boundary, wt% as UO2F2."""
    if t_c <= 150:
        branch = "alpha"
    elif t_c <= 240:
        branch = "beta"
    else:
        branch = "gamma"
    return _interpolate(FLUORIDE_SOLID[branch], t_c)


def fluoride_closed_tube_cloud_c(loaded_wt_pct: float) -> float:
    """Interpolate selected points on FE in the stoichiometric section."""
    return _interpolate(FLUORIDE_CLOUD, loaded_wt_pct)


def sulfate_cloud_c(molality: float, pressure_bar: float) -> float:
    """Cloud temperature for stoichiometric feeds, Marshall & Gill Eq. 1.

    Between adjacent measured molalities interpolate in m at fixed P, within
    the pressure range shared by those runs. At a tabulated m use its own span.
    """
    molalities = [row[0] for row in SULFATE_PRESSURE_FITS]
    if not molalities[0] <= molality <= molalities[-1]:
        raise ValueError("Composition outside the sulfate pressure series")
    i = bisect_left(molalities, molality)

    def on_line(row):
        _, t_ref, p_ref, slope, p_max = row
        if not p_ref <= pressure_bar <= p_max:
            raise ValueError(f"Pressure outside the experimental span [{p_ref}, {p_max}] bar")
        return t_ref + slope * (pressure_bar - p_ref)

    right = on_line(SULFATE_PRESSURE_FITS[i])
    if molality == molalities[i]:
        return right
    left = on_line(SULFATE_PRESSURE_FITS[i - 1])
    fraction = (molality - molalities[i - 1]) / (molalities[i] - molalities[i - 1])
    return left + fraction * (right - left)


def sulfate_boiling_elevation_k(molarity_label: float, pressure_bar: float) -> float:
    """Bubble temperature minus pure-water saturation T, on a Table 3-11 row."""
    from CoolProp.CoolProp import PropsSI
    from scipy.optimize import brentq

    if molarity_label not in SULFATE_VAPOR_RATIOS:
        raise ValueError("Select a measured Table 3-11 molarity")
    rows = SULFATE_VAPOR_RATIOS[molarity_label]

    def solution_pressure(t_c):
        p_water = PropsSI("P", "T", t_c + 273.15, "Q", 0, "Water")
        return _interpolate(rows, t_c) * p_water / 1e5

    low, high = rows[0][0], rows[-1][0]
    if not solution_pressure(low) <= pressure_bar <= solution_pressure(high):
        raise ValueError("Pressure outside the measured vapor-ratio temperature range")
    bubble_c = brentq(lambda t: solution_pressure(t) - pressure_bar, low, high)
    pure_k = PropsSI("T", "P", pressure_bar * 1e5, "Q", 0, "Water")
    return bubble_c + 273.15 - pure_k


SALT_MASS_KG_MOL = {"sulfate": 0.36609, "fluoride": 0.30803}
WATER_MASS_KG_MOL = 0.01801528
MAP_PRESSURES_BAR = (25, 50, 75, 100, 150, 200)


def feed_wt_pct(salt, mol_pct):
    """Binary formula-unit mole percent to anhydrous solute weight percent."""
    if not 0 <= mol_pct <= 100:
        raise ValueError("Require a mole percent between 0 and 100")
    salt_mass = mol_pct * SALT_MASS_KG_MOL[salt]
    return 100 * salt_mass / (salt_mass + (100 - mol_pct) * WATER_MASS_KG_MOL)


def _order(bubble, boundary):
    if boundary[1] < bubble[0]:
        return "boundary below bubble band"
    if bubble[1] < boundary[0]:
        return "bubble band below boundary"
    return "bands overlap"


def _cloud_near_saturation(m, p):
    """Interpolate at equal overpressure where fixed-p rows lack common support."""
    try:
        return sulfate_cloud_c(m, p), "fixed-pressure interpolation"
    except ValueError:
        pass
    rows = SULFATE_PRESSURE_FITS
    i = bisect_left([r[0] for r in rows], m)
    if i == 0 or i == len(rows) or m == rows[i][0]:
        return None, None
    left, right = rows[i-1], rows[i]
    f = (m - left[0]) / (right[0] - left[0])
    pref = (1-f) * left[2] + f * right[2]
    dp = p - pref
    if not 0 <= dp <= min(r[4] - r[2] for r in (left, right)):
        return None, None
    temp = sum(w * (r[1] + r[3]*dp) for w, r in ((1-f, left), (f, right)))
    return temp, "interpolation between measured rows at equal overpressure"


def isobaric_phase_path(salt, feed_weight_pct, pressure_bar, bpe_k=(0.0, 5.0)):
    """Screen an initially dissolved feed on heating at fixed absolute pressure.

    The BPE interval is imposed. Fluoride comparisons use closed-tube graph
    temperatures and a +/-3 K graph-reading allowance. The pressure shift is unknown. Solvent loss and total-feed quality have different denominators.
    """
    from CoolProp.CoolProp import PropsSI

    if not (0 < feed_weight_pct < 100 and 25 <= pressure_bar <= 200
            and 0 <= bpe_k[0] <= bpe_k[1] < float("inf")):
        raise ValueError("Invalid feed, pressure or BPE interval")
    w = feed_weight_pct / 100
    m0 = w / ((1-w) * SALT_MASS_KG_MOL[salt])
    ts = PropsSI("T", "P", pressure_bar * 1e5, "Q", 0, "Water") - 273.15
    bubble = [ts + v for v in bpe_k]
    row = dict(salt=salt, feed_wt_pct=feed_weight_pct, feed_mol_kg=m0,
               feed_mol_pct=100*m0/(m0 + 1/WATER_MASS_KG_MOL), p_bar=pressure_bar,
               water_Tsat_C=ts, assumed_bubble_C=bubble)
    if salt == "fluoride":
        if FLUORIDE_BASIC_SOLID[0][0] <= feed_weight_pct <= FLUORIDE_BASIC_SOLID[-1][0]:
            t = _interpolate(FLUORIDE_BASIC_SOLID, feed_weight_pct)
            boundary = "basic solid"
        elif FLUORIDE_CLOUD[0][0] <= feed_weight_pct <= FLUORIDE_CLOUD[-1][0]:
            t = fluoride_closed_tube_cloud_c(feed_weight_pct)
            boundary = "second liquid"
        else:
            raise ValueError("Feed outside digitized fluoride onset branches")
        row.update(closed_tube_boundary=boundary, reference_onset_C=t,
                   reference_order=_order(bubble, [t-3, t+3]),
                   bubble_minus_reference_K=[v-t for v in bubble],
                   order_vs_333C_invariant=_order(bubble, [333, 333]),
                   regime="closed-tube reference comparison with unknown isobaric shift")
        return row

    if not SULFATE_PRESSURE_FITS[0][0] <= m0 <= 4.02:
        raise ValueError("Select a dilute, initially soluble sulfate feed in the pressure series")
    tc, method = _cloud_near_saturation(m0, pressure_bar)
    row.update(cloud_C=tc, cloud_method=method)
    if tc is not None:
        row["bubble_minus_cloud_K"] = [v-tc for v in bubble]
        # Observed maximum absolute residual in the selected optical readings.
        # This separate stress test is descriptive, not a confidence interval.
        fit_error = max(abs(sulfate_cloud_c(m, p) - t) for m, p, t in SULFATE_OPTICAL)
        row["order_with_selected_fit_residual"] = _order(bubble, [tc-fit_error, tc+fit_error])
        order = _order(bubble, [tc, tc])
        if order == "boundary below bubble band":
            regime = ("nominal subcooled second liquid" if row["order_with_selected_fit_residual"]
                      == "bands overlap" else "subcooled second liquid")
            row.update(regime=regime, solvent_evaporated_fraction=0.0,
                       vapor_mass_fraction_of_feed=0.0)
        elif order == "bands overlap":
            row["regime"] = "feed cloud and boiling order depends on BPE"
        else:
            row["regime"] = "boiling first with unresolved subsequent concentration path"
    elif bubble[1] < min(t for _, t, _ in SULFATE_WANG) and 181 <= bubble[0] <= bubble[1] <= 287:
        # Secoy's stable monohydrate chord decreases in m over this interval.
        # Both endpoint compositions are on the liquid side just before onset.
        onset_w = [sulfate_saturation_mass_fraction(t) for t in reversed(bubble)]
        ms = [wc / (1-wc) / SALT_MASS_KG_MOL[salt] for wc in onset_w]
        solvent = [1-m0/m for m in ms]
        row.update(regime="boiling first, then monohydrate (liquidus chord)",
                   hydrate_onset_mol_kg=ms, solvent_evaporated_fraction=solvent,
                   vapor_mass_fraction_of_feed=[(1-w)*v for v in solvent])
    else:
        row["regime"] = "outside joint support of cloud and liquidus data"
    return row


def isobaric_map():
    rows = []
    for p in MAP_PRESSURES_BAR:
        for salt in ("sulfate", "fluoride"):
            feeds = [feed_wt_pct(salt, mol_pct) for mol_pct in (1, 2)]
            if salt == "fluoride":
                feeds += [5, 9.5, 13.5, 19]
            rows.extend(isobaric_phase_path(salt, w, p) for w in feeds)
    return {"assumed_BPE_K": [0, 5], "fluoride_graph_reading_K": 3,
            "sulfate_liquidus_basis": "Secoy 181-287 C chord with unknown pressure correction",
            "rows": rows}


def _residuals(differences):
    errors = list(differences)
    return {
        "n": len(errors),
        "rms": round(sqrt(fmean(e * e for e in errors)), 5),
        "max_abs": round(max(abs(e) for e in errors), 5),
        "bias_calculated_minus_observed": round(fmean(errors), 5),
    }


def measured_sections() -> dict:
    saturation_anchors = [(row[0], row[1]) for row in SULFATE_PRESSURE_FITS]
    return {
        "sulfate": {
            "secoy1948_trihydrate_C_mol_kg": SULFATE_TRIHYDRATE,
            "secoy1948_monohydrate_stable_C_mol_kg": ((181, 8.66), (287, 7.75)),
            "secoy1948_monohydrate_metastable_C_mol_kg": ((152, 8.97),),
            "secoy1950_loaded_wt_pct_cloud_C": SULFATE_CLOUD_1950,
            "secoy1950_monohydrate_C_loaded_wt_pct": SULFATE_MONOHYDRATE_1950,
            "marshall1974_m_Tref_C_Pref_est_bar_slope_K_bar_Pmax_bar": SULFATE_PRESSURE_FITS,
            "marshall1974_selected_m_Pbar_observed_C": SULFATE_OPTICAL,
            "wang2016_m_Tcloud_C_sd_K": SULFATE_WANG,
            "orban1956_air_solution_columns_m_then_mN_m_by_T_C": SULFATE_TENSION_T_C,
            "orban1956_air_solution_rows": SULFATE_TENSION,
            "mcduffie1958_vapor_ratio_by_M_rows_C_p_over_p0": SULFATE_VAPOR_RATIOS,
            "boiling_elevation_at_0.4_bar_by_M_K": {
                m: round(sulfate_boiling_elevation_k(m, 0.4), 4) for m in SULFATE_VAPOR_RATIOS
            },
        },
        "fluoride": {
            "marshall1954_hydrates_graph_C_nominal_wt_pct": FLUORIDE_SOLID,
            "marshall1954_basic_solid_graph_loaded_wt_pct_C": FLUORIDE_BASIC_SOLID,
            "marshall1954_cloud_graph_loaded_wt_pct_C": FLUORIDE_CLOUD,
            "consolute_bracket_loaded_wt_pct": [48.17, 52.75],
            "consolute_approx_C": 320,
            "four_phase_C": 333,
            "saturated_water_rich_critical_approx_C": [376, 377],
            "marshall1963_exploratory_m_slope_K_bar": [2.758, 0.10],
            "dean1944_solubility_C_wt_pct": FLUORIDE_DEAN,
        },
        "fit_checks": {
            "sulfate_trihydrate_in_sample_mol_kg": _residuals(
                sulfate_trihydrate_molality(t) - m for t, m in SULFATE_TRIHYDRATE
            ),
            "sulfate_pressure_eq1_in_sample_selected_K": _residuals(
                sulfate_cloud_c(m, p) - t for m, p, t in SULFATE_OPTICAL
            ),
            "sulfate_saturation_anchor_interpolation_vs_wang_K": _residuals(
                _interpolate(saturation_anchors, m) - t for m, t, _ in SULFATE_WANG
            ),
            "orban_air_solution_tension_in_sample_mN_m": _residuals(
                sulfate_surface_tension_mn_per_m(m, t) - measured
                for m, *values in SULFATE_TENSION
                for t, measured in zip(SULFATE_TENSION_T_C, values)
            ),
            "fluoride_alpha_vs_dean_external_wt_pct_points": _residuals(
                fluoride_hydrate_wt_pct(t) - w for t, w in FLUORIDE_DEAN
            ),
        },
    }


def results_json(sections):
    """Keep each numeric row of the isobar and mist tables on one line."""
    fields = []
    for name, value in sections.items():
        field = json.dumps({name: value}, allow_nan=False, indent=2)[2:-2]
        if name in ("isobaric_phase_map", "mist"):
            field = re.sub(r"\[\n(?: *[-+0-9.eE]+,?\n)+ *\]",
                           lambda row: json.dumps(json.loads(row[0])), field)
        fields.append(field)
    return "{\n" + ",\n".join(fields) + "\n}"


if __name__ == "__main__":
    if __package__:
        from .mist_fragment_heating import geometry_summary, mist_results
    else:
        from mist_fragment_heating import geometry_summary, mist_results

    results = measured_sections()
    results["sphere_geometry"] = geometry_summary()
    # Saeki & Ishimori (1972), p. 278. Projected mean recoil mass ranges
    # in solid oxide from radiochemical collection, ordered by product.
    results["saeki1972_solid_UO2_product_range_and_reported_error_mg_cm2"] = [
        ["Y-91", 8.90, 0.09], ["Zr-95", 9.22, 0.12], ["Mo-99", 8.70, 0.08],
        ["Te-132", 7.17, 0.07], ["Ba-140", 6.67, 0.06], ["Ce-141", 6.58, 0.08],
    ]
    results["isobaric_phase_map"] = isobaric_map()
    results["mist"] = mist_results()
    print(results_json(results))
