"""Tabulate the pure-water inlet enthalpy reference for the feed-temperature grid."""

import json

import CoolProp
import CoolProp.CoolProp as CP
from scipy.optimize import brentq, minimize_scalar

from .coupled_rz import WaterEOS95


COLD_FEED_K = 293.6
FEED_TEMPERATURES_K = {
    100: (293.6, 373.15, 450.0, 520.0, 555.0, 559.0, 575.0, 582.0),
    200: (293.6, 373.15, 450.0, 520.0, 559.0, 575.0, 582.0, 630.0),
    300: (293.6, 580.0),
}


def water_feed_reference() -> dict:
    """Return isobaric enthalpy increments per kg of water, measured from cold feed."""
    water = WaterEOS95()
    fluid = "HEOS::Water"
    isobars = []
    for p_bar, temperatures in FEED_TEMPERATURES_K.items():
        p_pa = p_bar * 1e5
        _, h_cold = water.state_pt(p_pa, COLD_FEED_K)
        rows = []
        isobar = {"pressure_bar": p_bar, "feed_states": rows}
        h_f = None
        if p_pa < CP.PropsSI("pcrit", fluid):
            h_f = CP.PropsSI("Hmass", "P", p_pa, "Q", 0, fluid)
            isobar["saturation_temperature_K"] = CP.PropsSI("T", "P", p_pa, "Q", 0, fluid)
        else:
            # The two expansion markers have distinct definitions on the 300 bar isobar.
            def minus_cp(t_k):
                return -CP.PropsSI("Cpmass", "P", p_pa, "T", t_k, fluid)

            def density_residual(t_k):
                return water.state_pt(p_pa, t_k)[0] - 322.0

            interval_k = (650.0, 700.0)
            peak = minimize_scalar(minus_cp, bounds=interval_k, method="bounded")
            if not peak.success:
                raise RuntimeError(peak.message)
            isobar["cp_peak_temperature_K"] = float(peak.x)
            isobar["temperature_at_322_kg_m3_K"] = brentq(density_residual, *interval_k)

        for t_k in temperatures:
            _, h = water.state_pt(p_pa, t_k)
            rows.append({
                "feed_temperature_K": t_k,
                "preheat_MJ_kg_water": (h - h_cold) * 1e-6,
                "subcooling_MJ_kg_water": (h_f - h) * 1e-6 if h_f is not None else None,
            })
        isobars.append(isobar)
    return {
        "quantity": "isobaric pure-water feed enthalpy reference",
        "fluid": fluid,
        "coolprop_version": CoolProp.__version__,
        "reference_temperature_K": COLD_FEED_K,
        "isobars": isobars,
    }


if __name__ == "__main__":
    print(json.dumps(water_feed_reference(), indent=2, allow_nan=False))
