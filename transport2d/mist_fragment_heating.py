"""Stereology for a sphere containing uniformly distributed points.

Distances here are in units of droplet diameter. The CDF counts straight
tracks reaching the surface. It has no material or energy dependence.
"""

from math import hypot, isfinite, sqrt


def distance_to_surface(radius_fraction: float, mu: float) -> float:
    """One-sided distance / diameter, given r/R and the outward radial cosine."""
    if not 0.0 <= radius_fraction <= 1.0 or not -1.0 <= mu <= 1.0:
        raise ValueError("Require 0 <= r/R <= 1 and -1 <= mu <= 1")
    projection = radius_fraction * mu
    gap = (1.0 - radius_fraction) * (1.0 + radius_fraction)
    root = hypot(projection, sqrt(gap))
    if projection > 0.0:
        # Rationalization retains accuracy for outward rays near the surface.
        return 0.5 * gap / (root + projection)
    return 0.5 * (root - projection)


def exit_distance_cdf(s_over_d: float) -> float:
    """P(distance to the surface <= s), for an isotropic ray from a volume point."""
    if not isfinite(s_over_d):
        raise ValueError("Require a finite distance in units of diameter")
    u = min(1.0, max(0.0, s_over_d))
    return 0.5 * u * (3.0 - u * u)


def geometry_summary() -> dict:
    return {
        "population": "uniform points in a sphere, isotropic directions",
        "observable": "probability of crossing the surface by distance s",
        "columns": ["s_over_d", "cdf"],
        "rows": [[u, exit_distance_cdf(u)] for u in (0, 0.1, 0.25, 0.5, 0.75, 1)],
        "mean_exit_distance_over_d": 3 / 8,
        "mean_isotropic_line_chord_over_d": 2 / 3,
    }
