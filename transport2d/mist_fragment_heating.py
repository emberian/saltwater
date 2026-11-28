"""Straight-track ion energy deposition and local heat transfer in a wet mist.

Lengths in the transport calculation are micrometres. A water-equivalent
length is the path in 298 K water that consumes the same residual range.
The source power in the thermal calculation is a prescribed input.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from math import hypot, isfinite, log, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.interpolate import PPoly
from scipy.optimize import brentq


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


# Winter, Cooling & Eaton (2020), Tables 4 and 5. Bubble-centre distance
# from the origin [um] and interval-averaged LET [MeV/um], in 298 K water.
STATIONS = {
    "Zr-100": ((2.41, 7.05, 11.25, 14.80, 17.50, 19.45, 20.94, 22.17),
               (5.93, 5.39, 4.67, 3.58, 2.39, 1.64, 1.25, 1.02)),
    "Sr-95": ((2.54, 7.45, 11.87, 15.39, 17.86, 19.60, 20.95, 22.09),
              (6.31, 5.81, 4.85, 3.32, 2.07, 1.44, 1.11, 0.91)),
    "Te-134": ((2.45, 6.88, 10.27, 12.72, 14.57, 16.08, 17.39, 18.57),
               (6.06, 4.66, 3.16, 2.17, 1.64, 1.33, 1.13, 0.99)),
    "Xe-138": ((2.67, 7.15, 10.20, 12.37, 14.10, 15.56, 16.81, 17.89),
               (6.71, 4.23, 2.67, 1.95, 1.55, 1.27, 1.04, 0.85)),
}
# Winter et al., Fig. 12 (author manuscript Fig. A.1, p. 43). The dashed
# SRIM curves in the vector drawing give the complete isotope-specific tracks.
# Each row has consecutive integer-um LET readings starting at zero, followed
# by (distance_um, LET_MeV_um) pairs resolving the last few plotted dashes.
FIG12_WATER_LET = {
    "Zr-100": (
        (6.147, 6.064, 5.972, 5.875, 5.769, 5.657, 5.537, 5.407, 5.268, 5.119, 4.947,
         4.749, 4.518, 4.236, 3.893, 3.521, 3.070, 2.602, 2.161, 1.781, 1.467, 1.232,
         1.044, 0.903, 0.792, 0.680, 0.540, 0.410),
        ((27.72, 0.328), (28, 0.267), (28.26, 0.211), (28.69, 0.052), (28.83, 0)),
    ),
    "Sr-95": (
        (6.430, 6.382, 6.325, 6.256, 6.177, 6.086, 5.984, 5.862, 5.724, 5.561, 5.367,
         5.121, 4.827, 4.464, 4.005, 3.516, 2.966, 2.439, 1.984, 1.607, 1.314, 1.095,
         0.924, 0.783, 0.649, 0.499, 0.374),
        ((26.41, 0.326), (27, 0.202), (27.39, 0.057), (27.54, 0)),
    ),
    "Te-134": (
        (6.573, 6.386, 6.179, 5.943, 5.678, 5.375, 5.007, 4.600, 4.199, 3.737, 3.263,
         2.812, 2.405, 2.055, 1.770, 1.534, 1.342, 1.187, 1.057, 0.945, 0.834, 0.714,
         0.582, 0.473),
        ((23.81, 0.401), (24, 0.366), (24.39, 0.293), (25.64, 0)),
    ),
    "Xe-138": (
        (7.840, 7.507, 7.106, 6.654, 6.142, 5.560, 4.917, 4.348, 3.751, 3.214, 2.753,
         2.368, 2.054, 1.800, 1.581, 1.381, 1.196, 1.011, 0.835, 0.677, 0.546),
        ((20.31, 0.502), (20.84, 0.348), (21, 0.267), (21.28, 0.124), (21.52, 0)),
    ),
}

WATER_RHO = 997.0  # kg/m3
WATER_AREAL = WATER_RHO * 1e-4  # mg/cm2 per um
SRIM_SCALES = (0.927, 1.0, 1.073)
OXIDE_FRACTION = {"fluoride": 270.03 / 308.03, "sulfate": 270.03 / 366.09,
                  "nitrate": 270.03 / 394.04}
# Fig. 13, same vector-axis readout as Fig. 12, 1 mol/L uranyl nitrate.
FIG13_RANGE_UM = {"Zr-100": 27.22, "Sr-95": 25.94, "Te-134": 24.17, "Xe-138": 20.40}
DIAMETERS_UM = (1, 2, 5, 10, 15, 20, 30, 50, 100)
SALT_FRACTIONS = (0.0, 0.26, 0.50, 0.70)


@dataclass(frozen=True)
class IonTrack:
    isotope: str
    e0: float
    residual: PPoly  # MeV versus equivalent path in reference water [um]
    oxide_range: float  # projected group proxy [mg/cm2]
    digitized_area: float  # direct Fig. 12 integral before Eq. 21 normalization [MeV]

    @property
    def range_um(self):
        return self.residual.x[-1]

    def mass_stopping_ratio(self, w_s, srim_scale=1.0, salt="fluoride"):
        """Bragg mixture relative to the nominal reference-water curve at E.

        Give the oxide the same energy dependence as water and scale it to
        its group range. Treat the remaining ligand mass as water-equivalent.
        The SRIM sensitivity varies the water-like component coherently. The
        independently calibrated oxide range stays at its measured value.
        """
        if not 0 <= w_s <= 1 or not isfinite(srim_scale) or srim_scale <= 0:
            raise ValueError("Require a salt mass fraction and positive stopping scale")
        oxide = w_s * OXIDE_FRACTION[salt]
        return (1 - oxide) * srim_scale + oxide * WATER_AREAL * self.range_um / self.oxide_range

    def energy_mev(self, xi_mg_cm2, w_s=0.0, srim_scale=1.0, salt="fluoride"):
        xi = np.asarray(xi_mg_cm2)
        if not np.all(np.isfinite(xi) & (xi >= 0)):
            raise ValueError("Areal thickness must be finite and nonnegative")
        scale = self.mass_stopping_ratio(w_s, srim_scale, salt)
        x = np.minimum(xi * scale / WATER_AREAL, self.range_um)
        return np.where(x < self.range_um, np.maximum(self.residual(x), 0.0), 0.0)

    def water_path_um(self, energy_mev):
        """Consumed reference-water path at the specified energy."""
        if not 0 <= energy_mev <= self.e0:
            raise ValueError("Energy outside the track")
        if energy_mev == 0:
            return self.range_um
        return brentq(lambda x: (self.residual(x) if x < self.range_um else 0.0) - energy_mev,
                      0, self.range_um)

    def mass_stopping(self, energy_mev, w_s=0.0, srim_scale=1.0, salt="fluoride"):
        """Positive mass stopping power [MeV cm2/mg] at fixed energy."""
        x = self.water_path_um(energy_mev)
        ratio = self.mass_stopping_ratio(w_s, srim_scale, salt)
        return max(0.0, -self.residual(x, nu=1)) * ratio / WATER_AREAL

    def vapor_range_um(self, energy_mev, rho_v, srim_scale=1.0):
        """Remaining steam path, assuming water's mass stopping at vapor density."""
        if not isfinite(rho_v) or rho_v <= 0 or not isfinite(srim_scale) or srim_scale <= 0:
            raise ValueError("Require positive vapor density and stopping scale")
        return (self.range_um - self.water_path_um(energy_mev)) * WATER_RHO / (rho_v * srim_scale)


@lru_cache(maxsize=None)
def water_track(isotope):
    mass = int(isotope.split("-")[1])
    e0 = 169.0 * (1 - mass / (236 - 2.43))
    regular, tail = FIG12_WATER_LET[isotope]
    x_tail, let_tail = zip(*tail)
    x = np.r_[np.arange(len(regular)), x_tail]
    let = np.r_[regular, let_tail]
    widths = np.diff(x)
    losses = widths * (let[1:] + let[:-1]) / 2
    area = float(losses.sum())
    let *= e0 / area
    # Backwards integration keeps near-end energies accurate. Piecewise
    # linear LET integrates to quadratic E, with the terminal value zero.
    residual_left = np.cumsum(losses[::-1])[::-1] * (e0 / area)
    residual_left[0] = e0
    coeff = np.vstack([-np.diff(let)/(2*widths), -let[:-1], residual_left])
    return IonTrack(isotope, e0, PPoly(coeff, x, extrapolate=False),
                    9.22 if mass < 120 else 6.67, area)


def station_checks(track):
    """Compare the figure integral with tabulated bubble-formation averages.

    Approximate the successively smaller bubble locations as the midpoints
    of contiguous formation intervals beginning at the site of emission.
    """
    centres, means = STATIONS[track.isotope]
    edges = [0.0]
    for centre in centres:
        edges.append(2*centre - edges[-1])
    calculated = -np.diff(track.residual(edges)) / np.diff(edges)
    return {"midpoints_um": centres, "tabulated_MeV_um": means,
            "reconstructed_interval_means_MeV_um": calculated.round(5).tolist(),
            "rms_difference_MeV_um": float(np.sqrt(np.mean((calculated-means)**2))),
            "energy_beyond_last_interval_MeV": float(track.residual(edges[-1]))}


def single_drop(track, diameter_um, rho_l, w_s=0.0, srim_scale=1.0, salt="fluoride"):
    """Crossing probability and escaped energy/E0 for uniform births in one sphere."""
    if not all(isfinite(x) and x > 0 for x in (diameter_um, rho_l)):
        raise ValueError("Require positive diameter [um] and liquid density [kg/m3]")
    x_d = diameter_um * rho_l / WATER_RHO * track.mass_stopping_ratio(w_s, srim_scale, salt)
    upper = min(1.0, track.range_um / x_d)
    knots = track.residual.x / x_d
    edges = np.r_[knots[knots < upper], upper]
    half = np.diff(edges) / 2
    mid = edges[:-1] + half
    # Three Gauss nodes integrate E(quadratic) times the quadratic exit density
    # exactly on every piece, including a clipped last interval.
    u = mid[:, None] + half[:, None] * np.array([-sqrt(3/5), 0, sqrt(3/5)])
    integrand = 1.5 * (1 - u**2) * track.residual(u * x_d) / track.e0
    return exit_distance_cdf(upper), float(half @ (integrand @ [5/9, 8/9, 5/9]))


@dataclass(frozen=True)
class DropletSpectrum:
    diameter_um: np.ndarray
    number_weights: np.ndarray

    def __post_init__(self):
        d, n = np.asarray(self.diameter_um, dtype=float), np.asarray(self.number_weights, dtype=float)
        if (d.ndim != 1 or d.size == 0 or d.shape != n.shape or
                not np.all(np.isfinite(d) & (d > 0) & np.isfinite(n) & (n >= 0)) or n.sum() <= 0):
            raise ValueError("Require positive diameters and nonnegative number weights")
        object.__setattr__(self, "diameter_um", d)
        object.__setattr__(self, "number_weights", n / n.sum())

    def weights(self, power):
        weights = self.number_weights * self.diameter_um**power
        return weights / weights.sum()

    @property
    def d32_um(self):
        return float(self.weights(2) @ self.diameter_um)

    @classmethod
    def truncated_lognormal(cls, dmax_um, geometric_sd=1.5, nodes=48):
        """Number median of the parent = cutoff/3. Integrate in normal log-size."""
        if not isfinite(dmax_um) or dmax_um <= 0 or not isfinite(geometric_sd) or geometric_sd <= 1:
            raise ValueError("Require positive cutoff and geometric standard deviation > 1")
        zmax = min(10.0, log(3.0) / log(geometric_sd))
        pts, weights = leggauss(nodes)
        z = (pts + 1) * (zmax + 10) / 2 - 10
        return cls(dmax_um / 3 * np.exp(z * log(geometric_sd)), weights * np.exp(-z*z/2))


def mist_deposition(track, spectrum, alpha_l, rho_v, rho_l, w_s, srim_scale=1.0,
                    salt="fluoride", intervals=1024):
    """Return birth escape and net vapor energy fractions in an unbounded mist.

    Vapor gaps are exponential. Encounter diameters are area weighted and
    incident chord CDFs are (s/d)^2. Track every subsequent encounter using
    the renewal equation for the probability of occupying vapor at path x.
    """
    if not 0 <= alpha_l < 1 or not isfinite(rho_v) or rho_v <= 0 or intervals < 2:
        raise ValueError("Require 0 <= liquid volume fraction < 1, positive vapor density and a mesh")
    diameters = spectrum.diameter_um
    volume = spectrum.weights(3)
    birth_escape = float(volume @ [single_drop(track, d, rho_l, w_s, srim_scale, salt)[1]
                                   for d in diameters])
    if alpha_l == 0:  # isolated birth droplet in the infinite-dilution limit
        return birth_escape, birth_escape
    d_equiv = diameters * rho_l / WATER_RHO * track.mass_stopping_ratio(w_s, srim_scale, salt)
    mean_gap = (2/3) * (1 - alpha_l) / alpha_l * spectrum.d32_um
    mean_gap_equiv = mean_gap * rho_v / WATER_RHO * srim_scale
    x = np.linspace(0, track.range_um, intervals + 1)
    u = np.minimum(1.0, x[:, None] / d_equiv)
    birth_cdf = (0.5 * u * (3 - u*u)) @ volume
    chord_survival = (1 - u*u) @ spectrum.weights(2)
    # P_v = F_birth - integral(P_v(t) * S_incident(x-t) dt) / mean_gap.
    # The implicit end weight is on the diagonal. P_v(0) is exactly zero.
    step = x[1] / mean_gap_equiv
    vapor = np.zeros_like(x)
    for i in range(1, x.size):
        history = vapor[1:i] @ chord_survival[i-1:0:-1]
        vapor[i] = (birth_cdf[i] - step * history) / (1 + step/2)
    # Exact energy decrement in each cell; trapezoid the phase occupation.
    lost = -np.diff(track.residual(x))
    net = lost @ ((vapor[1:] + vapor[:-1]) / 2) / track.e0
    return birth_escape, float(net)


def interfacial_conductance(d32_um, alpha_l, rho_v, slip_m_s, viscosity, conductivity, cp_v):
    """Ranz–Marshall area times coefficient [W/m3/K], all properties in SI."""
    if not (0 <= alpha_l <= 1 and isfinite(slip_m_s) and slip_m_s >= 0 and
            all(isfinite(v) and v > 0 for v in (d32_um, rho_v, viscosity, conductivity, cp_v))):
        raise ValueError("Invalid droplet or vapor properties")
    d = d32_um * 1e-6
    re = rho_v * slip_m_s * d / viscosity
    pr = viscosity * cp_v / conductivity
    return (6 * alpha_l / d) * (2 + 0.6 * sqrt(re) * pr**(1/3)) * conductivity / d


def wet_steady(q_w_m3, fraction, conductance, latent, cp_v):
    """Local wet asymptote (superheat [K], evaporation [kg/m3/s]) at fixed p."""
    if (not 0 <= fraction <= 1 or not isfinite(conductance) or conductance < 0 or
            not all(isfinite(v) and v > 0 for v in (q_w_m3, latent, cp_v))):
        raise ValueError("Invalid energy balance inputs")
    a = conductance * latent / (q_w_m3 * cp_v)
    b = 1 - fraction + a
    if b == 0:
        raise ValueError("All-vapor heating with no heat exchange has no wet steady state")
    y = 2 * fraction / (b + hypot(b, 2 * sqrt(a * fraction)))
    return y * latent / cp_v, q_w_m3 / (latent * (1 + y))


def wet_plug_flow(q_w_m3, fraction, conductance, latent, cp_v, liquid_flux, vapor_flux):
    """Axial approach from saturated inlet through dryout with frozen local properties.

    The inlet fluxes are evaporatable water and steam, in kg/m2/s. The
    derivatives of latent and excess enthalpy flux sum to the imposed power.
    Dryout is the first zero of the solvent inventory.
    """
    eq_k, _ = wet_steady(q_w_m3, fraction, conductance, latent, cp_v)
    if not all(isfinite(v) and v > 0 for v in (liquid_flux, vapor_flux)):
        raise ValueError("Both inlet phase mass fluxes must be positive")
    total = liquid_flux + vapor_flux

    def rhs(z, state):
        gv, excess_flux = state
        dt = excess_flux / (gv * cp_v)
        vapor_heat = fraction * q_w_m3 - conductance * dt
        return (q_w_m3 - vapor_heat) / latent, vapor_heat

    def dryout(z, state):
        return total - state[0]

    dryout.terminal = True
    dryout.direction = -1
    # At dryout q*z = initial liquid latent load + exit excess enthalpy flux.
    upper = (liquid_flux * latent + total * cp_v * eq_k) / q_w_m3
    result = solve_ivp(rhs, (0, upper * 1.000001), [vapor_flux, 0.0], method="Radau",
                       events=dryout, rtol=2e-9, atol=1e-11)
    if not result.success or len(result.t_events[0]) != 1:
        raise RuntimeError(f"Wet energy balance failed to locate dryout: {result.message}")
    z = float(result.t_events[0][0])
    dt = float(result.y_events[0][0, 1] / (total * cp_v))
    return {"dryout_m": z, "superheat_at_dryout_K": dt,
            "post_dryout_dh_dz_J_kg_m_at_continuing_q": q_w_m3 / total,
            "energy_residual_W_m2": q_w_m3*z - liquid_flux*latent - total*cp_v*dt}


def mist_results():
    """Reproducible isolated-drop, homogeneous-mist and thermal sensitivity cases."""
    from CoolProp.CoolProp import PropsSI

    tracks = [water_track(s) for s in STATIONS]
    weights = np.array([t.e0 for t in tracks])
    weights /= weights.sum()
    rho_l = 1000.0  # common prescribed density for comparing compositions
    track_rows, isolated = {}, []
    xi = [0, 0.5, 1, 2, 3, 4, 6]
    # Eq. 23 at 25 C, 1000 mol/m3 uranyl nitrate and zero nitric acid.
    nitrate_density = 0.31635*1000 - 0.0035898*25**2 - 0.047023*25 + 1001
    for track in tracks:
        nitrate_ratio = track.mass_stopping_ratio(394.04/nitrate_density, salt="nitrate")
        edges = track.residual.x
        track_rows[track.isotope] = {
            "E0_MeV": track.e0, "water_range_um": track.range_um,
            "water_range_mg_cm2": track.range_um * WATER_AREAL,
            "water_profile_knots_um": edges.tolist(),
            "digitized_integral_before_normalization_MeV": track.digitized_area,
            "water_residual_MeV_at_edges": track.energy_mev(edges * WATER_AREAL).tolist(),
            "table_4_5_check": station_checks(track),
            "nitrate_1M_range_check_um": {
                "figure_13": FIG13_RANGE_UM[track.isotope],
                "oxide_proxy": track.range_um * WATER_RHO / (nitrate_density*nitrate_ratio)},
            "oxide_proxy_range_mg_cm2": track.oxide_range,
            "residual_columns": ["w_s", "SRIM_scale", "E_MeV_at_listed_xi"],
            "residual_rows": [[w, s, track.energy_mev(xi, w, s).round(6).tolist()]
                              for w in SALT_FRACTIONS for s in SRIM_SCALES],
        }

    for w, d, s in product(SALT_FRACTIONS, DIAMETERS_UM, SRIM_SCALES):
        pairs = np.array([single_drop(t, d, rho_l, w, s) for t in tracks])
        isolated.append([w, d, s, *pairs[:, 0].round(7), *pairs[:, 1].round(7),
                         round(float(pairs[:, 0].mean()), 7), round(float(weights @ pairs[:, 1]), 7)])

    mist_rows, thermal, props = [], [], {}
    for p in (40, 100):
        def saturated(key, quality):
            return PropsSI(key, "P", p * 1e5, "Q", quality, "Water")

        rv, cp = saturated("D", 1), saturated("C", 1)
        latent = saturated("H", 1) - saturated("H", 0)
        mu, k = saturated("V", 1), saturated("L", 1)
        props[p] = dict(Tsat_K=saturated("T", 1), rho_v_kg_m3=rv, cp_v_J_kgK=cp,
                        h_fg_J_kg=latent, mu_Pa_s=mu, k_W_mK=k,
                        vapor_range_um_at_E0_and_half_E0={
                            t.isotope: [t.vapor_range_um(t.e0, rv), t.vapor_range_um(t.e0/2, rv)]
                            for t in tracks})
        for sigma in (10, 25, 50):
            dmax = 1e6 * 12 * (sigma / 1000) / (rv * 20**2)
            spectrum = DropletSpectrum.truncated_lognormal(dmax)
            for alpha, w, s in product((0.001, 0.01, 0.1), SALT_FRACTIONS, SRIM_SCALES):
                fractions = np.array([mist_deposition(t, spectrum, alpha, rv, rho_l, w, s)
                                      for t in tracks])
                birth, net = weights @ fractions
                mist_rows.append([p, sigma, alpha, w, s, round(dmax, 6),
                                  round(spectrum.d32_um, 6), round(birth, 7), round(net, 7)])
                if w == 0.26:
                    h = interfacial_conductance(spectrum.d32_um, alpha, rv, 1, mu, k, cp)
                    for q in (1e6, 1e8, 1e9):
                        dt, gamma = wet_steady(q, net, h, latent, cp)
                        thermal.append([p, sigma, alpha, q, net, h, dt, gamma, s])

    # The co-current inlet velocities differ by the 1 m/s heat-transfer slip.
    p, sigma, alpha, q = 100, 25, 0.01, 1e8
    row = next(row for row in thermal if row[:4] == [p, sigma, alpha, q] and row[-1] == 1)
    u_drop, u_steam = 1.0, 2.0
    gl = u_drop * 0.74 * alpha * rho_l
    gv = u_steam * (1-alpha) * props[p]["rho_v_kg_m3"]
    plug = wet_plug_flow(q, row[4], row[5], props[p]["h_fg_J_kg"], props[p]["cp_v_J_kgK"], gl, gv)
    plug.update(p_bar=p, sigma_mN_m=sigma, alpha_l_in=alpha, w_s=0.26,
                solvent_in_kg_m2_s=gl, steam_in_kg_m2_s=gv, q_W_m3=q,
                passive_salt_in_kg_m2_s=u_drop * 0.26 * alpha * rho_l,
                inlet_drop_m_s=u_drop, inlet_steam_m_s=u_steam)

    names = list(STATIONS)
    return {
        "assumptions": {
            "salt": "UO2F2; UO2 range-scaled water shape, ligand water-equivalent",
            "rho_l_kg_m3": rho_l, "reference_water_kg_m3": WATER_RHO,
            "mixture": "equal counts of the four representatives; energy weighted for deposited power",
            "SRIM_water_stopping_sensitivity_scales": SRIM_SCALES,
            "mass_range_source": "Saeki & Ishimori (1972), Zr-95 and Ba-140 projected ranges",
            "water_LET_source": "Winter et al. (2020), Fig. 12 and Tables 4 and 5; doi:10.1016/j.anucene.2020.107379",
            "mist": "independent exponential vapor gaps, area-weighted incident spheres, no wall leakage",
            "breakup_We": 12, "breakup_slip_m_s": 20, "thermal_slip_m_s": 1,
            "number_lognormal_parent_median_over_dmax": 1/3, "geometric_sd": 1.5,
        },
        "residual_xi_mg_cm2": xi, "tracks": track_rows,
        "single_drop": {"columns": ["w_s", "d_um", "SRIM_scale",
                                    *["P_cross_" + n for n in names], *["f_esc_" + n for n in names],
                                    "P_cross_mean", "f_esc_energy_weighted"], "rows": isolated},
        "saturated_steam_by_bar": props,
        "mist_transport": {"columns": ["p_bar", "sigma_mN_m", "alpha_l", "w_s", "SRIM_scale",
                                       "d_max_um", "d32_um", "f_birth_escape", "f_vap_net"],
                           "rows": mist_rows},
        "wet_balance": {"w_s": 0.26, "columns": ["p_bar", "sigma_mN_m", "alpha_l", "q_W_m3",
                        "f_vap_net", "a_h_W_m3K", "superheat_K", "evap_kg_m3_s", "SRIM_scale"], "rows": thermal},
        "frozen_plug_flow_example": plug,
    }
