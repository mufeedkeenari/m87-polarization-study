"""Fit a first-order polarimetric ring to April 11, 2017 M87* visibilities."""

from dataclasses import dataclass

import numpy as np
from scipy.special import jv


BANDS = ("hi", "lo")
STATIONS = ("AA", "AP", "AZ", "JC", "LM", "PV", "SM", "SR")
MODES = np.arange(-3, 4)
UAS_RAD_TIMES_GIGA = np.pi * 1e9 / 648_000_000_000
RING_SIGMA_UAS = 4.5

# Shared diameter and April 11 crescent from the earlier Stokes I closure fit.
DIAMETER_UAS = 39.555413446885396
RADIUS_RATIO = 0.25521463074329354
OFFSET_FRACTION = 0.3201033622963092
GRADIENT = 0.7184114665298781
POSITION_ANGLE_DEG = 192.30102868365384


def intensity_visibility(u, v):
    """Normalized Fourier transform of the fixed April 11 crescent at nonzero baselines."""
    radius = DIAMETER_UAS / (1 + RADIUS_RATIO)
    rho = np.hypot(u, v)
    k = 2 * np.pi * UAS_RAD_TIMES_GIGA * radius * rho
    angle = np.deg2rad(POSITION_ANGLE_DEG)
    direction = (u * np.sin(angle) + v * np.cos(angle)) / rho
    displacement = -OFFSET_FRACTION * (1 - RADIUS_RATIO)
    inner_mean = 1 + GRADIENT * displacement

    def disk(argument, mean, gradient):
        return 2 * (mean * jv(1, argument) + 1j * direction * gradient * jv(2, argument)) / argument

    outer = disk(k, 1, GRADIENT)
    inner = disk(k * RADIUS_RATIO, inner_mean, GRADIENT * RADIUS_RATIO)
    inner_phase = np.exp(1j * k * displacement * direction)
    return (outer - RADIUS_RATIO**2 * inner * inner_phase) / (1 - RADIUS_RATIO**2 * inner_mean)


def ring_modes(u, v):
    """Fourier responses to exp(i m phi) with position angle east of north."""
    k = 2 * np.pi * UAS_RAD_TIMES_GIGA * np.hypot(u, v)
    theta = np.arctan2(u, v)
    phase = np.exp(1j * theta[:, None] * MODES)
    blur = np.exp(-0.5 * (k * RING_SIGMA_UAS)**2)
    return (1j**MODES) * jv(MODES, (0.5 * DIAMETER_UAS * k)[:, None]) * phase * blur[:, None]


def design(data):
    """Return the complex design matrix and observations in weighted units.

    The first seven columns describe the sky. Each band then has one column
    per station for D_R followed by one per station for conjugate(D_L).
    Conjugating LR puts both cross hands into the same sky-coefficient basis.
    """
    observed, weights = data["visibility"], data["weight"]
    select = (np.hypot(data["u_gl"], data["v_gl"]) > 0.6) & (data["a"] != data["b"])
    select &= np.all(np.isfinite(observed[:, :2]) & np.isfinite(weights[:, :2])
                     & (weights[:, :2] > 0), axis=1)
    if "day" in data:
        select &= data["day"] == 11
    indices = np.flatnonzero(select)
    u, v = data["u_gl"][indices], data["v_gl"][indices]
    model_i = intensity_visibility(u, v)
    measured_i = observed[indices, :2].mean(axis=1)
    sigma_i = 0.5 * np.sqrt((1 / weights[indices, :2]).sum(axis=1))
    good = (abs(measured_i) >= 7 * sigma_i) & (abs(model_i) >= 0.04)
    cross_vis = observed[indices, 2:]
    cross_w = weights[indices, 2:]
    rows, hands = np.nonzero(good[:, None] & np.isfinite(cross_vis)
                             & np.isfinite(cross_w) & (cross_w > 0))
    if not len(rows):
        raise ValueError("No cross-hand measurements survive the visibility cuts.")
    input_rows = indices[rows]
    lr = hands == 1
    scale = np.where(lr, measured_i[rows].conj(), measured_i[rows])
    fixed_i = np.where(lr, model_i[rows].conj(), model_i[rows])
    # Reversing a baseline rotates it through pi: the m-th mode picks up (-1)^m.
    modes = ring_modes(u, v)[rows] * np.where(lr[:, None], 1 - 2 * (MODES % 2), 1)
    n_modes, n_stations = len(MODES), len(STATIONS)
    band = data["band"][input_rows].astype(int)
    a, b = (data[key][input_rows].astype(int) for key in ("a", "b"))
    if (np.any((band < 0) | (band >= len(BANDS))) or np.any((a < 0) | (a >= n_stations))
            or np.any((b < 0) | (b >= n_stations))):
        raise ValueError("Unrecognized station or band index.")
    matrix = np.zeros((len(rows), n_modes + len(BANDS) * 2 * n_stations), complex)
    matrix[:, :n_modes] = modes * (scale / fixed_i)[:, None]
    start = n_modes + band * 2 * n_stations
    i = np.arange(len(rows))
    matrix[i, start + a + lr * n_stations] = scale * data["feed_a"][input_rows]
    matrix[i, start + b + (~lr) * n_stations] = scale * data["feed_b"][input_rows]
    y = cross_vis[rows, hands]
    y = np.where(lr, y.conj(), y)
    sigma = np.sqrt(1 / cross_w[rows, hands] + (0.02 * abs(scale))**2 + (0.12 * sigma_i[rows])**2)
    return matrix / sigma[:, None], y / sigma


@dataclass
class PolarizationFit:
    coefficients: np.ndarray
    leakage: np.ndarray
    weighted_rms: float
    n_crosshands: int
    rank: int
    n_parameters: int

    @property
    def beta2(self):
        return complex(self.coefficients[MODES.tolist().index(2)])


def fit_polarization(data, *, include_leakage=True, include_spin_two=True):
    """Simultaneously estimate sky modes and first-order station leakage."""
    matrix, observed = design(data)
    active = np.any(matrix != 0, axis=0)
    if not include_leakage:
        active[len(MODES):] = False
    if not include_spin_two:
        active[MODES.tolist().index(2)] = False
    values, _, rank, _ = np.linalg.lstsq(matrix[:, active], observed, rcond=1e-10)
    coefficients = np.zeros(matrix.shape[1], complex)
    coefficients[active] = values
    residual = matrix @ coefficients - observed
    return PolarizationFit(
        coefficients[:len(MODES)], coefficients[len(MODES):].reshape(len(BANDS), 2, len(STATIONS)),
        float(np.sqrt(np.mean(abs(residual)**2))), len(observed), int(rank), int(active.sum()),
    )


def evaluate_fit(data, fit):
    """Complex weighted RMS with the supplied sky and station terms fixed."""
    matrix, observed = design(data)
    coefficients = np.concatenate((fit.coefficients, fit.leakage.ravel()))
    return float(np.sqrt(np.mean(abs(matrix @ coefficients - observed)**2)))


def evaluate_sky(data, fit):
    """Score a fixed sky on another calibration, fitting its station terms."""
    matrix, observed = design(data)
    after_sky = observed - matrix[:, :len(MODES)] @ fit.coefficients
    station_terms = matrix[:, len(MODES):]
    station_terms = station_terms[:, np.any(station_terms != 0, axis=0)]
    leakage, *_ = np.linalg.lstsq(station_terms, after_sky, rcond=1e-10)
    residual = after_sky - station_terms @ leakage
    return float(np.sqrt(np.mean(abs(residual)**2)))
