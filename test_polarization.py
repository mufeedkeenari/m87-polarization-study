"""Independent image-plane checks for the ring and cross-hand conventions."""

import unittest

import numpy as np

from polarization import (
    DIAMETER_UAS, MODES, RING_SIGMA_UAS, STATIONS, UAS_RAD_TIMES_GIGA,
    design, intensity_visibility, ring_modes,
)


def fourier_on_ring(u, v, samples):
    """Average the sampled azimuthal sky against the positive Fourier kernel."""
    phi = np.linspace(0, 2 * np.pi, len(samples), endpoint=False)
    phase = (u[:, None] * np.sin(phi) + v[:, None] * np.cos(phi))
    phase *= np.pi * UAS_RAD_TIMES_GIGA * DIAMETER_UAS
    response = np.exp(1j * phase) @ samples / len(samples)
    blur = np.exp(-0.5 * (2 * np.pi * UAS_RAD_TIMES_GIGA * RING_SIGMA_UAS * np.hypot(u, v))**2)
    return response * blur.reshape((len(u),) + (1,) * (samples.ndim - 1))


class FourierConventionTests(unittest.TestCase):
    def test_ring_modes_match_direct_quadrature(self):
        u = np.array([-5.1, 1.7, 4.3, 0.0])
        v = np.array([0.9, -3.2, 2.0, 0.0])
        phi = np.linspace(0, 2 * np.pi, 512, endpoint=False)
        expected = fourier_on_ring(u, v, np.exp(1j * phi[:, None] * MODES))
        np.testing.assert_allclose(ring_modes(u, v), expected, atol=2e-14, rtol=0)

    def test_both_circular_cross_hands_and_leakage(self):
        # Physically real Q and U give P=Q+iU in RL and conjugate(P) in LR
        # before the Fourier transform. That conjugation reverses the baseline.
        u, v = np.array([0.9, -2.1]), np.array([1.2, 0.7])
        a, b, band = np.array([0, 4]), np.array([3, 6]), np.array([0, 1])
        fa, fb = np.exp(1j * np.array([[0.2, -0.7], [-0.5, 1.9]]))
        beta = np.arange(1, 8) * (0.004 + 0.007j)
        phi = np.linspace(0, 2 * np.pi, 512, endpoint=False)
        sky = np.exp(1j * phi[:, None] * MODES) @ beta
        rng = np.random.default_rng(167)
        shape = (2, 2, len(STATIONS))
        d = 0.02 * (rng.normal(size=shape) + 1j * rng.normal(size=shape))
        intensity = intensity_visibility(u, v)
        # d[:,1] contains the conjugated left-hand leakage by convention.
        rl = fourier_on_ring(u, v, sky) + intensity * (d[band, 0, a] * fa + d[band, 1, b] * fb)
        lr = fourier_on_ring(u, v, sky.conj()) + intensity * (d[band, 1, a] * fa + d[band, 0, b] * fb).conj()
        data = {
            "u_gl": u, "v_gl": v, "a": a, "b": b, "band": band, "feed_a": fa, "feed_b": fb,
            "visibility": np.column_stack((intensity, intensity, rl, lr)),
            "weight": np.full((2, 4), 1e6),
        }
        matrix, observed = design(data)
        self.assertEqual(len(observed), 4)
        np.testing.assert_allclose(matrix @ np.r_[beta, d.ravel()], observed, atol=2e-12, rtol=0)


if __name__ == "__main__":
    unittest.main()
