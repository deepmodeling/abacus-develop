"""Analytic checks of the radial fields consumed by the LCAO correction."""

import unittest

import numpy as np

from prepare_dataset import core_tau_profile, radial_density_fields, radial_quadrature, radial_wave_fields


class RadialFieldsTest(unittest.TestCase):
    def test_single_orbital_core_kinetic_density(self):
        radius = np.linspace(1e-6, 8, 20001)
        density = np.exp(-radius**2)
        tau = 0.5 * radius**2 * density
        noisy_tau = tau * (1 + 3e-8 * np.cos(21 * radius))
        grid, profile = core_tau_profile(radius, density, density, noisy_tau, 0.5)
        expected = 0.5 * grid**2 * np.exp(-grid**2)
        np.testing.assert_allclose(profile, expected, rtol=3e-7, atol=1e-10)

    def test_partial_wave_gradient_and_laplacian(self):
        r = np.geomspace(1e-5, 4, 2500)
        points = np.geomspace(0.008, 2.6, 43)
        alpha = 0.81
        for ell in (0, 1, 2, 3):
            u = r**(ell+1)*np.exp(-alpha*r)
            value = points**ell*np.exp(-alpha*points)
            expected = np.column_stack((value, (ell/points-alpha)*value,
                                        (alpha**2-2*(ell+1)*alpha/points)*value))
            np.testing.assert_allclose(radial_wave_fields(r, u, ell, points), expected, rtol=7e-6, atol=1e-8)

    def test_core_density_gradient_and_laplacian(self):
        r = np.geomspace(1e-5, 4, 2500)
        points = np.geomspace(0.008, 2.6, 43)
        n = np.exp(-r)
        value = np.exp(-points)
        expected = np.column_stack((value, -value, (1-2/points)*value, value/8))
        np.testing.assert_allclose(radial_density_fields(r, n, n/8, points), expected, rtol=2e-5, atol=1e-8)

    def test_sphere_volume(self):
        radius = 2.5
        quadrature = radial_quadrature(1e-5, (1.2, 2.0, radius), 24)
        np.testing.assert_allclose(quadrature[:, 1].sum(), radius**3/3, rtol=1e-12)


if __name__ == "__main__":
    unittest.main()
