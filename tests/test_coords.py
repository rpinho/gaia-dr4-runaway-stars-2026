"""Unit tests for coordinate transforms, Milky Way potential, MC unbound probability, and backward orbits."""

import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from coords import (
    A_G,
    DEFAULT_MW_POTENTIAL,
    R_SUN_KPC,
    V_SUN_GC,
    Z_SUN_KPC,
    icrs_to_galactocentric,
    integrate_backward_orbit,
    monte_carlo_unbound,
)


def test_rotation_matrix_orthonormal():
    eye = A_G @ A_G.T
    assert np.allclose(eye, np.eye(3), atol=1e-12)
    assert np.isclose(np.linalg.det(A_G), 1.0, atol=1e-12)


def test_sun_and_gc_mapping():
    # Sun at dist=0, v=0
    pos, vel = icrs_to_galactocentric(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert np.allclose(pos, [-R_SUN_KPC, 0.0, Z_SUN_KPC], atol=1e-6)
    assert np.allclose(vel, V_SUN_GC, atol=1e-6)

    # Sgr A* at dist=8.122 kpc maps within 15 pc of (0,0,0)
    pos_gc, _ = icrs_to_galactocentric(266.41683, -29.00781, R_SUN_KPC, 0.0, 0.0, 0.0)
    assert np.linalg.norm(pos_gc) < 0.02


def test_milky_way_potential_properties():
    vc = DEFAULT_MW_POTENTIAL.v_circ(R_SUN_KPC)
    vesc = DEFAULT_MW_POTENTIAL.v_esc(R_SUN_KPC, 0.0, 0.0)
    assert 220.0 <= vc <= 240.0
    assert 520.0 <= vesc <= 580.0

    # Escape velocity decreases monotonically with radius
    r_vals = np.array([2.0, 8.122, 20.0, 50.0, 100.0])
    vesc_vals = DEFAULT_MW_POTENTIAL.v_esc(r_vals, np.zeros_like(r_vals), np.zeros_like(r_vals))
    assert np.all(np.diff(vesc_vals) < 0)


def test_acceleration_matches_numerical_gradient():
    x, y, z = 4.2, -3.1, 1.5
    eps = 1e-5
    ax, ay, az = DEFAULT_MW_POTENTIAL.acceleration(x, y, z)
    dphidx = (DEFAULT_MW_POTENTIAL.potential(x + eps, y, z) - DEFAULT_MW_POTENTIAL.potential(x - eps, y, z)) / (2 * eps)
    dphidy = (DEFAULT_MW_POTENTIAL.potential(x, y + eps, z) - DEFAULT_MW_POTENTIAL.potential(x, y - eps, z)) / (2 * eps)
    dphidz = (DEFAULT_MW_POTENTIAL.potential(x, y, z + eps) - DEFAULT_MW_POTENTIAL.potential(x, y, z - eps)) / (2 * eps)
    assert np.isclose(ax, -dphidx, rtol=1e-5)
    assert np.isclose(ay, -dphidy, rtol=1e-5)
    assert np.isclose(az, -dphidz, rtol=1e-5)


def test_backward_orbit_energy_conservation_and_gc_origin():
    # Launch a star radially outward from (0, 0, 0) at 1200 km/s; after 5 Myr it is ~6 kpc away
    # Integrating backward should recover d_min_gc < 0.1 kpc
    pos = np.array([3.0, 4.0, 2.0])
    vel = pos / np.linalg.norm(pos) * 1200.0
    orb = integrate_backward_orbit(pos, vel, t_back_myr=20.0, n_steps=400)
    assert orb["d_min_gc_kpc"] < 0.1
    assert "Galactic Center" in orb["origin"]

    # Check specific mechanical energy conservation along integrated orbit
    p = orb["pos_kpc"]
    v = orb["vel_kms"]
    phi = DEFAULT_MW_POTENTIAL.potential(p[:, 0], p[:, 1], p[:, 2])
    energy = 0.5 * np.sum(v ** 2, axis=1) + phi
    assert np.max(np.abs(energy - energy[0])) / np.abs(energy[0]) < 1e-5


def test_monte_carlo_unbound_clear_cases():
    # Clearly unbound star: RV = +900 km/s, plx = 1.0 +/- 0.05 mas
    fast_row = {
        "ra": 200.0, "dec": 30.0, "ra_error": 0.02, "dec_error": 0.02,
        "parallax": 1.0, "parallax_error": 0.05,
        "pmra": 0.0, "pmra_error": 0.05, "pmdec": 0.0, "pmdec_error": 0.05,
        "radial_velocity": 900.0, "radial_velocity_error": 2.0,
    }
    mc_fast = monte_carlo_unbound(fast_row, n_draws=500, seed=1)
    assert mc_fast["p_unbound"] > 0.99

    # Clearly bound star: RV = 0, pm = 0, plx = 1.0 mas
    slow_row = dict(fast_row, radial_velocity=0.0)
    mc_slow = monte_carlo_unbound(slow_row, n_draws=500, seed=1)
    assert mc_slow["p_unbound"] == 0.0
