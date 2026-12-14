"""Checks of the closed-form solutions used as references in the tutorials
(bwtutorials.solutions): limits, symmetries and consistency between the
functions, independent of BigWham."""
import numpy as np
import pytest

from bwtutorials.solutions import griffith_crack as griffith
from bwtutorials.solutions import penny_shaped_crack_uniform as penny
from bwtutorials.solutions import penny_shaped_crack_non_uniform as penny_nu

G, NU, SIG = 1.3, 0.27, 0.8


# --- Griffith crack (plane strain), crack |x1| < a under remote tension ---

def test_griffith_opening_at_center():
    a = 1.7
    w0 = griffith.width_griffith(np.array([0.0]), a=a, sig=SIG, G=G, nu=NU)[0]
    assert w0 == pytest.approx(2 * (1 - NU) * SIG * a / G, rel=1e-14)


def test_griffith_displacement_jump_equals_opening():
    x = np.array([-0.7, 0.1, 0.55])
    up = np.asarray(griffith.displacement_griffith(x + 1e-12j, sig=SIG, G=G, nu=NU))
    dn = np.asarray(griffith.displacement_griffith(x - 1e-12j, sig=SIG, G=G, nu=NU))
    jump = (up - dn).reshape(2, -1)
    assert np.allclose(jump[0], 0.0, atol=1e-10)
    assert np.allclose(jump[1], griffith.width_griffith(x, sig=SIG, G=G, nu=NU), rtol=1e-8)


def test_griffith_induced_stress_cancels_remote_load_on_faces_and_vanishes_far():
    on_face = griffith.stress_griffith(np.array([0.3 + 1e-8j]), sig=SIG, nu=NU)
    assert on_face[1][0] == pytest.approx(-SIG, rel=1e-10)      # sigma_22 = -sigma on the faces
    assert on_face[2][0] == pytest.approx(0.0, abs=1e-10)       # no shear
    far = griffith.stress_griffith(np.array([0.3 + 1e4j]), sig=SIG, nu=NU)
    assert max(abs(c[0]) for c in far) < 1e-7


# --- Penny-shaped crack, radius R, uniform pressure / remote tension ---

def test_penny_opening_at_center():
    R = 2.0
    w0 = penny.width(np.array([0.0]), R=R, sig=SIG, G=G, nu=NU)[0]
    assert w0 == pytest.approx(4 * (1 - NU) * SIG * R / (np.pi * G), rel=1e-14)


def test_penny_displacement_jump_equals_opening():
    x, y = np.array([0.3, -0.5]), np.array([0.2, 0.4])
    up = np.asarray(penny.displacement_tensile_penny_shaped(x, y, 1e-10 + 0 * x, sig=SIG, nu=NU, G=G))
    dn = np.asarray(penny.displacement_tensile_penny_shaped(x, y, -1e-10 + 0 * x, sig=SIG, nu=NU, G=G))
    jump = up - dn
    assert np.allclose(jump[:2], 0.0, atol=1e-8)
    assert np.allclose(jump[2], penny.width(np.hypot(x, y), sig=SIG, G=G, nu=NU), rtol=1e-6)


def test_penny_induced_stress_cancels_remote_load_on_faces():
    s = penny.stresses_tensile_penny_shaped(np.array([0.2]), np.array([0.1]), np.array([1e-5]), sig=SIG, G=G, nu=NU)
    assert s[2][0] == pytest.approx(-SIG, rel=1e-6)   # sigma_zz


# --- Penny-shaped crack, non-uniform loads (axisymmetric notebooks) ---

def test_uniform_load_functions_agree():
    r = np.linspace(0.0, 0.99, 50)
    assert np.allclose(penny_nu.width_uniform(r, R=1, sig=SIG, G=G, nu=NU),
                       penny.width(r, R=1, sig=SIG, G=G, nu=NU), rtol=1e-14)


@pytest.mark.parametrize("R", [1.0, 2.5])
def test_finite_region_tends_to_uniform_load(R):
    r = np.linspace(0.0, 0.999 * R, 200)
    w = penny_nu.width_finite_region(r, R=R, R_w=R * (1 - 1e-12), sig=SIG, G=G, nu=NU)
    assert np.allclose(w, penny_nu.width_uniform(r, R=R, sig=SIG, G=G, nu=NU), rtol=1e-9, atol=1e-12)


def test_finite_region_is_finite_and_continuous_at_its_edge():
    r = np.array([0.5 - 1e-9, 0.5, 0.5 + 1e-9])
    w = penny_nu.width_finite_region(r, R=1, R_w=0.5, sig=SIG, G=G, nu=NU)
    assert np.all(np.isfinite(w))
    assert np.ptp(w) < 1e-6 * w[1]


def test_finite_region_scales_with_crack_radius():
    r = np.linspace(0.01, 1.9, 100)
    w2 = penny_nu.width_finite_region(r, R=2, R_w=0.6, sig=SIG, G=G, nu=NU)
    w1 = penny_nu.width_finite_region(r / 2, R=1, R_w=0.3, sig=SIG, G=G, nu=NU)
    assert np.allclose(w2, 2 * w1, rtol=1e-12)


def test_small_loaded_region_tends_to_point_load():
    """A pressure P / (pi a_w^2) on r < a_w gives the point-load opening for r >> a_w."""
    P, r = 1.0, np.linspace(0.2, 0.9, 30)
    w_pt = penny_nu.width_ptload(r, R=1, P=P, G=G, nu=NU)
    errors = []
    for a_w in [0.02, 0.01]:
        w = penny_nu.width_finite_region(r, R=1, R_w=a_w, sig=P / (np.pi * a_w**2), G=G, nu=NU)
        errors.append(np.max(np.abs(w - w_pt) / w_pt))
    assert errors[1] < errors[0] < 1e-2
    assert errors[0] / errors[1] == pytest.approx(4.0, rel=0.1)   # error ~ a_w^2
