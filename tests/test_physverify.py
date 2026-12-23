"""Physics checks of pyraytrace against formulas, not against stored pyraytrace output.

* Snell's law: the angles come from cross products, and all three vectors are in one plane.
* Reversibility: a ray sent backward returns along the same path.
* Prism: the smallest deviation of a prism is 2 arcsin(n sin(A/2)) - A.
* Lenses: exact rays approach the paraxial focus as h^2, which is the order of spherical aberration.
* Lens and mirror equations: paraxial rays from one point meet at the image.
"""

import numpy as np
import pytest

from pyraytrace import pyparaxial
from pyraytrace.pyraytrace import Lens, Plane, Prism, Ray, Sphere, ThinLens, refract

physverify = pytest.importorskip("physverify")

HEIGHTS = np.array([0.4, 0.2, 0.1, 0.05])


def directions(count):
    """Return random unit vectors, the same every time."""
    vectors = np.random.default_rng(1).normal(size=(count, 3))
    return vectors / np.linalg.norm(vectors, axis=1)[:, None]


@pytest.mark.parametrize(("n_1", "n_2"), [(1, 1.5), (1.5, 1), (1.33, 1.7)])
def test_snell(n_1, n_2):
    """Snell's law is n1 sin(a1) = n2 sin(a2), or the ray is reflected."""
    reflected = 0
    for incident, normal in zip(directions(200), directions(400)[200:]):
        out = refract(incident, normal, n_1, n_2)
        side = np.cross(incident, normal)
        assert np.linalg.norm(out) == pytest.approx(1)
        if n_1 * np.linalg.norm(side) > n_2:
            reflected += 1
            assert np.allclose(np.cross(out, normal), side)
            assert np.dot(out, normal) == pytest.approx(-np.dot(incident, normal))
        else:
            assert np.allclose(n_2 * np.cross(out, normal), n_1 * side)
            assert np.dot(out, normal) * np.dot(incident, normal) > 0
            assert np.allclose(refract(-out, normal, n_2, n_1), -incident)
    assert (reflected > 0) == (n_1 > n_2)


def deviation(prism, angle):
    """Return the angle between a ray before and after a prism."""
    start = np.array([0, np.sin(angle), np.cos(angle)])
    ray = Ray(np.array([0, 0.5, 0]) - 5 * start, start)
    for outside in (True, False):
        ray.move(prism.distance(ray))
        ray.uvw = prism.refract(ray, outside)
    assert prism.distance(ray) == np.inf
    return np.arccos(np.dot(start, ray.uvw))


def test_minimum_deviation():
    """The deviation of a prism has a minimum that depends only on its index and apex angle."""
    apex, n = np.radians(40), 1.5
    c, s = np.cos(apex / 2), np.sin(apex / 2)
    # the apex is at y=1.5, and light goes toward +z
    prism = Prism(Plane((0, 1.5, 0), (0, s, -c)), Plane((0, 1.5, 0), (0, s, c)), Plane((0, -2, 0), (0, -1, 0)), n)
    smallest = min(deviation(prism, angle) for angle in np.radians(np.linspace(-5, 35, 4001)))
    assert smallest == pytest.approx(2 * np.arcsin(n * np.sin(apex / 2)) - apex, abs=1e-7)


def crossing(ray):
    """Return where a ray crosses the axis."""
    return ray.xyz[2] - ray.xyz[1] * ray.uvw[2] / ray.uvw[1]


def test_ball_lens():
    """The focal length of a ball lens is n R / (2 (n-1)) from its center."""
    n, radius = 1.5, 10
    errors = []
    for h in HEIGHTS * radius:
        ray = Ray((0, h, -20), (0, 0, 1))
        ball = Sphere((0, 0, 0), radius, n)
        for outside in (True, False):
            ray.move(ball.distance(ray))
            ray.uvw = ball.refract(ray, outside)
        errors.append(abs(crossing(ray) - n * radius / (2 * (n - 1))))
    result = physverify.check_order(HEIGHTS, errors, expected=2, tol=0.1)
    assert result.status == "PASS", result.message


def test_thick_lens():
    """The back focal length follows the lensmaker's equation for a thick lens."""
    n, r_1, r_2, t = 1.6, 40, 60, 8
    lens = Lens(Sphere((0, 0, r_1), r_1), Sphere((0, 0, t - r_2), r_2), n, t)
    power = (n - 1) * (1 / r_1 + 1 / r_2 - (n - 1) * t / (n * r_1 * r_2))
    focus = t + (1 - (n - 1) * t / (n * r_1)) / power
    errors = []
    for h in HEIGHTS * 20:
        ray = Ray((0, h, -20), (0, 0, 1))
        for surface in (1, 2):
            ray.move(lens.distance(ray, surface))
            ray.uvw = lens.refract(ray, surface)
        errors.append(abs(crossing(ray) - focus))
    result = physverify.check_order(HEIGHTS, errors, expected=2, tol=0.1)
    assert result.status == "PASS", result.message


@pytest.mark.parametrize(("f", "distance"), [(10, 30), (10, 5), (-10, 20)])
def test_thin_lens_image(f, distance):
    """All rays from a point meet at the image, real or virtual, with magnification -s'/s."""
    image = 1 / (1 / f - 1 / distance)
    lens = ThinLens(f, 0)
    source = np.array([1, 2, -distance])
    for x, y in [(0, 0), (3, -1), (-2, 4)]:
        toward = np.array([x, y, 0]) - source
        ray = Ray(source, toward / np.linalg.norm(toward))
        ray.move(lens.distance(ray))
        ray.uvw = lens.refract(ray)
        ray.move(image / ray.uvw[2])
        assert np.allclose(ray.xyz, [-image / distance, -2 * image / distance, image])


@pytest.mark.parametrize(
    ("element", "f"), [(pyparaxial.ThinLens(z=30, f=10), 10), (pyparaxial.Mirror(z=30, R=-20), 10)]
)
def test_paraxial_image(element, f, monkeypatch):
    """The focal length of a concave mirror is half of its radius."""
    ends = []
    monkeypatch.setattr(pyparaxial.plt, "plot", lambda z, y, **_: ends.append(y[1]))
    system = pyparaxial.ParaxialSystem()
    image = 1 / (1 / f - 1 / 30)
    for part in (pyparaxial.Object(z=0), element, pyparaxial.Plane(z=30 + image)):
        system.append(part)
    ray = pyparaxial.Ray()
    for y in (-3, 0, 5):
        ray.aim(z0=0, y0=2, z1=30, y1=y)
        system.draw_ray_through_system(ray)
        assert ends[-1] == pytest.approx(-2 * image / 30)
