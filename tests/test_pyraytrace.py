"""Tests of exact rays in three dimensions."""

import numpy as np
import pytest

import pyraytrace.pyraytrace as geom


@pytest.fixture(name="plots")
def _plots(monkeypatch):
    """Return a list that collects everything drawn."""
    calls = []
    monkeypatch.setattr(geom.plt, "plot", lambda *args, **kwargs: calls.append(args))
    return calls


@pytest.fixture(name="prism")
def _prism():
    """Return a right triangle with corners at (y, z) = (0, 0), (0, 2), and (2, 0)."""
    s = np.sqrt(0.5)
    return geom.Prism(
        geom.Plane((0, 0, 0), (0, 0, -1)), geom.Plane((0, 0, 0), (0, -1, 0)), geom.Plane((0, 2, 0), (0, s, s)), n=1.5
    )


def test_plane_distance():
    """The distance is a multiple of the direction, and infinite for a parallel ray."""
    plane = geom.Plane(xyz=(0, 0, 5), uvw=(0, 0, 1))
    assert plane.distance(geom.Ray((0, 0, 0), (0, 0, 2))) == pytest.approx(2.5)
    assert plane.distance(geom.Ray((0, 0, 0), (1, 0, 0))) == np.inf


def test_is_in_plane():
    """Small errors are ignored."""
    plane = geom.Plane(xyz=(0, 0, 1), uvw=(0, 0, 1))
    assert plane.is_in_plane(np.array([2, -3, 1 + 1e-7]))
    assert not plane.is_in_plane(np.array([0, 0, 1 + 1e-4]))


@pytest.mark.parametrize(
    ("xyz", "uvw", "window", "z", "y"),
    [
        ((0, 0, 3), (0, 0, 1), {"ymax": 12}, [3, 3], [0, 12]),
        ((0, 0, 2), (0, 1, 1), {"ymax": 2}, [2, 0], [0, 2]),
        ((0, 0, 2), (0, 1, 1), {"ymax": 2, "zmin": 0.5, "zmax": 1}, [1, 0.5], [1, 1.5]),
        ((0, 1, 0), (0, 1, 0), {"ymax": 3}, [0, 1], [1, 1]),
        ((0, 1, 0), (0, 1, 0), {"ymax": 3, "zmin": -2, "zmax": 2}, [-2, 2], [1, 1]),
    ],
)
def test_plane_draw(plots, xyz, uvw, window, z, y):
    """The line is cut off at the edges of the window without changing its angle."""
    geom.Plane(xyz, uvw).draw_zy(**window)
    assert np.allclose(plots[0][0], z)
    assert np.allclose(plots[0][1], y)


@pytest.mark.parametrize(
    ("xyz", "uvw", "window"),
    [
        ((0, 0, 3), (0, 0, 1), {"zmax": 2}),
        ((0, 0, 9), (0, 1, 1), {"zmax": 2}),
        ((0, 5, 0), (0, 1, 0), {}),
        ((1, 0, 0), (1, 0, 0), {}),
    ],
)
def test_plane_outside_window(plots, xyz, uvw, window):
    """Nothing is drawn."""
    geom.Plane(xyz, uvw).draw_zy(**window)
    assert not plots


def test_ray_reflect_and_move(plots):
    """The ray is drawn only when asked for."""
    ray = geom.Ray(xyz=(0, 0, 0), uvw=(0, 1, -1))
    ray.reflect_from_plane(geom.Plane(xyz=(0, 0, 0), uvw=(0, 0, 1)))
    assert np.allclose(ray.uvw, [0, 1, 1])
    ray.move(1)
    assert not plots
    ray.move(2, draw_zy=True)
    assert np.allclose(ray.xyz, [0, 3, 3])
    assert plots == [([1, 3], [1, 3], "b")]


@pytest.mark.parametrize("sign", [1, -1])
def test_refract(sign):
    """The direction of the normal does not matter, and it does not change."""
    normal = np.array([0.0, 0.0, sign])
    out = geom.refract(np.array([0, 0.5, np.sqrt(0.75)]), normal, 1, 1.5)
    assert np.allclose(out, [0, 1 / 3, np.sqrt(8) / 3])
    assert np.array_equal(normal, [0, 0, sign])


def test_total_internal_reflection():
    """The ray is reflected beyond the critical angle."""
    out = geom.refract(np.array([0, 0.8, 0.6]), np.array([0, 0, 1]), 1.5, 1)
    assert np.allclose(out, [0, 0.8, -0.6])


def test_sphere_distance():
    """The nearest surface in front of the ray is used."""
    sphere = geom.Sphere(xyz=(0, 0, 5), R=2)
    assert sphere.distance(geom.Ray((0, 0, 0), (0, 0, 1))) == pytest.approx(3)
    assert sphere.distance(geom.Ray((0, 0, 5), (0, 0, 1))) == pytest.approx(2)
    assert sphere.distance(geom.Ray((0, 0, 10), (0, 0, 1))) == np.inf
    assert sphere.distance(geom.Ray((0, 3, 0), (0, 0, 1))) == np.inf


def test_sphere_refract():
    """Rays bend toward the normal when they enter, and leave in the same direction as before."""
    sphere = geom.Sphere(xyz=(0, 0, 0), R=1, n=1.6)
    assert np.allclose(sphere.unit_normal_at(np.array([0, 0, -1])), [0, 0, -1])
    ray = geom.Ray((0, 0, -1), (0, 0.8, 0.6))
    ray.uvw = sphere.refract(ray, outside=True)
    assert np.allclose(ray.uvw, [0, 0.5, np.sqrt(0.75)])
    assert np.allclose(sphere.refract(ray, outside=False), [0, 0.8, 0.6])


def test_sphere_draw(plots):
    """The cross-section at x=0 is drawn around its center."""
    sphere = geom.Sphere(xyz=(3, 2, 10), R=5)
    sphere.draw_zy()
    assert len(plots) == 2
    for z, y, _ in plots:
        assert np.allclose((z - 10) ** 2 + (y - 2) ** 2, 16)
        assert np.allclose([min(y), max(y)], [-2, 6])
    sphere.draw_zy(side="right", ymax=1)
    assert min(plots[2][0]) > 10
    assert np.allclose([min(plots[2][1]), max(plots[2][1])], [-1, 1])
    sphere.draw_zy(side="left")
    assert max(plots[3][0]) < 10.001


def test_sphere_that_misses_the_drawing(plots):
    """There is no cross-section when the center is too far away."""
    geom.Sphere(xyz=(3, 0, 0), R=2).draw_zy()
    assert not plots


def test_prism_normal(prism):
    """Each face has its own normal."""
    assert np.allclose(prism.unit_normal_at(np.array([0, 1, 0])), [0, 0, -1])
    assert np.allclose(prism.unit_normal_at(np.array([0, 0, 1])), [0, -1, 0])
    assert np.allclose(prism.unit_normal_at(np.array([0, 1, 1])), np.array([0, 1, 1]) / np.sqrt(2))
    with pytest.raises(ValueError, match="not on a face"):
        prism.unit_normal_at(np.array([0, 9, 9]))


def test_prism_distance(prism):
    """Parts of a plane that are not on the prism are ignored."""
    assert prism.distance(geom.Ray((0, 1, -3), (0, 0, 1))) == pytest.approx(3)
    assert prism.distance(geom.Ray((0, 1, 0), (0, 0, 1))) == pytest.approx(1)
    assert prism.distance(geom.Ray((0, 3, -3), (0, 0, 1))) == np.inf


def test_prism_refract(prism):
    """A ray at 45 degrees inside glass is reflected, and the faces do not change."""
    before = repr(prism)
    ray = geom.Ray((0, 1, 0), (0, 0, 1))
    assert np.allclose(prism.refract(ray, outside=True), [0, 0, 1])
    ray.move(prism.distance(ray))
    assert np.allclose(prism.refract(ray, outside=False), [0, -1, 0])
    assert repr(prism) == before


def test_prism_draw(plots, prism):
    """Every face is drawn."""
    prism.draw_zy(ymin=-1, ymax=3, zmin=-1, zmax=3)
    assert len(plots) == 3


def test_lens(plots):
    """A parallel ray goes through the focal point."""
    lens = geom.Lens(geom.Sphere((0, 0, 50), 50), geom.Sphere((0, 0, -46), 50), 1.5, 4)
    ray = geom.Ray((0, 0.01, -10), (0, 0, 1))
    for surface in (1, 2):
        ray.move(lens.distance(ray, surface))
        ray.uvw = lens.refract(ray, surface)
    power = 0.5 * (2 / 50 - 0.5 * 4 / (1.5 * 50 * 50))
    assert ray.uvw[1] / ray.uvw[2] == pytest.approx(-0.01 * power, rel=1e-5)
    lens.draw_zy(ymax=5)
    assert np.all(plots[0][0] < plots[1][0])
    assert max(plots[0][1]) == pytest.approx(5)


def test_thin_lens(plots):
    """Rays through the center are straight, and parallel rays meet in the focal plane."""
    lens = geom.ThinLens(focal_length=10, vertex=(1, 2, 5), diameter=8)
    assert lens.distance(geom.Ray((0, 2, 1), (0, 0, 2))) == pytest.approx(2)
    assert lens.distance(geom.Ray((0, 2, 1), (1, 0, 0))) == np.inf
    center = geom.Ray((1, 2, 5), (0, 0.6, 0.8))
    assert np.allclose(lens.refract(center), center.uvw)
    for direction in (1, -1):
        ray = geom.Ray((4, 3, 5), (0, 0, direction))
        ray.uvw = lens.refract(ray)
        assert np.linalg.norm(ray.uvw) == pytest.approx(1)
        ray.move(10 / abs(ray.uvw[2]))
        assert np.allclose(ray.xyz, [1, 2, 5 + 10 * direction])
    lens.draw_zy()
    assert plots == [([5, 5], [-2, 6], ":r")]


def test_text(prism):
    """Every object can be printed."""
    sphere = geom.Sphere((1, 2, 3), 4)
    assert repr(geom.Plane((1, 2, 3), (0, 0, 1))) == "Plane([1.000000,2.000000,3.000000], [0.000000,0.000000,1.000000])"
    assert str(geom.Plane((1, 2, 3), (0, 0, 1))).endswith("norm=1.0000 D=-3.000000")
    assert repr(geom.Ray()) == "Ray([0.000000,0.000000,0.000000], [0.000000,0.000000,1.000000])"
    assert str(geom.Ray()).endswith("norm=1.0000")
    assert repr(sphere) == "Sphere([1.000000,2.000000,3.000000], 4.000000)"
    assert str(sphere) == "center=[1.000,2.000,3.000], radius = 4.000000"
    assert repr(prism).startswith("Prism(Plane([") and repr(prism).endswith(", 1.500000)")
    assert len(str(prism).splitlines()) == 3
    lens = geom.Lens(sphere, sphere, 1.5, 2)
    assert repr(lens).endswith(", 1.500000, 2.000000)")
    assert str(lens).endswith("thickness = 2.000000")
    assert repr(geom.ThinLens(10, 5)) == "ThinLens(10.000000, [0.000000,0.000000,5.000000], diameter=10.000000)"
    assert "focal length = 10" in str(geom.ThinLens(10, 5))
