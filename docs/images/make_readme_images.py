"""Generate the images in README.rst, using the code shown there."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from pyraytrace import pyparaxial, pyraytrace

IMAGES = Path(__file__).resolve().parent


def save(name):
    """Label and save the current figure."""
    plt.xlabel("z (mm)")
    plt.ylabel("y (mm)")
    plt.savefig(IMAGES / name, dpi=150, bbox_inches="tight")
    plt.close()


system = pyparaxial.ParaxialSystem()
system.append(pyparaxial.Object(z=0, h=4))
system.append(pyparaxial.ThinLens(z=50, f=35, h=12))
system.append(pyparaxial.Plane(z=50 + 116.7, h=12))
system.draw()
paraxial_ray = pyparaxial.Ray()
for y in (-8, 0, 4, 8):
    paraxial_ray.aim(z0=0, y0=4, z1=50, y1=y)
    system.draw_ray_through_system(paraxial_ray, color="tab:blue")
save("paraxial.png")

ball = pyraytrace.Sphere(xyz=(0, 0, 0), R=10, n=1.5)
screen = pyraytrace.Plane(xyz=(0, 0, 20), uvw=(0, 0, 1))
for y in np.linspace(-7, 7, 9):
    ray = pyraytrace.Ray(xyz=(0, y, -15), uvw=(0, 0, 1))
    ray.move(ball.distance(ray), draw_zy=True)
    ray.uvw = ball.refract(ray, outside=True)
    ray.move(ball.distance(ray), draw_zy=True)
    ray.uvw = ball.refract(ray, outside=False)
    ray.move(screen.distance(ray), draw_zy=True)
ball.draw_zy()
plt.gca().set_aspect("equal")
save("ball_lens.png")
