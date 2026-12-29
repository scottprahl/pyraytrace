.. |test-badge| image:: https://github.com/scottprahl/pyraytrace/actions/workflows/test.yaml/badge.svg
   :target: https://github.com/scottprahl/pyraytrace/actions/workflows/test.yaml
   :alt: Testing

.. |coverage-badge| image:: https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/scottprahl/pyraytrace/main/.github/coverage.json
   :target: https://github.com/scottprahl/pyraytrace/blob/main/.github/coverage.json
   :alt: Coverage

.. |pypi-badge| image:: https://img.shields.io/pypi/v/pyraytrace2?color=4c1
   :target: https://pypi.org/project/pyraytrace2/
   :alt: PyPI

.. |pyversions-badge| image:: https://img.shields.io/pypi/pyversions/pyraytrace2?color=4c1
   :target: https://pypi.org/project/pyraytrace2/
   :alt: Python versions

.. |conda-badge| image:: https://img.shields.io/conda/vn/conda-forge/pyraytrace2?label=conda&color=4c1
   :target: https://github.com/conda-forge/pyraytrace2-feedstock
   :alt: Conda

.. |downloads-badge| image:: https://img.shields.io/pypi/dm/pyraytrace2?color=4c1
   :target: https://pypi.org/project/pyraytrace2/
   :alt: Downloads

.. |license-badge| image:: https://img.shields.io/github/license/scottprahl/pyraytrace?color=4c1
   :target: https://github.com/scottprahl/pyraytrace/blob/main/LICENSE.txt
   :alt: License

.. |readthedocs-badge| image:: https://readthedocs.org/projects/pyraytrace/badge
   :target: https://pyraytrace.readthedocs.io
   :alt: Docs

.. |doi-badge| image:: https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25615824-4c1
   :target: https://doi.org/10.5281/zenodo.25615824
   :alt: DOI

.. |lite-badge| image:: https://img.shields.io/badge/try-JupyterLite-4c1.svg
   :target: https://scottprahl.github.io/pyraytrace/
   :alt: Try JupyterLite


pyraytrace
==========

=================  =====================================================================
**Testing**        |test-badge| |coverage-badge|
**Package**        |pypi-badge| |conda-badge| |pyversions-badge| |downloads-badge|
**Documentation**  |readthedocs-badge| |doi-badge| |license-badge|
**Explore**        |lite-badge|
=================  =====================================================================

``pyraytrace`` traces rays through simple optical systems.  It is meant for learning optics, so the
code is short and there are no lens catalogs or optimization.  It has two independent parts:

* ``pyraytrace.pyparaxial`` traces paraxial rays in two dimensions with ABCD matrices.  There are
  thin lenses, mirrors, apertures, and planes.
* ``pyraytrace.pyraytrace`` traces exact rays in three dimensions using Snell's law.  There are
  planes, spheres, prisms, lenses with two spherical surfaces, and ideal thin lenses.

Seriously consider using my other library `raylens <https://github.com/scottprahl/raylens>`_
which is much more capable.

Paraxial rays
-------------

An object 50 mm in front of a lens with a focal length of 35 mm has an image 117 mm behind it:

.. code-block:: python

    import matplotlib.pyplot as plt
    from pyraytrace.pyparaxial import Object, ParaxialSystem, Plane, Ray, ThinLens

    system = ParaxialSystem()
    system.append(Object(z=0, h=4))
    system.append(ThinLens(z=50, f=35, h=12))
    system.append(Plane(z=50 + 116.7, h=12))
    system.draw()

    ray = Ray()
    for y in (-8, 0, 4, 8):
        ray.aim(z0=0, y0=4, z1=50, y1=y)
        system.draw_ray_through_system(ray, color="tab:blue")

    plt.xlabel("z (mm)")
    plt.ylabel("y (mm)")
    plt.show()

.. image:: docs/images/paraxial.png
   :alt: Paraxial rays through a thin lens

Exact rays
----------

Rays are moved from one surface to the next.  The rays near the edge of this ball lens cross the
axis before the others, which is spherical aberration:

.. code-block:: python

    import matplotlib.pyplot as plt
    import numpy as np
    from pyraytrace.pyraytrace import Plane, Ray, Sphere

    ball = Sphere(xyz=(0, 0, 0), R=10, n=1.5)
    screen = Plane(xyz=(0, 0, 20), uvw=(0, 0, 1))

    for y in np.linspace(-7, 7, 9):
        ray = Ray(xyz=(0, y, -15), uvw=(0, 0, 1))
        ray.move(ball.distance(ray), draw_zy=True)
        ray.uvw = ball.refract(ray, outside=True)
        ray.move(ball.distance(ray), draw_zy=True)
        ray.uvw = ball.refract(ray, outside=False)
        ray.move(screen.distance(ray), draw_zy=True)

    ball.draw_zy()
    plt.gca().set_aspect("equal")
    plt.xlabel("z (mm)")
    plt.ylabel("y (mm)")
    plt.show()

.. image:: docs/images/ball_lens.png
   :alt: Exact rays through a ball lens

Both parts have a ``Ray``, a ``Plane``, and a ``ThinLens``.  The ones in ``pyraytrace`` itself are
paraxial, so import from ``pyraytrace.pyraytrace`` for exact rays.

Installation
------------

``pyraytrace`` needs Python 3.11 or later.  Its name on PyPI is ``pyraytrace2``::

    pip install pyraytrace2

The name to import is still ``pyraytrace``::

    import pyraytrace

Citation
--------

If you use ``pyraytrace`` in academic or technical work, please cite:

Prahl, S. (2026). *pyraytrace: Simple paraxial and three-dimensional ray tracing for learning optics*
(Version 0.2.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25615824

BibTeX
^^^^^^

.. code-block:: bibtex

   @software{pyraytrace_prahl_2026,
     author  = {Scott Prahl},
     title   = {{pyraytrace}: Simple paraxial and three-dimensional ray tracing for learning optics},
     year    = {2026},
     version = {0.2.0},
     doi     = {10.5281/zenodo.25615824},
     url     = {https://github.com/scottprahl/pyraytrace},
     publisher = {Zenodo}
   }

Citing an earlier version
^^^^^^^^^^^^^^^^^^^^^^^^^

The DOI above always resolves to the newest release.  Zenodo also assigns a separate DOI
to each release.  To cite the version that you used:

1. Find your version with ``print(pyraytrace.__version__)``.
2. Open the `Zenodo record <https://doi.org/10.5281/zenodo.25615824>`_ and select that
   version from the list of versions.
3. In the citation above, replace the version, the year, and the DOI with those shown on
   that page.

For example, version 0.2.0 was released in 2026 and its DOI is
`10.5281/zenodo.25615825 <https://doi.org/10.5281/zenodo.25615825>`_.

License
-------

``pyraytrace`` is licensed under the terms of the MIT license.
