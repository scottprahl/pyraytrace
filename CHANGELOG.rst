Changelog
=========

0.2.0 (2026-12-24)
------------------
* the name on PyPI is ``pyraytrace2``, but the name to import is still ``pyraytrace``

Changed results:

* ``refract()`` follows Snell's law.  The ratio of the indices was upside down, so rays bent the wrong way
* ``refract()`` does not change its ``normal``, which turned the faces of a ``Prism`` around
* rays leave a ``Lens`` at its second surface.  They entered glass at both surfaces
* ``ThinLens.refract()`` in ``pyraytrace.pyraytrace`` returns the new direction of the ray, not a number
* ``ParaxialSystem`` includes the first element, which was ignored if it was a lens or a mirror
* ``Prism.distance()`` ignores the parts of a plane that are not on the prism, and is ``np.inf`` for a miss, not 999
* ``Prism.unit_normal_at()`` raises ``ValueError`` when the point is not on the prism

Fixes:

* planes are drawn at the correct angle, and without printing coordinates
* a sphere with a center that is not on the axis is drawn in the correct place
* ``repr()`` of a ``Prism`` works
* ``vertex`` of the 3D ``ThinLens`` can be a point, for a lens that is not on the axis

Other:

* require Python 3.11 or later
* replace ``setup.py`` with ``pyproject.toml``
* add documentation, JupyterLite, tests of every line, and comparisons with formulas

0.1.0 (never released)
----------------------
* initial checkin
