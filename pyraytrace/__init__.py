"""
Simple ray tracing for learning optics.

``pyraytrace.pyparaxial`` has paraxial rays in two dimensions, and ``pyraytrace.pyraytrace``
has exact rays in three dimensions.  Both have a ``Ray``, ``Plane``, and ``ThinLens``.  The ones
here are paraxial, so import the module for exact rays.
"""

__version__ = "0.2.0"
__author__ = "Scott Prahl"
__email__ = "scott.prahl@oit.edu"
__copyright__ = "2018-2026, Scott Prahl"
__license__ = "MIT"
__url__ = "https://github.com/scottprahl/pyraytrace"

from .pyparaxial import Aperture
from .pyparaxial import Mirror
from .pyparaxial import Object
from .pyparaxial import ParaxialElement
from .pyparaxial import ParaxialSystem
from .pyparaxial import Plane
from .pyparaxial import Ray
from .pyparaxial import ThinLens
from .pyraytrace import Lens
from .pyraytrace import Prism
from .pyraytrace import Sphere

__all__ = [
    "Plane",
    "Ray",
    "Sphere",
    "Prism",
    "Lens",
    "ThinLens",
    "ParaxialElement",
    "Mirror",
    "Aperture",
    "Object",
    "ParaxialSystem",
]
