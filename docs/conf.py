"""
Sphinx configuration for pyraytrace documentation.

Uses:
- sphinx.ext.napoleon for Google-style docstrings
- nbsphinx for rendering Jupyter notebooks (pre-executed; no execution on RTD)
"""

from importlib.metadata import version as pkg_version

project = "pyraytrace"
release = pkg_version("pyraytrace2")  # the name on pypi.org
version = release

root_doc = "index"

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.mathjax",
    "sphinx_automodapi.automodapi",
    "nbsphinx",
]

napoleon_use_param = False
napoleon_use_rtype = False
numpydoc_show_class_members = False

exclude_patterns = [
    "_build",
    ".ipynb_checkpoints",
]

nbsphinx_execute = "never"
nbsphinx_allow_errors = False

html_theme = "sphinx_rtd_theme"
html_scaled_image_link = False
html_sourcelink_suffix = ""


def _readme_images(_app, _path, _docname, source):
    """Correct image paths in README.rst, which are relative to the root of the repo."""
    source[0] = source[0].replace(":: docs/images/", ":: images/")


def setup(app):
    """Connect to Sphinx."""
    app.connect("include-read", _readme_images)
