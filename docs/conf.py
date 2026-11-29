import importlib.util
import os
import sys

from sphinxcontrib import mat_types

sys.path.insert(0, os.path.abspath('..'))

# -- Project information -----------------------------------------------------

project = 'SPECTRA'
copyright = '2026, BioSystems Engineering and control (BiSECt) lab, IIT Madras'
author = 'Pavan Kumar S'

release = '0.1'

# -- General configuration ---------------------------------------------------

from importlib.metadata import PackageNotFoundError, version as _pkg_version
import sphinx

_use_rtd = importlib.util.find_spec('sphinx_rtd_theme') is not None
if _use_rtd and sphinx.version_info >= (7,):
    try:
        _rtd_ver = _pkg_version('sphinx-rtd-theme')
        if int(_rtd_ver.split('.', 1)[0]) < 2:
            _use_rtd = False
    except (PackageNotFoundError, ValueError):
        _use_rtd = False

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.napoleon',
    'sphinx.ext.viewcode',
    'sphinx.ext.mathjax',
    'sphinxcontrib.matlab',
    'sphinx.ext.linkcode',
]
if _use_rtd:
    extensions.append('sphinx_rtd_theme')


def linkcode_resolve(domain, info):
    """Point each documented function at its source on GitHub."""
    filename = info['module'].replace('.', '/')
    return (
        'https://github.com/bisect-group/SPECTRA/blob/main/'
        + filename
        + '/'
        + info['fullname']
        + '.m'
    )


napoleon_google_docstring = True

napoleon_custom_sections = [
    ('INPUTS', 'params_style'),
    ('INPUT', 'params_style'),
    ('OUTPUTS', 'params_style'),
    ('OUTPUT', 'params_style'),
    ('REQUIRED INPUTS', 'params_style'),
    ('REQUIRED INPUT', 'params_style'),
    ('OPTIONAL INPUTS', 'params_style'),
    ('OPTIONAL INPUT', 'params_style'),
    ('USAGE', 'params_style'),
    'Authors',
]

# -- MATLAB domain -----------------------------------------------------------

matlab_src_dir = os.path.abspath(os.path.join('..'))
primary_domain = 'mat'
add_module_names = False

source_suffix = ['.rst']
source_encoding = 'utf-8'
root_doc = 'index'

templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', 'src/depricated']
matlab_src_encoding = 'utf-8'

# Skip legacy archive and non-package directories when scanning MATLAB sources.
_orig_matlabify = mat_types.MatObject.matlabify


def _filtered_matlabify(objname):
    if objname and objname.lstrip('.').startswith(('src.depricated', 'test', 'docs')):
        return None
    return _orig_matlabify(objname)


mat_types.MatObject.matlabify = staticmethod(_filtered_matlabify)

# -- HTML output -------------------------------------------------------------

html_theme = 'sphinx_rtd_theme' if _use_rtd else 'alabaster'
_static_dir = os.path.join(os.path.dirname(__file__), '_static')
html_static_path = ['_static'] if os.path.isdir(_static_dir) else []

epub_show_urls = 'footnote'
