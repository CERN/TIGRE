"""Proton CT plugin: optimised proton radiographies (MATLAB/Plugins/pCT in MATLAB).

Not built by default. Build TIGRE with it::

    TIGRE_PLUGINS=pct pip install .

(Windows cmd: ``set TIGRE_PLUGINS=pct`` and then ``pip install .``.)
"""

try:
    from ._pct import INTERCEPTS  # noqa: F401
except ImportError as err:  # the compiled module is not there
    raise ImportError(
        "The TIGRE proton CT plugin is not compiled. Build TIGRE with it: set the environment "
        "variable TIGRE_PLUGINS=pct and reinstall (TIGRE_PLUGINS=pct pip install . from the TIGRE "
        "folder; in Windows cmd: set TIGRE_PLUGINS=pct, then pip install .)."
    ) from err

from .pCTCubicSpline import pCTCubicSpline  # noqa: E402

__all__ = ["pCTCubicSpline", "INTERCEPTS"]
