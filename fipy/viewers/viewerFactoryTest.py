"""Non-interactive tests of the installed Viewer entry points."""

__all__ = []


def _testViewerFactory():
    """
    A fresh interpreter must discover the installed Matplotlib viewer and
    render both line and image plots without a GUI (issue #1158). Run in
    a subprocess so the backend and interactive state of other tests
    remain unchanged.

    >>> import os
    >>> import subprocess
    >>> import sys
    >>> script = '''
    ... import matplotlib
    ... from matplotlib import pyplot as plt
    ... from fipy import (Grid1D, Grid2D, CellVariable, Viewer,
    ...                   Matplotlib1DViewer, Matplotlib2DGridViewer)
    ... assert matplotlib.get_backend().lower() == "agg"
    ... for mesh, cls in ((Grid1D(nx=3), Matplotlib1DViewer),
    ...                   (Grid2D(nx=3, ny=2), Matplotlib2DGridViewer)):
    ...     var = CellVariable(mesh=mesh, value=mesh.x)
    ...     viewer = Viewer(vars=var)
    ...     assert isinstance(viewer, cls)
    ...     assert viewer.vars[0] is var
    ...     viewer.fig.canvas.draw()
    ...     plt.close(viewer.fig)
    ... '''
    >>> env = dict(os.environ, MPLBACKEND="Agg", FIPY_SOLVERS="scipy",
    ...            FIPY_VIEWER="matplotlib")
    >>> result = subprocess.run([sys.executable, "-c", script], env=env,
    ...                         capture_output=True, text=True) # doctest: +SERIAL
    >>> assert result.returncode == 0, result.stderr # doctest: +SERIAL
    """
