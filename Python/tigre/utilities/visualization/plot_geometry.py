import matplotlib
import numpy as np

from ..vector_geometry import from_TIGRE_to_vector


def plot_geometry(geo, angles=None, view=0, trajectory=12, animate=False, show_plot=None, angle=None):
    """Draw the scanner geometry in 3D, to scale: the image, the source and the detector.

    The positions come from
    :func:`tigre.utilities.vector_geometry.from_TIGRE_to_vector`, the same model
    of the geometry that the projectors use, so any TIGRE cone-beam geometry is
    drawn as it is: offsets, detector rotations, the three angles, values that
    change from view to view, and trajectories that are not a circle.

    One view is drawn in full (the source, the cone of rays and the detector).
    The rest of the scan is drawn faintly: the paths of the source and of the
    detector centre, outlines of the detector at a few views along the scan,
    and the shadow of both paths on the floor of the plot.

    Use it to check that the image sits inside the cone of rays and that
    offsets and rotations point the right way.

    Parameters
    ----------
    geo : Geometry
        The scanner geometry (cone beam).
    angles : float or array_like, optional
        The angles of the scan, shape ``(N,)`` or ``(N, 3)``, in radians.
        Default: ``geo.angles`` if it is set, else a single view at 0.
    view : int, optional
        Index of the view drawn in full, from 0 (the title counts views from
        1, so ``view=0`` is "view 1 of N"). Default 0.
    trajectory : int, optional
        Number of views along the scan where a faint outline of the detector
        is drawn. 0 draws none. Default 12.
    animate : bool, optional
        Step the full view through all the views, on screen. Nothing is
        saved. In a Jupyter notebook with the default (inline) backend the
        animation is shown in the notebook instead, with at most 60 views.
        Default False.
    show_plot : bool, optional
        Call ``plt.show()``. Default: decided from the Matplotlib backend.
    angle : float, optional
        The old name of ``angles``, kept so that older scripts work.

    Returns
    -------
    fig, ax
        The Matplotlib figure and its 3D axes. With ``animate=True`` the
        animation is kept in ``fig.tigre_animation``.
    """
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation
    from matplotlib.ticker import MaxNLocator
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    if angles is None:
        angles = angle
    if angles is None:
        angles = getattr(geo, "angles", None)
    if angles is None:
        angles = 0.0
    angles = np.asarray(angles, dtype=float)
    if angles.ndim == 0:
        angles = angles.reshape(1)
    vectors = from_TIGRE_to_vector(geo, angles)
    n_views = vectors.shape[0]
    if not 0 <= view < n_views:
        raise ValueError("view must be between 0 and %d, got %d" % (n_views - 1, view))

    n_v, n_u = np.asarray(geo.nDetector).ravel()[:2]

    def detector(k):
        d, u, v = vectors[k, 3:6], vectors[k, 6:9], vectors[k, 9:12]
        return np.array([d - n_u / 2 * u - n_v / 2 * v, d + n_u / 2 * u - n_v / 2 * v,
                         d + n_u / 2 * u + n_v / 2 * v, d - n_u / 2 * u + n_v / 2 * v])

    half = np.asarray(geo.sVoxel, dtype=float).ravel()[::-1] / 2  # (x, y, z)
    box = np.array([[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]) * half
    every = np.vstack([box, vectors[:, 0:3], np.vstack([detector(k) for k in range(n_views)])])
    low, high = every.min(axis=0), every.max(axis=0)
    # x and y always get the same span, so a circle looks round; z is to scale
    middle = (low[:2] + high[:2]) / 2
    span = (high[:2] - low[:2]).max()
    low[:2], high[:2] = middle - span / 2, middle + span / 2
    floor = low[2] - 0.05 * (high[2] - low[2] + 1e-9)
    low[2] = floor

    fig = plt.figure(figsize=(7, 6))
    ax = fig.add_subplot(111, projection="3d")
    ax.set_title("TIGRE geometry, to scale: view %d of %d" % (view + 1, n_views))  # counted from 1
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    ax.grid(False)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_pane_color((1.0, 1.0, 1.0, 0.0))

    # The image
    for i in range(8):
        for j in range(i + 1, 8):
            if np.sum(box[i] != box[j]) == 1:
                ax.plot(*box[[i, j]].T, color="0.35", lw=0.8)
    axis_length = 0.6 * half.min()
    for e, color in zip(np.eye(3), ("tab:red", "tab:green", "tab:blue")):
        ax.quiver(0, 0, 0, *(axis_length * e), color=color, lw=1.2, arrow_length_ratio=0.2)

    # The rest of the scan, faintly
    if n_views > 1:
        source, centre = vectors[:, 0:3], vectors[:, 3:6]
        ax.plot(*source.T, color="tab:orange", lw=1.0, alpha=0.8, label="source path")
        ax.plot(*centre.T, color="0.45", lw=0.8, ls="--", label="detector centre path")
        for path in (source, centre):
            ax.plot(path[:, 0], path[:, 1], np.full(n_views, floor), color="0.75", lw=0.8)
    if trajectory > 0 and n_views > 1:
        for k in np.unique(np.linspace(0, n_views - 1, min(trajectory, n_views)).round().astype(int)):
            outline = detector(k)[[0, 1, 2, 3, 0]]  # a line: unfilled 3D polygons fail to draw in matplotlib < 3.11
            ax.plot(*outline.T, color="0.7", lw=0.6)

    # The view drawn in full
    panel = Poly3DCollection([detector(view)], facecolor="tab:blue", edgecolor="0.2", alpha=0.35, lw=0.8)
    ax.add_collection3d(panel)
    source_dot = ax.plot(*vectors[view, 0:3, None], "o", color="tab:orange", ms=7, label="source")[0]
    rays = [ax.plot(*np.array([vectors[view, 0:3], c]).T, color="tab:orange", lw=0.5, alpha=0.6)[0]
            for c in detector(view)]
    central = ax.plot(*vectors[view, 0:6].reshape(2, 3).T, color="0.3", lw=0.6, ls=":")[0]

    ax.set_xlim(low[0], high[0])
    ax.set_ylim(low[1], high[1])
    ax.set_zlim(low[2], high[2])
    ax.set_box_aspect(np.maximum(high - low, 1e-6 * (high - low).max()))
    ax.zaxis.set_major_locator(MaxNLocator(4))  # to scale, z is often short
    ax.legend(loc="upper left", fontsize=8, frameon=False)

    if animate and n_views > 1:
        def update(k):
            corners = detector(k)
            panel.set_verts([corners])
            source_dot.set_data_3d(*vectors[k, 0:3, None])
            for ray, c in zip(rays, corners):
                ray.set_data_3d(*np.array([vectors[k, 0:3], c]).T)
            central.set_data_3d(*vectors[k, 0:6].reshape(2, 3).T)
            ax.set_title("TIGRE geometry, to scale: view %d of %d" % (k + 1, n_views))
            return [panel, source_dot, central] + rays

        backend = matplotlib.get_backend().lower()
        if "inline" in backend:
            # A notebook's inline backend shows a still picture, so play the animation in the notebook
            from IPython.display import HTML, display

            frames = np.unique(np.linspace(0, n_views - 1, min(60, n_views)).round().astype(int))
            frames = np.r_[frames, np.full(12, frames[-1])]  # hold the last view for about a second
            fig.tigre_animation = FuncAnimation(fig, update, frames=frames, interval=80)
            display(HTML(fig.tigre_animation.to_jshtml()))
            plt.close(fig)
            return fig, ax
        frames = np.r_[np.arange(n_views), np.full(20, n_views - 1)]  # hold the last view for a second
        fig.tigre_animation = FuncAnimation(fig, update, frames=frames, interval=50)

    if show_plot is None:
        show_plot = matplotlib.get_backend().lower() not in ("agg", "cairo", "pdf", "pgf", "ps", "svg", "template")
    if show_plot:
        plt.show()
    return fig, ax
