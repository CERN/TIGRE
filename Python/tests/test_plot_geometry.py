"""plot_geometry draws any cone-beam geometry where from_TIGRE_to_vector puts it (no GPU needed)."""
import matplotlib.pyplot as plt
import numpy as np

import tigre
from tigre.utilities.vector_geometry import from_TIGRE_to_vector


def test_plot_geometry_follows_the_vectors():
    geo = tigre.geometry_default(high_resolution=False)
    n = 20
    angles = np.stack([np.linspace(0, 2 * np.pi, n, endpoint=False), np.full(n, 0.3), np.full(n, 0.2)], axis=1)
    geo.offDetector = np.array([5.0, 20.0])
    geo.rotDetector = np.array([0.1, 0.05, 0.0])

    fig, ax = tigre.plot_geometry(geo, angles, view=3, animate=True, show_plot=False)
    vectors = from_TIGRE_to_vector(geo, angles)
    path = [line for line in ax.lines if line.get_label() == "source path"][0]
    assert np.allclose(np.array(path.get_data_3d()).T, vectors[:, 0:3])
    fig.canvas.draw()  # drawing is where older matplotlib failed (3D polygons without a fill)
    fig.tigre_animation._func(7)  # one animation step
    fig.canvas.draw()
    plt.close(fig)

    fig, _ = tigre.plot_geometry(geo, angle=-np.pi / 6, show_plot=False)  # the old call
    plt.close(fig)
