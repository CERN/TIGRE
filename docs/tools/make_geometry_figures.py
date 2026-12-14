"""Make the figures that compare TIGRE's three ways of describing a cone-beam view.

One view of one scan, drawn three times, each time labelled with one description:

- ``geometry-tigre.png``: TIGRE's ``geo`` fields and angles;
- ``geometry-vectors.png``: the row of the vectors array (``from_TIGRE_to_vector``);
- ``geometry-rtk.png``: RTK's nine parameters (``tigre_geo_to_rtk_geo``).

The scanner is a small schematic one, not to scale (big pixels, so the
detector's axes can be seen). Every position and number in the figures is
computed by TIGRE's own conversion functions, so the figures show what they
return. It needs TIGRE but no GPU.

    python docs/tools/make_geometry_figures.py --out <folder>

The images go to ``docs/user-guide/images``.
"""

import argparse
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

import tigre  # noqa: E402
from tigre.utilities.rtk_geometry import tigre_geo_to_rtk_geo  # noqa: E402
from tigre.utilities.vector_geometry import from_TIGRE_to_vector  # noqa: E402

SOURCE_COLOR = "#A64B00"  # dark orange
D_COLOR = "#000000"
U_COLOR = "#0072B2"  # blue
V_COLOR = "#B4006E"  # magenta
PARAM_COLOR = "#3D3D3D"
RTK_COLOR = "#5B3A9E"  # purple
GREY_TEXT = "#5E5E5E"
DETECTOR_EDGE = "#4D4D4D"
DETECTOR_FILL = "#E9EEF3"
PIXEL0_FILL = "#9CC3E0"
IMAGE_COLOR = "#8C8C8C"
MONO = dict(family="DejaVu Sans Mono", fontsize=9)

AZIMUTH, ELEVATION = np.radians(-24.0), np.radians(36.0)


def example_scan():
    """The view drawn in all three figures: TIGRE's geometry and its angle."""
    geo = tigre.geometry_default(high_resolution=False)
    geo.DSO = 60.0
    geo.DSD = 100.0
    geo.nDetector = np.array([4, 5])
    geo.dDetector = np.array([12.0, 12.0])
    geo.sDetector = geo.nDetector * geo.dDetector
    geo.offDetector = np.array([6.0, 10.0])  # (v, u)
    geo.rotDetector = np.zeros(3)
    geo.offOrigin = np.zeros(3)
    geo.COR = 0.0
    angles = np.array([np.arctan2(3.0, 4.0)])  # 36.87 degrees: the source is at (48, 36, 0)
    return geo, angles


def screen(points):
    """Orthographic view of 3D points (..., 3) -> (..., 2)."""
    p = np.asarray(points, dtype=float)
    right = np.array([-np.sin(AZIMUTH), np.cos(AZIMUTH), 0.0])
    up = np.array([-np.cos(AZIMUTH) * np.sin(ELEVATION), -np.sin(AZIMUTH) * np.sin(ELEVATION), np.cos(ELEVATION)])
    return np.stack([p @ right, p @ up], axis=-1)


def detector_corners(vec, n_detector, rows=None, cols=None):
    """Corners of the detector, or of a block of its pixels, in one view: (4, 3)."""
    nv, nu = n_detector
    d, u, v = vec[3:6], vec[6:9], vec[9:12]
    r0, r1 = rows if rows is not None else (0, nv - 1)
    c0, c1 = cols if cols is not None else (0, nu - 1)

    def at(c, r):
        return d + (c - (nu - 1) / 2) * u + (r - (nv - 1) / 2) * v

    return np.array([at(c0 - 0.5, r0 - 0.5), at(c1 + 0.5, r0 - 0.5), at(c1 + 0.5, r1 + 0.5), at(c0 - 0.5, r1 + 0.5)])


def line(ax, points, **kw):
    p = screen(points)
    ax.plot(p[:, 0], p[:, 1], **kw)


def arrow(ax, a, b, color, lw=1.6, scale=10, zorder=6):
    ax.annotate("", xy=screen(b), xytext=screen(a), zorder=zorder,
                arrowprops=dict(arrowstyle="-|>", lw=lw, color=color, mutation_scale=scale, shrinkA=0, shrinkB=0))


def label(ax, point, text, dx=0.0, dy=0.0, **kw):
    p = screen(point)
    kw.setdefault("fontsize", 9)
    kw.setdefault("zorder", 8)
    ax.text(p[0] + dx, p[1] + dy, text, **kw)


def leader(ax, point, text, dx, dy, color, ha="left", va="center", fontsize=9, points=False):
    """A label placed (dx, dy) away on screen (data units, or points), joined to the point by a thin line."""
    p = screen(point)
    where = dict(xytext=(dx, dy), textcoords="offset points") if points else dict(xytext=(p[0] + dx, p[1] + dy))
    ax.annotate(text, xy=p, ha=ha, va=va, fontsize=fontsize, color=color, zorder=8,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=GREY_TEXT, shrinkA=2, shrinkB=2), **where)


def arc(ax, radius, a0, a1, color, axis="z", n=40):
    """An arrowed arc of the given radius about the origin, in the plane normal to the axis."""
    t = np.linspace(a0, a1, n)
    if axis == "z":
        pts = np.stack([radius * np.cos(t), radius * np.sin(t), np.zeros(n)], axis=1)
    p = screen(pts)
    ax.plot(p[:-1, 0], p[:-1, 1], color=color, lw=1.0, zorder=5)
    ax.annotate("", xy=p[-1], xytext=p[-4], zorder=5,
                arrowprops=dict(arrowstyle="-|>", lw=1.0, color=color, mutation_scale=8, shrinkA=0, shrinkB=0))
    return pts


def dimension(ax, a, b, drop, text, color=PARAM_COLOR, side=1.0, at=0.5):
    """A dimension line from a to b, drawn drop below them, with end ticks and a label."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    off = np.array([0, 0, -drop])
    line(ax, [a + off, b + off], color=color, lw=0.8, zorder=4)
    for p in (a, b):
        line(ax, [p + off * 0.75, p + off * 1.25], color=color, lw=0.8, zorder=4)
        line(ax, [p, p + off * 0.75], color=color, lw=0.4, ls=(0, (2, 2)), zorder=1)
    m = screen(a + at * (b - a) + off)
    sa, sb = screen(a), screen(b)
    angle = np.degrees(np.arctan2(sb[1] - sa[1], sb[0] - sa[0]))
    if angle > 90 or angle < -90:
        angle -= 180 * np.sign(angle)
    normal = np.array([-np.sin(np.radians(angle)), np.cos(np.radians(angle))])  # screen "up" of the text
    p = m - 2.2 * side * normal
    ax.text(p[0], p[1], text, ha="center", va="top" if side > 0 else "bottom", rotation=angle,
            rotation_mode="anchor", color=color, fontsize=9, zorder=8)


def scene(ax, vec, n_detector, image_half=8.0):
    """The parts common to all three figures: image, detector, source, central ray."""
    s, d = vec[0:3], vec[3:6]
    ax.add_patch(Polygon(screen(detector_corners(vec, n_detector)), closed=True, facecolor=DETECTOR_FILL,
                         edgecolor=DETECTOR_EDGE, lw=0.9, zorder=3))
    nv, nu = n_detector
    for c in range(1, nu):
        line(ax, detector_corners(vec, n_detector, cols=(c, c))[[0, 3]], color=DETECTOR_EDGE, lw=0.3, zorder=3.1)
    for r in range(1, nv):
        line(ax, detector_corners(vec, n_detector, rows=(r, r))[[0, 1]], color=DETECTOR_EDGE, lw=0.3, zorder=3.1)
    h = image_half
    cube = np.array([[x, y, z] for x in (-h, h) for y in (-h, h) for z in (-h, h)])
    for i in range(8):
        for j in range(i + 1, 8):
            if np.sum(cube[i] != cube[j]) == 1:
                line(ax, cube[[i, j]], color=IMAGE_COLOR, lw=0.8, zorder=2)
    # the central ray: from the source through the origin to the detector's plane
    normal = np.cross(vec[6:9], vec[9:12])
    t = np.dot(d - s, normal) / np.dot(-s, normal)
    hit = s + t * (-s)
    line(ax, [s, hit], color=GREY_TEXT, lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax.plot(*screen(s), marker="o", ms=6.5, color=SOURCE_COLOR, zorder=7)
    return hit


def centred_detector(ax, vec, n_detector, hit, color):
    """The detector without its offset (dashed), and an arrow from its centre to the real centre."""
    ghost = vec.copy()
    ghost[3:6] = hit
    p = screen(detector_corners(ghost, n_detector))
    ax.add_patch(Polygon(p, closed=True, fill=False, edgecolor=color, lw=0.8, ls=(0, (3, 2)), zorder=3.2))
    ax.plot(*screen(hit), marker="o", ms=5, mfc="white", mec=color, zorder=7)
    arrow(ax, hit, vec[3:6], color, lw=1.3, scale=9)
    ax.plot(*screen(vec[3:6]), marker="o", ms=4, color=color, zorder=7)


def ring(ax, centre, axis, start, radius, color, sweep=1.5 * np.pi):
    """A right-handed arrowed ring about the axis, starting towards start."""
    a = axis / np.linalg.norm(axis)
    b1 = start - np.dot(start, a) * a
    b1 /= np.linalg.norm(b1)
    b2 = np.cross(a, b1)
    t = np.linspace(0, sweep, 60)
    pts = centre + radius * (np.cos(t)[:, None] * b1 + np.sin(t)[:, None] * b2)
    p = screen(pts)
    ax.plot(p[:-1, 0], p[:-1, 1], color=color, lw=1.0, zorder=5)
    ax.annotate("", xy=p[-1], xytext=p[-5], zorder=5,
                arrowprops=dict(arrowstyle="-|>", lw=1.0, color=color, mutation_scale=7, shrinkA=0, shrinkB=0))
    return pts


def turn(ax, axis, a, b, radius, color):
    """A right-handed arrowed arc about the axis, from direction a to direction b."""
    k = axis / np.linalg.norm(axis)
    a1 = a - np.dot(a, k) * k
    a1 /= np.linalg.norm(a1)
    b1 = b - np.dot(b, k) * k
    angle = np.arctan2(np.dot(np.cross(a1, b1), k), np.dot(a1, b1))
    return ring(ax, np.zeros(3), k, a1, radius, color, sweep=angle)


def rz(t):
    return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])


def ry(t):
    return np.array([[np.cos(t), 0, np.sin(t)], [0, 1, 0], [-np.sin(t), 0, np.cos(t)]])


def inset_limits(ax, points, margin=1.0):
    """Limits that just hold the drawn points (the labels sit outside, in the figure's margin)."""
    p = screen(np.asarray(points))
    ax.set_xlim(p[:, 0].min() - margin, p[:, 0].max() + margin)
    ax.set_ylim(p[:, 1].min() - margin, p[:, 1].max() + margin)
    ax.set_aspect("equal")
    ax.axis("off")


def euler_inset(ax):
    """The three angles of one view: the scanner turns by Rz(alpha) Ry(theta) Rz(psi), about z, y' and z''."""
    alpha, theta, psi = np.radians([50.0, 40.0, 40.0])  # chosen so that the axes are apart on screen
    ex, ey, ez = np.eye(3)
    for e, name in ((ex, "x"), (ey, "y"), (ez, "z")):
        arrow(ax, np.zeros(3), 9 * e, IMAGE_COLOR, lw=0.8, scale=7, zorder=4)
        label(ax, 10.3 * e, name, ha="center", va="center", color=GREY_TEXT, style="italic", fontsize=8)
    r1 = rz(alpha)
    r2 = r1 @ ry(theta)
    y1, z2 = r1 @ ey, r2 @ ez
    x_final = r2 @ rz(psi) @ ex
    line(ax, [np.zeros(3), 9 * y1], color=PARAM_COLOR, lw=0.8, ls=(0, (3, 2)), zorder=4)
    label(ax, 10.3 * y1, "y′", ha="center", va="center", color=PARAM_COLOR, style="italic", fontsize=8)
    arrow(ax, np.zeros(3), 9 * z2, PARAM_COLOR, lw=1.0, scale=7)
    label(ax, 10.3 * z2, "z″", ha="center", va="center", color=PARAM_COLOR, style="italic", fontsize=8)
    arrow(ax, np.zeros(3), 9 * x_final, SOURCE_COLOR, lw=1.3, scale=8)
    label(ax, 9.6 * x_final, "to the source", dx=1.2, ha="left", va="center", color=SOURCE_COLOR, fontsize=8)
    pa = turn(ax, ez, ey, y1, 6.0, PARAM_COLOR)  # the same turn about z, shown from y to y'
    pt = turn(ax, y1, ez, z2, 6.5, PARAM_COLOR)
    pp = turn(ax, z2, r2 @ ex, x_final, 6.5, PARAM_COLOR)
    leader(ax, pa[len(pa) // 2], "α = angles[i, 0], about z", 30, 14, PARAM_COLOR, fontsize=8, points=True)
    leader(ax, pt[len(pt) // 2], "θ = angles[i, 1],\nabout y′", -38, 8, PARAM_COLOR, ha="right", fontsize=8,
           points=True)
    leader(ax, pp[len(pp) // 2], "ψ = angles[i, 2],\nabout z″", 46, -6, PARAM_COLOR, va="top", fontsize=8,
           points=True)
    ax.set_title("angles[i] = (α, θ, ψ): source and detector turn together,\nby Rz(α)·Ry(θ)·Rz(ψ); θ = ψ = 0 for a circle",
                 loc="left", fontsize=8.5, color=PARAM_COLOR)
    inset_limits(ax, 10.5 * np.vstack([np.eye(3), y1, z2, x_final, np.zeros(3)]))


def detector_rotation_inset(ax):
    """geo.rotDetector: the detector turns about its own centre; normal (to the source), u and v."""
    n, u, v = np.eye(3)
    corners = np.array([-5 * u - 4 * v, 5 * u - 4 * v, 5 * u + 4 * v, -5 * u + 4 * v])
    ax.add_patch(Polygon(screen(corners), closed=True, facecolor=DETECTOR_FILL, edgecolor=DETECTOR_EDGE, lw=0.9,
                         zorder=3))
    arrow(ax, np.zeros(3), 10 * n, GREY_TEXT, lw=1.0, scale=7)
    arrow(ax, np.zeros(3), 8 * u, U_COLOR, lw=1.0, scale=7)
    arrow(ax, np.zeros(3), 7.5 * v, V_COLOR, lw=1.0, scale=7)
    label(ax, 10.8 * n, "to the\nsource", ha="center", va="top", color=GREY_TEXT, fontsize=8)
    label(ax, 9.0 * u, "u", ha="left", va="center", color=U_COLOR, style="italic", fontsize=8)
    label(ax, 8.6 * v, "v", ha="center", va="bottom", color=V_COLOR, style="italic", fontsize=8)
    pr = ring(ax, 7.0 * n, n, v, 1.4, PARAM_COLOR)
    pp = ring(ax, 6.5 * u, u, v, 1.4, PARAM_COLOR)
    py = ring(ax, 5.8 * v, v, n, 1.4, PARAM_COLOR)
    leader(ax, pr[30], "rotDetector[0], roll:\nin its own plane", -30, -16, PARAM_COLOR, ha="right", va="top",
           fontsize=8, points=True)
    leader(ax, pp[45], "[1], pitch: about u", 22, -12, PARAM_COLOR, va="top", fontsize=8, points=True)
    leader(ax, py[15], "[2], yaw: about v", 26, 6, PARAM_COLOR, fontsize=8, points=True)
    ax.set_title("geo.rotDetector = (roll, pitch, yaw):\nthe detector turns about its own centre", loc="left",
                 fontsize=8.5, color=PARAM_COLOR)
    inset_limits(ax, np.vstack([corners, 11.5 * n, 9.0 * u, 9.0 * v]))


def axes_triad(ax, length, names, color="black", offset=1.2):
    for k in range(3):
        e = np.zeros(3)
        e[k] = length
        arrow(ax, np.zeros(3), e, color, lw=0.9, scale=8, zorder=5)
        label(ax, offset * e, names[k], ha="center", va="center", color=color, style="italic")


def finish(fig, ax, vec, n_detector):
    """Same limits in every figure (the scene, the dimension lines and room for labels), so the three overlay."""
    s = vec[0:3]
    pts = np.vstack([detector_corners(vec, n_detector), s, s + [0, 0, -42.0], [[0, 0, -42.0], [0, 0, 18.0]]])
    p = screen(pts)
    ax.set_xlim(p[:, 0].min() - 22, p[:, 0].max() + 14)
    ax.set_ylim(p[:, 1].min() - 2, p[:, 1].max() + 4)
    ax.set_aspect("equal")
    ax.axis("off")


def strip_rows(ax, rows, x_name=0.08, x_value=0.36, x_note=0.62, top=0.9, step=0.2):
    """Monospace "name = value" lines with a grey note each."""
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    for k, (name, value, note, color) in enumerate(rows):
        y = top - k * step
        ax.text(x_name, y, name, ha="left", va="center", color=color, **MONO)
        ax.text(x_value, y, "= " + value, ha="left", va="center", color=color, **MONO)
        ax.text(x_note, y, note, ha="left", va="center", color=GREY_TEXT, fontsize=8)


def tigre_figure(geo, angles):
    vec = from_TIGRE_to_vector(geo, angles)[0]
    s, d, u, v = vec[0:3], vec[3:6], vec[6:9], vec[9:12]
    fig = plt.figure(figsize=(8.0, 9.4))
    ax = fig.add_axes([0.0, 0.47, 1.0, 0.53])
    hit = scene(ax, vec, geo.nDetector)
    axes_triad(ax, 19.0, ("x", "y", "z"))
    leader(ax, np.zeros(3), "origin O", -12.0, -13.0, "black", ha="right", va="top")
    alpha = angles[0]
    pts = arc(ax, 30.0, 0.0, alpha, PARAM_COLOR)
    leader(ax, pts[len(pts) // 2], "α = angles[i, 0]", 14.0, 9.0, PARAM_COLOR)
    dimension(ax, np.zeros(3), s, 20.0, "DSO", at=0.5)
    dimension(ax, hit, s, 32.0, "DSD", at=0.28)
    centred_detector(ax, vec, geo.nDetector, hit, PARAM_COLOR)
    leader(ax, (hit + d) / 2, "offDetector", -34.0, 4.0, PARAM_COLOR, ha="right")
    leader(ax, detector_corners(np.r_[vec[:3], hit, vec[6:]], geo.nDetector)[0], "centred detector", -14.0, -4.0,
           PARAM_COLOR, ha="right", va="top", fontsize=8)
    corner = detector_corners(vec, geo.nDetector)[0]
    arrow(ax, corner, corner + 1.6 * u, U_COLOR, lw=1.3, scale=9)
    arrow(ax, corner, corner + 1.6 * v, V_COLOR, lw=1.3, scale=9)
    label(ax, corner + 1.75 * u, "u", dx=3.0, dy=-3.5, ha="left", va="top", color=U_COLOR, style="italic")
    label(ax, corner + 1.75 * v, "v", dx=-9.0, ha="right", va="center", color=V_COLOR, style="italic")
    label(ax, s, "source", dy=2.5, ha="center", va="bottom", color=SOURCE_COLOR)
    label(ax, detector_corners(vec, geo.nDetector)[2], "detector", dx=1.0, ha="left", va="top")
    finish(fig, ax, vec, geo.nDetector)
    euler_inset(fig.add_axes([0.03, 0.235, 0.44, 0.2]))
    detector_rotation_inset(fig.add_axes([0.53, 0.235, 0.44, 0.2]))

    strip = fig.add_axes([0.0, 0.0, 1.0, 0.2])
    rows = [
        ("geo.DSO", "%g" % geo.DSO, "source to origin O (the image centre, when offOrigin = 0)", PARAM_COLOR),
        ("geo.DSD", "%g" % geo.DSD, "source to detector, along the central ray", PARAM_COLOR),
        ("angles[i]", "(%.4f, 0, 0)" % alpha, "(α, θ, ψ) in radians; here α = %.2f° about z, θ = ψ = 0"
         % np.degrees(alpha), PARAM_COLOR),
        ("geo.offDetector", "(%g, %g)" % tuple(np.ravel(geo.offDetector)),
         "(v, u): shift of the detector from its centred position", PARAM_COLOR),
        ("geo.rotDetector", "(0, 0, 0)", "(roll, pitch, yaw) in radians, about its centre (here none)", PARAM_COLOR),
        ("geo.offOrigin", "(0, 0, 0)", "shift of the image centre from O (here none)", PARAM_COLOR),
        ("geo.COR", "0", "sideways shift of source and detector (here none)", PARAM_COLOR),
    ]
    strip_rows(strip, rows, x_value=0.27, x_note=0.48, top=0.95, step=0.135)
    return fig


def vectors_figure(geo, angles):
    vec = from_TIGRE_to_vector(geo, angles)[0]
    first = from_TIGRE_to_vector(geo, angles, detector_reference="first_pixel")[0]
    s, d, u, v, p0 = vec[0:3], vec[3:6], vec[6:9], vec[9:12], first[3:6]
    fig = plt.figure(figsize=(8.0, 6.2))
    ax = fig.add_axes([0.0, 0.3, 1.0, 0.7])
    scene(ax, vec, geo.nDetector)
    axes_triad(ax, 19.0, ("x", "y", "z"))
    ax.add_patch(Polygon(screen(detector_corners(vec, geo.nDetector, rows=(0, 0), cols=(0, 0))), closed=True,
                         facecolor=PIXEL0_FILL, edgecolor=DETECTOR_EDGE, lw=0.6, zorder=3.5))
    arrow(ax, p0, p0 + u, U_COLOR)
    arrow(ax, p0, p0 + v, V_COLOR)
    ax.plot(*screen(d), marker="o", ms=4.5, color=D_COLOR, zorder=7)
    ax.plot(*screen(p0), marker="o", ms=3, color="black", zorder=7)
    label(ax, s, "s: source\nvectors[i, 0:3]", dx=2.5, dy=-2.0, ha="left", va="top", color=SOURCE_COLOR)
    top = detector_corners(vec, geo.nDetector)[2]
    ds, ts = screen(d), screen(top)
    ax.annotate("d: detector centre\nvectors[i, 3:6]", xy=ds, xytext=(ts[0] + 4, ts[1]), ha="left", va="top",
                fontsize=9, color=D_COLOR, zorder=8,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=GREY_TEXT, shrinkA=2, shrinkB=3))
    leader(ax, p0 + u, "u: to the next column\nvectors[i, 6:9]", 6.0, -20.0, U_COLOR, va="top")
    leader(ax, p0 + v, "v: to the next row\nvectors[i, 9:12]", -14.0, 6.0, V_COLOR, ha="right", va="bottom")
    leader(ax, p0, "pixel\n(row 0, column 0)", -14.0, -6.0, GREY_TEXT, ha="right", va="top", fontsize=8)
    finish(fig, ax, vec, geo.nDetector)

    strip = fig.add_axes([0.0, 0.0, 1.0, 0.24])
    strip.axis("off")
    strip.set_xlim(0, 1)
    strip.set_ylim(0, 1)
    groups = (("s", "source", "0:3", SOURCE_COLOR), ("d", "detector centre", "3:6", D_COLOR),
              ("u", "next column", "6:9", U_COLOR), ("v", "next row", "9:12", V_COLOR))
    x_start, cell = 0.19, 0.056
    strip.text(x_start - 0.015, 0.62, "vectors[i] =", ha="right", va="center", **MONO)
    strip.text(x_start - 0.015, 0.30, "index:", ha="right", va="center", color=GREY_TEXT, **MONO)
    for g, (name, what, py, color) in enumerate(groups):
        x0 = x_start + g * 3 * cell
        for k in range(3):
            x = x0 + (k + 0.5) * cell
            value = vec[3 * g + k]
            strip.text(x, 0.62, "%g" % (0.0 if abs(value) < 1e-9 else round(value, 4)), ha="center", va="center",
                       color=color, **MONO)
            strip.text(x, 0.30, str(3 * g + k), ha="center", va="center", color=GREY_TEXT, **MONO)
        strip.add_patch(Rectangle((x0 + 0.004, 0.47), 3 * cell - 0.008, 0.30, fill=False, edgecolor=color, lw=1.0))
        strip.text(x0 + 1.5 * cell, 0.86, "%s  (%s)" % (name, what), ha="center", va="bottom", fontsize=9,
                   color=color)
        strip.text(x0 + 1.5 * cell, 0.10, "vectors[i, %s]" % py, ha="center", va="center", color=color, **MONO)
    strip.text(x_start + 12 * cell + 0.015, 0.62, "one row per view i:\nvectors has shape (N, 12)",
               ha="left", va="center", fontsize=8, color=GREY_TEXT)
    strip.text(x_start + 12 * cell + 0.015, 0.10, "MATLAB counts from 1:\nvectors(i, 1:3) ... (i, 10:12)",
               ha="left", va="center", fontsize=8, color=GREY_TEXT)
    return fig


def rtk_figure(geo, angles):
    vec = from_TIGRE_to_vector(geo, angles)[0]
    rtk, origin = tigre_geo_to_rtk_geo(geo, angles)
    s, d, u, v = vec[0:3], vec[3:6], vec[6:9], vec[9:12]
    fig = plt.figure(figsize=(8.0, 6.2))
    ax = fig.add_axes([0.0, 0.3, 1.0, 0.7])
    hit = scene(ax, vec, geo.nDetector)
    # RTK's axes, drawn in TIGRE's world: RTK (x, y, z) = TIGRE (y, z, x)
    for e, name in ((np.array([0, 19.0, 0]), "x"), (np.array([0, 0, 19.0]), "y"), (np.array([19.0, 0, 0]), "z")):
        arrow(ax, np.zeros(3), e, RTK_COLOR, lw=0.9, scale=8, zorder=5)
        label(ax, 1.2 * e, name, ha="center", va="center", color=RTK_COLOR, style="italic")
    leader(ax, np.array([0, 0, 17.0]), "rotation axis", 12.0, 6.0, RTK_COLOR)
    leader(ax, np.zeros(3), "isocentre", -12.0, -13.0, "black", ha="right", va="top")
    gantry = np.radians(rtk["GantryAngle"][0])
    pts = arc(ax, 30.0, 0.0, gantry, RTK_COLOR)
    leader(ax, pts[len(pts) // 2], "GantryAngle", 14.0, 9.0, RTK_COLOR)
    dimension(ax, np.zeros(3), s, 20.0, "SourceToIsocenterDistance", color=RTK_COLOR, at=0.48)
    dimension(ax, hit, s, 32.0, "SourceToDetectorDistance", color=RTK_COLOR, at=0.28)
    centred_detector(ax, vec, geo.nDetector, hit, RTK_COLOR)
    leader(ax, (hit + d) / 2, "ProjectionOffset (X, Y)", -34.0, 4.0, RTK_COLOR, ha="right")
    corner = detector_corners(vec, geo.nDetector)[0]
    arrow(ax, corner, corner + 1.6 * u, U_COLOR, lw=1.3, scale=9)
    arrow(ax, corner, corner + 1.6 * v, V_COLOR, lw=1.3, scale=9)
    label(ax, corner + 1.75 * u, "u (along x)", dx=3.0, dy=-3.5, ha="left", va="top", color=U_COLOR)
    label(ax, corner + 1.75 * v, "v (along y)", dx=-9.0, ha="right", va="center", color=V_COLOR)
    label(ax, s, "source", dy=2.5, ha="center", va="bottom", color=SOURCE_COLOR)
    label(ax, detector_corners(vec, geo.nDetector)[2], "detector", dx=1.0, ha="left", va="top")
    finish(fig, ax, vec, geo.nDetector)

    strip = fig.add_axes([0.0, 0.0, 1.0, 0.26])
    rows = [
        ("GantryAngle", "%.2f" % rtk["GantryAngle"][0], "degrees, about RTK's y axis (TIGRE's z): TIGRE's α",
         RTK_COLOR),
        ("OutOfPlaneAngle, InPlaneAngle", "0, 0", "degrees, about x, then about z", RTK_COLOR),
        ("SourceToIsocenterDistance", "%g" % rtk["SourceToIsocenterDistance"][0], "TIGRE's DSO", RTK_COLOR),
        ("SourceToDetectorDistance", "%g" % rtk["SourceToDetectorDistance"][0], "TIGRE's DSD", RTK_COLOR),
        ("ProjectionOffsetX, Y", "%g, %g" % (rtk["ProjectionOffsetX"][0], rtk["ProjectionOffsetY"][0]),
         "TIGRE's offDetector (u, v); SourceOffsetX, Y = 0, 0", RTK_COLOR),
        ("first pixel (MetaImage Offset)", "%g, %g" % origin, "kept with the projections, not in geometry.xml",
         GREY_TEXT),
    ]
    strip_rows(strip, rows, x_value=0.41, x_note=0.55, top=0.95, step=0.17)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default="docs/user-guide/images", help="output folder")
    args = parser.parse_args()
    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans"})
    geo, angles = example_scan()
    for name, make in (("tigre", tigre_figure), ("vectors", vectors_figure), ("rtk", rtk_figure)):
        fig = make(geo, angles)
        fig.savefig(out / ("geometry-%s.png" % name), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print("saved", out / ("geometry-%s.png" % name))


if __name__ == "__main__":
    main()
