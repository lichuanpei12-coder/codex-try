"""Build and visualize the bent-pipe NURBS volume from geometry_NURBS.m.

The control points, weights, and knot vectors are copied from the MATLAB
script, but the NURBS evaluation is implemented directly in Python.
Run:

    python geometry_nurbs.py
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product

import matplotlib.pyplot as plt
import numpy as np


@dataclass(frozen=True)
class NURBSVolume:
    """A 3D NURBS volume stored with Cartesian control points and weights."""

    points: np.ndarray
    weights: np.ndarray
    knots: tuple[np.ndarray, np.ndarray, np.ndarray]
    degrees: tuple[int, int, int]

    @property
    def shape(self) -> tuple[int, int, int]:
        return self.weights.shape


def bspline_basis(i: int, degree: int, u: float, knots: np.ndarray) -> float:
    """Cox-de Boor B-spline basis function."""
    if degree == 0:
        is_in_span = knots[i] <= u < knots[i + 1]
        is_at_end = np.isclose(u, knots[-1]) and np.isclose(knots[i + 1], knots[-1])
        return 1.0 if is_in_span or is_at_end else 0.0

    value = 0.0
    left_den = knots[i + degree] - knots[i]
    right_den = knots[i + degree + 1] - knots[i + 1]

    if left_den > 0.0:
        value += (u - knots[i]) / left_den * bspline_basis(i, degree - 1, u, knots)
    if right_den > 0.0:
        value += (knots[i + degree + 1] - u) / right_den * bspline_basis(
            i + 1, degree - 1, u, knots
        )

    return value


def basis_vector(u: float, degree: int, knots: np.ndarray, npts: int) -> np.ndarray:
    return np.array([bspline_basis(i, degree, u, knots) for i in range(npts)])


def evaluate_volume(volume: NURBSVolume, u: float, v: float, w: float) -> np.ndarray:
    """Evaluate one Cartesian point on the NURBS volume."""
    bu = basis_vector(u, volume.degrees[0], volume.knots[0], volume.shape[0])
    bv = basis_vector(v, volume.degrees[1], volume.knots[1], volume.shape[1])
    bw = basis_vector(w, volume.degrees[2], volume.knots[2], volume.shape[2])

    numerator = np.zeros(3)
    denominator = 0.0

    for i, j, k in product(range(volume.shape[0]), range(volume.shape[1]), range(volume.shape[2])):
        coeff = bu[i] * bv[j] * bw[k] * volume.weights[i, j, k]
        numerator += coeff * volume.points[i, j, k]
        denominator += coeff

    if np.isclose(denominator, 0.0):
        raise ZeroDivisionError("NURBS weight denominator is zero at this parameter.")

    return numerator / denominator


def evaluate_grid(
    volume: NURBSVolume,
    us: np.ndarray,
    vs: np.ndarray,
    ws: np.ndarray,
) -> np.ndarray:
    grid = np.empty((len(us), len(vs), len(ws), 3))
    for iu, u in enumerate(us):
        for iv, v in enumerate(vs):
            for iw, w in enumerate(ws):
                grid[iu, iv, iw] = evaluate_volume(volume, float(u), float(v), float(w))
    return grid


def build_bent_pipe() -> NURBSVolume:
    """Create the same bent-pipe NURBS volume as geometry_NURBS.m."""
    knots1 = np.array([0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1], dtype=float)
    knots2 = np.array([0, 0, 1, 1], dtype=float)
    knots3 = np.array([0, 0, 0, 0.5, 0.5, 1, 1, 1], dtype=float)

    coefs = np.zeros((9, 2, 5, 4), dtype=float)
    sqrt2 = np.sqrt(2.0)

    data = {
        0: [
            [[1, 0, 4, 1], [2, 0, 4, 1]],
            [[1, 0, 2.5, 1], [2, 0, 2.5, 1]],
            [[1, 0, 1, 1], [2, 0, 1, 1]],
            [[1, 0, -1, 1 / sqrt2], [2, 0, 0, 1 / sqrt2]],
            [[3, 0, -1, 1], [3, 0, 0, 1]],
        ],
        1: [
            [[1, 1, 4, 1 / sqrt2], [2, 2, 4, 1 / sqrt2]],
            [[1, 1, 2.5, 1 / sqrt2], [2, 2, 2.5, 1 / sqrt2]],
            [[1, 1, 1, 1 / sqrt2], [2, 2, 1, 1 / sqrt2]],
            [[1, 1, -1, 1 / 2], [2, 2, 0, 1 / 2]],
            [[3, 1, -1, 1 / sqrt2], [3, 2, 0, 1 / sqrt2]],
        ],
        2: [
            [[0, 1, 4, 1], [0, 2, 4, 1]],
            [[0, 1, 2.5, 1], [0, 2, 2.5, 1]],
            [[0, 1, 1, 1], [0, 2, 1, 1]],
            [[0, 1, -2, 1 / sqrt2], [0, 2, -2, 1 / sqrt2]],
            [[3, 1, -2, 1], [3, 2, -2, 1]],
        ],
        3: [
            [[-1, 1, 4, 1 / sqrt2], [-2, 2, 4, 1 / sqrt2]],
            [[-1, 1, 2.5, 1 / sqrt2], [-2, 2, 2.5, 1 / sqrt2]],
            [[-1, 1, 1, 1 / sqrt2], [-2, 2, 1, 1 / sqrt2]],
            [[-1, 1, -3, 1 / 2], [-2, 2, -4, 1 / 2]],
            [[3, 1, -3, 1 / sqrt2], [3, 2, -4, 1 / sqrt2]],
        ],
        4: [
            [[-1, 0, 4, 1], [-2, 0, 4, 1]],
            [[-1, 0, 2.5, 1], [-2, 0, 2.5, 1]],
            [[-1, 0, 1, 1], [-2, 0, 1, 1]],
            [[-1, 0, -3, 1 / sqrt2], [-2, 0, -4, 1 / sqrt2]],
            [[3, 0, -3, 1], [3, 0, -4, 1]],
        ],
        5: [
            [[-1, -1, 4, 1 / sqrt2], [-2, -2, 4, 1 / sqrt2]],
            [[-1, -1, 2.5, 1 / sqrt2], [-2, -2, 2.5, 1 / sqrt2]],
            [[-1, -1, 1, 1 / sqrt2], [-2, -2, 1, 1 / sqrt2]],
            [[-1, -1, -3, 1 / 2], [-2, -2, -4, 1 / 2]],
            [[3, -1, -3, 1 / sqrt2], [3, -2, -4, 1 / sqrt2]],
        ],
        6: [
            [[0, -1, 4, 1], [0, -2, 4, 1]],
            [[0, -1, 2.5, 1], [0, -2, 2.5, 1]],
            [[0, -1, 1, 1], [0, -2, 1, 1]],
            [[0, -1, -2, 1 / sqrt2], [0, -2, -2, 1 / sqrt2]],
            [[3, -1, -2, 1], [3, -2, -2, 1]],
        ],
        7: [
            [[1, -1, 4, 1 / sqrt2], [2, -2, 4, 1 / sqrt2]],
            [[1, -1, 2.5, 1 / sqrt2], [2, -2, 2.5, 1 / sqrt2]],
            [[1, -1, 1, 1 / sqrt2], [2, -2, 1, 1 / sqrt2]],
            [[1, -1, -1, 1 / 2], [2, -2, 0, 1 / 2]],
            [[3, -1, -1, 1 / sqrt2], [3, -2, 0, 1 / sqrt2]],
        ],
        8: [
            [[1, 0, 4, 1], [2, 0, 4, 1]],
            [[1, 0, 2.5, 1], [2, 0, 2.5, 1]],
            [[1, 0, 1, 1], [2, 0, 1, 1]],
            [[1, 0, -1, 1 / sqrt2], [2, 0, 0, 1 / sqrt2]],
            [[3, 0, -1, 1], [3, 0, 0, 1]],
        ],
    }

    for i, layers in data.items():
        for k, radial_pair in enumerate(layers):
            for j, point in enumerate(radial_pair):
                coefs[i, j, k] = point

    return NURBSVolume(
        points=coefs[..., :3],
        weights=coefs[..., 3],
        knots=(knots1, knots2, knots3),
        degrees=(2, 1, 2),
    )


def plot_control_net(ax: plt.Axes, volume: NURBSVolume) -> None:
    pts = volume.points
    ax.scatter(pts[..., 0], pts[..., 1], pts[..., 2], color="crimson", s=28, depthshade=False)

    for i in range(volume.shape[0]):
        for j in range(volume.shape[1]):
            ax.plot(pts[i, j, :, 0], pts[i, j, :, 1], pts[i, j, :, 2], "k--", linewidth=0.7)
        for k in range(volume.shape[2]):
            ax.plot(pts[i, :, k, 0], pts[i, :, k, 1], pts[i, :, k, 2], "k--", linewidth=0.7)

    for j in range(volume.shape[1]):
        for k in range(volume.shape[2]):
            ax.plot(pts[:, j, k, 0], pts[:, j, k, 1], pts[:, j, k, 2], "k--", linewidth=0.7)


def plot_boundary_surfaces(ax: plt.Axes, volume: NURBSVolume, samples: int = 31) -> None:
    params = np.linspace(0.0, 1.0, samples)
    face_specs = [
        ("u", 0.0),
        ("u", 1.0),
        ("v", 0.0),
        ("v", 1.0),
        ("w", 0.0),
        ("w", 1.0),
    ]

    for fixed_axis, fixed_value in face_specs:
        surface = np.empty((samples, samples, 3))
        for a, first in enumerate(params):
            for b, second in enumerate(params):
                if fixed_axis == "u":
                    surface[a, b] = evaluate_volume(volume, fixed_value, first, second)
                elif fixed_axis == "v":
                    surface[a, b] = evaluate_volume(volume, first, fixed_value, second)
                else:
                    surface[a, b] = evaluate_volume(volume, first, second, fixed_value)

        ax.plot_surface(
            surface[:, :, 0],
            surface[:, :, 1],
            surface[:, :, 2],
            color="#7db7d8",
            alpha=0.46,
            linewidth=0,
            antialiased=True,
            shade=True,
        )


def set_equal_axes(ax: plt.Axes, points: np.ndarray) -> None:
    mins = points.reshape(-1, 3).min(axis=0)
    maxs = points.reshape(-1, 3).max(axis=0)
    center = (mins + maxs) / 2.0
    radius = (maxs - mins).max() / 2.0
    ax.set_xlim(center[0] - radius, center[0] + radius)
    ax.set_ylim(center[1] - radius, center[1] + radius)
    ax.set_zlim(center[2] - radius, center[2] + radius)


def main() -> None:
    volume = build_bent_pipe()
    sample_points = evaluate_grid(
        volume,
        np.linspace(0.0, 1.0, 9),
        np.linspace(0.0, 1.0, 3),
        np.linspace(0.0, 1.0, 7),
    )

    fig = plt.figure(figsize=(9, 7))
    ax = fig.add_subplot(111, projection="3d")
    plot_boundary_surfaces(ax, volume)
    plot_control_net(ax, volume)
    set_equal_axes(ax, sample_points)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_zlabel("Z")
    ax.set_title("Bent Pipe NURBS Volume")
    ax.view_init(elev=25, azim=-45)
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
