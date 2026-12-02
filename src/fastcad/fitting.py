"""Globally checked analytical primitive estimates, without assuming design intent."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

from fastcad.geometry import GeometryError


@dataclass(frozen=True)
class CylinderFit:
    axis: tuple[float, float, float]
    center: tuple[float, float, float]
    radius_mm: float
    maximum_vertex_residual_mm: float
    rms_vertex_residual_mm: float
    angular_coverage_degrees: float


def fit_cylinder(vertices: np.ndarray, facet_normals: np.ndarray, areas: np.ndarray,
                 maximum_residual: float, minimum_coverage_degrees: float = 120) -> CylinderFit:
    """Fit a cylinder to a pre-selected connected surface patch.

    Selection and curved B-rep trimming are separate operations. A good fit by
    itself does not authorize emitting a cylindrical STEP face.
    """
    points = np.asarray(vertices, dtype=float)
    normals = np.asarray(facet_normals, dtype=float)
    weights = np.asarray(areas, dtype=float)
    if len(points) < 6 or len(normals) < 4 or not np.isfinite(points).all():
        raise GeometryError("FIT_UNDERCONSTRAINED: insufficient finite cylinder support")
    matrix = (normals * weights[:, None]).T @ normals
    eigenvalues, eigenvectors = np.linalg.eigh(matrix)
    if eigenvalues[1] < 1e-9 * max(eigenvalues[-1], 1e-15):
        raise GeometryError("FIT_UNDERCONSTRAINED: normals do not determine cylinder axis")
    axis0 = eigenvectors[:, 0]
    origin = np.mean(points, axis=0)
    basis1 = eigenvectors[:, 1]
    basis2 = np.cross(axis0, basis1)
    basis2 /= np.linalg.norm(basis2)
    uv = np.column_stack(((points - origin) @ basis1, (points - origin) @ basis2))
    initial = np.linalg.lstsq(np.column_stack((2 * uv, np.ones(len(uv)))),
                              np.sum(uv * uv, axis=1), rcond=None)[0]
    center2 = initial[:2]
    radius0 = np.mean(np.linalg.norm(uv - center2, axis=1))
    if radius0 <= 0:
        raise GeometryError("FIT_UNDERCONSTRAINED: zero radius")

    def parameters(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        axis = axis0 + x[0] * basis1 + x[1] * basis2
        axis /= np.linalg.norm(axis)
        # Gauge: reference point lies on a plane through origin normal to axis.
        center = origin + x[2] * basis1 + x[3] * basis2
        center -= axis * np.dot(center - origin, axis)
        return axis, center, float(x[4])

    def residual(x: np.ndarray) -> np.ndarray:
        axis, center, radius = parameters(x)
        delta = points - center
        radial = delta - np.outer(delta @ axis, axis)
        return np.linalg.norm(radial, axis=1) - radius

    fitted = least_squares(residual, [0, 0, center2[0], center2[1], radius0],
                           bounds=([-1, -1, -np.inf, -np.inf, 1e-12],
                                   [1, 1, np.inf, np.inf, np.inf]), max_nfev=300)
    axis, center, radius = parameters(fitted.x)
    errors = residual(fitted.x)
    if not fitted.success or np.max(np.abs(errors)) > maximum_residual:
        raise GeometryError("CYLINDER_FIT_EXCEEDS_TOLERANCE")
    delta = points - center
    radial = delta - np.outer(delta @ axis, axis)
    angles = np.mod(np.arctan2(radial @ basis2, radial @ basis1), 2 * np.pi)
    sorted_angles = np.sort(angles)
    coverage = 360 - float(np.rad2deg(np.max(np.diff(np.r_[sorted_angles,
                                                              sorted_angles[0] + 2 * np.pi]))))
    if coverage < minimum_coverage_degrees:
        raise GeometryError("FIT_UNDERCONSTRAINED: short circular arc is ambiguous")
    return CylinderFit((float(axis[0]), float(axis[1]), float(axis[2])),
                       (float(center[0]), float(center[1]), float(center[2])),
                       radius, float(np.max(np.abs(errors))),
                       float(np.sqrt(np.mean(errors**2))), coverage)
