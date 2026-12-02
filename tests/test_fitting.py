import numpy as np
import pytest

from fastcad.fitting import fit_cylinder
from fastcad.geometry import GeometryError


def cylinder_samples(arc=2 * np.pi):
    theta = np.linspace(0, arc, 32, endpoint=False)
    basis = np.stack((np.cos(theta), np.sin(theta)), axis=1)
    points = np.array([[3 + 4 * u, -7 + 4 * v, z]
                       for z in (-5.0, 5.0) for u, v in basis])
    normals = np.array([[u, v, 0.0] for u, v in basis])
    return points, normals


def test_fits_rotated_cylinder():
    points, normals = cylinder_samples()
    axis = np.array([1.0, 2.0, 3.0])
    axis /= np.linalg.norm(axis)
    from scipy.spatial.transform import Rotation

    rotation = Rotation.from_rotvec(axis * 0.62)
    fitted = fit_cylinder(rotation.apply(points), rotation.apply(normals),
                          np.ones(len(normals)), 1e-5)
    assert fitted.radius_mm == pytest.approx(4, abs=1e-6)
    assert abs(np.dot(fitted.axis, rotation.apply([0, 0, 1]))) == pytest.approx(1, abs=1e-6)
    assert fitted.maximum_vertex_residual_mm < 1e-6


def test_rejects_short_arc():
    points, normals = cylinder_samples(arc=0.15)
    with pytest.raises(GeometryError, match="FIT_UNDERCONSTRAINED"):
        fit_cylinder(points, normals, np.ones(len(normals)), 1e-5)
