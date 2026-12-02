"""Numerical mesh processing, independent of the CAD kernel."""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import trimesh
from shapely.geometry import Polygon


class GeometryError(ValueError):
    """A named, non-silent failure of reconstruction."""


@dataclass
class Mesh:
    vertices: np.ndarray
    triangles: np.ndarray
    source_triangles: int


@dataclass
class Segmentation:
    labels: np.ndarray
    normals: np.ndarray
    offsets: np.ndarray
    loops: list[list[list[int]]]
    components: list[list[int]]


def load_mesh(path: Path, units: str) -> Mesh:
    scale = {"mm": 1.0, "cm": 10.0, "m": 1000.0, "in": 25.4}.get(units)
    if scale is None:
        raise GeometryError("INPUT_UNITS_REQUIRED: choose mm, cm, m or in")
    try:
        source = trimesh.load(path, file_type="stl", process=False, force="mesh")
    except Exception as exc:
        raise GeometryError(f"STL_READ_FAILED: {exc}") from exc
    if not isinstance(source, trimesh.Trimesh) or len(source.faces) == 0:
        raise GeometryError("EMPTY_MESH: STL contains no triangles")
    points = np.asarray(source.vertices, dtype=np.float64) * scale
    if not np.isfinite(points).all():
        raise GeometryError("NONFINITE_VERTEX: STL contains NaN or infinite coordinates")
    vertices, inverse = np.unique(points, axis=0, return_inverse=True)
    triangles = inverse[np.asarray(source.faces, dtype=np.int64)]
    if np.any((triangles[:, 0] == triangles[:, 1]) |
              (triangles[:, 1] == triangles[:, 2]) |
              (triangles[:, 2] == triangles[:, 0])):
        raise GeometryError("DEGENERATE_TRIANGLE: coincident corners")
    areas = np.linalg.norm(np.cross(vertices[triangles[:, 1]] - vertices[triangles[:, 0]],
                                    vertices[triangles[:, 2]] - vertices[triangles[:, 0]]), axis=1)
    if np.any(areas <= 1e-14):
        raise GeometryError("DEGENERATE_TRIANGLE: zero-area triangle")
    unique = np.sort(triangles, axis=1)
    if len(np.unique(unique, axis=0)) != len(triangles):
        raise GeometryError("DUPLICATE_TRIANGLE: repeated geometric facet")
    return Mesh(vertices, triangles, len(triangles))


def orient_and_adjacency(mesh: Mesh) -> tuple[list[list[int]], list[list[int]]]:
    """Orient faces and return edge-adjacent faces and connected components."""
    faces = mesh.triangles
    edges: dict[tuple[int, int], list[tuple[int, int]]] = defaultdict(list)
    for i, (a, b, c) in enumerate(faces):
        for u, v in ((a, b), (b, c), (c, a)):
            edges[(min(u, v), max(u, v))].append((i, 1 if u < v else -1))
    if any(len(uses) != 2 for uses in edges.values()):
        wrong = sum(len(uses) == 1 for uses in edges.values())
        over = sum(len(uses) > 2 for uses in edges.values())
        raise GeometryError(f"NONMANIFOLD_OR_OPEN_MESH: {wrong} open, {over} overused edges")
    neighbors: list[list[int]] = [[] for _ in faces]
    parity: list[list[tuple[int, int]]] = [[] for _ in faces]
    for uses in edges.values():
        (i, si), (j, sj) = uses
        neighbors[i].append(j)
        neighbors[j].append(i)
        relative = int(si == sj)
        parity[i].append((j, relative))
        parity[j].append((i, relative))
    # Two closed sheets touching only at a vertex have manifold edges but
    # nonmanifold vertex links; reject rather than claiming one material body.
    incident: dict[int, list[int]] = defaultdict(list)
    for i, face in enumerate(faces):
        for vertex in face:
            incident[int(vertex)].append(i)
    for vertex, fan in incident.items():
        allowed = set(fan)
        visited = {fan[0]}
        fan_stack = [fan[0]]
        while fan_stack:
            for adjacent in neighbors[fan_stack.pop()]:
                if adjacent in allowed and adjacent not in visited:
                    visited.add(adjacent)
                    fan_stack.append(adjacent)
        if len(visited) != len(allowed):
            raise GeometryError(f"NONMANIFOLD_VERTEX: disconnected fan at vertex {vertex}")
    flips: np.ndarray = np.full(len(faces), -1, dtype=np.int8)
    components = []
    for seed in range(len(faces)):
        if flips[seed] != -1:
            continue
        flips[seed] = 0
        queue = deque([seed])
        component = []
        while queue:
            i = queue.popleft()
            component.append(i)
            for j, relative in parity[i]:
                expected = int(flips[i]) ^ relative
                if flips[j] == -1:
                    flips[j] = expected
                    queue.append(j)
                elif flips[j] != expected:
                    raise GeometryError("INCONSISTENT_WINDING: non-orientable mesh")
        components.append(component)
    for i_value in np.flatnonzero(flips):
        i = int(i_value)
        faces[i, 1], faces[i, 2] = faces[i, 2], faces[i, 1]
    for component in components:
        tri = faces[component]
        vol = float(np.einsum("ij,ij->", mesh.vertices[tri[:, 0]],
                              np.cross(mesh.vertices[tri[:, 1]], mesh.vertices[tri[:, 2]]))) / 6
        if abs(vol) < 1e-15:
            raise GeometryError("ZERO_VOLUME: oriented component has no enclosed volume")
        if vol < 0:
            faces[np.ix_(component, [1, 2])] = faces[np.ix_(component, [2, 1])]
    if len(components) > 1:
        for i, ci in enumerate(components):
            mi = trimesh.Trimesh(vertices=mesh.vertices, faces=faces[ci], process=False)
            for cj in components[i + 1:]:
                mj = trimesh.Trimesh(vertices=mesh.vertices, faces=faces[cj], process=False)
                if (np.all(mi.bounds[0] < mj.bounds[1]) and
                    np.all(mj.bounds[0] < mi.bounds[1]) and
                    (mi.contains(mesh.vertices[faces[cj[0], 0]][None, :])[0] or
                     mj.contains(mesh.vertices[faces[ci[0], 0]][None, :])[0])):
                    raise GeometryError("NESTED_SHELLS_UNSUPPORTED: cavity shell is not a second solid")
    return neighbors, components


def planar_regions(mesh: Mesh, neighbors: list[list[int]], components: list[list[int]],
                   tolerance: float, angle_degrees: float = 0.1) -> Segmentation:
    points, faces = mesh.vertices, mesh.triangles
    cross = np.cross(points[faces[:, 1]] - points[faces[:, 0]],
                     points[faces[:, 2]] - points[faces[:, 0]])
    area2 = np.linalg.norm(cross, axis=1)
    normals = cross / area2[:, None]
    labels: np.ndarray = np.full(len(faces), -1, dtype=np.int64)
    region_normals: list[np.ndarray] = []
    region_offsets: list[float] = []
    cos_gate = float(np.cos(np.deg2rad(angle_degrees)))
    for seed in range(len(faces)):
        if labels[seed] >= 0:
            continue
        n = normals[seed]
        d = float(n @ points[faces[seed, 0]])
        group = len(region_normals)
        queue = deque([seed])
        labels[seed] = group
        members = []
        while queue:
            i = queue.popleft()
            members.append(i)
            for j in neighbors[i]:
                if labels[j] != -1 or normals[j] @ n < cos_gate:
                    continue
                if np.max(np.abs(points[faces[j]] @ n - d)) > tolerance:
                    continue
                labels[j] = group
                queue.append(j)
        # Globally check the fitted plane, not merely pairwise adjacent normals.
        verts = np.unique(faces[members])
        weights = np.bincount(faces[members].ravel(), weights=np.repeat(area2[members], 3),
                              minlength=len(points))[verts]
        center = np.average(points[verts], axis=0, weights=weights)
        centered = points[verts] - center
        covariance = (centered * weights[:, None]).T @ centered
        fitted = np.linalg.eigh(covariance)[1][:, 0]
        if fitted @ n < 0:
            fitted = -fitted
        offset = float(fitted @ center)
        if (np.max(np.abs(points[verts] @ fitted - offset)) > tolerance or
                np.min(normals[members] @ fitted) < cos_gate):
            # A seed-fixed growth can produce a region marginally outside the fitted
            # plane. Reject rather than silently accepting a bent surface.
            raise GeometryError("PLANE_FIT_EXCEEDS_TOLERANCE: region not globally planar")
        region_normals.append(fitted)
        region_offsets.append(offset)
    loops = extract_loops(mesh, labels, len(region_normals))
    return Segmentation(labels, np.asarray(region_normals), np.asarray(region_offsets), loops,
                        components)


def extract_loops(mesh: Mesh, labels: np.ndarray, count: int) -> list[list[list[int]]]:
    membership: dict[int, set[int]] = defaultdict(set)
    for face_id, triangle in enumerate(mesh.triangles):
        for vertex in triangle:
            membership[int(vertex)].add(int(labels[face_id]))
    edge_owner: dict[tuple[int, int], list[tuple[int, int, int]]] = defaultdict(list)
    for face_id, (a, b, c) in enumerate(mesh.triangles):
        for u, v in ((a, b), (b, c), (c, a)):
            edge_owner[(min(u, v), max(u, v))].append((int(labels[face_id]), int(u), int(v)))
    boundary: list[list[tuple[int, int]]] = [[] for _ in range(count)]
    for uses in edge_owner.values():
        if len(uses) != 2:
            raise GeometryError("TOPOLOGY_CHANGED: incomplete edge incidence")
        if uses[0][0] != uses[1][0]:
            for region, u, v in uses:
                boundary[region].append((u, v))
    result = []
    for region_edges in boundary:
        outgoing: dict[int, list[int]] = defaultdict(list)
        for u, v in region_edges:
            outgoing[u].append(v)
        if any(len(v) != 1 for v in outgoing.values()):
            raise GeometryError("BOUNDARY_BRANCH: region has pinched or ambiguous loops")
        pending = set(region_edges)
        region_loops = []
        while pending:
            start = min(pending)
            u, v = start
            loop = [u]
            while (u, v) in pending:
                pending.remove((u, v))
                loop.append(v)
                if v == loop[0]:
                    break
                if v not in outgoing:
                    raise GeometryError("BOUNDARY_OPEN: broken region boundary")
                u, v = v, outgoing[v][0]
            if loop[-1] != loop[0] or len(loop) < 4:
                raise GeometryError("BOUNDARY_OPEN: incomplete loop")
            loop = loop[:-1]
            # Delete interior points of a shared straight chain on both incident
            # faces. Corners (three or more support regions) are never deleted.
            # This is an exact-with-scale test, not a tolerance that could erase
            # thin intentional features.
            simplified = []
            scale = max(float(np.ptp(mesh.vertices, axis=0).max()), 1.0)
            for index, vertex in enumerate(loop):
                before = mesh.vertices[loop[index - 1]]
                here = mesh.vertices[vertex]
                after = mesh.vertices[loop[(index + 1) % len(loop)]]
                a, b = here - before, after - here
                collinear = (np.linalg.norm(np.cross(a, b)) <=
                             1e-11 * scale * min(np.linalg.norm(a), np.linalg.norm(b)) and
                             a @ b > 0)
                if len(membership[vertex]) != 2 or not collinear:
                    simplified.append(vertex)
            if len(simplified) < 3:
                raise GeometryError("BOUNDARY_INVALID: simplified wire collapsed")
            region_loops.append(simplified)
        result.append(region_loops)
    return result


def classify_loops(vertices: np.ndarray, loops: list[list[int]], normal: np.ndarray
                   ) -> list[tuple[list[int], list[list[int]]]]:
    """Return outer loops and their holes, preserving source orientation."""
    helper = np.eye(3)[int(np.argmin(np.abs(normal)))]
    xaxis = np.cross(helper, normal)
    xaxis /= np.linalg.norm(xaxis)
    yaxis = np.cross(normal, xaxis)
    polygons = [Polygon([(float(vertices[i] @ xaxis), float(vertices[i] @ yaxis)) for i in loop])
                for loop in loops]
    if any(not p.is_valid or p.area <= 0 for p in polygons):
        raise GeometryError("BOUNDARY_INVALID: self-intersecting or empty loop")
    parents = []
    for i, poly in enumerate(polygons):
        candidates = [j for j, other in enumerate(polygons)
                      if j != i and other.area > poly.area and other.contains(poly)]
        parents.append(min(candidates, key=lambda j: polygons[j].area) if candidates else None)
    depth = []
    for i in range(len(loops)):
        d, j, seen = 0, parents[i], {i}
        while j is not None:
            if j in seen:
                raise GeometryError("BOUNDARY_INVALID: containment cycle")
            seen.add(j)
            d += 1
            j = parents[j]
        depth.append(d)
    return [(loop, [loops[j] for j in range(len(loops)) if parents[j] == i])
            for i, loop in enumerate(loops) if depth[i] % 2 == 0]
