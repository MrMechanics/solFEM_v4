# -*- coding: utf-8 -*-
"""
Post-processing display lists and ``*.out`` import for the FE viewer.

Builds OpenGL display lists for deformed mesh geometry (displacements) and
stress contours (legacy viewFEM: element nodal stress or nodal average).
"""

from __future__ import annotations

import os
from types import SimpleNamespace

import numpy as np

try:
    from PyQt5 import QtGui
except ImportError:
    QtGui = None

from OpenGL.GL import (
    GL_COMPILE,
    GL_LINES,
    GL_TRIANGLES,
    glBegin,
    glColor3f,
    glEnd,
    glEndList,
    glGenLists,
    glLineWidth,
    glNewList,
    glNormal3f,
    glVertex3f,
)
from gmsh_mesher import (
    boundary_edges_from_volume_mesh,
    boundary_skin_node_triangles,
    boundary_triangles_from_mesh,
)
from meshes import Mesh
from nodes import Node, node_xyz


class _DisplayElement(SimpleNamespace):
    """Minimal element record for boundary extraction and GL drawing."""

    def __init__(self, number, etype, nodes, solutions=None):
        super().__init__(
            number=int(number),
            type=str(etype),
            nodes=nodes,
            solutions=solutions or {},
        )


class OutResultsSession(object):
    """Loaded ``*.out`` data attached to :class:`FEmodel`."""

    def __init__(self, path, model_name, mesh, solution_names, active_solution,
                 solution_meta=None, nfmt=None):
        self.path = path
        self.model_name = model_name
        self.mesh = mesh
        self.solution_names = list(solution_names)
        self.active_solution = active_solution
        self.solution_meta = dict(solution_meta or {})
        self.NFMT = dict(nfmt or {})
        self.nodesets = {}
        self.elementsets = {}
        self.constraints_meta = []
        self.sets_source = None
        self.highlight_nodeset_name = None
        self.max_disp_mag = 0.0
        self.smoothed_von_mises = {}
        self._display_dirty = True
        # Cached eigenmode animation: key -> list[13] of {wireframe, elements, ...}
        self._eigen_dl_cache = {}
        self._eigen_frames = None
        self._eigen_cache_key = None
        # Runtime eigen cache (fast per-frame deformation; no frame display lists)
        self._eigen_runtime_cache = {}
        self._eigen_runtime_key = None
        self._results_build_key = None
        self.modal_dynamics = {}

    def mark_display_dirty(self):
        self._display_dirty = True

    def solution_type(self, solution_name=None):
        name = solution_name or self.active_solution
        return (self.solution_meta.get(name) or {}).get('type', '')

    def is_eigenmodes(self, solution_name=None):
        return self.solution_type(solution_name) == 'Eigenmodes'

    def is_modaldynamic(self, solution_name=None):
        return self.solution_type(solution_name) == 'ModalDynamic'

    def modal_data(self, solution_name=None):
        name = solution_name or self.active_solution
        return (self.modal_dynamics or {}).get(name) or {}

    def eigenfrequencies(self, solution_name=None):
        name = solution_name or self.active_solution
        return list((self.solution_meta.get(name) or {}).get(
            'eigenfrequencies') or [])

    def num_modes(self, solution_name=None):
        freqs = self.eigenfrequencies(solution_name)
        if freqs:
            return len(freqs)
        name = solution_name or self.active_solution
        meta = self.solution_meta.get(name) or {}
        return int(meta.get('modeshapes') or 0)


def _coord_triple(coord):
    if isinstance(coord[0], (list, tuple)):
        return float(coord[0][0]), float(coord[1][0]), float(coord[2][0])
    return float(coord[0]), float(coord[1]), float(coord[2])


def _triangle_normal(p1, p2, p3):
    v1 = np.array(p2, dtype=np.float64) - np.array(p1, dtype=np.float64)
    v2 = np.array(p3, dtype=np.float64) - np.array(p1, dtype=np.float64)
    n = np.cross(v1, v2)
    norm = float(np.linalg.norm(n))
    if norm <= 1e-16:
        return (0.0, 0.0, 1.0)
    n = n / norm
    return (float(n[0]), float(n[1]), float(n[2]))


# 13-level palette and bucketing (matches legacy viewFEM drawLegend / stress plots).
CONTOUR_LEVEL_COUNT = 13
CONTOUR_COLORS = [
    (0.0, 0.0, 1.0),
    (0.0, 0.333, 1.0),
    (0.0, 0.666, 1.0),
    (0.0, 1.0, 1.0),
    (0.0, 1.0, 0.666),
    (0.0, 1.0, 0.333),
    (0.0, 1.0, 0.0),
    (0.333, 1.0, 0.0),
    (0.666, 1.0, 0.0),
    (1.0, 1.0, 0.0),
    (1.0, 0.666, 0.0),
    (1.0, 0.333, 0.0),
    (1.0, 0.0, 0.0),
]
CONTOUR_UNDER_COLOR = (0.82, 0.82, 0.82)  # light grey
CONTOUR_OVER_COLOR = (0.25, 0.25, 0.25)   # dark grey
_BEAM_TYPES = frozenset(['ROD2N2D', 'ROD2N', 'BEAM2N2D', 'BEAM2N'])

# Local corner-node index pairs for wireframe drawing (all element types).
_ELEMENT_DISPLAY_EDGES = {
    'ROD2N2D': ((0, 1),),
    'ROD2N': ((0, 1),),
    'BEAM2N2D': ((0, 1),),
    'BEAM2N': ((0, 1),),
    'TRI3N': ((0, 1), (1, 2), (2, 0)),
    'TRI6N': ((0, 1), (1, 2), (2, 0)),
    'QUAD4N': ((0, 1), (1, 2), (2, 3), (3, 0)),
    'QUAD8N': tuple((i, (i + 1) % 8) for i in range(8)),
    'TET4N': ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)),
    'TET10N': ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)),
    'HEX8N': (
        (0, 1), (1, 2), (2, 3), (3, 0),
        (4, 5), (5, 6), (6, 7), (7, 4),
        (0, 4), (1, 5), (2, 6), (3, 7),
    ),
    'HEX20N': (
        (0, 1), (1, 2), (2, 3), (3, 0),
        (4, 5), (5, 6), (6, 7), (7, 4),
        (0, 4), (1, 5), (2, 6), (3, 7),
    ),
}


def mesh_display_edges(mesh):
    """Unique edges for every element in *mesh* (wireframe / eigen animation)."""
    cached = getattr(mesh, '_cached_display_edges', None)
    if cached is not None:
        return cached
    edges = set()
    for el in mesh.elements.values():
        et = getattr(el, 'type', '')
        pairs = _ELEMENT_DISPLAY_EDGES.get(et)
        if not pairs:
            continue
        nnums = [int(nd.number) for nd in el.nodes]
        for i, j in pairs:
            if i >= len(nnums) or j >= len(nnums):
                continue
            a, b = nnums[i], nnums[j]
            edges.add((min(a, b), max(a, b)))
    mesh._cached_display_edges = edges
    return edges


def contour_rgb(t):
    """Blue (low) -> cyan -> green -> yellow -> red (high), *t* in [0, 1]."""
    t = max(0.0, min(1.0, float(t)))
    if t < 0.25:
        s = t / 0.25
        return (0.0, s, 1.0)
    if t < 0.5:
        s = (t - 0.25) / 0.25
        return (0.0, 1.0, 1.0 - s)
    if t < 0.75:
        s = (t - 0.5) / 0.25
        return (s, 1.0, 0.0)
    s = (t - 0.75) / 0.25
    return (1.0, 1.0 - s, 0.0)


def contour_thresholds(vmin, vmax, n_levels=CONTOUR_LEVEL_COUNT):
    """Legacy viewFEM: 13 threshold levels from min to max (inclusive)."""
    vmin, vmax = float(vmin), float(vmax)
    if abs(vmax - vmin) < 1e-30:
        vmax = vmin + 1.0
    span = vmax - vmin
    denom = float(max(n_levels - 1, 1))
    return [vmin + span * (i / denom) for i in range(n_levels)]


def color_for_contour_value(
        value,
        thresholds,
        colors=None,
        under_color=None,
        over_color=None):
    """Pick discrete color band (value > threshold[k] skips to next band)."""
    colors = colors or CONTOUR_COLORS
    if value is None:
        return (0.1, 0.1, 0.1)
    val = float(value)
    if thresholds:
        if under_color is not None and val < float(thresholds[0]):
            return under_color
        if over_color is not None and val > float(thresholds[-1]):
            return over_color
    for k in range(len(thresholds)):
        if val > thresholds[k]:
            continue
        return colors[min(k, len(colors) - 1)]
    return colors[-1]


def element_facenodes(etype):
    """Local node indices for each triangular face (legacy viewFEM)."""
    et = str(etype)
    if et == 'TRI3N':
        return [[0, 1, 2]]
    if et == 'TRI6N':
        return [[0, 3, 5], [3, 1, 4], [4, 2, 5], [5, 3, 4]]
    if et == 'QUAD4N':
        return [[0, 1, 3], [1, 2, 3]]
    if et == 'QUAD8N':
        return [[0, 1, 8], [1, 2, 8], [2, 3, 8], [3, 4, 8],
                [4, 5, 8], [5, 6, 8], [6, 7, 8], [7, 0, 8]]
    if et == 'TET4N':
        return [[0, 1, 3], [1, 2, 3], [2, 0, 3], [0, 2, 1]]
    if et == 'TET10N':
        return [
            [0, 4, 7], [7, 4, 8], [8, 4, 1], [7, 8, 3], [1, 5, 8], [8, 5, 9],
            [9, 3, 8], [5, 2, 9], [2, 6, 9], [9, 6, 7], [6, 0, 7], [9, 7, 3],
            [5, 6, 2], [4, 0, 6], [6, 5, 4], [4, 5, 1],
        ]
    if et == 'HEX8N':
        return [
            [2, 1, 0], [0, 3, 2], [3, 7, 2], [2, 7, 6], [7, 3, 0], [0, 4, 7],
            [5, 6, 7], [7, 4, 5], [1, 2, 6], [1, 6, 5], [1, 4, 0], [5, 4, 1],
        ]
    if et == 'HEX20N':
        return [
            [0, 8, 22], [8, 1, 22], [1, 13, 22], [13, 5, 22], [5, 16, 22],
            [16, 4, 22], [4, 12, 22], [12, 0, 22],
            [1, 9, 23], [9, 2, 23], [2, 14, 23], [14, 6, 23], [6, 17, 23],
            [17, 5, 23], [5, 13, 23], [13, 1, 23],
            [2, 10, 24], [10, 3, 24], [3, 15, 24], [15, 7, 24], [7, 18, 24],
            [18, 6, 24], [6, 14, 24], [14, 2, 24],
            [3, 11, 25], [11, 0, 25], [0, 12, 25], [12, 4, 25], [4, 19, 25],
            [19, 7, 25], [7, 15, 25], [15, 3, 25],
            [0, 11, 20], [11, 3, 20], [3, 10, 20], [10, 2, 20], [2, 9, 20],
            [9, 1, 20], [1, 8, 20], [8, 0, 20],
            [4, 16, 21], [16, 5, 21], [5, 17, 21], [17, 6, 21], [6, 18, 21],
            [18, 7, 21], [7, 19, 21], [19, 4, 21],
        ]
    return []


def _stress_record(nodal_dict, local_corner_idx):
    if not nodal_dict:
        return None
    key = int(local_corner_idx) + 1
    return nodal_dict.get(key) or nodal_dict.get(str(key))


def _element_solution_spec(element, solution_name):
    sols = getattr(element, 'solutions', None) or {}
    if solution_name in sols:
        return sols.get(solution_name) or {}
    sk = str(solution_name)
    if sk in sols:
        return sols.get(sk) or {}
    return {}


def element_corner_stress(element, solution_name, subresult, local_corner_idx):
    """Element ``stress['nodal']`` at local corner (1-based keys in file)."""
    spec = _element_solution_spec(element, solution_name)
    st = spec.get('stress') or {}
    rec = _stress_record(st.get('nodal'), local_corner_idx)
    if not isinstance(rec, dict):
        return None
    key = subresult if subresult in rec else 'VonMises'
    if key not in rec:
        return None
    return float(rec[key])


def nodal_avg_stress(node, solution_name, subresult):
    spec = _node_solution_spec(node, solution_name)
    avg = spec.get('avg_stress')
    if not isinstance(avg, dict):
        return None
    key = subresult if subresult in avg else 'VonMises'
    if key not in avg:
        return None
    return float(avg[key])


def collect_element_stress_range(mesh, solution_name, subresult):
    vmin, vmax = None, None
    for el in mesh.elements.values():
        n_corners = len(el.nodes)
        for j in range(n_corners):
            v = element_corner_stress(el, solution_name, subresult, j)
            if v is None:
                continue
            vmin = v if vmin is None else min(vmin, v)
            vmax = v if vmax is None else max(vmax, v)
    if vmin is None:
        return 0.0, 1.0
    return float(vmin), float(vmax)


def collect_nodal_avg_stress_range(mesh, solution_name, subresult):
    vmin, vmax = None, None
    for node in mesh.nodes.values():
        v = nodal_avg_stress(node, solution_name, subresult)
        if v is None:
            continue
        vmin = v if vmin is None else min(vmin, v)
        vmax = v if vmax is None else max(vmax, v)
    if vmin is None:
        return 0.0, 1.0
    return float(vmin), float(vmax)


def _stress_at_corner(element, mesh, solution_name, subresult, local_idx, use_average):
    if use_average:
        node = element.nodes[local_idx]
        return nodal_avg_stress(node, solution_name, subresult)
    return element_corner_stress(element, solution_name, subresult, local_idx)


def _face_third_vertex(element, facenodes, face_idx, mesh, solution_name,
                       scale_factor, session):
    """Deformed position for third corner; handles QUAD8N / HEX20N mid nodes."""
    et = element.type
    corners = facenodes[face_idx]
    if et == 'QUAD8N' and corners[2] == 8:
        n0 = element.nodes[0]
        n4 = element.nodes[4]
        p0 = deformed_position(n0, solution_name, scale_factor, session)
        p4 = deformed_position(n4, solution_name, scale_factor, session)
        return ((p0[0] + p4[0]) * 0.5, (p0[1] + p4[1]) * 0.5, (p0[2] + p4[2]) * 0.5)
    if et == 'HEX20N' and corners[2] in (20, 21, 22, 23, 24, 25):
        mid = corners[2]
        node_a, node_b = 1, 2
        if mid == 20:
            node_a, node_b = 0, 2
        elif mid == 21:
            node_a, node_b = 4, 6
        elif mid == 22:
            node_a, node_b = 0, 5
        elif mid == 23:
            node_a, node_b = 1, 6
        elif mid == 24:
            node_a, node_b = 2, 7
        elif mid == 25:
            node_a, node_b = 3, 4
        na = element.nodes[node_a]
        nb = element.nodes[node_b]
        pa = deformed_position(na, solution_name, scale_factor, session)
        pb = deformed_position(nb, solution_name, scale_factor, session)
        return ((pa[0] + pb[0]) * 0.5, (pa[1] + pb[1]) * 0.5, (pa[2] + pb[2]) * 0.5)
    node = element.nodes[corners[2]]
    return deformed_position(node, solution_name, scale_factor, session)


def build_stress_contour_display_list(mesh, solution_name, scale_factor, subresult,
                                      use_average, vmin, vmax, session=None,
                                      under_color=None, over_color=None):
    """
    Stress contours using legacy viewFEM rules.

    *use_average* False: element ``stress['nodal']`` per corner.
    *use_average* True: nodal ``avg_stress`` per corner node.
    """
    thresholds = contour_thresholds(vmin, vmax)
    dl = glGenLists(1)
    glNewList(dl, GL_COMPILE)
    for el in mesh.elements.values():
        if el.type in _BEAM_TYPES:
            continue
        facenodes = element_facenodes(el.type)
        for face_idx, _corners in enumerate(facenodes):
            if len(_corners) < 3:
                continue
            glBegin(GL_TRIANGLES)
            for local_i in range(3):
                if local_i < 2:
                    node = el.nodes[_corners[local_i]]
                    pos = deformed_position(
                        node, solution_name, scale_factor, session)
                    val = _stress_at_corner(
                        el, mesh, solution_name, subresult, _corners[local_i],
                        use_average)
                else:
                    pos = _face_third_vertex(
                        el, facenodes, face_idx, mesh, solution_name,
                        scale_factor, session)
                    if use_average:
                        val = nodal_avg_stress(
                            el.nodes[_corners[2]], solution_name, subresult)
                    else:
                        val = element_corner_stress(
                            el, solution_name, subresult, _corners[2])
                rgb = color_for_contour_value(
                    val, thresholds, under_color=under_color, over_color=over_color)
                glColor3f(rgb[0], rgb[1], rgb[2])
                glVertex3f(pos[0], pos[1], pos[2])
            glEnd()
    glEndList()
    return dl


def _node_solution_spec(node, solution_name):
    """Lookup per-solution results on a node (string or int keys from msgpack)."""
    sols = getattr(node, 'solutions', {}) or {}
    if solution_name in sols:
        return sols.get(solution_name) or {}
    sk = str(solution_name)
    if sk in sols:
        return sols.get(sk) or {}
    try:
        bk = sk.encode('utf-8')
        if bk in sols:
            return sols.get(bk) or {}
    except (TypeError, ValueError, UnicodeEncodeError):
        pass
    try:
        ik = int(solution_name)
        if ik in sols:
            return sols.get(ik) or {}
    except (TypeError, ValueError):
        pass
    for key in sols:
        if str(key) == sk:
            return sols.get(key) or {}
    return {}


def nodal_displacement(node, solution_name):
    """Return [Ux, Uy, Uz, Rx, Ry, Rz, magnitude] or None."""
    spec = _node_solution_spec(node, solution_name)
    disp = spec.get('displacement')
    if disp is None:
        return None
    if len(disp) < 7:
        d = list(disp) + [0.0] * (7 - len(disp))
    else:
        d = list(disp[:7])
    return [float(x) for x in d]


def nodal_displacement_magnitude(node, solution_name):
    """Translational displacement magnitude (index 6, or from Ux,Uy,Uz)."""
    disp = nodal_displacement(node, solution_name)
    if disp is None:
        return None
    if len(disp) > 6 and disp[6] > 0.0:
        return float(disp[6])
    return float((disp[0] ** 2 + disp[1] ** 2 + disp[2] ** 2) ** 0.5)


def nodal_von_mises(node, solution_name):
    """Von Mises from nodal ``avg_stress`` if present."""
    spec = _node_solution_spec(node, solution_name)
    avg = spec.get('avg_stress')
    if isinstance(avg, dict) and 'VonMises' in avg:
        return float(avg['VonMises'])
    return None


def collect_nodal_scalar_range(mesh, solution_name, scalar_fn, pct_lo=2.0, pct_hi=98.0):
    """
    Robust display range using percentiles so a few outliers do not wash out the map.
    """
    vals = []
    for node in mesh.nodes.values():
        v = scalar_fn(node, solution_name)
        if v is not None:
            vals.append(float(v))
    if not vals:
        return 0.0, 1.0
    arr = np.array(vals, dtype=np.float64)
    lo = float(np.percentile(arr, pct_lo))
    hi = float(np.percentile(arr, pct_hi))
    if hi <= lo:
        lo, hi = float(arr.min()), float(arr.max())
    if abs(hi - lo) < 1e-30:
        hi = lo + 1.0
    return lo, hi


def collect_von_mises_range(mesh, solution_name):
    return collect_nodal_scalar_range(mesh, solution_name, nodal_von_mises)


def collect_displacement_magnitude_range(mesh, solution_name):
    return collect_nodal_scalar_range(
        mesh, solution_name, nodal_displacement_magnitude, pct_lo=0.0, pct_hi=100.0)


# Static results toolbar: (result_type, subresult key, dropdown label)
STATIC_DISPLAY_FIELDS = (
    ('displacement', 'x', 'Displacement Ux'),
    ('displacement', 'y', 'Displacement Uy'),
    ('displacement', 'z', 'Displacement Uz'),
    ('displacement', 'magnitude', 'Displacement |u|'),
    ('stress', 'VonMises', 'Von Mises stress'),
    ('stress', 'MaxPrinc', 'Max principal stress'),
    ('stress', 'MinPrinc', 'Min principal stress'),
    ('stress', 'MaxShear', 'Max shear stress'),
)

STRESS_SUBRESULTS = ('VonMises', 'MaxPrinc', 'MinPrinc', 'MaxShear')

MODAL_PLOT_KINDS = (
    ('displacement', 'X', 'Relative displacement Ux'),
    ('displacement', 'Y', 'Relative displacement Uy'),
    ('displacement', 'Z', 'Relative displacement Uz'),
    ('velocity', 'X', 'Velocity Vx'),
    ('velocity', 'Y', 'Velocity Vy'),
    ('velocity', 'Z', 'Velocity Vz'),
    ('acceleration', 'X', 'Acceleration Ax'),
    ('acceleration', 'Y', 'Acceleration Ay'),
    ('acceleration', 'Z', 'Acceleration Az'),
    ('stress', 'VonMises', 'Von Mises stress'),
    ('stress', 'MaxPrinc', 'Max principal stress'),
    ('stress', 'MinPrinc', 'Min principal stress'),
    ('stress', 'MaxShear', 'Max shear stress'),
)


def _normalize_displacement_subresult(subresult):
    """Map toolbar / legacy names to a displacement component key."""
    if not subresult:
        return 'magnitude'
    s = str(subresult).strip().lower()
    if s in ('magnitude', 'mag', '|u|', '6'):
        return 'magnitude'
    if s in ('x', 'ux', '0'):
        return 'x'
    if s in ('y', 'uy', '1'):
        return 'y'
    if s in ('z', 'uz', '2'):
        return 'z'
    return 'magnitude'


def nodal_displacement_scalar(node, solution_name, subresult):
    """Scalar displacement component for contour plots (signed Ux/Uy/Uz or |u|)."""
    disp = nodal_displacement(node, solution_name)
    if disp is None:
        return None
    key = _normalize_displacement_subresult(subresult)
    if key == 'magnitude':
        return nodal_displacement_magnitude(node, solution_name)
    idx = {'x': 0, 'y': 1, 'z': 2}[key]
    return float(disp[idx])


def collect_displacement_scalar_range(mesh, solution_name, subresult):
    def _fn(node, sn):
        return nodal_displacement_scalar(node, sn, subresult)

    return collect_nodal_scalar_range(
        mesh, solution_name, _fn, pct_lo=0.0, pct_hi=100.0)


def legend_title_for_field(result_type, subresult, view_averaged=False):
    """Legend caption for the active static result field."""
    if result_type == 'stress':
        key = subresult if subresult in STRESS_SUBRESULTS else 'VonMises'
        titles = {
            'VonMises': 'Von Mises stress',
            'MaxPrinc': 'Max principal stress',
            'MinPrinc': 'Min principal stress',
            'MaxShear': 'Max shear stress',
        }
        base = titles.get(key, key)
        if view_averaged:
            return base + ' (nodal average)'
        return base
    key = _normalize_displacement_subresult(subresult)
    titles = {
        'x': 'Displacement Ux (scaled)',
        'y': 'Displacement Uy (scaled)',
        'z': 'Displacement Uz (scaled)',
        'magnitude': '|u| (scaled)',
    }
    return titles.get(key, '|u| (scaled)')


def static_field_index(result_type, subresult):
    """Index into :data:`STATIC_DISPLAY_FIELDS` for *result_type* / *subresult*."""
    rt = str(result_type or 'displacement')
    if rt == 'stress':
        sr = subresult if subresult in STRESS_SUBRESULTS else 'VonMises'
    else:
        sr = _normalize_displacement_subresult(subresult)
    for i, (r, s, _label) in enumerate(STATIC_DISPLAY_FIELDS):
        if r == rt and s == sr:
            return i
    return 3 if rt != 'stress' else 4


def compute_max_displacement_magnitude(mesh, solution_name):
    mags = []
    for node in mesh.nodes.values():
        m = nodal_displacement_magnitude(node, solution_name)
        if m is not None:
            mags.append(m)
    return max(mags) if mags else 0.0


def visual_translation(node, solution_name, scale_factor, session=None):
    """
    Scaled translational displacement for plotting (legacy viewFEM: ``scale * U``).

    Uses stored nodal ``displacement[0:3]`` directly; the solver already zeroes
    fixed DOFs. NFS masking is reserved for eigenmode shape components only.
    """
    disp = nodal_displacement(node, solution_name)
    if disp is None:
        return (0.0, 0.0, 0.0)

    s = float(scale_factor)
    return (
        s * float(disp[0]),
        s * float(disp[1]),
        s * float(disp[2]),
    )


def deformed_position(node, solution_name, scale_factor, session=None):
    x, y, z = node_xyz(node)
    tx, ty, tz = visual_translation(node, solution_name, scale_factor, session)
    return (x + tx, y + ty, z + tz)


def _build_node_neighbors(mesh):
    neighbors = {nid: set() for nid in mesh.nodes}
    for el in mesh.elements.values():
        ids = [int(n.number) for n in el.nodes]
        for i, a in enumerate(ids):
            for b in ids[i + 1:]:
                neighbors[a].add(b)
                neighbors[b].add(a)
    return neighbors


def build_smoothed_nodal_field(mesh, solution_name, scalar_fn, iterations=5):
    """Laplacian-style smoothing of a nodal scalar field on the mesh graph."""
    raw = {}
    for nid, node in mesh.nodes.items():
        v = scalar_fn(node, solution_name)
        if v is not None:
            raw[int(nid)] = float(v)
    if not raw:
        return {}

    neighbors = _build_node_neighbors(mesh)
    smoothed = dict(raw)
    for _ in range(max(1, int(iterations))):
        nxt = {}
        for nid, val in smoothed.items():
            nb_vals = [smoothed[j] for j in neighbors.get(nid, ()) if j in smoothed]
            if nb_vals:
                nxt[nid] = (val + sum(nb_vals)) / (1.0 + len(nb_vals))
            else:
                nxt[nid] = val
        smoothed = nxt
    return smoothed


def smoothed_von_mises_fn(session):
    """Scalar accessor using pre-smoothed Von Mises values on the session."""

    def _fn(node, solution_name):
        return session.smoothed_von_mises.get(int(node.number))

    return _fn


def parse_mode_index(subresult):
    """``Mode1`` / ``mode2`` -> 0-based mode index."""
    if not subresult:
        return 0
    s = str(subresult)
    if len(s) >= 5 and s[:4].lower() == 'mode':
        try:
            return max(0, int(s[4:]) - 1)
        except ValueError:
            return 0
    return 0


def mode_subresult_name(mode_index):
    return 'Mode%d' % (int(mode_index) + 1)


EIGENMODE_FRAME_COUNT = 13


def eigenmode_move_scale(frame, scale_factor):
    """Legacy viewFEM oscillation factor for animation frame 0..12."""
    return (int(frame) - 6) * 0.1 * float(scale_factor)


def eigenmode_cache_key(solution_name, mode_index, scale_factor, show_reference):
    return (
        str(solution_name),
        int(mode_index),
        round(float(scale_factor), 6),
        bool(show_reference),
    )


def clear_eigenmode_display_cache(session):
    """Delete all cached eigenmode GL display lists."""
    if session is None:
        return
    cache = getattr(session, '_eigen_dl_cache', None) or {}
    for frames in cache.values():
        for frame in frames:
            for key in ('wireframe', 'elements', 'wireframe_undeformed'):
                lid = frame.get(key)
                if lid:
                    try:
                        from OpenGL.GL import glDeleteLists
                        glDeleteLists(lid, 1)
                    except Exception:
                        pass
    session._eigen_dl_cache = {}
    session._eigen_frames = None
    session._eigen_cache_key = None
    session._eigen_runtime_cache = {}
    session._eigen_runtime_key = None


def ensure_eigenmode_runtime_cache(session, mesh, solution_name, mode_index):
    """
    Build (or return cached) compact arrays for fast eigenmode animation.

    This cache avoids prebuilding OpenGL display lists for all animation frames.
    """
    if session is None or mesh is None:
        return None
    key = (str(solution_name), int(mode_index))
    cache = getattr(session, '_eigen_runtime_cache', None)
    if cache is None:
        session._eigen_runtime_cache = {}
        cache = session._eigen_runtime_cache
    if key in cache:
        session._eigen_runtime_key = key
        return cache[key]

    # Stable node ordering for vectorized updates
    node_ids = sorted(int(nid) for nid in mesh.nodes.keys())
    if not node_ids:
        return None
    idx_of = {nid: i for i, nid in enumerate(node_ids)}
    base = np.zeros((len(node_ids), 3), dtype=np.float64)
    mode = np.zeros((len(node_ids), 3), dtype=np.float64)
    for i, nid in enumerate(node_ids):
        node = mesh.nodes.get(nid)
        if node is None:
            continue
        x, y, z = node_xyz(node)
        base[i, 0] = float(x)
        base[i, 1] = float(y)
        base[i, 2] = float(z)
        tx, ty, tz = nodal_eigenmode_translation(node, solution_name, mode_index)
        mode[i, 0] = float(tx)
        mode[i, 1] = float(ty)
        mode[i, 2] = float(tz)

    edge_pairs = []
    for i, j in mesh_display_edges(mesh):
        ii = idx_of.get(int(i))
        jj = idx_of.get(int(j))
        if ii is None or jj is None:
            continue
        edge_pairs.append((ii, jj))

    tri_idx = []
    for a, b, c in boundary_skin_node_triangles(mesh, facenodes_fn=element_facenodes):
        ia = idx_of.get(int(a))
        ib = idx_of.get(int(b))
        ic = idx_of.get(int(c))
        if ia is None or ib is None or ic is None:
            continue
        tri_idx.append((ia, ib, ic))

    out = {
        'solution': str(solution_name),
        'mode_index': int(mode_index),
        'node_ids': node_ids,
        'base': base,
        'mode': mode,
        'edges': edge_pairs,
        'tris': tri_idx,
        'frame_lists': {},
        'wireframe_ref': None,
    }
    cache[key] = out
    session._eigen_runtime_key = key
    return out


def ensure_eigenmode_runtime_frame_lists(
        session, mesh, solution_name, mode_index,
        scale_factor, frame_index, colors, show_reference, need_elements=True):
    """
    Build (or return cached) GL lists for one requested eigenmode frame.

    Uses the runtime cache geometry and compiles only requested frames lazily.
    """
    cache = ensure_eigenmode_runtime_cache(session, mesh, solution_name, mode_index)
    if not cache:
        return None
    fidx = max(0, min(int(frame_index), EIGENMODE_FRAME_COUNT - 1))
    fl = cache.get('frame_lists')
    if fl is None:
        fl = {}
        cache['frame_lists'] = fl
    if fidx in fl and fl[fidx]:
        if show_reference and cache.get('wireframe_ref') is None:
            cache['wireframe_ref'] = build_undeformed_wireframe_list(mesh, colors)
        if need_elements and fl[fidx].get('elements') is None:
            move = float(eigenmode_move_scale(fidx, scale_factor))
            xyz = cache['base'] + cache['mode'] * move
            el = glGenLists(1)
            glNewList(el, GL_COMPILE)
            base_col = (0.85, 0.55, 0.2)
            for ia, ib, ic in cache['tris']:
                p1 = xyz[ia]
                p2 = xyz[ib]
                p3 = xyz[ic]
                _gl_triangle_both_sides(p1, p2, p3, base_col)
            glEndList()
            fl[fidx]['elements'] = el
        return {
            'wireframe': fl[fidx].get('wireframe'),
            'elements': fl[fidx].get('elements') if need_elements else None,
            'wireframe_undeformed': cache.get('wireframe_ref') if show_reference else None,
        }

    move = float(eigenmode_move_scale(fidx, scale_factor))
    xyz = cache['base'] + cache['mode'] * move

    # Wireframe list
    wf = glGenLists(1)
    glNewList(wf, GL_COMPILE)
    c = colors.get('element_lines_post', (0.15, 0.45, 0.75))
    glLineWidth(2.2)
    glColor3f(c[0], c[1], c[2])
    glBegin(GL_LINES)
    for i, j in cache['edges']:
        p1 = xyz[i]
        p2 = xyz[j]
        glVertex3f(float(p1[0]), float(p1[1]), float(p1[2]))
        glVertex3f(float(p2[0]), float(p2[1]), float(p2[2]))
    glEnd()
    glEndList()

    # Shaded list (optional; can be deferred for fast first paint).
    el = None
    if need_elements:
        el = glGenLists(1)
        glNewList(el, GL_COMPILE)
        base_col = (0.85, 0.55, 0.2)
        for ia, ib, ic in cache['tris']:
            p1 = xyz[ia]
            p2 = xyz[ib]
            p3 = xyz[ic]
            _gl_triangle_both_sides(p1, p2, p3, base_col)
        glEndList()

    fl[fidx] = {'wireframe': wf, 'elements': el}
    if show_reference and cache.get('wireframe_ref') is None:
        cache['wireframe_ref'] = build_undeformed_wireframe_list(mesh, colors)
    return {
        'wireframe': wf,
        'elements': el if need_elements else None,
        'wireframe_undeformed': cache.get('wireframe_ref') if show_reference else None,
    }


def _build_single_eigen_frame(mesh, solution_name, mode_index, frame, scale_factor, colors):
    move = eigenmode_move_scale(frame, scale_factor)
    return {
        'wireframe': build_eigenmode_wireframe_list(
            mesh, solution_name, mode_index, move, colors),
        'elements': build_eigenmode_shaded_list(
            mesh, solution_name, mode_index, move),
    }


def ensure_eigenmode_animation_cache(session, mesh, solution_name, mode_index,
                                     scale_factor, colors, show_reference,
                                     requested_frame=None):
    """
    Build (or return cached) display lists for an eigenmode animation.

    Frames are compiled lazily: only *requested_frame* is guaranteed to exist,
    reducing long UI stalls when opening large eigenmode ``*.out`` files.
    """
    key = eigenmode_cache_key(
        solution_name, mode_index, scale_factor, show_reference)
    cache = session._eigen_dl_cache
    if key in cache:
        frames = cache[key]
        if requested_frame is not None and frames:
            idx = max(0, min(int(requested_frame), len(frames) - 1))
            if frames[idx] is None:
                frame_dict = _build_single_eigen_frame(
                    mesh, solution_name, mode_index, idx, scale_factor, colors)
                frame_dict['wireframe_undeformed'] = (
                    frames[0].get('wireframe_undeformed')
                    if frames[0] is not None else None)
                frames[idx] = frame_dict
        session._eigen_frames = frames
        session._eigen_cache_key = key
        return frames

    undeformed_ref = None
    if show_reference:
        undeformed_ref = build_undeformed_wireframe_list(mesh, colors)

    frames = [None] * EIGENMODE_FRAME_COUNT
    init_frame = 0 if requested_frame is None else max(
        0, min(int(requested_frame), EIGENMODE_FRAME_COUNT - 1))
    frame_dict = _build_single_eigen_frame(
        mesh, solution_name, mode_index, init_frame, scale_factor, colors)
    frame_dict['wireframe_undeformed'] = undeformed_ref
    frames[init_frame] = frame_dict
    cache[key] = frames
    session._eigen_frames = frames
    session._eigen_cache_key = key
    return frames


def apply_eigenmode_frame_display(part, frames, frame_index):
    """Point *part* display list slots at one pre-built animation frame."""
    if not frames:
        return
    idx = max(0, min(int(frame_index), len(frames) - 1))
    f = frames[idx]
    if f is None:
        return
    part.displayLists['wireframe'] = f.get('wireframe')
    part.displayLists['elements'] = f.get('elements')
    part.displayLists['wireframe_undeformed'] = f.get('wireframe_undeformed')
    part.displayLists['average'] = None


def _normalize_node_nfs_for_display(node):
    """
    Ensure translational DOFs are free for plotting when NFS is missing or all-zero.

    Exported ``NFS`` of ``[0,0,0,0,0,0]`` would otherwise zero every displacement component.
    """
    nfs = list(getattr(node, 'NFS', None) or [])
    while len(nfs) < 6:
        nfs.append(0)
    if not any(int(nfs[i]) == 1 for i in range(3)):
        nfs[0] = nfs[1] = nfs[2] = 1
    node.NFS = nfs


def _mask_translation_by_nfs(node, ux, uy, uz):
    """Zero components on constrained translational DOFs (NFS != 1)."""
    nfs = getattr(node, 'NFS', None)
    if not nfs or len(nfs) < 3:
        return ux, uy, uz
    if not any(int(nfs[i]) == 1 for i in range(3)):
        return ux, uy, uz
    if nfs[0] != 1:
        ux = 0.0
    if nfs[1] != 1:
        uy = 0.0
    if nfs[2] != 1:
        uz = 0.0
    return ux, uy, uz


def _solution_has_displacement(mesh, solution_name):
    """True if any node carries a displacement vector for *solution_name*."""
    for node in mesh.nodes.values():
        if nodal_displacement(node, solution_name) is not None:
            return True
    return False


def resolve_results_solution_name(session, mesh, model=None):
    """
    Pick the solution name that actually has nodal displacement on the mesh.

    The name in ``payload['solutions']`` can differ from keys on ``node.solutions``.
    """
    preferred = None
    if model is not None:
        cr = getattr(model, 'currentResults', None) or {}
        preferred = cr.get('solution')
    if preferred is None and session is not None:
        preferred = session.active_solution
    if preferred and _solution_has_displacement(mesh, preferred):
        return preferred
    if session is not None:
        for name in session.solution_names:
            if _solution_has_displacement(mesh, name):
                return name
    for node in mesh.nodes.values():
        for key in (getattr(node, 'solutions', {}) or {}):
            sk = str(key)
            if _solution_has_displacement(mesh, sk):
                return sk
    if preferred:
        return preferred
    if session is not None and session.solution_names:
        return session.solution_names[0]
    return 'Solution'


def max_displacement_extent(mesh, solution_name, scale_factor):
    """Peak |scaled translation| on the mesh (for diagnostics / auto-scale)."""
    peak = 0.0
    for node in mesh.nodes.values():
        tx, ty, tz = visual_translation(
            node, solution_name, scale_factor, session=None)
        peak = max(peak, abs(tx), abs(ty), abs(tz))
    return peak


def nodal_eigenmode_translation(node, solution_name, mode_index):
    spec = (getattr(node, 'solutions', None) or {}).get(solution_name) or {}
    em = spec.get('eigenmodes') or {}
    modes = em.get('modes') or []
    if mode_index < 0 or mode_index >= len(modes):
        return (0.0, 0.0, 0.0)
    row = modes[mode_index]
    if len(row) < 3:
        return (0.0, 0.0, 0.0)
    ux, uy, uz = float(row[0]), float(row[1]), float(row[2])
    return _mask_translation_by_nfs(node, ux, uy, uz)


def eigenmode_position(node, solution_name, mode_index, move):
    x, y, z = node_xyz(node)
    tx, ty, tz = nodal_eigenmode_translation(node, solution_name, mode_index)
    return (x + move * tx, y + move * ty, z + move * tz)


def mesh_from_out_mesh_record(mesh_rec):
    """Build :class:`Mesh` from one ``meshes[]`` entry in a msgpack payload."""
    nodes = {}
    for nid_s, nd in (mesh_rec.get('nodes') or {}).items():
        nid = int(nid_s)
        c = nd.get('coord') or [0.0, 0.0, 0.0]
        node = Node(nid, c[0], c[1], c[2] if len(c) > 2 else 0.0)
        node.solutions = nd.get('solutions') or {}
        nfs = nd.get('NFS') or nd.get('nfs')
        if nfs is not None:
            node.NFS = [int(x) for x in nfs]
        else:
            node.NFS = [1, 1, 1, 0, 0, 0]
        _normalize_node_nfs_for_display(node)
        nodes[nid] = node

    elements = {}
    for eid_s, ed in (mesh_rec.get('elements') or {}).items():
        eid = int(eid_s)
        enodes = []
        for nid in ed.get('nodes') or []:
            n = nodes.get(int(nid))
            if n is not None:
                enodes.append(n)
        if not enodes:
            continue
        elements[eid] = _DisplayElement(
            eid,
            ed.get('type') or 'TET4N',
            enodes,
            ed.get('solutions') or {},
        )
    mesh = Mesh(nodes, elements)
    nfmt = mesh_rec.get('NFMT')
    if nfmt:
        mesh.NFMT = {int(k): int(v) for k, v in nfmt.items()}
    return mesh


def mesh_from_solver(solver):
    """Build :class:`Mesh` from a legacy pickled :class:`Solver`."""
    mesh_obj = None
    for mid, m in solver.meshes.items():
        if m == 1:
            continue
        mesh_obj = m
        break
    if mesh_obj is None:
        raise ValueError('No mesh found in solver results.')

    nodes = {}
    for nid, node in mesh_obj.nodes.items():
        _normalize_node_nfs_for_display(node)
        nodes[int(nid)] = node

    elements = {}
    for eid, el in mesh_obj.elements.items():
        elements[int(eid)] = _DisplayElement(
            el.number,
            getattr(el, 'type', 'TET4N'),
            list(el.nodes),
            dict(getattr(el, 'solutions', {}) or {}),
        )
    mesh = Mesh(nodes, elements)
    if getattr(mesh_obj, 'NFMT', None):
        mesh.NFMT = dict(mesh_obj.NFMT)
    return mesh


def _pick_default_active_solution(names, solution_meta, mesh, modal_dynamics=None):
    """Prefer Static, then ModalDynamic with data, then displacement, then Eigenmodes."""
    modal_dynamics = modal_dynamics or {}
    for name in names:
        if (solution_meta.get(name) or {}).get('type') == 'Static':
            if _solution_has_displacement(mesh, name):
                return name
    for name in names:
        if (solution_meta.get(name) or {}).get('type') == 'ModalDynamic':
            if modal_dynamics.get(name):
                return name
    for name in names:
        if _solution_has_displacement(mesh, name):
            return name
    for name in names:
        if (solution_meta.get(name) or {}).get('type') == 'Eigenmodes':
            return name
    return names[0]


def _collect_solution_names(payload, mesh):
    """Deck order first, then any extra keys stored on nodes/elements."""
    names = []
    seen = set()
    for name in (payload.get('solutions') or {}):
        sk = str(name)
        if sk not in seen:
            names.append(sk)
            seen.add(sk)
    for node in mesh.nodes.values():
        for key in (getattr(node, 'solutions', {}) or {}):
            sk = str(key)
            if sk not in seen:
                names.append(sk)
                seen.add(sk)
    for el in mesh.elements.values():
        for key in (getattr(el, 'solutions', {}) or {}):
            sk = str(key)
            if sk not in seen:
                names.append(sk)
                seen.add(sk)
    return names if names else ['Solution']


def session_from_msgpack_payload(payload, path=''):
    if not payload.get('meshes'):
        raise ValueError('No mesh data in .out file.')
    mesh_rec = payload['meshes'][0]
    mesh = mesh_from_out_mesh_record(mesh_rec)
    names = _collect_solution_names(payload, mesh)
    solution_meta = payload.get('solutions') or {}
    active = _pick_default_active_solution(
        names, solution_meta, mesh, payload.get('modal_dynamics'))
    model_name = payload.get('name') or os.path.splitext(os.path.basename(path))[0]
    nfmt = getattr(mesh, 'NFMT', None) or mesh_rec.get('NFMT')
    nfmt_map = {int(k): int(v) for k, v in (nfmt or {}).items()}
    session = OutResultsSession(
        path, model_name, mesh, names, active,
        solution_meta=solution_meta, nfmt=nfmt_map)
    session.modal_dynamics = dict(payload.get('modal_dynamics') or {})
    _attach_results_sets(session, payload, path)
    return session


def _attach_results_sets(session, payload, path):
    import sys
    modules_dir = os.path.normpath(
        os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'Modules'))
    if modules_dir not in sys.path:
        sys.path.insert(1, modules_dir)
    from results_sets import attach_results_sets
    attach_results_sets(session, payload, path)


def session_from_legacy_solver(solver, path=''):
    mesh = mesh_from_solver(solver)
    names = list(getattr(solver, 'solutions', {}).keys())
    if not names:
        for node in mesh.nodes.values():
            names.extend(node.solutions.keys())
        names = sorted(set(names))
    if not names:
        names = ['Solution']
    solution_meta = {}
    mesh_obj = None
    for mid, m in solver.meshes.items():
        if m != 1:
            mesh_obj = m
            break
    for name, sol in getattr(solver, 'solutions', {}).items():
        stype = getattr(sol, 'type', '')
        meta = {'type': stype}
        if stype == 'Eigenmodes':
            if hasattr(sol, 'storeNodalEigenmodesForExport'):
                has_modes = False
                for node in mesh.nodes.values():
                    em = (node.solutions.get(name) or {}).get('eigenmodes')
                    if em and em.get('modes'):
                        has_modes = True
                        break
                if not has_modes:
                    sol.storeNodalEigenmodesForExport()
            meta['eigenfrequencies'] = list(
                getattr(sol, 'eigenfrequencies', []) or [])
            req = getattr(sol, 'results', {}) or {}
            meta['modeshapes'] = int(
                req.get('modeshapes', len(meta['eigenfrequencies'])))
        solution_meta[name] = meta
    try:
        from modal_dynamic_io import attach_modal_exports_to_solver
        modal_exports = attach_modal_exports_to_solver(solver)
    except Exception:
        modal_exports = {}
    active = _pick_default_active_solution(
        names, solution_meta, mesh, modal_exports)
    if mesh_obj is not None and getattr(mesh_obj, 'NFMT', None):
        mesh.NFMT = dict(mesh_obj.NFMT)
    model_name = getattr(solver, 'name', None) or os.path.splitext(os.path.basename(path))[0]
    session = OutResultsSession(
        path, model_name, mesh, names, active,
        solution_meta=solution_meta,
        nfmt=getattr(mesh, 'NFMT', {}))
    session.modal_dynamics = modal_exports
    payload = {
        'format': 'finiteelement-out',
        'name': model_name,
        'nodesets': getattr(solver, 'nodesets', {}),
        'elementsets': getattr(solver, 'elementsets', {}),
        'solutions': solution_meta,
    }
    try:
        import sys
        modules_dir = os.path.normpath(
            os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'Modules'))
        if modules_dir not in sys.path:
            sys.path.insert(1, modules_dir)
        from results_sets import serialize_solver_constraints
        payload['constraints'] = serialize_solver_constraints(solver)
    except Exception:
        payload['constraints'] = []
    _attach_results_sets(session, payload, path)
    return session


def update_eigenmode_view_bounds(part, mesh, solution_name, mode_index, scale_factor):
    """
    Fixed camera bounds: undeformed mesh plus peak animated excursion.

    Does not re-center each animation frame (avoids fixed supports appearing to bob).
    """
    peak = abs(eigenmode_move_scale(12, scale_factor))
    xs, ys, zs = [], [], []
    for node in mesh.nodes.values():
        x, y, z = node_xyz(node)
        tx, ty, tz = nodal_eigenmode_translation(
            node, solution_name, mode_index)
        xs.extend((x - peak * abs(tx), x + peak * abs(tx)))
        ys.extend((y - peak * abs(ty), y + peak * abs(ty)))
        zs.extend((z - peak * abs(tz), z + peak * abs(tz)))
    if not xs:
        update_part_view_bounds(part, mesh)
        return
    part.x_min, part.x_max = min(xs), max(xs)
    part.y_min, part.y_max = min(ys), max(ys)
    part.z_min, part.z_max = min(zs), max(zs)
    part.view_scope = {
        'max': [part.x_max, part.y_max, part.z_max],
        'min': [part.x_min, part.y_min, part.z_min],
    }
    part.view_radius = max(
        part.x_max - part.x_min,
        part.y_max - part.y_min,
        part.z_max - part.z_min,
    ) * 0.5 or 1.0


def update_part_view_bounds(part, mesh, solution_name=None, scale_factor=0.0, session=None):
    xs, ys, zs = [], [], []
    for node in mesh.nodes.values():
        if solution_name and scale_factor:
            x, y, z = deformed_position(
                node, solution_name, scale_factor, session=session)
        else:
            x, y, z = node_xyz(node)
        xs.append(x)
        ys.append(y)
        zs.append(z)
    if not xs:
        return
    part.x_min, part.x_max = min(xs), max(xs)
    part.y_min, part.y_max = min(ys), max(ys)
    part.z_min, part.z_max = min(zs), max(zs)
    part.view_scope = {
        'max': [part.x_max, part.y_max, part.z_max],
        'min': [part.x_min, part.y_min, part.z_min],
    }
    part.view_radius = max(
        part.x_max - part.x_min,
        part.y_max - part.y_min,
        part.z_max - part.z_min,
    ) * 0.5 or 1.0


def _protected_eigenmode_list_ids(session):
    """GL list ids owned by the eigenmode animation cache (do not delete)."""
    if session is None:
        return set()
    protected = set()
    for frames in (getattr(session, '_eigen_dl_cache', None) or {}).values():
        for frame in frames:
            if not frame:
                continue
            for key in ('wireframe', 'elements', 'wireframe_undeformed'):
                lid = frame.get(key)
                if lid:
                    protected.add(lid)
    return protected


def _delete_display_lists(part, keys, session=None):
    protected = _protected_eigenmode_list_ids(session)
    for key in keys:
        lid = part.displayLists.get(key)
        if lid and lid not in protected:
            try:
                from OpenGL.GL import glDeleteLists
                glDeleteLists(lid, 1)
            except Exception:
                pass
        part.displayLists[key] = None


def build_undeformed_wireframe_list(mesh, colors):
    """Ghost wireframe at original coordinates."""
    edge_set = mesh_display_edges(mesh)
    dl = glGenLists(1)
    glNewList(dl, GL_COMPILE)
    c = colors.get('element_lines_pre', (0.5, 0.5, 0.5))
    glLineWidth(1.0)
    glColor3f(c[0] * 0.65, c[1] * 0.65, c[2] * 0.65)
    glBegin(GL_LINES)
    for i, j in edge_set:
        n1 = mesh.nodes.get(i)
        n2 = mesh.nodes.get(j)
        if n1 is None or n2 is None:
            continue
        p1 = node_xyz(n1)
        p2 = node_xyz(n2)
        glVertex3f(p1[0], p1[1], p1[2])
        glVertex3f(p2[0], p2[1], p2[2])
    glEnd()
    glEndList()
    return dl


def build_deformed_wireframe_list(mesh, solution_name, scale_factor, colors, session=None):
    edge_set = mesh_display_edges(mesh)
    dl = glGenLists(1)
    glNewList(dl, GL_COMPILE)
    c = colors.get('element_lines_post', colors.get('element_lines_pre', (0.2, 0.2, 0.25)))
    glLineWidth(1.5)
    glColor3f(c[0], c[1], c[2])
    glBegin(GL_LINES)
    for i, j in edge_set:
        n1 = mesh.nodes.get(i)
        n2 = mesh.nodes.get(j)
        if n1 is None or n2 is None:
            continue
        p1 = deformed_position(n1, solution_name, scale_factor, session=session)
        p2 = deformed_position(n2, solution_name, scale_factor, session=session)
        glVertex3f(p1[0], p1[1], p1[2])
        glVertex3f(p2[0], p2[1], p2[2])
    glEnd()
    glEndList()
    return dl


def build_eigenmode_wireframe_list(mesh, solution_name, mode_index, move, colors):
    """Boundary wireframe for one eigenmode animation frame."""
    edge_set = mesh_display_edges(mesh)
    dl = glGenLists(1)
    glNewList(dl, GL_COMPILE)
    c = colors.get('element_lines_post', (0.15, 0.45, 0.75))
    glLineWidth(2.5)
    glColor3f(c[0], c[1], c[2])
    glBegin(GL_LINES)
    for i, j in edge_set:
        n1 = mesh.nodes.get(i)
        n2 = mesh.nodes.get(j)
        if n1 is None or n2 is None:
            continue
        p1 = eigenmode_position(n1, solution_name, mode_index, move)
        p2 = eigenmode_position(n2, solution_name, mode_index, move)
        glVertex3f(p1[0], p1[1], p1[2])
        glVertex3f(p2[0], p2[1], p2[2])
    glEnd()
    glEndList()
    return dl


def _gl_triangle_both_sides(p1, p2, p3, color):
    """Draw one triangle with both orientations (avoids holes with quadratic skin)."""
    nvec = _triangle_normal(p1, p2, p3)
    glColor3f(color[0], color[1], color[2])
    glBegin(GL_TRIANGLES)
    glNormal3f(nvec[0], nvec[1], nvec[2])
    glVertex3f(p1[0], p1[1], p1[2])
    glVertex3f(p2[0], p2[1], p2[2])
    glVertex3f(p3[0], p3[1], p3[2])
    glEnd()
    glBegin(GL_TRIANGLES)
    glNormal3f(-nvec[0], -nvec[1], -nvec[2])
    glVertex3f(p3[0], p3[1], p3[2])
    glVertex3f(p2[0], p2[1], p2[2])
    glVertex3f(p1[0], p1[1], p1[2])
    glEnd()


def build_eigenmode_shaded_list(mesh, solution_name, mode_index, move):
    """Lit exterior skin for eigenmode animation (TET10N subdivided, double-sided)."""
    from OpenGL.GL import GL_SMOOTH, glShadeModel

    tris = getattr(mesh, '_cached_boundary_skin_tris', None)
    if tris is None:
        tris = boundary_skin_node_triangles(mesh, facenodes_fn=element_facenodes)
        mesh._cached_boundary_skin_tris = tris
    dl = glGenLists(1)
    glNewList(dl, GL_COMPILE)
    glShadeModel(GL_SMOOTH)
    base = (0.85, 0.55, 0.2)
    for a, b, cidx in tris:
        nodes = [mesh.nodes.get(a), mesh.nodes.get(b), mesh.nodes.get(cidx)]
        if any(n is None for n in nodes):
            continue
        corners = [
            eigenmode_position(n, solution_name, mode_index, move) for n in nodes]
        _gl_triangle_both_sides(corners[0], corners[1], corners[2], base)
    glEndList()
    return dl


def build_scalar_contour_list(mesh, solution_name, scale_factor, scalar_fn, vmin, vmax,
                            session=None, under_color=None, over_color=None):
    """
    Deformed exterior skin with Gouraud-shaded nodal scalar colors.

    Display with lighting disabled so vertex colors are not overridden.
    """
    from OpenGL.GL import GL_SMOOTH, glShadeModel

    tris = getattr(mesh, '_cached_boundary_tris', None)
    if tris is None:
        tris = boundary_triangles_from_mesh(mesh)
        mesh._cached_boundary_tris = tris
    dl = glGenLists(1)
    glNewList(dl, GL_COMPILE)
    glShadeModel(GL_SMOOTH)
    span = max(float(vmax) - float(vmin), 1e-30)
    for a, b, cidx in tris:
        nodes = [mesh.nodes.get(a), mesh.nodes.get(b), mesh.nodes.get(cidx)]
        if any(n is None for n in nodes):
            continue
        corners = [
            deformed_position(n, solution_name, scale_factor, session) for n in nodes]
        values = []
        for n in nodes:
            v = scalar_fn(n, solution_name)
            values.append(float(v) if v is not None else float(vmin))
        nvec = _triangle_normal(corners[0], corners[1], corners[2])
        glBegin(GL_TRIANGLES)
        glNormal3f(nvec[0], nvec[1], nvec[2])
        for p, val in zip(corners, values):
            fv = float(val)
            if under_color is not None and fv < float(vmin):
                r, g, b = under_color
            elif over_color is not None and fv > float(vmax):
                r, g, b = over_color
            else:
                t = (fv - float(vmin)) / span
                r, g, b = contour_rgb(t)
            glColor3f(r, g, b)
            glVertex3f(p[0], p[1], p[2])
        glEnd()
    glEndList()
    return dl


def _ortho_filled_rect(x0, y0, x1, y1):
    """Filled axis-aligned rectangle in the current 2D orthographic overlay."""
    from OpenGL.GL import GL_QUADS, glBegin, glEnd, glVertex2f

    glBegin(GL_QUADS)
    glVertex2f(x0, y0)
    glVertex2f(x1, y0)
    glVertex2f(x1, y1)
    glVertex2f(x0, y1)
    glEnd()


def draw_color_legend(
        viewer, x, y, bar_w, bar_h, vmin, vmax, title, n_ticks=13,
        show_underflow=False, show_overflow=False,
        under_color=CONTOUR_UNDER_COLOR, over_color=CONTOUR_OVER_COLOR):
    """
    Vertical color bar (legacy viewFEM style) using filled ``GL_QUADS`` bands.

    PyOpenGL's ``glRectf`` is a no-op stub, so quads are required for visible fill.

    *y* is the top of the bar (maximum value / red). *n_ticks* = 13 gives 14 labels.
    """
    from OpenGL.GL import (
        GL_COLOR_MATERIAL,
        GL_CULL_FACE,
        GL_DEPTH_TEST,
        GL_LIGHTING,
        GL_LINE_LOOP,
        GL_POLYGON_OFFSET_FILL,
        glBegin,
        glColor3f,
        glDisable,
        glEnable,
        glEnd,
        glIsEnabled,
        glLineWidth,
        glShadeModel,
        glVertex2f,
        GL_FLAT,
        GL_SMOOTH,
    )

    if vmin is None or vmax is None:
        return
    vmin, vmax = float(vmin), float(vmax)
    span = vmax - vmin
    if span < 1e-30:
        span = 1.0

    w = float(viewer.width)
    title_gap = 30.0
    label_w = 100.0
    title_y = float(y) - title_gap
    pad = 8.0
    box_x0 = max(4.0, float(x) - pad)
    box_y0 = max(4.0, title_y - 6.0)
    box_x1 = min(w - 4.0, float(x) + float(bar_w) + label_w + pad)
    h = float(viewer.height)
    box_y1 = min(h - 4.0, float(y) + float(bar_h) + pad)

    lighting_was_on = bool(glIsEnabled(GL_LIGHTING))
    cull_was_on = bool(glIsEnabled(GL_CULL_FACE))
    offset_was_on = bool(glIsEnabled(GL_POLYGON_OFFSET_FILL))
    color_mat_was_on = bool(glIsEnabled(GL_COLOR_MATERIAL))

    glDisable(GL_LIGHTING)
    glDisable(GL_DEPTH_TEST)
    glDisable(GL_CULL_FACE)
    glDisable(GL_POLYGON_OFFSET_FILL)
    glDisable(GL_COLOR_MATERIAL)
    glShadeModel(GL_FLAT)

    glColor3f(0.98, 0.98, 0.98)
    _ortho_filled_rect(box_x0, box_y0, box_x1, box_y1)

    n_bands = CONTOUR_LEVEL_COUNT
    band_h = float(bar_h) / n_bands
    bx0, bx1 = float(x), float(x) + float(bar_w)
    for i in range(n_bands):
        y0 = float(y) + band_h * i
        y1 = float(y) + band_h * (i + 1)
        ci = n_bands - 1 - i
        glColor3f(*CONTOUR_COLORS[ci])
        _ortho_filled_rect(bx0, y0, bx1, y1)

    glColor3f(0.2, 0.2, 0.2)
    glLineWidth(1.0)
    glBegin(GL_LINE_LOOP)
    glVertex2f(bx0, float(y))
    glVertex2f(bx1, float(y))
    glVertex2f(bx1, float(y) + float(bar_h))
    glVertex2f(bx0, float(y) + float(bar_h))
    glEnd()

    cap_h = max(6.0, min(14.0, float(bar_h) * 0.04))
    if show_underflow:
        glColor3f(*under_color)
        _ortho_filled_rect(bx0, float(y) - cap_h, bx1, float(y))
        glColor3f(0.2, 0.2, 0.2)
        glBegin(GL_LINE_LOOP)
        glVertex2f(bx0, float(y) - cap_h)
        glVertex2f(bx1, float(y) - cap_h)
        glVertex2f(bx1, float(y))
        glVertex2f(bx0, float(y))
        glEnd()
    if show_overflow:
        glColor3f(*over_color)
        _ortho_filled_rect(bx0, float(y) + float(bar_h), bx1, float(y) + float(bar_h) + cap_h)
        glColor3f(0.2, 0.2, 0.2)
        glBegin(GL_LINE_LOOP)
        glVertex2f(bx0, float(y) + float(bar_h))
        glVertex2f(bx1, float(y) + float(bar_h))
        glVertex2f(bx1, float(y) + float(bar_h) + cap_h)
        glVertex2f(bx0, float(y) + float(bar_h) + cap_h)
        glEnd()

    glShadeModel(GL_SMOOTH)
    if cull_was_on:
        glEnable(GL_CULL_FACE)
    if offset_was_on:
        glEnable(GL_POLYGON_OFFSET_FILL)
    if color_mat_was_on:
        glEnable(GL_COLOR_MATERIAL)
    if lighting_was_on:
        glEnable(GL_LIGHTING)
    glEnable(GL_DEPTH_TEST)

    if QtGui is None:
        return
    font_lbl = QtGui.QFont('helvetica', 10)
    font_title = QtGui.QFont('helvetica', 11, QtGui.QFont.Bold)
    viewer.renderText(int(x), int(title_y), title, font_title)
    for i in range(int(n_ticks) + 1):
        frac = i / float(n_ticks)
        val = vmax - frac * span
        ty = int(y + bar_h * frac + 3)
        viewer.renderText(int(x + bar_w + 8), ty, '%6.3E' % val, font_lbl)


def _results_build_key(
        result_type, solution_name, scale_factor,
        subresult=None, view_averaged=False, legend_min=None, legend_max=None):
    return (
        str(result_type),
        str(solution_name),
        round(float(scale_factor), 6),
        str(subresult or ''),
        bool(view_averaged),
        '' if legend_min is None else round(float(legend_min), 6),
        '' if legend_max is None else round(float(legend_max), 6),
    )


def rebuild_results_display_lists(model, part, result_type, scale_factor=None, viewer=None):
    """
    Recompile ``part.displayLists`` for the active ``*.out`` session.

    Sets ``model.results_stress_range`` when *result_type* is ``stress``.
    """
    session = getattr(model, 'out_results', None)
    if session is None or part is None:
        return None

    if viewer is None and getattr(model, 'interface', None) is not None:
        viewer = getattr(model.interface, 'viewer', None)
    if viewer is not None and hasattr(viewer, 'makeCurrent'):
        viewer.makeCurrent()

    if scale_factor is None:
        scale_factor = float(getattr(model, 'scale_factor', 20.0))
    else:
        scale_factor = float(scale_factor)
    mesh = session.mesh
    sol = resolve_results_solution_name(session, mesh, model)
    if model.currentResults is not None:
        model.currentResults['solution'] = sol
    session.active_solution = sol
    colors = part.colors

    meta = {'solution': sol, 'result': result_type, 'vmin': None, 'vmax': None}

    if result_type == 'modeshapes' and session is not None and session.is_eigenmodes(sol):
        mode_index = parse_mode_index(
            (model.currentResults or {}).get('subresult'))
        frame = int(getattr(viewer, 'viewFrame', 0) if viewer else 0)
        show_ref = bool(
            viewer is not None and getattr(
                viewer, 'viewUndeformedReference', False))
        ensure_eigenmode_runtime_cache(session, mesh, sol, mode_index)
        # For eigenmodes we now render directly from runtime cache; keep only
        # optional undeformed reference as a display list.
        part.displayLists['wireframe'] = None
        part.displayLists['elements'] = None
        part.displayLists['average'] = None
        if show_ref:
            part.displayLists['wireframe_undeformed'] = build_undeformed_wireframe_list(
                mesh, colors)
        else:
            part.displayLists['wireframe_undeformed'] = None
        freqs = session.eigenfrequencies(sol)
        freq_hz = freqs[mode_index] if mode_index < len(freqs) else 0.0
        meta['info'] = '%.4E Hz' % freq_hz
        meta['legend_title'] = 'Mode %d' % (mode_index + 1)
        meta['subresult'] = mode_subresult_name(mode_index)
        meta['mode_index'] = mode_index
        meta['result'] = 'modeshapes'
        # Updating bounds per mode is expensive on large eigenmode files.
        # Reuse one bounds pass per (solution, scale) instead.
        bounds_key = (sol, float(scale_factor))
        if getattr(session, '_eigen_bounds_key', None) != bounds_key:
            update_eigenmode_view_bounds(
                part, mesh, sol, mode_index, scale_factor)
            session._eigen_bounds_key = bounds_key
        session._display_dirty = False
        session._results_build_key = _results_build_key(
            'modeshapes', sol, scale_factor,
            (model.currentResults or {}).get('subresult'))
        return meta

    keys = ('wireframe', 'elements', 'average', 'wireframe_undeformed')
    _delete_display_lists(part, keys, session=session)

    if session is not None:
        session.max_disp_mag = compute_max_displacement_magnitude(mesh, sol)

    part.displayLists['wireframe_undeformed'] = build_undeformed_wireframe_list(
        mesh, colors)
    part.displayLists['wireframe'] = build_deformed_wireframe_list(
        mesh, sol, scale_factor, colors, session)

    update_part_view_bounds(part, mesh, sol, scale_factor, session=session)

    use_avg = bool(getattr(viewer, 'viewAveraged', False))

    if result_type == 'stress':
        subresult = (model.currentResults or {}).get('subresult') or 'VonMises'
        if subresult not in STRESS_SUBRESULTS:
            subresult = 'VonMises'
        vmin, vmax = collect_element_stress_range(mesh, sol, subresult)
        vmin_a, vmax_a = collect_nodal_avg_stress_range(mesh, sol, subresult)
        lim_min = (model.currentResults or {}).get('legend_limit_min')
        lim_max = (model.currentResults or {}).get('legend_limit_max')
        clip_min = float(lim_min) if lim_min is not None else None
        clip_max = float(lim_max) if lim_max is not None else None
        if clip_min is not None and clip_max is not None and clip_min >= clip_max:
            clip_min, clip_max = None, None
        disp_min = clip_min if clip_min is not None else (vmin_a if use_avg else vmin)
        disp_max = clip_max if clip_max is not None else (vmax_a if use_avg else vmax)
        model.results_scalar_range = (vmin, vmax)
        model.results_stress_range = (vmin, vmax)
        model.results_avg_scalar_range = (vmin_a, vmax_a)
        meta['legend_title'] = legend_title_for_field(
            'stress', subresult, use_avg)
        meta['subresult'] = subresult
        part.displayLists['elements'] = build_stress_contour_display_list(
            mesh, sol, scale_factor, subresult, False, disp_min, disp_max, session,
            under_color=CONTOUR_UNDER_COLOR, over_color=CONTOUR_OVER_COLOR)
        if session is not None:
            def _avg_vm(n, sn):
                return nodal_avg_stress(n, sn, subresult)

            session.smoothed_von_mises = build_smoothed_nodal_field(
                mesh, sol, _avg_vm, iterations=8)
            part.displayLists['average'] = build_scalar_contour_list(
                mesh, sol, scale_factor, smoothed_von_mises_fn(session),
                disp_min, disp_max, session=session,
                under_color=CONTOUR_UNDER_COLOR, over_color=CONTOUR_OVER_COLOR)
        else:
            part.displayLists['average'] = build_stress_contour_display_list(
                mesh, sol, scale_factor, subresult, True, disp_min, disp_max,
                session, under_color=CONTOUR_UNDER_COLOR, over_color=CONTOUR_OVER_COLOR)
        active_min = vmin_a if use_avg else vmin
        active_max = vmax_a if use_avg else vmax
        meta['vmin'] = disp_min
        meta['vmax'] = disp_max
        meta['legend_underflow'] = bool(active_min < disp_min - 1e-12)
        meta['legend_overflow'] = bool(active_max > disp_max + 1e-12)
        session._display_dirty = False
        session._results_build_key = _results_build_key(
            'stress', sol, scale_factor, subresult, use_avg, clip_min, clip_max)
        return meta
    else:
        if session is not None:
            session.smoothed_von_mises = {}
        subresult = _normalize_displacement_subresult(
            (model.currentResults or {}).get('subresult'))
        if model.currentResults is not None:
            model.currentResults['subresult'] = subresult
        vmin, vmax = collect_displacement_scalar_range(mesh, sol, subresult)
        model.results_scalar_range = (vmin, vmax)
        model.results_stress_range = None
        meta['legend_title'] = legend_title_for_field(
            'displacement', subresult)
        meta['subresult'] = subresult

        def _disp_scalar(n, sn):
            return nodal_displacement_scalar(n, sn, subresult)

        contour = build_scalar_contour_list(
            mesh, sol, scale_factor, _disp_scalar, vmin, vmax,
            session=session)

    meta['vmin'] = vmin
    meta['vmax'] = vmax
    part.displayLists['average'] = contour
    part.displayLists['elements'] = contour

    session._display_dirty = False
    session._results_build_key = _results_build_key(
        'displacement', sol, scale_factor, subresult, False, None, None)
    return meta


def ensure_results_display_lists(model, part, viewer=None):
    """Rebuild display lists when the session or display options changed."""
    session = getattr(model, 'out_results', None)
    if session is None:
        return None
    cr = model.currentResults or {}
    result_type = cr.get('result') or 'displacement'
    sol = resolve_results_solution_name(session, session.mesh, model)
    sf = float(getattr(model, 'scale_factor', 20.0))
    view_avg = bool(
        viewer is not None and getattr(viewer, 'viewAveraged', False))
    build_key = _results_build_key(
        result_type,
        sol,
        sf,
        cr.get('subresult'),
        view_avg,
        cr.get('legend_limit_min') if result_type == 'stress' else None,
        cr.get('legend_limit_max') if result_type == 'stress' else None)
    if build_key != getattr(session, '_results_build_key', None):
        session._display_dirty = True
    if session._display_dirty:
        if viewer is not None and hasattr(viewer, 'makeCurrent'):
            viewer.makeCurrent()
        return rebuild_results_display_lists(
            model, part, result_type, scale_factor=sf, viewer=viewer)
    sol = (model.currentResults or {}).get('solution')
    if sol and sol != session.active_solution:
        session.active_solution = sol
        session._display_dirty = True
        return rebuild_results_display_lists(
            model, part, result_type, scale_factor=sf, viewer=viewer)
    if result_type == 'modeshapes':
        sub = (model.currentResults or {}).get('subresult')
        if sub != getattr(session, '_eigen_subresult', None):
            session._eigen_subresult = sub
            session._display_dirty = True
            return rebuild_results_display_lists(
                model, part, result_type, scale_factor=sf, viewer=viewer)
        ref_on = bool(
            viewer is not None and getattr(
                viewer, 'viewUndeformedReference', False))
        if ref_on != getattr(session, '_eigen_show_ref', False):
            session._eigen_show_ref = ref_on
            session._display_dirty = True
            return rebuild_results_display_lists(
                model, part, result_type, scale_factor=sf, viewer=viewer)
    return None


def attach_results_to_model(model, session, part):
    """Wire session and results part on *model*; set view state."""
    model.out_results = session
    model.results_part = part
    model.results_highlight_nodes = set()
    model.results_highlight_elements = set()
    part.mesh = session.mesh
    model.scale_factor = 20.0
    model.results_scalar_range = None
    model.results_avg_scalar_range = None

    if session.is_eigenmodes(session.active_solution):
        model.currentResults = {
            'solution': session.active_solution,
            'result': 'modeshapes',
            'subresult': 'Mode1',
        }
    elif session.is_modaldynamic(session.active_solution):
        model.currentResults = {
            'solution': session.active_solution,
            'result': 'modaldynamic',
            'subresult': '',
        }
    else:
        sol = resolve_results_solution_name(session, session.mesh, model)
        session.active_solution = sol
        session.max_disp_mag = compute_max_displacement_magnitude(
            session.mesh, sol)
        model.currentResults = {
            'solution': sol,
            'result': 'displacement',
            'subresult': 'magnitude',
        }
        if session.max_disp_mag <= 0.0:
            print(
                '\n\tWARNING: no nodal displacement found in this .out file '
                'for solution "%s".' % sol)
    session._display_dirty = True
    session._results_build_key = None
    clear_eigenmode_display_cache(session)


def import_out_payload(model, payload, path=''):
    """
    Import loaded ``*.out`` data onto *model*.

    *payload* is a msgpack dict or ``('pickle', solver)`` from :func:`load_out_file`.
    Returns the results :class:`Part`.
    """
    if isinstance(payload, tuple) and len(payload) >= 2 and payload[0] == 'pickle':
        session = session_from_legacy_solver(payload[1], path)
    elif isinstance(payload, dict):
        session = session_from_msgpack_payload(payload, path)
    else:
        raise ValueError('Unsupported .out payload type: %r' % (type(payload),))

    from parts import Part

    part_name = 'results-%s' % (session.model_name or 'model')
    base = part_name
    n = 1
    while part_name in model.parts:
        n += 1
        part_name = '%s-%d' % (base, n)

    part = Part(part_name, session.mesh)
    model.parts[part_name] = part
    # Avoid forcing an immediate heavy viewer display-list rebuild while importing.
    # The caller will switch to results mode and rebuild in a controlled step.
    model.currentPart = part
    attach_results_to_model(model, session, part)
    return part


def load_out_into_model(model, path):
    """Load *path* and attach to *model*. Requires ``result_io.load_out_file``."""
    import sys
    modules_dir = os.path.normpath(
        os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'Modules'))
    if modules_dir not in sys.path:
        sys.path.insert(1, modules_dir)
    from result_io import load_out_file

    payload = load_out_file(path)
    part = import_out_payload(model, payload, path)
    return part, getattr(model, 'out_results', None)
