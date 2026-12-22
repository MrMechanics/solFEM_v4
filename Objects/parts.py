#
#
#	parts.py
#  ----------
#
#	STEP parts for solFEM_v4. A part holds CAD geometry
#	(vertices, lines, faces) and the node/element ids of
#	the mesh that was generated for it. Parts are stored
#	on a Mesh. Geometry is positioned in the CAD system
#	before import; this module only reads the STEP file.
#


import os
import hashlib
import re

import numpy as np

from geometry import Point3D, Vertex, Line, Face

try:
    from matplotlib.colors import CSS4_COLORS, to_rgb
except Exception:
    CSS4_COLORS = {}

    def to_rgb(color):
        return (0.5, 0.5, 0.5)


# Default shaded colours already used for STEP parts.
PART_DEFAULT_COLORS = (
    (0.55, 0.62, 0.56),
    (0.66, 0.58, 0.46),
    (0.50, 0.60, 0.68),
    (0.68, 0.54, 0.52),
    (0.58, 0.64, 0.48),
    (0.60, 0.54, 0.68),
)

# Colours offered in the part Edit dialog, in display order.
PART_EDIT_COLORS = (
    'black', 'dimgrey', 'grey', 'darkgrey', 'silver', 'lightgrey',
    'whitesmoke', 'white', 'firebrick', 'lightcoral', 'peru', 'tan',
    'orange', 'goldenrod', 'darkkhaki', 'olive', 'forestgreen',
    'lightseagreen', 'cadetblue', 'steelblue', 'mediumpurple',
    'mediumorchid', 'orchid', 'palevioletred',
)


def cssColorNames():
    '''Matplotlib CSS colour names for the part Edit dialog, in display order.'''
    return [name for name in PART_EDIT_COLORS if name in CSS4_COLORS]


def cssColorRGB(name):
    '''RGB triple in 0..1 for a matplotlib CSS colour name.'''
    hexcol = CSS4_COLORS.get(str(name))
    if not hexcol:
        return None
    rgb = to_rgb(hexcol)
    return (float(rgb[0]), float(rgb[1]), float(rgb[2]))


def closestCssColor(rgb):
    '''Part Edit colour name nearest to an RGB triple.'''
    names = cssColorNames()
    if not names:
        return ''
    target = (float(rgb[0]), float(rgb[1]), float(rgb[2]))
    best_name = ''
    best_dist = None
    for name in names:
        cr, cg, cb = to_rgb(CSS4_COLORS[name])
        dist = (cr - target[0]) ** 2 + (cg - target[1]) ** 2 + (cb - target[2]) ** 2
        if best_dist is None or dist < best_dist:
            best_dist = dist
            best_name = name
    return best_name


def defaultPartColor(index):
    return PART_DEFAULT_COLORS[int(index) % len(PART_DEFAULT_COLORS)]


def ensurePartColor(part, index=0):
    '''Give a part a stored colour if an older file did not save one.'''
    rgb = getattr(part, 'color', None)
    name = getattr(part, 'color_name', None) or ''
    if rgb and len(rgb) >= 3:
        part.color = (float(rgb[0]), float(rgb[1]), float(rgb[2]))
        if not name:
            part.color_name = closestCssColor(part.color)
        return part.color
    css = cssColorRGB(name) if name else None
    if css is not None:
        part.color = css
        part.color_name = str(name)
        return part.color
    part.color = defaultPartColor(index)
    part.color_name = closestCssColor(part.color)
    return part.color




class Part(object):
    '''
One solid from a STEP file.

The finite-element nodes and elements live on the parent Mesh.
This object keeps the ids that belong to the part, plus the CAD
entities used for picking and local mesh seeding.
'''
    def __init__(self, name):
        self.name = name
        self.color = None
        self.color_name = ''
        self.lines = {}
        self.faces = {}
        self.vertices = {}
        self.step_source_path = None
        self.step_body_bbox = None
        self.view_scope = {'max': [1., 1., 1.], 'min': [-1., -1., -1.]}
        self.view_radius = 2.
        self.node_ids = set()
        self.element_ids = set()
        self.elementset_id = None
        self.gmsh_face_map = {}

    def finalize_geometry(self):
        '''Build vertices from line ends and the view bounds.'''
        self._build_vertices()
        self._update_view_scope()

    def _build_vertices(self):
        diag = 1.0
        if self.step_body_bbox:
            mn = np.array(self.step_body_bbox['min'], dtype=float)
            mx = np.array(self.step_body_bbox['max'], dtype=float)
            diag = float(np.linalg.norm(mx - mn))
        tol = max(1e-7, 1e-6 * max(diag, 1e-6))
        verts = []

        def find(point):
            for vert in verts:
                if vert.point.distance(point) <= tol:
                    return vert
            vert = Vertex(len(verts) + 1, point.returnCopy())
            verts.append(vert)
            return vert

        for line in self.lines.values():
            if len(line.points) < 1:
                continue
            a = find(line.points[0])
            b = find(line.points[-1])
            if line.number not in a.lines:
                a.lines.append(line.number)
            if line.number not in b.lines:
                b.lines.append(line.number)
        self.vertices = {}
        for vert in verts:
            self.vertices[vert.number] = vert

    def _update_view_scope(self):
        xs, ys, zs = [], [], []
        if self.step_body_bbox:
            mn, mx = self.step_body_bbox['min'], self.step_body_bbox['max']
            xs.extend((mn[0], mx[0]))
            ys.extend((mn[1], mx[1]))
            zs.extend((mn[2], mx[2]))
        for line in self.lines.values():
            for p in line.points:
                xs.append(p.x())
                ys.append(p.y())
                zs.append(p.z())
        if not xs:
            return
        self.view_scope = {
            'max': [max(xs), max(ys), max(zs)],
            'min': [min(xs), min(ys), min(zs)],
        }
        dx = self.view_scope['max'][0] - self.view_scope['min'][0]
        dy = self.view_scope['max'][1] - self.view_scope['min'][1]
        dz = self.view_scope['max'][2] - self.view_scope['min'][2]
        self.view_radius = 1.25 * max(dx, dy, dz, 1e-6) / 2.

    def populate_from_occ(self, occ_data):
        '''Fill lines and faces from a tessellation dict. Shared edges stay one line.'''
        line_id = 1
        shared = {}
        for face_data in occ_data['faces']:
            face = Face(face_data['id'], face_data.get('type', 'occ'))
            face.g_mesh['nodes'] = face_data['g_mesh']['nodes']
            face.g_mesh['elements'] = face_data['g_mesh']['elements']
            face.updateCentroid()
            for polyline in face_data['edge_polylines']:
                if len(polyline) < 2:
                    continue
                key = _polyline_key(polyline)
                line = shared.get(key)
                if line is None:
                    line = Line(line_id)
                    line.setPolyline(polyline)
                    self.lines[line_id] = line
                    shared[key] = line
                    line_id += 1
                face.lines[line.number] = line
            self.faces[face.number] = face
        self.step_body_bbox = occ_data.get('bbox')
        self.finalize_geometry()


def _polyline_key(polyline):
    '''Identity of an edge, so a curve shared by two faces is stored once.

    A circle is often two arcs with the same endpoints and the same
    number of samples. The point farthest from that chord keeps the
    two arcs as two lines.
    '''
    def rnd(p):
        return (round(float(p[0]), 5), round(float(p[1]), 5), round(float(p[2]), 5))
    a = rnd(polyline[0])
    b = rnd(polyline[-1])
    if b < a:
        a, b = b, a
    return (a, b, _polyline_bulge(polyline))


def _polyline_bulge(polyline):
    start = np.asarray(polyline[0], dtype=float)
    end = np.asarray(polyline[-1], dtype=float)
    chord = end - start
    length2 = float(np.dot(chord, chord))
    chord_len = length2 ** 0.5 if length2 > 0. else 0.
    best = start
    best_d = -1.0
    for p in polyline:
        v = np.asarray(p, dtype=float)
        if length2 > 1e-18:
            t = float(np.dot(v - start, chord)) / length2
            foot = start + t * chord
        else:
            foot = start
        offset = v - foot
        d = float(np.dot(offset, offset))
        if d > best_d:
            best_d = d
            best = v
    # A straight edge has no bulge. Drop it so the two face directions
    # still collapse to one line. A real arc stays.
    if best_d <= (1e-3 * max(chord_len, 1e-6)) ** 2:
        return (0.0, 0.0, 0.0)
    return (round(float(best[0]), 4), round(float(best[1]), 4), round(float(best[2]), 4))


def seed_line(line, element_size):
    '''
Place seeds along a line so the spacing is about element_size.
The seeds are what Gmsh uses as the local element size.
'''
    element_size = float(element_size)
    if element_size <= 0.:
        raise ValueError('Element size must be a positive number.')
    line.element_size = element_size
    if len(line.points) == 0:
        line.seeds = []
        return
    if len(line.points) == 1 or line.length <= element_size:
        line.seeds = [line.points[0].coordinates[:], line.points[-1].coordinates[:]]
        return
    xyz = np.array([p.coordinates for p in line.points], dtype=float)
    seg = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
    total = float(np.sum(seg))
    if total <= 1e-12:
        line.seeds = [xyz[0].tolist(), xyz[-1].tolist()]
        return
    n_intervals = max(1, int(round(total / element_size)))
    targets = np.linspace(0., total, n_intervals + 1)
    cum = np.concatenate(([0.], np.cumsum(seg)))
    seeds = []
    last = len(seg) - 1
    for t in targets:
        i = int(np.searchsorted(cum, t, side='right') - 1)
        i = min(max(i, 0), last)
        span = seg[i]
        local = 0. if span <= 1e-15 else (t - cum[i]) / span
        local = min(max(local, 0.), 1.)
        seeds.append((xyz[i] * (1. - local) + xyz[i + 1] * local).tolist())
    line.seeds = seeds


def _step_file_stem(filename):
    base = os.path.basename(filename)
    for ext in ('.step', '.STEP', '.stp', '.STP'):
        if base.endswith(ext):
            return base[:-len(ext)]
    return os.path.splitext(base)[0]


def _sanitize_part_name(name):
    name = (name or '').strip()
    if not name:
        return ''
    name = re.sub(r'[^\w\-.]+', '_', name, flags=re.UNICODE)
    name = name.strip('._')
    return name[:80] if name else ''


def _unique_name(name, used):
    name = _sanitize_part_name(name) or 'part'
    if name not in used:
        used.add(name)
        return name
    i = 2
    while '%s-%d' % (name, i) in used:
        i += 1
    taken = '%s-%d' % (name, i)
    used.add(taken)
    return taken


def _bbox_from_faces(faces):
    xs, ys, zs = [], [], []
    for face in faces:
        for node in face['g_mesh']['nodes'].values():
            xs.append(node[0])
            ys.append(node[1])
            zs.append(node[2])
    if not xs:
        return None
    return {'min': (min(xs), min(ys), min(zs)), 'max': (max(xs), max(ys), max(zs))}


def import_step_file_as_parts(filename):
    '''
Read a STEP file and return one Part per solid.

OpenCascade is used when the Python bindings are installed.
Otherwise Gmsh tessellates the solids (Gmsh carries its own
OpenCascade kernel).
'''
    filename = os.path.abspath(filename)
    try:
        specs = _import_step_occ(filename)
        backend = specs[0].get('backend', 'OpenCascade') if specs else 'OpenCascade'
    except Exception as occ_error:
        print('\n\tReading STEP geometry with Gmsh (%s).' % type(occ_error).__name__)
        specs = _import_step_gmsh(filename)
        backend = 'Gmsh'
    used = set()
    parts = []
    for spec in specs:
        part = Part(_unique_name(spec.get('name'), used))
        part.step_source_path = filename
        part.populate_from_occ(spec)
        parts.append(part)
    if parts:
        print('\n\tSTEP import backend: %s (%d part%s)' % (
            backend, len(parts), '' if len(parts) == 1 else 's'))
    return parts


# -----------------------------------------------------------------
# OpenCascade tessellation (same path as the FiniteElement version)
# -----------------------------------------------------------------

_IMPORT_CACHE = {}


def _is_wrong_ocp_package():
    try:
        import ocp  # noqa: F401
    except Exception:
        return False
    try:
        return hasattr(ocp, 'node_path')
    except Exception:
        return False


def _load_occ_bindings():
    last_error = None
    for backend in ('OCP', 'OCC'):
        try:
            if backend == 'OCP':
                from OCP.IFSelect import IFSelect_RetDone
                from OCP.STEPControl import STEPControl_Reader
                from OCP.BRepMesh import BRepMesh_IncrementalMesh
                from OCP.BRep import BRep_Tool
                from OCP.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_SOLID
                from OCP.TopExp import TopExp_Explorer
                from OCP.TopLoc import TopLoc_Location
                from OCP.TopoDS import TopoDS
                from OCP.GCPnts import GCPnts_QuasiUniformDeflection
                from OCP.BRepAdaptor import BRepAdaptor_Curve

                def cast_face(shape):
                    return TopoDS.Face_s(shape)

                def cast_edge(shape):
                    return TopoDS.Edge_s(shape)

                def cast_solid(shape):
                    return TopoDS.Solid_s(shape)
            else:
                from OCC.Core.IFSelect import IFSelect_RetDone
                from OCC.Core.STEPControl import STEPControl_Reader
                from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
                from OCC.Core.BRep import BRep_Tool
                from OCC.Core.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_SOLID
                from OCC.Core.TopExp import TopExp_Explorer
                from OCC.Core.TopLoc import TopLoc_Location
                from OCC.Core.TopoDS import topods_Face, topods_Edge, topods_Solid
                from OCC.Core.GCPnts import GCPnts_QuasiUniformDeflection
                from OCC.Core.BRepAdaptor import BRepAdaptor_Curve

                def cast_face(shape):
                    return topods_Face(shape)

                def cast_edge(shape):
                    return topods_Edge(shape)

                def cast_solid(shape):
                    return topods_Solid(shape)

            return {
                'backend': backend,
                'IFSelect_RetDone': IFSelect_RetDone,
                'STEPControl_Reader': STEPControl_Reader,
                'BRepMesh_IncrementalMesh': BRepMesh_IncrementalMesh,
                'BRep_Tool': BRep_Tool,
                'TopAbs_FACE': TopAbs_FACE,
                'TopAbs_EDGE': TopAbs_EDGE,
                'TopAbs_SOLID': TopAbs_SOLID,
                'TopExp_Explorer': TopExp_Explorer,
                'TopLoc_Location': TopLoc_Location,
                'cast_face': cast_face,
                'cast_edge': cast_edge,
                'cast_solid': cast_solid,
                'GCPnts_QuasiUniformDeflection': GCPnts_QuasiUniformDeflection,
                'BRepAdaptor_Curve': BRepAdaptor_Curve,
            }
        except Exception as err:
            last_error = err
            continue
    hint = ''
    if _is_wrong_ocp_package():
        hint = (
            " Detected package 'ocp' (not CAD bindings). "
            "Install 'cadquery-ocp' (module 'OCP') and uninstall 'ocp'."
        )
    raise ImportError(
        'No OpenCascade bindings available (tried OCP and pythonocc-core): %s.%s'
        % (last_error, hint))


def _shape_cache_key(filename, linear_deflection, angular_deflection):
    abspath = os.path.abspath(filename)
    stat = os.stat(abspath)
    key = '%s|%s|%s|%s|%s|multi-v1' % (
        abspath, stat.st_mtime_ns, stat.st_size, linear_deflection, angular_deflection)
    return hashlib.sha1(key.encode('utf-8')).hexdigest()


def _root_label(reader, root_index):
    for method in ('RootName', 'Name', 'FileName'):
        fn = getattr(reader, method, None)
        if not callable(fn):
            continue
        try:
            try:
                label = fn(root_index)
            except TypeError:
                label = fn()
            if label is None:
                continue
            clean = _sanitize_part_name(str(label).strip())
            if clean:
                return clean
        except Exception:
            continue
    return ''


def _shape_is_empty(shape):
    if shape is None:
        return True
    try:
        return bool(shape.IsNull())
    except Exception:
        return False


def _explode_solids(occ, shape):
    solids = []
    exp = occ['TopExp_Explorer'](shape, occ['TopAbs_SOLID'])
    while exp.More():
        solids.append(occ['cast_solid'](exp.Current()))
        exp.Next()
    return solids


def _append_body_entries(named_shapes, occ, base_label, shape, stem):
    if _shape_is_empty(shape):
        return
    base_label = _sanitize_part_name(base_label) or stem
    solids = _explode_solids(occ, shape)
    if len(solids) > 1:
        for j, solid in enumerate(solids, start=1):
            label = _sanitize_part_name('%s-%d' % (base_label, j)) or '%s-%d' % (stem, len(named_shapes) + 1)
            named_shapes.append((label, solid))
    else:
        named_shapes.append((base_label, shape))


def _reader_nb_roots(reader):
    if hasattr(reader, 'NbRootsForTransfer'):
        return int(reader.NbRootsForTransfer())
    if hasattr(reader, 'NbRoots'):
        return int(reader.NbRoots())
    return 1


def _reader_transfer_root(reader, root_index):
    if hasattr(reader, 'TransferOneRoot'):
        reader.TransferOneRoot(root_index)
        return
    if hasattr(reader, 'TransferRoot'):
        reader.TransferRoot(root_index)
        return
    raise RuntimeError('STEP reader has no per-root transfer API.')


def _shapes_from_step_reader(occ, reader, filename):
    stem = _sanitize_part_name(_step_file_stem(filename)) or 'part'
    n_roots = _reader_nb_roots(reader)
    named_shapes = []
    if n_roots > 1:
        for i in range(1, n_roots + 1):
            _reader_transfer_root(reader, i)
            shape = reader.OneShape()
            label = _root_label(reader, i) or '%s-%d' % (stem, i)
            _append_body_entries(named_shapes, occ, label, shape, stem)
        if named_shapes:
            return named_shapes
    reader.TransferRoots()
    shape = reader.OneShape()
    if _shape_is_empty(shape):
        raise RuntimeError('STEP file produced no geometry.')
    _append_body_entries(named_shapes, occ, stem, shape, stem)
    if named_shapes:
        return named_shapes
    raise RuntimeError('STEP file produced no geometry.')


def _tessellate_shape_faces(occ, shape, linear_deflection, angular_deflection):
    occ['BRepMesh_IncrementalMesh'](shape, linear_deflection, False, angular_deflection, True)
    top_exp_face = occ['TopExp_Explorer'](shape, occ['TopAbs_FACE'])
    faces = []
    face_count = 0
    brep_tool = occ['BRep_Tool']
    while top_exp_face.More():
        face_count += 1
        face = occ['cast_face'](top_exp_face.Current())
        loc = occ['TopLoc_Location']()
        try:
            tri = brep_tool.Triangulation(face, loc)
        except Exception:
            tri = brep_tool.Triangulation_s(face, loc)
        if tri is None:
            top_exp_face.Next()
            continue
        transform = loc.Transformation()
        nodes = {}
        for i in range(1, tri.NbNodes() + 1):
            p = tri.Node(i).Transformed(transform)
            nodes[i] = (float(p.X()), float(p.Y()), float(p.Z()))
        elements = {}
        for i in range(1, tri.NbTriangles() + 1):
            t = tri.Triangle(i)
            n1, n2, n3 = t.Get()
            elements[i] = (n1, n2, n3)
        edge_polylines = []
        edge_exp = occ['TopExp_Explorer'](face, occ['TopAbs_EDGE'])
        while edge_exp.More():
            edge = occ['cast_edge'](edge_exp.Current())
            try:
                curve = occ['BRepAdaptor_Curve'](edge)
                discretizer = occ['GCPnts_QuasiUniformDeflection'](curve, linear_deflection)
                if discretizer.IsDone() and discretizer.NbPoints() >= 2:
                    pts = []
                    for j in range(1, discretizer.NbPoints() + 1):
                        p = discretizer.Value(j)
                        pts.append((float(p.X()), float(p.Y()), float(p.Z())))
                    edge_polylines.append(pts)
            except Exception:
                pass
            edge_exp.Next()
        faces.append({
            'id': face_count,
            'type': 'occ',
            'g_mesh': {'nodes': nodes, 'elements': elements},
            'edge_polylines': edge_polylines,
        })
        top_exp_face.Next()
    return faces


def _import_step_occ(filename, linear_deflection=0.08, angular_deflection=0.15):
    occ = _load_occ_bindings()
    cache_key = _shape_cache_key(filename, linear_deflection, angular_deflection)
    if cache_key in _IMPORT_CACHE:
        return _IMPORT_CACHE[cache_key]
    reader = occ['STEPControl_Reader']()
    status = reader.ReadFile(filename)
    if status != occ['IFSelect_RetDone']:
        raise RuntimeError('STEP reader failed for file: %s' % filename)
    named_shapes = _shapes_from_step_reader(occ, reader, filename)
    backend = occ['backend']
    parts = []
    for part_name, shape in named_shapes:
        faces = _tessellate_shape_faces(occ, shape, linear_deflection, angular_deflection)
        if not faces:
            continue
        parts.append({
            'name': part_name,
            'faces': faces,
            'bbox': _bbox_from_faces(faces),
            'backend': backend,
        })
    if not parts:
        raise RuntimeError('No tessellated faces from STEP file: %s' % filename)
    _IMPORT_CACHE[cache_key] = parts
    return parts


# -----------------------------------------------------------------
# Gmsh tessellation (used when Python OpenCascade is not installed)
# -----------------------------------------------------------------

def _get_gmsh():
    try:
        import gmsh
    except ImportError as exc:
        raise ImportError('Gmsh is not installed. Install with: pip install gmsh') from exc
    return gmsh


def _chain_curve_nodes(segments):
    '''Order 2-node curve elements into one polyline of node tags.'''
    if not segments:
        return []
    adj = {}
    for a, b in segments:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    start = None
    for node, nbrs in adj.items():
        if len(nbrs) == 1:
            start = node
            break
    if start is None:
        start = next(iter(adj))
    path = [start]
    prev = None
    cur = start
    guard = 0
    limit = len(adj) + 2
    while guard < limit:
        guard += 1
        nxts = [n for n in adj.get(cur, []) if n != prev]
        if not nxts:
            break
        nxt = nxts[0]
        if nxt == start and len(path) > 2:
            path.append(nxt)
            break
        if nxt in path:
            break
        path.append(nxt)
        prev, cur = cur, nxt
    return path


def _curve_polyline(g, curve_tag, coord):
    types, _etags, nodes = g.model.mesh.getElements(1, int(curve_tag))
    segments = []
    for etype, enodes in zip(types, nodes):
        enodes = list(enodes)
        npe = {1: 2, 8: 3, 26: 4, 27: 5, 28: 6}.get(int(etype))
        if not npe or len(enodes) < npe:
            continue
        count = len(enodes) // npe
        for i in range(count):
            row = enodes[i * npe:(i + 1) * npe]
            segments.append((int(row[0]), int(row[-1])))
    ordered = _chain_curve_nodes(segments)
    pts = []
    for tag in ordered:
        if tag in coord:
            pts.append(coord[tag])
    if len(pts) >= 2:
        return pts
    try:
        bounds = g.model.getParametrizationBounds(1, int(curve_tag))
        p0, p1 = float(bounds[0][0]), float(bounds[1][0])
        samples = []
        for t in np.linspace(p0, p1, 16):
            xyz = g.model.getValue(1, int(curve_tag), [float(t)])
            samples.append((float(xyz[0]), float(xyz[1]), float(xyz[2])))
        return samples
    except Exception:
        return pts


def _entity_name(g, dim, tag, fallback):
    try:
        raw = g.model.getEntityName(dim, tag) or ''
    except Exception:
        raw = ''
    raw = raw.strip()
    if not raw:
        return fallback
    # Gmsh's own "Volume 1" labels are not part names from the CAD file.
    tail = raw.split('/')[-1]
    if tail.lower().startswith('volume') or tail.lower().startswith('solid'):
        return fallback
    return _sanitize_part_name(tail) or fallback


def _import_step_gmsh(filename):
    g = _get_gmsh()
    try:
        if g.isInitialized():
            g.finalize()
    except Exception:
        pass
    g.initialize()
    try:
        g.option.setNumber('General.Terminal', 0)
        g.option.setNumber('General.Verbosity', 1)
        g.model.add('step-import')
        g.model.occ.importShapes(filename)
        g.model.occ.synchronize()
        volumes = [(int(dim), int(tag)) for dim, tag in g.model.getEntities(3)]
        if not volumes:
            raise RuntimeError('No solid volumes found in STEP file: %s' % filename)
        boxes = []
        for dim, tag in volumes:
            xmin, ymin, zmin, xmax, ymax, zmax = g.model.occ.getBoundingBox(dim, tag)
            boxes.append((xmin, ymin, zmin, xmax, ymax, zmax))
        span = max(max(b[3] - b[0], b[4] - b[1], b[5] - b[2]) for b in boxes)
        span = max(float(span), 1e-3)
        g.option.setNumber('Mesh.MeshSizeMax', span / 25.)
        g.option.setNumber('Mesh.MeshSizeMin', span / 250.)
        g.option.setNumber('Mesh.MeshSizeFromCurvature', 12)
        g.model.mesh.generate(2)

        node_tags, coords, _ = g.model.mesh.getNodes()
        coords = np.asarray(coords, dtype=float).reshape(-1, 3)
        coord = {}
        for i, tag in enumerate(node_tags):
            coord[int(tag)] = (float(coords[i, 0]), float(coords[i, 1]), float(coords[i, 2]))

        stem = _sanitize_part_name(_step_file_stem(filename)) or 'part'
        specs = []
        for index, (dim, tag) in enumerate(volumes, start=1):
            fallback = stem if len(volumes) == 1 else '%s-%d' % (stem, index)
            surfaces = []
            for ent in g.model.getBoundary([(dim, tag)], combined=False, oriented=False, recursive=False):
                if len(ent) >= 2 and int(ent[0]) == 2:
                    surfaces.append(int(ent[1]))
            surfaces = list(dict.fromkeys(surfaces))
            faces = []
            seen_curves = {}
            face_count = 0
            for stag in surfaces:
                face_count += 1
                types, _etags, enodes = g.model.mesh.getElements(2, stag)
                tri_nodes = {}
                tri_elems = {}
                elem_i = 1
                for etype, nodes in zip(types, enodes):
                    npe = {2: 3, 9: 6}.get(int(etype))
                    if not npe:
                        continue
                    nodes = list(nodes)
                    count = len(nodes) // npe
                    for i in range(count):
                        row = [int(n) for n in nodes[i * npe:(i + 1) * npe][:3]]
                        if any(n not in coord for n in row):
                            continue
                        for n in row:
                            tri_nodes[n] = coord[n]
                        tri_elems[elem_i] = tuple(row)
                        elem_i += 1
                curves = []
                for ent in g.model.getBoundary([(2, stag)], combined=False, oriented=False, recursive=False):
                    if len(ent) >= 2 and int(ent[0]) == 1:
                        curves.append(int(ent[1]))
                polylines = []
                for ctag in dict.fromkeys(curves):
                    if ctag not in seen_curves:
                        seen_curves[ctag] = _curve_polyline(g, ctag, coord)
                    if len(seen_curves[ctag]) >= 2:
                        polylines.append(seen_curves[ctag])
                if not tri_nodes and not polylines:
                    continue
                faces.append({
                    'id': face_count,
                    'type': 'gmsh',
                    'g_mesh': {'nodes': tri_nodes, 'elements': tri_elems},
                    'edge_polylines': polylines,
                })
            if not faces:
                continue
            xmin, ymin, zmin, xmax, ymax, zmax = boxes[index - 1]
            specs.append({
                'name': _entity_name(g, dim, tag, fallback),
                'faces': faces,
                'bbox': {'min': (xmin, ymin, zmin), 'max': (xmax, ymax, zmax)},
                'backend': 'Gmsh',
            })
        if not specs:
            raise RuntimeError('STEP file produced no faces: %s' % filename)
        return specs
    finally:
        try:
            g.finalize()
        except Exception:
            pass
