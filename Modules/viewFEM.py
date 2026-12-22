#! /usr/bin/env python3
#
#
#	viewFEM.py
#  ------------
#
#	This is the viewFEM module. Describe module here...
#	


import sys
import time
from copy import deepcopy

sys.path.insert(1, '../Objects')
sys.path.insert(1, '../Modules')

import math
import numpy as np
import matplotlib.pyplot as plt
from camera import *
from contourplot import ColormapTextures, RAINBOW_COLORS, emitFlatNormal
from resultfields import NODE_DOF_TREE_LABELS, FRF_PART_TREE, levelLabel, jointPlotSeries

try:
    from OpenGL.GL import *
    from OpenGL.GLU import *
except:
    print(' Error PyOpenGL not installed properly!!')
    sys.exit()

try:
    from PyQt5 import QtGui, QtWidgets, QtCore
    from PyQt5.QtOpenGL import *
except:
    print(' Error PyQt5 not installed properly!!')
    sys.exit()


_FRF_PART_LABELS = {key: label for label, key in FRF_PART_TREE}

# Click vs drag: a short left-button move is a point pick, a longer one is a box.
_PICK_DRAG_PX = 12
# Qt wheel angleDelta is typically ±120 per notch.
_WHEEL_ZOOM_PIXELS_PER_DELTA = 1.44


def _contact_segment(item, at):
    '''Line from the slave node to its footprint on the master face.'''
    if isinstance(item, dict):
        slave = item.get('slave')
        masters = item.get('masters') or []
        p0 = at(slave, None)
        if p0 is None or not masters:
            return None
        foot = np.zeros(3)
        weight_sum = 0.0
        for nid, weight in masters:
            point = at(nid, None)
            if point is None:
                return None
            foot += float(weight) * np.asarray(point, dtype=float)
            weight_sum += float(weight)
        if weight_sum <= 0.0:
            return None
        foot /= weight_sum
        return p0, foot
    slave, master = item
    p0 = at(slave, (0.0, 0.0, 0.0))
    p1 = at(master, (0.0, 0.0, 0.0))
    return p0, p1


def _surface_center_and_span(triangles):
    acc = np.zeros(3)
    count = 0
    mins = np.array([np.inf, np.inf, np.inf])
    maxs = -mins
    for tri in triangles:
        for point in tri:
            p = np.asarray(point, dtype=float)
            acc += p
            count += 1
            mins = np.minimum(mins, p)
            maxs = np.maximum(maxs, p)
    center = acc / float(count) if count else np.zeros(3)
    span = float(np.max(maxs - mins)) if count else 1.0
    return center, max(span, 1.0e-6)


def _oriented_surface(surf):
    '''
    Triangle corners wound so the normal points out of the superelement.
    A closed 3D hull from the mesher is often wound inward, which draws
    the cavity instead of the outside.
    '''
    corners = surf.get('corners') or []
    triangles = surf.get('triangles') or []
    if not triangles:
        return [], []
    center, span = _surface_center_and_span(triangles)
    oriented = []
    normals = []
    flat_dots = []
    for i, tri in enumerate(triangles):
        ids = corners[i] if i < len(corners) else None
        p0, p1, p2 = [np.asarray(p, dtype=float) for p in tri]
        normal = np.cross(p1 - p0, p2 - p0)
        mid = (p0 + p1 + p2) / 3.0
        flat_dots.append(abs(float(np.dot(normal, mid - center))))
        if ids is not None and float(np.dot(normal, mid - center)) < 0.0:
            ids = (ids[0], ids[2], ids[1])
            normal = -normal
        oriented.append(ids)
        normals.append(normal)
    # A flat sheet has no inside. Keep one consistent side, the + dominant axis.
    if flat_dots and max(flat_dots) < 1.0e-4 * span * span:
        total = np.zeros(3)
        for normal in normals:
            total += normal
        axis = int(np.argmax(np.abs(total))) if np.linalg.norm(total) > 0.0 else 2
        if total[axis] < 0.0:
            oriented = [
                (ids[0], ids[2], ids[1]) if ids is not None else None
                for ids in oriented
            ]
            normals = [-normal for normal in normals]
    return oriented, normals


def _cycle_has_samples(cycle):
    '''True when a resonance cycle stores at least one animation frame.'''
    if not cycle:
        return False
    samples = cycle.get('samples')
    if samples is None:
        return False
    try:
        return len(samples) > 0
    except TypeError:
        return False


def _cycle_covers(cycle, node_ids):
    '''True when the animation cycle stores every exterior node of the skin.'''
    if not cycle or node_ids is None:
        return False
    nodes = cycle.get('nodes')
    coords = cycle.get('coords')
    if nodes is None:
        return False
    if isinstance(coords, dict):
        have = coords
    else:
        try:
            have = set(int(nid) for nid in nodes)
        except TypeError:
            return False
    for nid in node_ids:
        if int(nid) not in have:
            return False
    return True


def _skin_buffers(mesh):
    '''Vertex indices for the stored exterior faces and outline edges.'''
    surfaces = getattr(mesh, 'superelement_surfaces', None) or []
    key = tuple(
        (surf.get('id'), len(surf.get('faces') or []), len(surf.get('edges') or []), len(surf.get('nodes') or []))
        for surf in surfaces
    )
    cached = getattr(mesh, '_skin_buffers', None)
    if cached is not None and cached.get('key') == key:
        return cached
    if not surfaces or any(not surf.get('faces') for surf in surfaces):
        mesh._skin_buffers = None
        return None
    nodes = []
    seen = set()
    triangles = []
    edges = []
    for surf in surfaces:
        for nid in surf.get('nodes') or []:
            nid = int(nid)
            if nid not in seen:
                seen.add(nid)
                nodes.append(nid)
    index = {nid: i for i, nid in enumerate(nodes)}
    for surf in surfaces:
        for face in surf.get('faces') or []:
            corners = face[0::2] if len(face) in (6, 8) else face
            if len(corners) < 3 or any(int(nid) not in index for nid in corners):
                continue
            for i in range(1, len(corners) - 1):
                triangles.append((index[int(corners[0])], index[int(corners[i])], index[int(corners[i + 1])]))
        for a, b in surf.get('edges') or []:
            if int(a) in index and int(b) in index:
                edges.append((index[int(a)], index[int(b)]))
    rest = np.zeros((len(nodes), 3), dtype=np.float32)
    for i, nid in enumerate(nodes):
        node = mesh.nodes.get(nid)
        if node is None:
            continue
        rest[i, 0] = node.coord[0][0]
        rest[i, 1] = node.coord[1][0]
        rest[i, 2] = node.coord[2][0]
    cached = {
        'key': key,
        'nodes': nodes,
        'rest': rest,
        'triangles': np.asarray(triangles, dtype=np.uint32),
        'edges': np.asarray(edges, dtype=np.uint32),
    }
    mesh._skin_buffers = cached
    return cached


def _cycle_lookup(cycle):
    '''Node-id row map for compact animation arrays. Older cycles stay as dicts.'''
    if not cycle:
        return None
    coords = cycle.get('coords')
    nodes = cycle.get('nodes')
    if isinstance(coords, dict) or nodes is None or isinstance(nodes, dict):
        return None
    try:
        return {int(nid): i for i, nid in enumerate(nodes)}
    except TypeError:
        return None


def _surface_outline(surf):
    '''
    Outer edges of a superelement.

    An elementset skin stores its exterior edges. A hull falls back to
    boundary edges, or to crease edges when the surface is closed.
    '''
    edges = surf.get('edges')
    if edges:
        return edges
    oriented, normals = _oriented_surface(surf)
    if not oriented or any(ids is None for ids in oriented):
        triangles = surf.get('triangles') or []
        counts = {}
        for tri in triangles:
            for i in range(3):
                a = tuple(float(v) for v in tri[i])
                b = tuple(float(v) for v in tri[(i + 1) % 3])
                key = (a, b) if a <= b else (b, a)
                counts[key] = counts.get(key, 0) + 1
        return [key for key, n in counts.items() if n == 1]
    edge_normals = {}
    for ids, normal in zip(oriented, normals):
        ia, ib, ic = ids
        for a, b in ((ia, ib), (ib, ic), (ic, ia)):
            key = (a, b) if a <= b else (b, a)
            edge_normals.setdefault(key, []).append(normal)
    crease = np.cos(np.radians(25.0))
    edges = []
    for key, face_normals in edge_normals.items():
        if len(face_normals) < 2:
            edges.append(key)
            continue
        n0 = face_normals[0]
        n1 = face_normals[1]
        l0 = float(np.linalg.norm(n0))
        l1 = float(np.linalg.norm(n1))
        if l0 < 1.0e-12 or l1 < 1.0e-12:
            continue
        if float(np.dot(n0, n1)) / (l0 * l1) < crease:
            edges.append(key)
    return edges


def _series1d(a):
    return np.asarray(a).reshape(-1)


def _plotXy(x, y, label, loglog=False, semilogx=False, scatter=False):
    x = _series1d(x)
    y = _series1d(y)
    n = min(len(x), len(y))
    x = x[:n]
    y = y[:n]
    lines = None
    xs, ys = x, y
    if loglog:
        mask = (x > 0) & (np.abs(y) > 0)
        if np.count_nonzero(mask) >= 2:
            xs, ys = x[mask], np.abs(y[mask])
            lines = plt.loglog(xs, ys, label=label)
    elif semilogx:
        mask = x > 0
        if np.count_nonzero(mask) >= 2:
            xs, ys = x[mask], y[mask]
            lines = plt.semilogx(xs, ys, label=label)
    if lines is None:
        xs, ys = x, y
        lines = plt.plot(xs, ys, label=label)
    if scatter and lines:
        plt.scatter(xs, ys, color=lines[0].get_color(), s=22, zorder=3)


def _dofLabel(dof):
    return NODE_DOF_TREE_LABELS.get(dof, dof)


def _complexPart(entry, part_key):
    if not isinstance(entry, dict):
        return _series1d(entry)
    if part_key in entry:
        return _series1d(entry[part_key])
    if 'MAGN' in entry:
        return _series1d(entry['MAGN'])
    return None


def _solid_faces(element_type):
    '''Corner faces used to fill an element.'''
    faces = {
        'TRI3N': ((0, 1, 2),),
        'SHELL3N': ((0, 1, 2),),
        'QUAD4N': ((0, 1, 2, 3),),
        'SHELL4N': ((0, 1, 2, 3),),
        'QUAD8N': ((0, 2, 4, 6),),
        'SHELL8N': ((0, 2, 4, 6),),
        'TET4N': ((0, 1, 2), (0, 3, 1), (1, 3, 2), (0, 2, 3)),
        'TET10N': ((0, 1, 2), (0, 3, 1), (1, 3, 2), (0, 2, 3)),
        'HEX8N': (
            (0, 1, 2, 3), (4, 5, 6, 7),
            (0, 1, 5, 4), (1, 2, 6, 5),
            (2, 3, 7, 6), (3, 0, 4, 7),
        ),
    }
    return faces.get(element_type, ())


class Viewer(QGLWidget):
    '''
3D viewer for rendering the geometry
and mesh with or without contour plots,
animations, loads, etc.
'''
    def __init__(self, gui):
        QGLWidget.__init__(self, gui)
        self.gui = gui
        self.model = gui.model

        self.setMouseTracking(True)
        self.setFocusPolicy(QtCore.Qt.StrongFocus)
        self.setMinimumSize(500, 500)
        self.width = 100
        self.height = 100
        self.viewport = None
        self.projection = None
        self.view_matrix = None

        self.currentGeometry = 'None'
        self.currentMesh = 'None'
        self.currentSolution = 'None'
        self.currentResults = 'None'

        self.viewLoadingMessage = False
        self.viewGeometry = False
        self.viewMesh = True
        self.viewBoundaries = False
        self.viewConstraints = False
        self.viewLoads = False
        self.viewSolutions = False
        self.viewResults = False
        self.viewNewResults = False
        self.viewOrigin = False
        self.viewNodes = False
        self.viewShaded = False
        self.viewAverage = True
        self.viewDiscreteColormap = True
        self.colormapTextures = ColormapTextures()
        self.viewWireframe = True
        self.viewMeshLines = True
        self.viewSuperelementsOnly = False
        self.highlighted_superelement = None
        self._hl_se_list = None
        self._hl_se_key = None
        self.viewLighting = False
        self.lightingConfigured = False
        self.viewMeshTree = True
        self.viewAnimate = False
        self.viewFrame = 12
        self.veiwFrameRising = True
        self.viewAnimationSpeed = [0.05+(0.005**2)*math.sin((3.14159*i)/12) for i in range(7)]
        self.viewAnimationSpeed = self.viewAnimationSpeed[::-1]
        self.viewAnimationSpeed += self.viewAnimationSpeed[:0:-1]

        self.activeCTRL = False
        self.activeSHIFT = False
        self.activeALT = False
        self.oldx = self.oldy = 0
        self.mouseButtonPressed = False
        self.activeSelection = False
        self._mid_press_xy = (0, 0)
        self._mid_dragged = False
        self._orbit_mid_latch = False
        self._rmb_zoom_mode = False
        self._rmb_pan_mode = False
        self._rmb_rotate_mode = False
        self.selectionRectangleStart = [0,0]
        self.selectionRectangleEnd = [0,0]

        self.currentDisplayList = { 'mesh':			None,
                                    'geometry':		None,
                                    'solution': 	'None',
                                    'result': 		'None',
                                    'subresult':	'None',
                                    'info':			'None',
                                    'avg_info':		'None',
                                    'max_val':		None,
                                    'min_val':		None,
                                    'avg_max_val':	None,
                                    'avg_min_val':	None,
                                    'view radius': 	2,
                                    'view scope':  	{ 'max': [ 1., 1., 1.],
                                                      'min': [-1.,-1.,-1.] },
                                    'displaylist':	{ 'orientation': None,
                                                      'nodes':		 None,
                                                      'wireframe':	 None,
                                                      'shaded':		 None,
                                                      'average':	 None } }

        self.camera = Camera()
        self.camera.setSceneRadius( self.currentDisplayList['view radius'] )
        self.camera.reset()
        self.modelCentered = False

        self.coordSys0 = CoordSys3D(Point3D(0.,0.,0.),Vector3D(1.,0.,0.),Vector3D(0.,1.,0.))
        self.coordSys0_centered = CoordSys3D(Point3D(0.,0.,0.),Vector3D(1.,0.,0.),Vector3D(0.,1.,0.))


    def ensureSolutionSelected(self):
        '''
    Make sure currentDisplayList has a real solution name when the
    current mesh has model solution definitions (dict). Result meshes
    store solutions as a list of names and cannot drive BC/load overlays.
        '''
        mesh = self.currentDisplayList.get('mesh')
        if mesh is None:
            return False
        sols = mesh.solutionDefinitions() if hasattr(mesh, 'solutionDefinitions') else {}
        if not sols:
            return False
        sol = self.currentDisplayList.get('solution')
        if sol in sols:
            self.currentSolution = sol
            return True
        if self.currentSolution in sols:
            self.currentDisplayList['solution'] = self.currentSolution
            return True
        # Fall back to the first solution on the mesh
        sol = next(iter(sols))
        self.currentDisplayList['solution'] = sol
        self.currentSolution = sol
        return True


    def rebuildSolutionOverlaysIfNeeded(self):
        '''
    If solution data exists but OpenGL display lists for
    boundaries/constraints/loads are missing, recreate them.
    Call this when switching to a solution-related view (not every frame).
        '''
        if not self.ensureSolutionSelected():
            return
        mesh = self.currentDisplayList['mesh']
        solution = self.currentDisplayList['solution']
        meshname = self.currentMesh
        if meshname == 'None' or meshname not in self.model.meshes:
            for name, m in self.model.meshes.items():
                if m is mesh:
                    meshname = name
                    break
        sols = mesh.solutionDefinitions()
        if solution not in sols:
            return
        sol = sols[solution]
        if 'solutions' not in mesh.displayLists:
            mesh.displayLists['solutions'] = {}
        if solution not in mesh.displayLists['solutions']:
            mesh.displayLists['solutions'][solution] = {'boundaries': {}, 'constraints': {}, 'loads': {}}
        sol_lists = mesh.displayLists['solutions'][solution]

        for boundary in sol.get('Boundaries', {}):
            if boundary in sol_lists.get('boundaries', {}):
                continue
            b = sol['Boundaries'][boundary]
            self.gui.new_boundary = {
                'Mesh': meshname,
                'Name': boundary,
                'Solution': solution,
                'Type': b.get('Type', 'Displacement'),
                'Nodeset': str(b['Nodeset']),
                'Displacement': str(b.get('Displacement', '0.')),
                'DOFs': str(b.get('DOFs', []))[1:-1],
            }
            self.model.applyBoundary()
            self.gui.new_boundary.clear()

        for constraint in sol.get('Constraints', {}):
            if constraint in sol_lists.get('constraints', {}):
                continue
            c = sol['Constraints'][constraint]
            self.gui.new_constraint = {
                'Mesh': meshname,
                'Name': constraint,
                'Solution': solution,
                'Type': c.get('Type', 'NodeLock'),
                'Nodeset1': str(c['Nodeset1']),
                'Nodeset2': str(c['Nodeset2']),
                'DOFs': c.get('DOFs', [1, 2, 3]),
            }
            if 'Tolerance' in c:
                self.gui.new_constraint['Tolerance'] = c['Tolerance']
            self.model.applyConstraint()
            self.gui.new_constraint.clear()

        for load in sol.get('Loads', {}):
            if load in sol_lists.get('loads', {}):
                continue
            ld = sol['Loads'][load]
            self.gui.new_load = {
                'Mesh': meshname,
                'Name': load,
                'Solution': solution,
                'Type': ld.get('Type', 'Force'),
                'x-vector': str(ld.get('x-vector', '0.')),
                'y-vector': str(ld.get('y-vector', '0.')),
                'z-vector': str(ld.get('z-vector', '0.')),
            }
            for key in ('Nodeset', 'Elementset', 'Force', 'Force/Length', 'Torque', 'Acceleration'):
                if key in ld:
                    self.gui.new_load[key] = str(ld[key])
            if 'Torque' in ld:
                self.gui.new_load['mx-vector'] = str(ld.get('x-vector', '0.'))
                self.gui.new_load['my-vector'] = str(ld.get('y-vector', '0.'))
                self.gui.new_load['mz-vector'] = str(ld.get('z-vector', '0.'))
            self.model.applyLoad()
            self.gui.new_load.clear()


    def _superelement_mesh(self):
        mesh = self.currentDisplayList.get('mesh')
        if mesh is None or mesh == 'None':
            return None
        if not getattr(mesh, 'superelement_surfaces', None):
            return None
        return mesh


    def _cycle_display_scale(self, cycle):
        '''
        Size the largest stored displacement to about 15% of the part, then
        apply the toolbar scale factor (20 is the default, meaning no extra gain).
        '''
        peak = 0.0
        for sample in cycle['samples']:
            values = sample.values() if isinstance(sample, dict) else sample
            for disp in values:
                peak = max(peak, float(disp[0]) ** 2 + float(disp[1]) ** 2 + float(disp[2]) ** 2)
        peak = peak ** 0.5
        coords = cycle['coords']
        if isinstance(coords, dict):
            coords = list(coords.values())
        span = 1.0
        if len(coords):
            xs = [c[0] for c in coords]
            ys = [c[1] for c in coords]
            zs = [c[2] for c in coords]
            span = max(max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs), 1.0e-6)
        base = 0.15 * span / max(peak, 1.0e-30)
        factor = float(getattr(self.model, 'scale_factor', 20.0)) / 20.0
        return base * factor


    def _highlightSuperelementKey(self, mesh, hl):
        elements = hl.get('elements') or []
        nodes = hl.get('nodes') or []
        return (
            id(mesh),
            hl.get('id'),
            len(getattr(mesh, 'elements', {}) or {}),
            len(getattr(mesh, 'nodes', {}) or {}),
            len(elements),
            len(nodes),
            elements[0] if elements else None,
            elements[-1] if elements else None,
        )

    def _compileHighlightedSuperelement(self, mesh, hl):
        '''Build the green superelement highlight once, then reuse it while orbiting.'''
        elements = getattr(mesh, 'elements', None) or {}
        nodes = getattr(mesh, 'nodes', None) or {}
        if self._hl_se_list:
            glDeleteLists(self._hl_se_list, 1)
        self._hl_se_list = glGenLists(1)
        glNewList(self._hl_se_list, GL_COMPILE)
        glColor4f(0.65, 0.90, 0.62, 0.45)
        for eid in hl.get('elements') or []:
            elm = elements.get(eid)
            if elm is None:
                continue
            for face in _solid_faces(getattr(elm, 'type', '')):
                if max(face) >= len(elm.nodes):
                    continue
                glBegin(GL_POLYGON)
                for index in face:
                    nd = elm.nodes[index]
                    glVertex3f(nd.coord[0][0], nd.coord[1][0], nd.coord[2][0])
                glEnd()
        glPointSize(8.0)
        glColor3f(0.05, 0.32, 0.10)
        glBegin(GL_POINTS)
        for nid in hl.get('nodes') or []:
            nd = nodes.get(nid)
            if nd is None:
                continue
            glVertex3f(nd.coord[0][0], nd.coord[1][0], nd.coord[2][0])
        glEnd()
        glPointSize(5.0)
        glEndList()
        self._hl_se_key = self._highlightSuperelementKey(mesh, hl)

    def _drawHighlightedSuperelement(self):
        '''Light green volume, darker green external nodes, over the wireframe.'''
        hl = getattr(self, 'highlighted_superelement', None)
        mesh = self.currentDisplayList.get('mesh')
        if not hl or mesh in (None, 'None'):
            return
        elements = getattr(mesh, 'elements', None)
        nodes = getattr(mesh, 'nodes', None)
        if not elements or not nodes:
            return
        key = self._highlightSuperelementKey(mesh, hl)
        if self._hl_se_list is None or self._hl_se_key != key:
            self._compileHighlightedSuperelement(mesh, hl)
        glDisable(GL_LIGHTING)
        glEnable(GL_BLEND)
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
        glEnable(GL_POLYGON_OFFSET_FILL)
        glPolygonOffset(-1.0, -1.0)
        glCallList(self._hl_se_list)
        glDisable(GL_POLYGON_OFFSET_FILL)
        glDisable(GL_BLEND)
        glPointSize(5.0)


    def _showResonanceAnimation(self, sol, label, level=None):
        '''Show one stored resonance cycle in the superelement view.'''
        from resultfields import animationGroups
        chosen = None
        for level_label, cycles in animationGroups(sol):
            if level not in (None, '', 'None') and level_label != str(level):
                continue
            for cyc in cycles:
                if '%.6g Hz' % float(cyc['frequency']) == str(label):
                    chosen = cyc
                    break
            if chosen is not None:
                break
        if chosen is None:
            print('\n\tNo resonance animation is stored for this solution.')
            return
        mesh = sol.mesh
        mesh.resonance_cycle = chosen
        freq_label = '%.6g Hz' % float(chosen['frequency'])
        shown_level = levelLabel(chosen.get('level'))
        self.currentDisplayList['mesh'] = mesh
        self.currentDisplayList['solution'] = sol.name
        self.currentDisplayList['result'] = 'animation'
        self.currentDisplayList['subresult'] = freq_label
        self.viewSuperelementsOnly = True
        self.viewResults = False
        self.viewAnimate = False
        self.viewFrame = int(chosen.get('peak_index', 0))
        if hasattr(self.gui, 'superelementsAction'):
            self.gui.superelementsAction.setChecked(True)
        self.gui.statusBar().showMessage('  ANIMATION  %s  %s' % (shown_level, freq_label))
        print('\n\tAnimation at %s, %s. Press Play.' % (shown_level, freq_label))

    def drawSuperelementCycle(self):
        '''Blue superelement surfaces and orange contact pairs, one cycle frame.'''
        mesh = self._superelement_mesh()
        if mesh is None:
            return
        from jointsolve import refresh_superelement_surfaces
        refresh_superelement_surfaces(mesh)
        cycle = getattr(mesh, 'resonance_cycle', None)
        sample = None
        scale = 0.0
        idx = 0
        if _cycle_has_samples(cycle):
            scale = self._cycle_display_scale(cycle)
            if self.viewAnimate:
                idx = self.viewFrame % int(cycle['n_samples'])
            else:
                idx = int(cycle.get('peak_index', 0)) % int(cycle['n_samples'])
            sample = cycle['samples'][idx]

        lookup = _cycle_lookup(cycle)

        def rest(nid):
            nd = mesh.nodes.get(nid)
            if nd is None:
                return None
            return (nd.coord[0][0], nd.coord[1][0], nd.coord[2][0])

        def at(nid, fallback):
            if fallback is None:
                fallback = rest(nid)
            if not cycle:
                return fallback
            if lookup is None:
                coords = cycle.get('coords')
                base = coords.get(nid, fallback) if isinstance(coords, dict) else fallback
                if base is None or sample is None or not isinstance(sample, dict) or nid not in sample:
                    return base
                disp = sample[nid]
                return (
                    base[0] + scale * disp[0],
                    base[1] + scale * disp[1],
                    base[2] + scale * disp[2],
                )
            row = lookup.get(int(nid))
            if row is None:
                return fallback
            base = cycle['coords'][row]
            if sample is None:
                return (float(base[0]), float(base[1]), float(base[2]))
            disp = sample[row]
            return (
                float(base[0]) + scale * float(disp[0]),
                float(base[1]) + scale * float(disp[1]),
                float(base[2]) + scale * float(disp[2]),
            )

        def triangles_of(surf):
            faces = surf.get('faces')
            if faces:
                for face in faces:
                    corners = face[0::2] if len(face) in (6, 8) else face
                    if len(corners) < 3:
                        continue
                    pts = [at(nid, None) for nid in corners]
                    if any(p is None for p in pts):
                        continue
                    for i in range(1, len(corners) - 1):
                        yield pts[0], pts[i], pts[i + 1]
                return
            oriented, _normals = _oriented_surface(surf)
            triangles = surf.get('triangles') or []
            for i, tri in enumerate(triangles):
                ids = oriented[i] if i < len(oriented) else None
                if ids is not None:
                    yield (
                        at(ids[0], tri[0]),
                        at(ids[1], tri[1]),
                        at(ids[2], tri[2]),
                    )
                else:
                    yield tri

        show_faces = self.viewShaded
        show_lines = self.viewWireframe or (self.viewShaded and self.viewMeshLines)
        buffers = _skin_buffers(mesh)
        # A 2D sheet is visible from either side. One superelement's
        # triangles are wound the other way, and culling would hide them.
        glDisable(GL_CULL_FACE)
        if buffers is not None:
            verts = np.array(buffers['rest'], dtype=np.float32, copy=True)
            if sample is not None and _cycle_covers(cycle, buffers['nodes']):
                if lookup is not None:
                    rows = np.fromiter((lookup[nid] for nid in buffers['nodes']), dtype=np.int32, count=len(buffers['nodes']))
                    verts = np.asarray(cycle['coords'], dtype=np.float32)[rows] + np.float32(scale) * np.asarray(sample, dtype=np.float32)[rows]
                elif isinstance(sample, dict) and isinstance(cycle.get('coords'), dict):
                    for i, nid in enumerate(buffers['nodes']):
                        base = cycle['coords'].get(nid)
                        disp = sample.get(nid)
                        if base is None or disp is None:
                            continue
                        verts[i, 0] = base[0] + scale * disp[0]
                        verts[i, 1] = base[1] + scale * disp[1]
                        verts[i, 2] = base[2] + scale * disp[2]
            glEnableClientState(GL_VERTEX_ARRAY)
            glVertexPointer(3, GL_FLOAT, 0, verts)
            if show_faces and len(buffers['triangles']):
                self.disableSurfaceLighting()
                glEnable(GL_POLYGON_OFFSET_FILL)
                glPolygonOffset(1.0, 1.0)
                glEnable(GL_BLEND)
                glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
                glColor4f(0.20, 0.45, 0.90, 0.88)
                glDrawElements(GL_TRIANGLES, int(buffers['triangles'].size), GL_UNSIGNED_INT, buffers['triangles'])
                glDisable(GL_BLEND)
                glDisable(GL_POLYGON_OFFSET_FILL)
            if show_lines and len(buffers['edges']):
                glLineWidth(1.5)
                glColor3f(0.05, 0.15, 0.45)
                glDrawElements(GL_LINES, int(buffers['edges'].size), GL_UNSIGNED_INT, buffers['edges'])
            if self.viewNodes:
                glPointSize(6.0)
                glColor3f(0.05, 0.10, 0.05)
                glDrawArrays(GL_POINTS, 0, len(verts))
            glDisableClientState(GL_VERTEX_ARRAY)
        else:
            if show_faces:
                self.disableSurfaceLighting()
                glEnable(GL_POLYGON_OFFSET_FILL)
                glPolygonOffset(1.0, 1.0)
                glEnable(GL_BLEND)
                glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
                glColor4f(0.20, 0.45, 0.90, 0.88)
                glBegin(GL_TRIANGLES)
                for surf in mesh.superelement_surfaces:
                    for p0, p1, p2 in triangles_of(surf):
                        emitFlatNormal(p0, p1, p2)
                        glVertex3f(p0[0], p0[1], p0[2])
                        glVertex3f(p1[0], p1[1], p1[2])
                        glVertex3f(p2[0], p2[1], p2[2])
                glEnd()
                glDisable(GL_BLEND)
                glDisable(GL_POLYGON_OFFSET_FILL)

            if show_lines:
                glLineWidth(1.5)
                glColor3f(0.05, 0.15, 0.45)
                glBegin(GL_LINES)
                for surf in mesh.superelement_surfaces:
                    use_nodes = bool(surf.get('faces') or surf.get('edges') or surf.get('corners'))
                    for a, b in _surface_outline(surf):
                        if use_nodes:
                            p0 = at(a, None)
                            p1 = at(b, None)
                        else:
                            p0, p1 = a, b
                        if p0 is None or p1 is None:
                            continue
                        glVertex3f(p0[0], p0[1], p0[2])
                        glVertex3f(p1[0], p1[1], p1[2])
                glEnd()

            if self.viewNodes:
                node_ids = []
                if cycle and cycle.get('nodes') is not None and len(cycle.get('nodes')):
                    node_ids = list(cycle['nodes'])
                else:
                    seen = set()
                    for surf in mesh.superelement_surfaces:
                        for nid in surf.get('nodes') or []:
                            if nid not in seen:
                                seen.add(nid)
                                node_ids.append(nid)
                glPointSize(6.0)
                glColor3f(0.05, 0.10, 0.05)
                glBegin(GL_POINTS)
                for nid in node_ids:
                    p = at(nid, None)
                    if p is None:
                        continue
                    glVertex3f(p[0], p[1], p[2])
                glEnd()
        glEnable(GL_CULL_FACE)

        contacts = (cycle or {}).get('contacts') or []
        if contacts and (show_faces or show_lines):
            glColor3f(0.95, 0.42, 0.08)
            glLineWidth(3.0)
            glBegin(GL_LINES)
            drawn = []
            for item in contacts:
                ends = _contact_segment(item, at)
                if ends is None:
                    continue
                p0, p1 = ends
                drawn.append((p0, p1))
                glVertex3f(p0[0], p0[1], p0[2])
                glVertex3f(p1[0], p1[1], p1[2])
            glEnd()
            glPointSize(7.0)
            glBegin(GL_POINTS)
            for p0, p1 in drawn:
                glVertex3f(p0[0], p0[1], p0[2])
                glVertex3f(p1[0], p1[1], p1[2])
            glEnd()

        if cycle:
            label = 'Superelements   %s   %.4g Hz' % (
                levelLabel(cycle.get('level')), cycle['frequency'])
            if self.viewAnimate:
                label += '    frame %d / %d' % (idx + 1, int(cycle['n_samples']))
            glColor3f(0.1, 0.15, 0.25)
            self.renderText(12, int(self.height) - 28, label, QtGui.QFont('helvetica', 12))


    def drawSolutionOverlays(self):
        '''
    Draw boundary / constraint / load display lists for the current
    solution. Drawn after the mesh so they are not depth-occluded.
        '''
        if not self.ensureSolutionSelected():
            return
        mesh = self.currentDisplayList['mesh']
        solution = self.currentDisplayList['solution']
        if 'solutions' not in mesh.displayLists:
            return
        if solution not in mesh.displayLists['solutions']:
            return
        sol_lists = mesh.displayLists['solutions'][solution]

        glDisable(GL_DEPTH_TEST)
        try:
            show_boundaries = self.viewBoundaries or self.viewSolutions
            show_constraints = self.viewConstraints or self.viewSolutions
            show_loads = self.viewLoads or self.viewSolutions

            if show_boundaries and 'boundaries' in sol_lists:
                for boundary in sol_lists['boundaries']:
                    glCallList(sol_lists['boundaries'][boundary])
            if show_constraints and 'constraints' in sol_lists:
                for constraint in sol_lists['constraints']:
                    glCallList(sol_lists['constraints'][constraint])
            if show_loads and 'loads' in sol_lists:
                for load in sol_lists['loads']:
                    glCallList(sol_lists['loads'][load])
        finally:
            glEnable(GL_DEPTH_TEST)


    def applyPendingDialogActions(self):
        '''
    Apply model/view updates from completed modal dialogs.
    Must run while this widget's OpenGL context is current
    (normally from paintGL), because boundaries/loads/mesh
    build OpenGL display lists.
        '''
        mesh_tree_dirty = False

        if len(self.gui.new_mesh) != 0:
            if getattr(self.gui, 'edit_context', None) and self.gui.edit_context.get('kind') == 'Mesh':
                self.model.editFromModel()
                self.gui.edit_context = {}
            else:
                self.model.createNewMesh()
            self.gui.new_mesh.clear()
            mesh_tree_dirty = True

        if len(self.gui.new_solfile) != 0:
            self.model.writeSolFile(self.currentMesh)
            self.gui.new_solfile.clear()

        if len(self.gui.new_geometry_view) != 0:
            self.currentDisplayList['geometry'] = self.model.geometry[self.gui.new_geometry_view['Geometry']]
#			self.currentDisplayList['mesh'] = self.model.meshes[self.gui.new_mesh_view['Mesh']]
            self.currentDisplayList['solution'] = 'None'
            self.currentDisplayList['result'] = 'None'
            self.currentDisplayList['subresult'] = 'None'
            self.gui.updateDisplayList(True,False,False)
            self.gui.statusBar().showMessage('  GEOMETRY  ')
            self.viewMesh = self.viewBoundaries = self.viewConstraints = self.viewLoads = self.viewSolutions = self.viewResults = False
            self.viewGeometry = True
            self.model.elementsSelected = False
            self.currentGeometry = self.gui.new_geometry_view['Geometry']
            self.currentSolution = 'None'
            self.gui.new_geometry_view.clear()
            pos = deepcopy(self.camera.position)
            trg = deepcopy(self.camera.target)
            self.gui.centerModel()
            self.camera.reset()
            self.gui.centerModel()
            self.camera.position = pos
            self.camera.target = trg			
            self.update()
            
        if len(self.gui.new_mesh_view) != 0:
            self.currentDisplayList['mesh'] = self.model.meshes[self.gui.new_mesh_view['Mesh']]
            self.currentDisplayList['solution'] = 'None'
            self.currentDisplayList['result'] = 'None'
            self.currentDisplayList['subresult'] = 'None'
            self.gui.updateDisplayList(False,True,False)
            self.gui.statusBar().showMessage('  MESH  ')
            self.viewGeometry = self.viewBoundaries = self.viewConstraints = self.viewLoads = self.viewSolutions = self.viewResults = False
            self.viewMesh = True
            self.model.elementsSelected = False
            self.currentMesh = self.gui.new_mesh_view['Mesh']
            self.currentSolution = 'None'
            self.gui.new_mesh_view.clear()
            # Prefer a real solution so Boundaries/Loads/Solutions views work immediately
            self.ensureSolutionSelected()
            self.gui.refreshMeshTree()
            pos = deepcopy(self.camera.position)
            trg = deepcopy(self.camera.target)
            self.gui.centerModel()
            self.camera.reset()
            self.gui.centerModel()
            self.camera.position = pos
            self.camera.target = trg			
            self.update()

        if len(self.gui.new_solution_view) != 0:
            self.currentDisplayList['mesh'] = self.model.meshes[self.gui.new_solution_view['Mesh']]
            self.currentMesh = self.gui.new_solution_view['Mesh']
            self.currentDisplayList['solution'] = self.gui.new_solution_view['Solution']
            self.currentDisplayList['result'] = 'None'
            self.currentDisplayList['subresult'] = 'None'
            self.gui.updateDisplayList(False,True,False)
            self.gui.statusBar().showMessage('  SOLUTION  ')
            self.viewGeometry = self.viewBoundaries = self.viewConstraints = self.viewLoads = self.viewMesh = self.viewResults = False
            self.viewSolutions = True
            self.model.elementsSelected = False
            self.currentSolution = self.gui.new_solution_view['Solution']
            self.currentResults = 'None'
            self.gui.new_solution_view.clear()
            self.rebuildSolutionOverlaysIfNeeded()
            self.update()

        if len(self.gui.new_material) != 0:
            if getattr(self.gui, 'edit_context', None) and self.gui.edit_context.get('kind') == 'Material':
                self.model.editFromModel()
            else:
                self.model.createMaterial()
            self.gui.new_material.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True

        if len(self.gui.new_section) != 0:
            if getattr(self.gui, 'edit_context', None) and self.gui.edit_context.get('kind') == 'Section':
                self.model.editFromModel()
            else:
                self.model.createSection()
            self.gui.new_section.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True

        if len(self.gui.new_section_assignment) != 0:
            self.model.applySection()
            self.gui.new_section_assignment.clear()
            mesh_tree_dirty = True

        if getattr(self.gui, 'pending_mesh_display_rebuild', False):
            self.model.refreshMeshDisplayLists()
            self.gui.pending_mesh_display_rebuild = False

        if len(self.gui.new_solution) > 2:
            self.model.createSolution()
            self.gui.new_solution.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True

        if len(self.gui.new_boundary) > 2:
            if getattr(self.gui, 'edit_context', None) and self.gui.edit_context.get('kind') == 'Boundary':
                self.model.editFromModel()
            else:
                self.model.applyBoundary()
            self.gui.new_boundary.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True

        if len(self.gui.new_load) > 1:
            if getattr(self.gui, 'edit_context', None) and self.gui.edit_context.get('kind') == 'Load':
                self.model.editFromModel()
            else:
                self.model.applyLoad()
            self.gui.new_load.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True

        if len(self.gui.new_constraint) > 1:
            if getattr(self.gui, 'edit_context', None) and self.gui.edit_context.get('kind') == 'Constraint':
                self.model.editFromModel()
            else:
                self.model.applyConstraint()
            self.gui.new_constraint.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True

        if len(self.gui.new_node) > 1:
            if getattr(self.gui, 'edit_context', None) and self.gui.edit_context.get('kind') == 'Node':
                self.model.editFromModel()
            else:
                self.model.createNewNode()
            self.gui.new_node.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True

        if len(getattr(self.gui, 'new_edit_element', {})) > 0:
            if getattr(self.gui, 'edit_context', None) and self.gui.edit_context.get('kind') == 'Element':
                self.model.editFromModel()
            self.gui.new_edit_element.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True

        if len(getattr(self.gui, 'new_edit_set', {})) > 0:
            if getattr(self.gui, 'edit_context', None) and self.gui.edit_context.get('kind') in ('Nodeset', 'Elementset'):
                self.model.editFromModel()
            self.gui.new_edit_set.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True

        if len(self.gui.new_node_movement) > 1:
            self.model.moveSelectedNodes()
            self.gui.new_node_movement.clear()

        if len(self.gui.new_deletion) > 1:
            self.model.deleteFromModel()
            self.gui.new_deletion.clear()
            mesh_tree_dirty = True

        if len(self.gui.new_position) > 1:
            self.model.moveElements()
            self.gui.new_position.clear()

        if len(self.gui.new_rotation) > 1:
            self.model.rotateElements()
            self.gui.new_rotation.clear()

        if len(self.gui.new_elements) > 1:
            self.model.createNewElement()
            self.gui.new_elements.clear()
            mesh_tree_dirty = True

        if len(self.gui.new_point_mass) > 1:
            self.model.createNewPointMass()
            self.gui.new_point_mass.clear()

        if len(getattr(self.gui, 'new_superelement', {})) > 1:
            self.model.applySuperelement()
            self.gui.new_superelement.clear()
            self.gui.edit_context = {}
            mesh_tree_dirty = True
            mesh_tree_dirty = True

        if len(self.gui.new_extrusion) > 1:
            self.model.createNewExtrusion()
            self.gui.new_extrusion.clear()
            mesh_tree_dirty = True

        if len(self.gui.new_conversion) != 0:
            self.model.elementConversion()
            self.gui.new_conversion.clear()
            mesh_tree_dirty = True
            
        if len(self.gui.new_orientation) != 0:
            self.model.elementOrientation(True)
            self.gui.new_orientation.clear()

        if mesh_tree_dirty:
            self.gui.refreshMeshTree()

        cur = self.gui.current_results if isinstance(self.gui.current_results, dict) else {}
        if (self.viewNewResults == True
                and cur.get('Solution') not in (None, 'None', '')
                and cur.get('Result') not in (None, 'None', '')
                and cur.get('Subresult') not in (None, 'None', '')):
            solution = cur['Solution']
            result = cur['Result']
            subresult = cur['Subresult']
            newResults = 'None'
            for newResult in self.model.results:
                if solution in self.model.results[newResult].solutions:
                    newResults = newResult
            if result == 'animation' and newResults != 'None':
                sol = self.model.results[newResults].solutions[solution]
                self._showResonanceAnimation(sol, subresult, cur.get('Part'))
                self.viewNewResults = False
                self.viewLoadingMessage = False
                self.gui.refreshMeshTree()
                self.update()
                return
            hasNoDisplayList = False
            if solution in self.model.displayLists:
                if result in self.model.displayLists[solution]:
                    if subresult in self.model.displayLists[solution][result]:
                        pass
                    else:
                        hasNoDisplayList = True
                        self.model.displayLists[solution][result][subresult] = {}
                else:
                    hasNoDisplayList = True
                    self.model.displayLists[solution][result] = {}
                    self.model.displayLists[solution][result][subresult] = {}
            else:
                hasNoDisplayList = True
                self.model.displayLists[solution] = {}
                self.model.displayLists[solution][result] = {}
                self.model.displayLists[solution][result][subresult] = {}
            if hasNoDisplayList:
                if newResults != 'None':
                    if solution in self.model.results[newResults].solutions:
                        self.model.buildDisplayList(self.model.results[newResults].solutions[solution].mesh,[solution,result,subresult])
            if newResults != 'None':
                if solution in self.model.results[newResults].solutions:
                    sol = self.model.results[newResults].solutions[solution]
                    component = None
                    part = None
                    if isinstance(self.gui.current_results, dict):
                        component = self.gui.current_results.get('Component')
                        part = self.gui.current_results.get('Part')
                    if sol.type == 'ModalDynamic':
                        self._plotModalDynamic(sol, solution, result, subresult, component)
                    elif sol.type == 'SteadyState' or sol.type == 'JointHarmonic':
                        self._plotSteadyState(sol, solution, result, subresult, component, part)
            self.gui.updateDisplayList(False,False,True)
            self.gui.statusBar().showMessage('  RESULTS  ')
            self.viewResults = True
            self.viewGeometry = self.viewMesh = self.viewBoundaries = \
                self.viewConstraints = self.viewLoads = self.viewSolutions = False
            self.viewNewResults = False
            if result in ('modeshapes', 'energydensity'):
                # Static contoured peak view; animation only after Play
                self.viewAnimate = False
                self.viewFrame = 12
                self.veiwFrameRising = False
            self.gui.shadedView()
            self.viewLoadingMessage = False
            self.gui.refreshMeshTree()
            self.update()


    def _historyStore(self, sol, result):
        if result in ('displacement', 'velocity', 'acceleration', 'stress', 'strain'):
            return getattr(sol, result, {}) or {}
        return {}

    def _plotModalDynamic(self, sol, solution, result, subresult, component):
        store = self._historyStore(sol, result)
        if not store:
            print('\n\tUnknown type of result for ModalDynamic solution:', result)
            return
        is_element = result in ('stress', 'strain')
        try:
            item_id = int(str(subresult).split()[1])
        except (IndexError, ValueError):
            print('\n\tCould not parse result target:', subresult)
            return
        if item_id not in store:
            print('\n\tNo %s data for %s' % (result, subresult))
            return
        keys = [component] if component in store[item_id] else list(store[item_id].keys())
        for key in keys:
            label = '%s: %s' % (subresult, _dofLabel(key) if not is_element else key)
            _plotXy(sol.t, store[item_id][key], label)
        plt.xlabel('time (s)')
        if result == 'displacement':
            plt.ylabel('displacement\n(relative to base if acceleration load)')
        else:
            ylab = result
            if component:
                ylab = '%s %s' % (result, _dofLabel(component) if not is_element else component)
            plt.ylabel(ylab)
        plt.title('ModalDynamics: ' + solution)
        plt.legend()
        plt.show()

    def _plotSteadyState(self, sol, solution, result, subresult, component, part):
        is_joint = getattr(sol, 'type', '') == 'JointHarmonic'
        series = jointPlotSeries(sol) if is_joint else [{
            'level': None,
            'f': getattr(sol, 'f', None),
            'displacement': self._historyStore(sol, 'displacement'),
            'velocity': self._historyStore(sol, 'velocity'),
            'acceleration': self._historyStore(sol, 'acceleration'),
            'stress': self._historyStore(sol, 'stress'),
            'strain': self._historyStore(sol, 'strain'),
        }]
        is_element = result in ('stress', 'strain')
        try:
            item_id = int(str(subresult).split()[1])
        except (IndexError, ValueError):
            print('\n\tCould not parse result target:', subresult)
            return
        part_key = part if part in ('REAL', 'IMAG', 'MAGN', 'PHASE') else 'MAGN'
        use_loglog = part_key == 'MAGN'
        use_semilogx = part_key != 'MAGN'
        plotted = 0
        for entry in series:
            store = entry.get(result) or {}
            if item_id not in store:
                continue
            keys = [component] if component in store[item_id] else list(store[item_id].keys())
            freqs = entry.get('f')
            if freqs is None:
                freqs = getattr(sol, 'f', None)
            for key in keys:
                y = _complexPart(store[item_id][key], part_key)
                if y is None:
                    continue
                name = _dofLabel(key) if not is_element else key
                part_lbl = _FRF_PART_LABELS.get(part_key, part_key)
                label = '%s: %s %s' % (subresult, name, part_lbl)
                if is_joint and entry.get('level') is not None:
                    label = '%s, %s' % (levelLabel(entry['level']), label)
                _plotXy(freqs, y, label, loglog=use_loglog, semilogx=use_semilogx, scatter=True)
                plotted += 1
        if not plotted:
            print('\n\tNo %s data for %s' % (result, subresult))
            return
        plt.xlabel('freq (Hz)')
        ylab = result
        if component:
            ylab = '%s %s' % (result, _dofLabel(component) if not is_element else component)
        plt.ylabel('%s %s' % (ylab, _FRF_PART_LABELS.get(part_key, part_key).lower()))
        if is_joint and len(series) > 1:
            title = 'JointHarmonic FRF, all levels'
        elif is_joint and series and series[0].get('level') is not None:
            title = 'JointHarmonic FRF, %s' % levelLabel(series[0]['level'])
        elif is_joint:
            title = 'JointHarmonic FRF'
        else:
            title = 'SteadyState FRF'
        plt.title(title + ': ' + solution)
        plt.legend()
        plt.show()

    def paintGL(self):
        if getattr(self.gui, 'suspend_viewer', False):
            return

        # Render all 3D objects
        glMatrixMode( GL_PROJECTION )
        glLoadIdentity()
        self.camera.transform()
        glMatrixMode( GL_MODELVIEW )
        glLoadIdentity()

        glClear( GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT )

        glDepthFunc( GL_LEQUAL )
        glEnable( GL_DEPTH_TEST )
        glEnable( GL_CULL_FACE )
        glFrontFace( GL_CCW )
        glDisable( GL_LIGHTING )
        glShadeModel( GL_SMOOTH )
        
        # for transparent shear and bending moment diagrams
        glEnable(GL_BLEND)
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)

        self.viewport = glGetIntegerv( GL_VIEWPORT )
        self.projection = glGetDoublev( GL_PROJECTION_MATRIX )
        self.view_matrix = glGetDoublev( GL_MODELVIEW_MATRIX )

        # Headlight in eye space (independent of camera orbit)
        if self.viewLighting:
            self.ensureLightingConfigured()
            glPushMatrix()
            glLoadIdentity()
#            glLightfv(GL_LIGHT0, GL_POSITION, (0.25, 0.45, 1.0, 0.0))
            glLightfv(GL_LIGHT0, GL_POSITION, (-0.707, 0.707, 0.707, 0.0))
            glPopMatrix()

        if len(self.gui.new_file_import) != 0:
            if self.viewLoadingMessage == False:
                self.viewLoadingMessage = True
                self.update()
            else:
                low = self.gui.new_file_import['file'].lower()
                if low.endswith('.step') or low.endswith('.stp'):
                    self.model.importStepAssembly(self.gui.new_file_import['file'])
                else:
                    self.model.importMesh(self.gui.new_file_import['file'])
                self.viewLoadingMessage = False
                self.gui.new_file_import.clear()

        if len(self.gui.new_results_open) != 0:
            if self.viewLoadingMessage == False:
                self.viewLoadingMessage = True
                self.update()
            else:
                self.model.readResults(self.gui.new_results_open['file'])
                self.viewLoadingMessage = False
                self.gui.new_results_open.clear()
                self.gui.refreshMeshTree()

        if len(self.gui.new_model_open) != 0:
            if self.viewLoadingMessage == False:
                self.viewLoadingMessage = True
                self.update()
            else:
                self.model.loadModel(self.gui.new_model_open['file'])
                self.viewLoadingMessage = False
                self.gui.new_model_open.clear()
                self.gui.refreshMeshTree()

        # Dialog results and import view switches: build display lists here
        # (OpenGL context is current inside paintGL).
        self.applyPendingDialogActions()
        pending_geom = getattr(self.gui, 'pending_geometry_rebuild', None)
        if pending_geom:
            self.gui.pending_geometry_rebuild = None
            if pending_geom in self.model.meshes:
                self.model.rebuildPartGeometryDisplay(pending_geom)

        if self.modelCentered:
            glTranslatef(-(self.currentDisplayList['view scope']['max'][0]+self.currentDisplayList['view scope']['min'][0])/2.,
                         -(self.currentDisplayList['view scope']['max'][1]+self.currentDisplayList['view scope']['min'][1])/2.,
                         -(self.currentDisplayList['view scope']['max'][2]+self.currentDisplayList['view scope']['min'][2])/2.)

        if self.viewOrigin == True:
            glLineWidth(5.0)
            glColor(0.6, 0.01, 0.01)
            glBegin(GL_LINES)
            glVertex(0.,0.,0.)
            glVertex(0.15*self.currentDisplayList['view radius'], 0., 0.)
            glEnd()
            glColor(0.15, 0.6, 0.01)
            glBegin(GL_LINES)
            glVertex(0.,0.,0.)
            glVertex(0.,0.15*self.currentDisplayList['view radius'], 0.)
            glEnd()
            glColor(0.01, 0.24, 0.6)
            glBegin(GL_LINES)
            glVertex(0.,0.,0.)
            glVertex(0., 0., 0.15*self.currentDisplayList['view radius'])
            glEnd()
            if self.currentMesh != 'None':
                if 'orientation' not in self.currentDisplayList['mesh'].displayLists:
                    self.currentDisplayList['mesh'].displayLists['orientation'] = glGenLists(1)
                    glNewList(self.currentDisplayList['mesh'].displayLists['orientation'], GL_COMPILE)
                    glEndList()
                if self.currentDisplayList['displaylist']['orientation'] == None: 
                    self.currentDisplayList['displaylist']['orientation'] = self.currentDisplayList['mesh'].displayLists['orientation']
                glCallList(self.currentDisplayList['mesh'].displayLists['orientation'])


        if self.viewGeometry:
            pass
            
        elif self.viewMesh:
            pass

        elif self.viewBoundaries:
            pass

        elif self.viewConstraints:
            pass
    
        elif self.viewLoads:
            pass

        elif self.viewSolutions:
            pass

        elif self.viewResults:
            pass

        else:
            pass

        if self.viewGeometry:
            geom = self.currentDisplayList.get('geometry')
            if geom and geom.get('is_parts') and not self.viewNodes:
                seed_list = geom.get('displayLists', {}).get('nodes')
                if seed_list:
                    glCallList(seed_list)

        se_only = self.viewSuperelementsOnly and self._superelement_mesh() is not None

        if self.viewNodes and not se_only:
            if self.currentDisplayList['result'] in ('modeshapes', 'energydensity') and self.viewResults:
                dl = self.model.displayLists[self.currentDisplayList['solution']] \
                        [self.currentDisplayList['result']][self.currentDisplayList['subresult']]
                if self.viewAnimate and dl.get('animation_ready'):
                    glCallList(dl[self.viewFrame]['nodes'])
                elif dl.get('nodes') is not None:
                    glCallList(dl['nodes'])
            elif self.currentDisplayList['displaylist']['nodes'] != None:
                glCallList(self.currentDisplayList['displaylist']['nodes'])
            else:
                pass

        if se_only:
            self.drawSuperelementCycle()
        elif self.viewShaded:
            # Push filled faces slightly away in depth so coplanar edge lines stay visible
            glEnable(GL_POLYGON_OFFSET_FILL)
            glPolygonOffset(1.0, 1.0)
            if self.viewLighting:
                self.enableSurfaceLighting()
            if self.currentDisplayList['result'] in ('modeshapes', 'energydensity') and self.viewResults:
                dl = self.model.displayLists[self.currentDisplayList['solution']] \
                        [self.currentDisplayList['result']][self.currentDisplayList['subresult']]
                if self.viewAnimate and dl.get('animation_ready'):
                    # Solid green animation frames
                    glCallList(dl[self.viewFrame]['shaded'])
                    self.disableSurfaceLighting()
                    glDisable(GL_POLYGON_OFFSET_FILL)
                    if self.viewMeshLines:
                        glCallList(dl[self.viewFrame]['wireframe'])
                else:
                    # Static contoured peak-deformation view
                    self.colormapTextures.bind(discrete=self.viewDiscreteColormap)
                    glCallList(dl['shaded'])
                    self.colormapTextures.unbind()
                    self.disableSurfaceLighting()
                    glDisable(GL_POLYGON_OFFSET_FILL)
                    if self.viewMeshLines:
                        glCallList(dl['wireframe'])
            else:
                use_colormap = self.viewResults and self.currentDisplayList['result'] in (
                    'displacement', 'stress', 'strain')
                if use_colormap:
                    self.colormapTextures.bind(discrete=self.viewDiscreteColormap)
                if self.currentDisplayList['displaylist']['average'] != None and self.viewAverage:
                    glCallList(self.currentDisplayList['displaylist']['average'])
                else:
                    if self.currentDisplayList['displaylist']['shaded'] != None:
                        glCallList(self.currentDisplayList['displaylist']['shaded'])
                if use_colormap:
                    self.colormapTextures.unbind()
                self.disableSurfaceLighting()
                glDisable(GL_POLYGON_OFFSET_FILL)
                if self.viewMeshLines and self.currentDisplayList['displaylist']['wireframe'] != None:
                    glCallList(self.currentDisplayList['displaylist']['wireframe'])
        elif self.viewWireframe:
            fade_wire = bool(getattr(self, 'highlighted_superelement', None))
            if fade_wire:
                glEnable(GL_BLEND)
                glBlendFunc(GL_CONSTANT_ALPHA, GL_ONE_MINUS_CONSTANT_ALPHA)
                glBlendColor(0.0, 0.0, 0.0, 0.3)
            if not self.viewMeshLines:
                pass
            elif self.currentDisplayList['result'] in ('modeshapes', 'energydensity') and self.viewResults:
                dl = self.model.displayLists[self.currentDisplayList['solution']] \
                        [self.currentDisplayList['result']][self.currentDisplayList['subresult']]
                if self.viewAnimate and dl.get('animation_ready'):
                    glCallList(dl[self.viewFrame]['wireframe'])
                else:
                    glCallList(dl['wireframe'])
            else:
                if self.currentDisplayList['displaylist']['wireframe'] != None:
                    glCallList(self.currentDisplayList['displaylist']['wireframe'])
            if fade_wire:
                glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
                glDisable(GL_BLEND)
        else:
            pass

        # Boundaries / constraints / loads must be drawn after the mesh, or the
        # wireframe/shaded geometry hides them via the depth buffer.
        if self.viewBoundaries or self.viewConstraints or self.viewLoads or self.viewSolutions:
            self.drawSolutionOverlays()

        self._drawHighlightedSuperelement()

        if self.model.nodesSelected:
            glPointSize(10.0)
            glBegin(GL_POINTS)
            glColor3f(1.0, 0.0, 0.0)
            for point in self.model.selected_nodes:
                glVertex3f(self.currentDisplayList['mesh'].nodes[point].coord[0][0],
                           self.currentDisplayList['mesh'].nodes[point].coord[1][0],
                           self.currentDisplayList['mesh'].nodes[point].coord[2][0])
            glEnd()

        elif self.model.elementsSelected:
            mesh = self.currentDisplayList.get('mesh')
            sel_list = None
            if mesh is not None and hasattr(mesh, 'displayLists'):
                sel_list = mesh.displayLists.get('selected elements')
            if sel_list is not None:
                glCallList(sel_list)
            else:
                self.model.selected_elements.clear()
                self.model.elementsSelected = False

        elif self.model.linesSelected:
            if len(self.model.geometry) > 0:
                glCallList(self.currentDisplayList['geometry']['displayLists']['selected lines'])
            else:
                self.model.selected_lines.clear()
                self.model.linesSelected = False
        
        elif self.model.facesSelected:
            if len(self.model.geometry) > 0:
                glCallList(self.currentDisplayList['geometry']['displayLists']['selected faces'])
            else:
                self.model.selected_faces.clear()
                self.model.facesSelected = False

        elif self.model.verticesSelected:
            geom = self.currentDisplayList.get('geometry')
            vert_list = None
            if geom:
                vert_list = geom.get('displayLists', {}).get('selected vertices')
            if vert_list:
                glCallList(vert_list)

        elif self.model.volumesSelected:
            geom = self.currentDisplayList.get('geometry')
            vol_list = None
            if geom:
                vol_list = geom.get('displayLists', {}).get('selected volumes')
            if vol_list:
                glCallList(vol_list)

        else:
            pass


        # Draw RGB triad in left corner
        glViewport(0, 0, self.width//3, self.height//3)
        if self.modelCentered:
            glTranslatef((self.currentDisplayList['view scope']['max'][0]+self.currentDisplayList['view scope']['min'][0])/2.,
                         (self.currentDisplayList['view scope']['max'][1]+self.currentDisplayList['view scope']['min'][1])/2.,
                         (self.currentDisplayList['view scope']['max'][2]+self.currentDisplayList['view scope']['min'][2])/2.)

        view_length = -(self.camera.position - self.camera.target).length()

        glLineWidth(5.0)
        glColor(0.6, 0.01, 0.01)
        # X-dir
        glBegin(GL_LINES)
        glVertex( self.camera.target.x(), self.camera.target.y(), self.camera.target.z())
        glVertex( self.camera.target.x() - 1.*view_length*0.2, self.camera.target.y(), self.camera.target.z())
        glEnd()
        glColor(0.15, 0.6, 0.01)
        # Y-dir
        glBegin(GL_LINES)
        glVertex( self.camera.target.x(), self.camera.target.y(), self.camera.target.z())
        glVertex( self.camera.target.x(), self.camera.target.y() - 1.*view_length*0.2, self.camera.target.z())
        glEnd()
        glColor(0.01, 0.24, 0.6)
        # Z-dir
        glBegin(GL_LINES)
        glVertex( self.camera.target.x(), self.camera.target.y(), self.camera.target.z())
        glVertex( self.camera.target.x(), self.camera.target.y(), self.camera.target.z() - 1.*view_length*0.2)
        glEnd()

        glLineWidth(2.0)
        glColor(0.6, 0.01, 0.01)
        # 3D-X
        glBegin(GL_LINES)
        glVertex( self.camera.target.x() - view_length*0.25, self.camera.target.y() - view_length*0.02, self.camera.target.z() + view_length*0.01)
        glVertex( self.camera.target.x() - view_length*0.21, self.camera.target.y() + view_length*0.02, self.camera.target.z() - view_length*0.01)
        glEnd()
        glBegin(GL_LINES)
        glVertex( self.camera.target.x() - view_length*0.21, self.camera.target.y() - view_length*0.02, self.camera.target.z() - view_length*0.01)
        glVertex( self.camera.target.x() - view_length*0.25, self.camera.target.y() + view_length*0.02, self.camera.target.z() + view_length*0.01)
        glEnd()
        glColor(0.15, 0.6, 0.01)
        # 3D-Y
        glBegin(GL_LINES)
        glVertex( self.camera.target.x(), self.camera.target.y() - view_length*0.23, self.camera.target.z())
        glVertex( self.camera.target.x() + view_length*0.02, self.camera.target.y() - view_length*0.25, self.camera.target.z() - view_length*0.01)
        glEnd()
        glBegin(GL_LINES)
        glVertex( self.camera.target.x(), self.camera.target.y() - view_length*0.23, self.camera.target.z())
        glVertex( self.camera.target.x() - view_length*0.02, self.camera.target.y() - view_length*0.25, self.camera.target.z() + view_length*0.01)
        glEnd()
        glBegin(GL_LINES)
        glVertex( self.camera.target.x(), self.camera.target.y() - view_length*0.23, self.camera.target.z())
        glVertex( self.camera.target.x(), self.camera.target.y() - view_length*0.21, self.camera.target.z())
        glEnd()
        glColor(0.01, 0.24, 0.6)
        # 3D-Z
        glBegin(GL_LINES)
        glVertex( self.camera.target.x() - view_length*0.02, self.camera.target.y() - view_length*0.02, self.camera.target.z() - view_length*0.235)
        glVertex( self.camera.target.x() + view_length*0.02, self.camera.target.y() + view_length*0.02, self.camera.target.z() - view_length*0.245)
        glEnd()
        glBegin(GL_LINES)
        glVertex( self.camera.target.x() - view_length*0.02, self.camera.target.y() - view_length*0.02, self.camera.target.z() - view_length*0.235)
        glVertex( self.camera.target.x() + view_length*0.02, self.camera.target.y() - view_length*0.02, self.camera.target.z() - view_length*0.245)
        glEnd()
        glBegin(GL_LINES)
        glVertex( self.camera.target.x() + view_length*0.02, self.camera.target.y() + view_length*0.02, self.camera.target.z() - view_length*0.245)
        glVertex( self.camera.target.x() - view_length*0.02, self.camera.target.y() + view_length*0.02, self.camera.target.z() - view_length*0.235)
        glEnd()

        glViewport(0, 0, self.width, self.height)


        # Render all 2D overlay
        glClear(GL_DEPTH_BUFFER_BIT)
        glMatrixMode(GL_PROJECTION)
        glLoadIdentity()
        gluOrtho2D(0, self.width, self.height, 0)
        glMatrixMode(GL_MODELVIEW)
        glLoadIdentity()

        if self.viewGeometry:
            glColor3f(1., 1., 1.)
            if self.currentDisplayList['geometry'] != None:
                self.renderText(40, self.height-40, self.currentDisplayList['geometry']['name'], QtGui.QFont( 'helvetica', 18 ) )
            if self.viewMeshTree:
                self.drawGeometryTree()
            
        elif self.viewMesh:
            pass

        elif self.viewBoundaries or self.viewConstraints or self.viewLoads or self.viewSolutions:
            if self.currentDisplayList['solution'] != 'None':
                self.writeInfo(self.currentDisplayList['solution'])

        elif self.viewResults:
            if self.viewAverage and self.currentDisplayList['avg_max_val'] != None:
                if self.currentDisplayList['subresult'] in ['FY', 'FZ']:
                    self.drawLegend(self.currentDisplayList['avg_max_val'],self.currentDisplayList['avg_min_val'],[True,False])
                elif self.currentDisplayList['subresult'] in ['MX', 'MY', 'MZ']:
                    self.drawLegend(self.currentDisplayList['avg_max_val'],self.currentDisplayList['avg_min_val'],[False,True])
                else:
                    self.drawLegend(self.currentDisplayList['avg_max_val'],self.currentDisplayList['avg_min_val'])
                self.writeInfo(self.currentDisplayList['solution'],self.currentDisplayList['result'],
                                self.currentDisplayList['subresult'],self.currentDisplayList['avg_info'])
            else:
                if self.currentDisplayList['max_val'] != None:
                    if self.currentDisplayList['subresult'] in ['FY', 'FZ']:
                        self.drawLegend(self.currentDisplayList['max_val'],self.currentDisplayList['min_val'],[True,False])
                    elif self.currentDisplayList['subresult'] in ['MX', 'MY', 'MZ']:
                        self.drawLegend(self.currentDisplayList['max_val'],self.currentDisplayList['min_val'],[False,True])
                    else:
                        self.drawLegend(self.currentDisplayList['max_val'],self.currentDisplayList['min_val'])
                self.writeInfo(self.currentDisplayList['solution'],self.currentDisplayList['result'],
                                    self.currentDisplayList['subresult'],self.currentDisplayList['info'])

        else:
            pass


        if self.mouseButtonPressed == True:
            if self.activeSelection == True:
                self.drawRectangle()

        if self.viewAnimate and self.viewSuperelementsOnly:
            mesh = self._superelement_mesh()
            cycle = getattr(mesh, 'resonance_cycle', None) if mesh is not None else None
            if not _cycle_has_samples(cycle):
                self.viewAnimate = False
            else:
                self.viewFrame = (self.viewFrame + 1) % int(cycle['n_samples'])
                speeds = self.viewAnimationSpeed
                # 16 frames was the original cycle. Extra frames keep the same period.
                time.sleep(speeds[self.viewFrame % len(speeds)] * 16.0 / float(cycle['n_samples']))
                self.update()

        if self.viewAnimate == True and self.currentDisplayList['result'] in ('modeshapes', 'energydensity'):
            dl = self.model.displayLists.get(self.currentDisplayList['solution'], {}) \
                    .get(self.currentDisplayList['result'], {}) \
                    .get(self.currentDisplayList['subresult'], {})
            if not dl.get('animation_ready'):
                self.viewAnimate = False
            else:
                if self.viewFrame == 12:
                    self.veiwFrameRising = False
                    self.viewFrame = 11
                elif self.viewFrame == 0:
                    self.veiwFrameRising = True
                    self.viewFrame = 1
                else:
                    if self.veiwFrameRising == True:
                        self.viewFrame += 1
                    else:
                        self.viewFrame -= 1
                time.sleep(self.viewAnimationSpeed[self.viewFrame])
                self.update()

        if self.viewLoadingMessage == True:
            glColor3f(1., 1., 1.)
            self.renderText(int(self.width/2.)-50, int(self.height/2.), 'Loading...', QtGui.QFont( 'helvetica', 16 ) )

        glFlush()


    def resizeGL(self, widthInPixels, heightInPixels):
        self.camera.setViewportDimensions(widthInPixels, heightInPixels)
        self.width = widthInPixels
        self.height = heightInPixels
        glViewport(0, 0, widthInPixels, heightInPixels)


    def initializeGL(self):
#        glClearColor(0.33, 0.43, 0.33, 1.0)
        glClearColor(0.8359375,  0.8671875,  0.890625, 1.0)
        glClearDepth(1.0)
        self.lightingConfigured = False


    def ensureLightingConfigured(self):
        '''One-time material / light setup (needs a current GL context).'''
        if self.lightingConfigured:
            return
        glEnable(GL_LIGHT0)
        glLightModelfv(GL_LIGHT_MODEL_AMBIENT, (0.32, 0.32, 0.32, 1.0))
        glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, GL_TRUE)
        glLightfv(GL_LIGHT0, GL_AMBIENT, (0.18, 0.18, 0.18, 1.0))
        glLightfv(GL_LIGHT0, GL_DIFFUSE, (0.88, 0.88, 0.88, 1.0))
        glLightfv(GL_LIGHT0, GL_SPECULAR, (0.35, 0.35, 0.35, 1.0))
        glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, (0.2, 0.2, 0.2, 1.0))
        glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, 24.0)
        glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE)
        self.lightingConfigured = True


    def enableSurfaceLighting(self):
        if not self.viewLighting:
            return
        self.ensureLightingConfigured()
        glEnable(GL_COLOR_MATERIAL)
        glEnable(GL_LIGHTING)
        glEnable(GL_LIGHT0)


    def disableSurfaceLighting(self):
        glDisable(GL_LIGHTING)
        glDisable(GL_COLOR_MATERIAL)


    def _sync_modifiers(self, event):
        '''Keep CTRL / SHIFT / ALT in sync with the mouse event.'''
        mods = event.modifiers()
        self.activeCTRL = bool(mods & QtCore.Qt.ControlModifier)
        self.activeSHIFT = bool(mods & QtCore.Qt.ShiftModifier)
        self.activeALT = bool(mods & QtCore.Qt.AltModifier)


    def mouseMoveEvent(self, mouseEvent):
        '''
        FreeCAD-style CAD navigation:
        - Orbit: middle + left (or middle + right; middle may be released after right).
        - Pan: middle only.
        - Zoom: mouse wheel (toward cursor); Ctrl+Shift+right drag.
        - Pan (alt): Ctrl+right drag. Rotate (alt): Shift+right drag.
        Left drag draws a selection box.
        '''
        self._sync_modifiers(mouseEvent)
        buttons = int(mouseEvent.buttons())
        nx = mouseEvent.x()
        ny = mouseEvent.y()
        delta_x = nx - self.oldx
        delta_y = self.oldy - ny

        if buttons & QtCore.Qt.MidButton:
            if abs(nx - self._mid_press_xy[0]) > 3 or abs(ny - self._mid_press_xy[1]) > 3:
                self._mid_dragged = True

        orbiting = False
        if (buttons & QtCore.Qt.MidButton) and (buttons & QtCore.Qt.LeftButton):
            orbiting = True
        elif (buttons & QtCore.Qt.MidButton) and (buttons & QtCore.Qt.RightButton):
            orbiting = True
        elif self._orbit_mid_latch and (buttons & QtCore.Qt.RightButton):
            orbiting = True

        if orbiting:
            self.camera.orbit(self.oldx, self.oldy, nx, ny)
            self.activeSelection = False
        elif buttons == QtCore.Qt.MidButton:
            self.camera.translateSceneRightAndUp(delta_x, delta_y)
        elif self._rmb_zoom_mode and (buttons & QtCore.Qt.RightButton):
            self.camera.dollyCameraForward(3 * (delta_x + delta_y), False)
        elif self._rmb_pan_mode and (buttons & QtCore.Qt.RightButton):
            self.camera.translateSceneRightAndUp(delta_x, delta_y)
        elif self._rmb_rotate_mode and (buttons & QtCore.Qt.RightButton):
            self.camera.orbit(self.oldx, self.oldy, nx, ny)
        elif buttons & QtCore.Qt.LeftButton:
            self.activeSelection = True
            self.selectionRectangleEnd = [nx, ny]

        if buttons != QtCore.Qt.NoButton:
            self.update()
        self.oldx = nx
        self.oldy = ny


    def wheelEvent(self, e):
        '''Zoom toward the cursor, same as FiniteElement_OLD.'''
        dy = e.angleDelta().y()
        if dy == 0:
            return
        delta_pix = -_WHEEL_ZOOM_PIXELS_PER_DELTA * dy
        mx, my = e.x(), e.y()
        self.makeCurrent()
        self._bind_and_cache_main_view_matrices()
        anchor = self._point_on_view_plane_at_pixel(mx, my)
        if anchor is not None:
            self.camera.dollyCameraForward(delta_pix, False)
            self._bind_and_cache_main_view_matrices()
            anchor_after = self._point_on_view_plane_at_pixel(mx, my, depth_world=anchor)
            if anchor_after is not None:
                shift = anchor - anchor_after
                self.camera.target = self.camera.target + shift
                self.camera.position = self.camera.position + shift
        else:
            self.camera.dollyCameraForward(delta_pix, False)
        e.accept()
        self.update()


    def mouseDoubleClickEvent(self, mouseEvent):
        self.model.selected_elements.clear()
        self.model.elementsSelected = False
        self.model.selected_nodes.clear()
        self.model.nodesSelected = False
        self.model.selected_lines.clear()
        self.model.linesSelected = False
        self.model.selected_faces.clear()
        self.model.facesSelected = False
        self.model.selected_vertices.clear()
        self.model.verticesSelected = False
        self.model.selected_volumes.clear()
        self.model.volumesSelected = False
        self.update()


    def mousePressEvent(self, e):
        '''
        Left alone: rectangle or point selection.
        Middle + left/right: orbit. Middle click: focus under the cursor.
        '''
        self._sync_modifiers(e)
        b = e.button()
        held = e.buttons()

        if b == QtCore.Qt.MidButton:
            self.setFocus(QtCore.Qt.MouseFocusReason)
            self._mid_press_xy = (e.x(), e.y())
            self._mid_dragged = False

        if b == QtCore.Qt.RightButton:
            if held & QtCore.Qt.MidButton:
                self._orbit_mid_latch = True
            else:
                mods = e.modifiers()
                if (mods & QtCore.Qt.ControlModifier) and (mods & QtCore.Qt.ShiftModifier):
                    self._rmb_zoom_mode = True
                elif mods & QtCore.Qt.ShiftModifier:
                    self._rmb_rotate_mode = True
                elif mods & QtCore.Qt.ControlModifier:
                    self._rmb_pan_mode = True

        if b == QtCore.Qt.LeftButton:
            if not (held & QtCore.Qt.MidButton):
                self.setFocus(QtCore.Qt.MouseFocusReason)
                self.selectionRectangleStart = [e.x(), e.y()]
                self.selectionRectangleEnd = [e.x(), e.y()]
                self.activeSelection = True
                self.mouseButtonPressed = True


    def mouseReleaseEvent(self, e):
        self._sync_modifiers(e)
        b = e.button()
        if b == QtCore.Qt.MidButton:
            if not self._mid_dragged:
                self._focus_under_cursor(self._mid_press_xy[0], self._mid_press_xy[1])
            if not (e.buttons() & QtCore.Qt.RightButton):
                self._orbit_mid_latch = False
        if b == QtCore.Qt.RightButton:
            self._orbit_mid_latch = False
            self._rmb_zoom_mode = False
            self._rmb_pan_mode = False
            self._rmb_rotate_mode = False

        if b != QtCore.Qt.LeftButton:
            return

        self.mouseButtonPressed = False
        if not self.activeSelection:
            return

        self.selectionRectangleEnd = [e.x(), e.y()]
        self.makeCurrent()
        self._bind_and_cache_main_view_matrices()

        if self.viewGeometry:
            geom = self.currentDisplayList['geometry']
            if geom is not None and geom.get('is_parts'):
                self.selectPartGeometry(geom)
            elif geom is not None:
                self.selectLegacyGeometry(geom)
            self.activeSelection = False
            self.update()
            return

        mesh = self.currentDisplayList.get('mesh')
        if mesh is not None:
            self.selectMeshEntities(mesh)
        self.activeSelection = False
        self.update()


    def _bind_and_cache_main_view_matrices(self):
        '''
        Cache projection and modelview for gluUnProject / pick rays.
        solFEM stores the camera on the projection matrix and applies
        model centering after this cache, so the modelview stays identity.
        '''
        glViewport(0, 0, max(int(self.width), 1), max(int(self.height), 1))
        glMatrixMode(GL_PROJECTION)
        glLoadIdentity()
        self.camera.transform()
        glMatrixMode(GL_MODELVIEW)
        glLoadIdentity()
        self.viewport = glGetIntegerv(GL_VIEWPORT)
        self.projection = glGetDoublev(GL_PROJECTION_MATRIX)
        self.view_matrix = glGetDoublev(GL_MODELVIEW_MATRIX)


    def _gl_widget_pixel_size(self):
        w = int(self.width) if getattr(self, 'width', 0) else 0
        h = int(self.height) if getattr(self, 'height', 0) else 0
        if w < 1 or h < 1:
            w = max(int(self.width()), 1)
            h = max(int(self.height()), 1)
        return w, h


    def _point_on_view_plane_at_pixel(self, wx, wy, depth_world=None):
        '''World-space point under the cursor on the view plane through the look-at target.'''
        if (self.viewport is None
                or getattr(self, 'view_matrix', None) is None
                or getattr(self, 'projection', None) is None):
            return None
        w, h = self._gl_widget_pixel_size()
        if w < 1 or h < 1:
            return None
        ref = depth_world if depth_world is not None else self.camera.target
        try:
            win_ref = gluProject(
                float(ref.x()), float(ref.y()), float(ref.z()),
                self.view_matrix, self.projection, self.viewport)
        except (ValueError, TypeError):
            win_ref = None
        if win_ref is None:
            return self._point_on_view_plane_at_pixel_ray(wx, wy, w, h)
        vy = float(h) - float(wy)
        try:
            obj = gluUnProject(
                float(wx), vy, float(win_ref[2]),
                self.view_matrix, self.projection, self.viewport)
        except (ValueError, TypeError):
            obj = None
        if obj is None:
            return self._point_on_view_plane_at_pixel_ray(wx, wy, w, h)
        return Point3D(float(obj[0]), float(obj[1]), float(obj[2]))


    def _point_on_view_plane_at_pixel_ray(self, wx, wy, w, h):
        vy = float(h) - float(wy)
        try:
            near = gluUnProject(
                float(wx), vy, 0.0,
                self.view_matrix, self.projection, self.viewport)
            far = gluUnProject(
                float(wx), vy, 1.0,
                self.view_matrix, self.projection, self.viewport)
        except (ValueError, TypeError):
            return None
        if near is None or far is None:
            return None
        ray_o = Point3D(float(near[0]), float(near[1]), float(near[2]))
        raw_d = Vector3D(
            float(far[0]) - near[0], float(far[1]) - near[1], float(far[2]) - near[2])
        if raw_d.length() < 1e-12:
            return None
        ray_d = raw_d.normalized()
        view_dir = (self.camera.target - self.camera.position).normalized()
        denom = float(ray_d * view_dir)
        if abs(denom) < 1e-12:
            t_along = float((self.camera.target - ray_o) * ray_d)
            return ray_o + ray_d * t_along
        t_hit = float((self.camera.target - ray_o) * view_dir) / denom
        return ray_o + ray_d * t_hit


    def _focus_under_cursor(self, wx, wy):
        self.makeCurrent()
        self._bind_and_cache_main_view_matrices()
        hit = self._point_on_view_plane_at_pixel(wx, wy)
        if hit is None:
            return
        delta_v = hit - self.camera.target
        self.camera.target = self.camera.target + delta_v
        self.camera.position = self.camera.position + delta_v
        self.update()
        

    def _selectionIsClick(self):
        x0, y0 = self.selectionRectangleStart
        x1, y1 = self.selectionRectangleEnd
        return abs(x1 - x0) <= _PICK_DRAG_PX and abs(y1 - y0) <= _PICK_DRAG_PX


    def _hidden_part_names(self, geom=None, mesh=None):
        names = set()
        if mesh is None and geom is not None:
            mesh_name = geom.get('mesh_name')
            if mesh_name and mesh_name in self.model.meshes:
                mesh = self.model.meshes[mesh_name]
        if mesh is None:
            mesh = self.currentDisplayList.get('mesh')
        if mesh is not None:
            names.update(getattr(mesh, 'hidden_parts', None) or ())
        return names


    def _part_key_hidden(self, key, hidden):
        return bool(hidden) and isinstance(key, tuple) and key and key[0] in hidden


    def _storeMeshHits(self, kind, hits, mesh):
        if kind == 'nodes':
            store = self.model.selected_nodes
            other = self.model.selected_elements
            self.model.elementsSelected = False
            other.clear()
        else:
            store = self.model.selected_elements
            other = self.model.selected_nodes
            self.model.nodesSelected = False
            other.clear()
        if self.activeSHIFT:
            store.update(hits)
        elif self.activeCTRL:
            for key in hits:
                store.pop(key, None)
        else:
            store.clear()
            store.update(hits)
        if kind == 'nodes':
            self.model.nodesSelected = len(store) != 0
        else:
            self.model.elementsSelected = len(store) != 0
            self.makeCurrent()
            self.model.selectedElementsDisplay(mesh)
        self.model.linesSelected = False
        self.model.facesSelected = False
        self.model.verticesSelected = False
        self.model.volumesSelected = False


    def selectMeshEntities(self, mesh):
        '''Click picks one node or element. A drag box-selects.'''
        x1, y1 = self.selectionRectangleEnd
        if self.model.selectOption == 'Elements':
            if self._selectionIsClick():
                hits = self._clickElement(mesh, x1, y1)
            else:
                hits = self._boxElements(mesh)
            self._storeMeshHits('elements', hits, mesh)
        else:
            if self._selectionIsClick():
                hits = self._clickNode(mesh, x1, y1)
            else:
                hits = self.nodeSelect() or {}
            self._storeMeshHits('nodes', hits, mesh)


    def selectLegacyGeometry(self, geom):
        '''Click or box select lines and faces on imported STEP curves.'''
        x1, y1 = self.selectionRectangleEnd
        mode = self.model.geoSelectOption
        if self._selectionIsClick():
            if mode == 'Faces':
                hits = self._clickLegacyFace(geom, x1, y1)
                self._storeGeometryHits('faces', hits)
                self._legacyFaceBoundaryLines(geom)
            else:
                hits = self._clickLegacyLine(geom, x1, y1)
                self._storeGeometryHits('lines', hits)
        else:
            selected_lines = self.lineSelect() or {}
            if mode == 'Faces':
                hits = {}
                for face in geom.get('faces') or {}:
                    selected = True
                    for edge in geom['faces'][face].get('edges') or {}:
                        for line in geom['faces'][face]['edges'][edge].get('lines') or []:
                            if line not in selected_lines:
                                selected = False
                                break
                        if not selected:
                            break
                    if selected:
                        hits[face] = geom['faces'][face]
                self._storeGeometryHits('faces', hits)
                self.model.selected_lines.clear()
                self.model.selected_lines.update(selected_lines)
            else:
                self._storeGeometryHits('lines', selected_lines)
        self.makeCurrent()
        self.model.selectedGeometryDisplay(geom)


    def _legacyFaceBoundaryLines(self, geom):
        '''Legacy face highlight draws the boundary lines stored in selected_lines.'''
        lines = {}
        geom_lines = geom.get('lines') or {}
        for face in self.model.selected_faces.values():
            if not isinstance(face, dict):
                continue
            for edge in face.get('edges') or {}:
                for line in face['edges'][edge].get('lines') or []:
                    if line in geom_lines:
                        lines[line] = geom_lines[line]
        self.model.selected_lines.clear()
        self.model.selected_lines.update(lines)


    def _nodeXYZ(self, node):
        return (node.coord[0][0], node.coord[1][0], node.coord[2][0])


    def _meshPickSkip(self, mesh):
        hidden = self._hidden_part_names(mesh=mesh)
        skip_nodes = set()
        skip_elms = set()
        parts = getattr(mesh, 'parts', None) or {}
        for name in hidden:
            part = parts.get(name)
            if part is None:
                continue
            skip_nodes.update(getattr(part, 'node_ids', None) or ())
            skip_elms.update(getattr(part, 'element_ids', None) or ())
        return skip_nodes, skip_elms


    def _clickNode(self, mesh, sx, sy):
        skip_nodes, _skip_elms = self._meshPickSkip(mesh)
        best = None
        px_tol = max(8.0, float(_PICK_DRAG_PX) * 0.75)
        for nid, node in mesh.nodes.items():
            if nid in skip_nodes:
                continue
            win = self._projectPick(self._nodeXYZ(node))
            if win is None:
                continue
            dist = self._pixelDistPoint(sx, sy, win)
            if dist > px_tol:
                continue
            cand = (dist, win[2])
            if best is None or cand < best[0]:
                best = (cand, nid, node)
        if best is None:
            return {}
        return {best[1]: best[2]}


    def _iter_element_pick_triangles(self, element):
        try:
            coords = [self._toPickSpace(self._nodeXYZ(n)) for n in element.nodes]
        except (AttributeError, TypeError, IndexError):
            return
        n = len(coords)
        if n == 0:
            return
        et = str(getattr(element, 'type', '')).upper()
        if et.startswith('TET'):
            corners = coords[:4]
            for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
                yield corners[a], corners[b], corners[c]
            return
        if et.startswith('HEX'):
            corners = coords[:8]
            quads = (
                (0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4),
                (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7),
            )
            for i0, i1, i2, i3 in quads:
                yield corners[i0], corners[i1], corners[i2]
                yield corners[i0], corners[i2], corners[i3]
            return
        if n >= 4 and et in ('QUAD4N', 'QUAD8N', 'SHELL4N', 'SHELL8N'):
            yield coords[0], coords[1], coords[2]
            yield coords[0], coords[2], coords[3]
            return
        if n >= 3 and et in ('TRI3N', 'TRI6N', 'SHELL3N', 'SHELL6N'):
            yield coords[0], coords[1], coords[2]
            return
        if n == 3:
            yield coords[0], coords[1], coords[2]
            return
        if n >= 4 and not et.startswith(('ROD', 'BEAM', 'DAMP', 'STIFF', 'MASS')):
            centroid = np.mean(coords, axis=0)
            for i in range(n):
                yield centroid, coords[i], coords[(i + 1) % n]


    def _clickElement(self, mesh, sx, sy):
        _skip_nodes, skip_elms = self._meshPickSkip(mesh)
        ray = self._pickRay(sx, sy)
        best = None
        px_tol = max(10.0, float(_PICK_DRAG_PX))
        for eid, element in mesh.elements.items():
            if eid in skip_elms:
                continue
            hit_tri = False
            if ray is not None:
                ro, rd = ray
                for v0, v1, v2 in self._iter_element_pick_triangles(element):
                    t_hit = self._rayTriangleT(ro, rd, v0, v1, v2)
                    if t_hit is None:
                        continue
                    hit_tri = True
                    # Ray is in pick space; _projectPick expects model coordinates.
                    hit_model = ro + t_hit * rd
                    if self.modelCentered:
                        origin = self.coordSys0_centered.origin
                        hit_model = hit_model - np.array(
                            [origin.x(), origin.y(), origin.z()], dtype=float)
                    pix = self._projectPick(hit_model)
                    d_px = (float('inf') if pix is None else
                            math.hypot(float(sx) - pix[0], float(sy) - pix[1]))
                    depth = t_hit
                    cand = (d_px, depth)
                    if best is None or cand < best[0]:
                        best = (cand, eid, element)
            if hit_tri:
                continue
            try:
                coords = [np.asarray(self._nodeXYZ(n), dtype=float) for n in element.nodes]
            except (AttributeError, TypeError):
                continue
            if not coords:
                continue
            if len(coords) == 1:
                win = self._projectPick(coords[0])
                if win is None:
                    continue
                dist = self._pixelDistPoint(sx, sy, win)
                depth = win[2]
            elif len(coords) >= 2 and str(getattr(element, 'type', '')).upper().startswith(
                    ('ROD', 'BEAM', 'DAMP', 'STIFF')):
                a = self._projectPick(coords[0])
                b = self._projectPick(coords[1])
                if a is None or b is None:
                    continue
                dist, depth = self._pixelDistSegment(sx, sy, a, b)
            else:
                center = np.mean(coords, axis=0)
                win = self._projectPick(center)
                if win is None:
                    continue
                dist = self._pixelDistPoint(sx, sy, win)
                depth = win[2]
            if dist > px_tol:
                continue
            cand = (dist, depth)
            if best is None or cand < best[0]:
                best = (cand, eid, element)
        if best is None:
            return {}
        return {best[1]: best[2]}


    def _boxElements(self, mesh):
        found = self._selectionFrustum()
        if found is None:
            return {}
        P, frustum = found
        _skip_nodes, skip_elms = self._meshPickSkip(mesh)
        hits = {}
        for eid, element in mesh.elements.items():
            if eid in skip_elms:
                continue
            try:
                coords = [np.asarray(self._nodeXYZ(n), dtype=float) for n in element.nodes]
            except (AttributeError, TypeError):
                continue
            if not coords:
                continue
            center = np.mean(coords, axis=0)
            if self._pointInsideFrustum((float(center[0]), float(center[1]), float(center[2])), P, frustum):
                hits[eid] = element
        return hits


    def _clickLegacyLine(self, geom, sx, sy):
        best = None
        for key, line in (geom.get('lines') or {}).items():
            pts = line.get('points') if isinstance(line, dict) else None
            if not pts or len(pts) < 2:
                continue
            for i in range(len(pts) - 1):
                a = self._projectPick(pts[i])
                b = self._projectPick(pts[i + 1])
                if a is None or b is None:
                    continue
                dist, depth = self._pixelDistSegment(sx, sy, a, b)
                if dist > 10.0:
                    continue
                cand = (dist, depth)
                if best is None or cand < best[0]:
                    best = (cand, key, line)
        if best is None:
            return {}
        return {best[1]: best[2]}


    def _clickLegacyFace(self, geom, sx, sy):
        line_hits = self._clickLegacyLine(geom, sx, sy)
        if not line_hits:
            return {}
        line_key = next(iter(line_hits))
        best = None
        for key, face in (geom.get('faces') or {}).items():
            owns = False
            pts = []
            for edge in face.get('edges') or {}:
                for lid in face['edges'][edge].get('lines') or []:
                    if lid == line_key:
                        owns = True
                    line = (geom.get('lines') or {}).get(lid)
                    if isinstance(line, dict):
                        pts.extend(line.get('points') or [])
            if not owns or not pts:
                continue
            acc = np.mean(np.asarray(pts, dtype=float), axis=0)
            win = self._projectPick(acc)
            if win is None:
                continue
            dist = self._pixelDistPoint(sx, sy, win)
            cand = (dist, win[2])
            if best is None or cand < best[0]:
                best = (cand, key, face)
        if best is None:
            return {}
        return {best[1]: best[2]}


    def _selectionFrustum(self):
        '''World-space frustum of the selection rectangle.'''
        x0, y0 = self.selectionRectangleStart
        x1, y1 = self.selectionRectangleEnd
        if x1 < x0:
            xs = [x1, x0, x1, x0]
        else:
            xs = [x0, x1, x0, x1]
        if y1 < y0:
            ys = [self.height - y1, self.height - y1, self.height - y0, self.height - y0]
        else:
            ys = [self.height - y0, self.height - y0, self.height - y1, self.height - y1]
        startpoint = [(0., 0., 0.)] * 4
        endpoint = [(0., 0., 0.)] * 4
        for i in range(4):
            try:
                startpoint[i] = gluUnProject(xs[i], ys[i], 0., self.view_matrix, self.projection, self.viewport)
                endpoint[i] = gluUnProject(xs[i], ys[i], 1., self.view_matrix, self.projection, self.viewport)
            except ValueError:
                return None
        P = np.zeros((8, 3))
        P[0] = np.array(startpoint[0])
        P[1] = np.array(startpoint[1])
        P[2] = np.array(startpoint[2])
        P[3] = np.array(startpoint[3])
        P[4] = np.array(endpoint[0])
        P[5] = np.array(endpoint[1])
        P[6] = np.array(endpoint[2])
        P[7] = np.array(endpoint[3])
        frustum = [
            np.cross((P[5] - P[1]), (P[4] - P[0])),
            np.cross((P[7] - P[3]), (P[5] - P[1])),
            np.cross((P[6] - P[2]), (P[7] - P[3])),
            np.cross((P[4] - P[0]), (P[6] - P[2])),
        ]
        return P, frustum


    def _pointInsideFrustum(self, xyz, P, frustum):
        if self.modelCentered:
            origin = self.coordSys0_centered.origin
            point = np.array([
                xyz[0] + origin.x(), xyz[1] + origin.y(), xyz[2] + origin.z()])
        else:
            point = np.array([xyz[0], xyz[1], xyz[2]], dtype=float)
        if np.dot(P[0] - point, frustum[0]) < 0:
            return False
        if np.dot(P[1] - point, frustum[1]) < 0:
            return False
        if np.dot(P[3] - point, frustum[2]) < 0:
            return False
        if np.dot(P[2] - point, frustum[3]) < 0:
            return False
        return True


    def _storeGeometryHits(self, kind, hits):
        buckets = {
            'lines': (self.model.selected_lines, 'linesSelected'),
            'faces': (self.model.selected_faces, 'facesSelected'),
            'vertices': (self.model.selected_vertices, 'verticesSelected'),
            'volumes': (self.model.selected_volumes, 'volumesSelected'),
        }
        for name, (store, flag) in buckets.items():
            if name == kind:
                continue
            store.clear()
            setattr(self.model, flag, False)
        store, flag = buckets[kind]
        if self.activeSHIFT:
            store.update(hits)
        elif self.activeCTRL:
            for key in hits:
                if key in store:
                    del store[key]
        else:
            store.clear()
            store.update(hits)
        setattr(self.model, flag, len(store) != 0)
        self.model.nodesSelected = False
        self.model.elementsSelected = False


    def _toPickSpace(self, xyz):
        '''Model point in the same space as the matrices captured before centering.'''
        if self.modelCentered:
            origin = self.coordSys0_centered.origin
            return np.array([
                float(xyz[0]) + origin.x(),
                float(xyz[1]) + origin.y(),
                float(xyz[2]) + origin.z()], dtype=float)
        return np.array([float(xyz[0]), float(xyz[1]), float(xyz[2])], dtype=float)


    def _pickRay(self, sx, sy):
        vy = float(self.height) - float(sy)
        try:
            near = gluUnProject(float(sx), vy, 0., self.view_matrix, self.projection, self.viewport)
            far = gluUnProject(float(sx), vy, 1., self.view_matrix, self.projection, self.viewport)
        except (ValueError, TypeError):
            return None
        if near is None or far is None:
            return None
        ro = np.array(near, dtype=float)
        rd = np.array(far, dtype=float) - ro
        length = float(np.linalg.norm(rd))
        if length < 1e-12:
            return None
        return ro, rd / length


    def _projectPick(self, xyz):
        p = self._toPickSpace(xyz)
        try:
            win = gluProject(
                float(p[0]), float(p[1]), float(p[2]),
                self.view_matrix, self.projection, self.viewport)
        except (ValueError, TypeError):
            return None
        if win is None:
            return None
        return (float(win[0]), float(self.height) - float(win[1]), float(win[2]))


    @staticmethod
    def _pixelDistPoint(sx, sy, win):
        return math.hypot(float(sx) - win[0], float(sy) - win[1])


    @staticmethod
    def _pixelDistSegment(sx, sy, a, b):
        dx = b[0] - a[0]
        dy = b[1] - a[1]
        len2 = dx * dx + dy * dy
        if len2 < 1e-12:
            t = 0.0
        else:
            t = ((float(sx) - a[0]) * dx + (float(sy) - a[1]) * dy) / len2
            if t < 0.0:
                t = 0.0
            elif t > 1.0:
                t = 1.0
        depth = a[2] + t * (b[2] - a[2])
        return math.hypot(float(sx) - (a[0] + t * dx), float(sy) - (a[1] + t * dy)), depth


    @staticmethod
    def _rayTriangleT(ro, rd, v0, v1, v2, eps=1e-7):
        edge1 = v1 - v0
        edge2 = v2 - v0
        h = np.cross(rd, edge2)
        a = float(np.dot(edge1, h))
        if -eps < a < eps:
            return None
        f = 1.0 / a
        s = ro - v0
        u = f * float(np.dot(s, h))
        if u < 0.0 or u > 1.0:
            return None
        q = np.cross(s, edge1)
        v = f * float(np.dot(rd, q))
        if v < 0.0 or u + v > 1.0:
            return None
        t = f * float(np.dot(edge2, q))
        if t > eps:
            return t
        return None


    def _faceHitT(self, face, ro, rd):
        nodes = (face.g_mesh or {}).get('nodes') or {}
        tris = (face.g_mesh or {}).get('elements') or {}
        best = None
        for tri in tris.values():
            if len(tri) < 3 or any(n not in nodes for n in tri[:3]):
                continue
            t = self._rayTriangleT(
                ro, rd,
                self._toPickSpace(nodes[tri[0]]),
                self._toPickSpace(nodes[tri[1]]),
                self._toPickSpace(nodes[tri[2]]))
            if t is not None and (best is None or t < best):
                best = t
        return best


    def _clickVertex(self, geom, sx, sy):
        best = None
        hidden = self._hidden_part_names(geom=geom)
        for key, vert in geom['vertices'].items():
            if self._part_key_hidden(key, hidden):
                continue
            win = self._projectPick((vert.point.x(), vert.point.y(), vert.point.z()))
            if win is None:
                continue
            dist = self._pixelDistPoint(sx, sy, win)
            if dist > 10.0:
                continue
            cand = (dist, win[2])
            if best is None or cand < best[0]:
                best = (cand, key, vert)
        if best is None:
            return {}
        return {best[1]: best[2]}


    def _clickLine(self, geom, sx, sy):
        best = None
        hidden = self._hidden_part_names(geom=geom)
        for key, line in geom['lines'].items():
            if self._part_key_hidden(key, hidden):
                continue
            pts = line.points
            for i in range(len(pts) - 1):
                a = self._projectPick((pts[i].x(), pts[i].y(), pts[i].z()))
                b = self._projectPick((pts[i + 1].x(), pts[i + 1].y(), pts[i + 1].z()))
                if a is None or b is None:
                    continue
                dist, depth = self._pixelDistSegment(sx, sy, a, b)
                if dist > 10.0:
                    continue
                cand = (dist, depth)
                if best is None or cand < best[0]:
                    best = (cand, key, line)
        if best is None:
            return {}
        return {best[1]: best[2]}


    def _clickFace(self, geom, sx, sy):
        ray = self._pickRay(sx, sy)
        if ray is None:
            return {}
        ro, rd = ray
        best = None
        hidden = self._hidden_part_names(geom=geom)
        for key, face in geom['faces'].items():
            if self._part_key_hidden(key, hidden):
                continue
            t = self._faceHitT(face, ro, rd)
            if t is None:
                continue
            if best is None or t < best[0]:
                best = (t, key, face)
        if best is None:
            return {}
        return {best[1]: best[2]}


    def _clickVolume(self, geom, sx, sy):
        ray = self._pickRay(sx, sy)
        if ray is None:
            return {}
        ro, rd = ray
        best = None
        hidden = self._hidden_part_names(geom=geom)
        for key, face in geom['faces'].items():
            if self._part_key_hidden(key, hidden):
                continue
            t = self._faceHitT(face, ro, rd)
            if t is None:
                continue
            if best is None or t < best[0]:
                best = (t, key[0])
        if best is None:
            return {}
        name = best[1]
        part = geom['volumes'].get(name)
        if part is None:
            return {}
        return {name: part}


    def _boxVertices(self, geom, P, frustum):
        hits = {}
        hidden = self._hidden_part_names(geom=geom)
        for key, vert in geom['vertices'].items():
            if self._part_key_hidden(key, hidden):
                continue
            xyz = (vert.point.x(), vert.point.y(), vert.point.z())
            if self._pointInsideFrustum(xyz, P, frustum):
                hits[key] = vert
        return hits


    def _boxLines(self, geom, P, frustum):
        hits = {}
        hidden = self._hidden_part_names(geom=geom)
        for key, line in geom['lines'].items():
            if self._part_key_hidden(key, hidden):
                continue
            for p in line.points:
                if self._pointInsideFrustum((p.x(), p.y(), p.z()), P, frustum):
                    hits[key] = line
                    break
        return hits


    def _boxFaces(self, geom, P, frustum):
        hits = {}
        hidden = self._hidden_part_names(geom=geom)
        for key, face in geom['faces'].items():
            if self._part_key_hidden(key, hidden):
                continue
            c = face.centroid_np
            if c is None:
                continue
            if self._pointInsideFrustum((float(c[0]), float(c[1]), float(c[2])), P, frustum):
                hits[key] = face
        return hits


    def _boxVolumes(self, geom, P, frustum):
        hits = {}
        hidden = self._hidden_part_names(geom=geom)
        for name, part in geom['volumes'].items():
            if name in hidden:
                continue
            scope = getattr(part, 'view_scope', None)
            if not scope:
                continue
            center = (
                0.5 * (scope['max'][0] + scope['min'][0]),
                0.5 * (scope['max'][1] + scope['min'][1]),
                0.5 * (scope['max'][2] + scope['min'][2]),
            )
            if self._pointInsideFrustum(center, P, frustum):
                hits[name] = part
        return hits


    def selectPartGeometry(self, geom):
        '''
        Point-pick one vertex, line, face or volume.
        A drag selects every entity of that kind inside the box.
        '''
        x0, y0 = self.selectionRectangleStart
        x1, y1 = self.selectionRectangleEnd
        mode = self.model.geoSelectOption
        small = self._selectionIsClick()
        if small:
            if mode == 'Vertices':
                hits, kind = self._clickVertex(geom, x1, y1), 'vertices'
            elif mode == 'Faces':
                hits, kind = self._clickFace(geom, x1, y1), 'faces'
            elif mode == 'Volumes':
                hits, kind = self._clickVolume(geom, x1, y1), 'volumes'
            else:
                hits, kind = self._clickLine(geom, x1, y1), 'lines'
        else:
            found = self._selectionFrustum()
            if found is None:
                return
            P, frustum = found
            if mode == 'Vertices':
                hits, kind = self._boxVertices(geom, P, frustum), 'vertices'
            elif mode == 'Faces':
                hits, kind = self._boxFaces(geom, P, frustum), 'faces'
            elif mode == 'Volumes':
                hits, kind = self._boxVolumes(geom, P, frustum), 'volumes'
            else:
                hits, kind = self._boxLines(geom, P, frustum), 'lines'
        self._storeGeometryHits(kind, hits)
        self.makeCurrent()
        self.model.selectedGeometryDisplay(geom)


    def lineSelect(self):
        if self.currentDisplayList['geometry'] != None:
            if self.selectionRectangleEnd[0] < self.selectionRectangleStart[0]:
                x = [self.selectionRectangleEnd[0], self.selectionRectangleStart[0],
                     self.selectionRectangleEnd[0], self.selectionRectangleStart[0]]
            else:
                x = [self.selectionRectangleStart[0], self.selectionRectangleEnd[0],
                     self.selectionRectangleStart[0], self.selectionRectangleEnd[0]]
            if self.selectionRectangleEnd[1] < self.selectionRectangleStart[1]:
                y = [self.height-self.selectionRectangleEnd[1], self.height-self.selectionRectangleEnd[1],
                     self.height-self.selectionRectangleStart[1], self.height-self.selectionRectangleStart[1]]
            else:
                y = [self.height-self.selectionRectangleStart[1], self.height-self.selectionRectangleStart[1],
                     self.height-self.selectionRectangleEnd[1], self.height-self.selectionRectangleEnd[1]]
            startpoint = [(0.,0.,0.),(0.,0.,0.),(0.,0.,0.),(0.,0.,0.)]
            endpoint = [(0.,0.,0.),(0.,0.,0.),(0.,0.,0.),(0.,0.,0.)]
            for i in range(4):
                try:
                    startpoint[i] = gluUnProject(x[i], y[i], 0., self.view_matrix, self.projection, self.viewport)
                    endpoint[i] = gluUnProject(x[i], y[i], 1., self.view_matrix, self.projection, self.viewport)
                except ValueError:
                    pass
                else:
                    ray_direction = (endpoint[i][0] - startpoint[i][0],
                                     endpoint[i][1] - startpoint[i][1],
                                     endpoint[i][2] - startpoint[i][2])
                    endpoint[i] = (startpoint[i][0] + ray_direction[0],
                                   startpoint[i][1] + ray_direction[1],
                                   startpoint[i][2] + ray_direction[2])
            P = np.zeros((8,3))
            P[0] = np.array([startpoint[0][0], startpoint[0][1], startpoint[0][2]]) # front top left
            P[1] = np.array([startpoint[1][0], startpoint[1][1], startpoint[1][2]]) # front top right
            P[2] = np.array([startpoint[2][0], startpoint[2][1], startpoint[2][2]]) # front bottom left
            P[3] = np.array([startpoint[3][0], startpoint[3][1], startpoint[3][2]]) # front bottom right
            P[4] = np.array([  endpoint[0][0],   endpoint[0][1],   endpoint[0][2]]) # back top left
            P[5] = np.array([  endpoint[1][0],   endpoint[1][1],   endpoint[1][2]]) # back top right
            P[6] = np.array([  endpoint[2][0],   endpoint[2][1],   endpoint[2][2]]) # back bottom left
            P[7] = np.array([  endpoint[3][0],   endpoint[3][1],   endpoint[3][2]]) # back bottom right
            Frustum = []
            Frustum.append(np.cross((P[5]-P[1]),(P[4]-P[0]))) # top plane normal vector
            Frustum.append(np.cross((P[7]-P[3]),(P[5]-P[1]))) # right plane normal vector
            Frustum.append(np.cross((P[6]-P[2]),(P[7]-P[3]))) # bottom plane normal vector
            Frustum.append(np.cross((P[4]-P[0]),(P[6]-P[2]))) # left plane normal vector
            selected_lines = {}
            lines = self.currentDisplayList['geometry']['lines']
            for line in lines:
                all_line_points_selected = True
                for point in range(len(lines[line]['points'])):
                    if self.modelCentered:
                        point_to_check = np.array([lines[line]['points'][point][0]+self.coordSys0_centered.origin.x(),
                                                   lines[line]['points'][point][1]+self.coordSys0_centered.origin.y(),
                                                   lines[line]['points'][point][2]+self.coordSys0_centered.origin.z()])
                    else:
                        point_to_check = np.array([lines[line]['points'][point][0], 
                                                   lines[line]['points'][point][1], 
                                                   lines[line]['points'][point][2]])
                    if np.dot(P[0]-point_to_check,Frustum[0]) < 0:
                        all_line_points_selected = False
                        break
                    elif np.dot(P[1]-point_to_check,Frustum[1]) < 0:
                        all_line_points_selected = False
                        break
                    elif np.dot(P[3]-point_to_check,Frustum[2]) < 0:
                        all_line_points_selected = False
                        break
                    elif np.dot(P[2]-point_to_check,Frustum[3]) < 0:
                        all_line_points_selected = False
                        break
                    else:
                        pass
                if all_line_points_selected:
                    selected_lines[line] = lines[line]
            return selected_lines


    def nodeSelect(self):
        if self.currentDisplayList['mesh'] != None:
            if self.selectionRectangleEnd[0] < self.selectionRectangleStart[0]:
                x = [self.selectionRectangleEnd[0], self.selectionRectangleStart[0],
                     self.selectionRectangleEnd[0], self.selectionRectangleStart[0]]
            else:
                x = [self.selectionRectangleStart[0], self.selectionRectangleEnd[0],
                     self.selectionRectangleStart[0], self.selectionRectangleEnd[0]]
            if self.selectionRectangleEnd[1] < self.selectionRectangleStart[1]:
                y = [self.height-self.selectionRectangleEnd[1], self.height-self.selectionRectangleEnd[1],
                     self.height-self.selectionRectangleStart[1], self.height-self.selectionRectangleStart[1]]
            else:
                y = [self.height-self.selectionRectangleStart[1], self.height-self.selectionRectangleStart[1],
                     self.height-self.selectionRectangleEnd[1], self.height-self.selectionRectangleEnd[1]]
            startpoint = [(0.,0.,0.),(0.,0.,0.),(0.,0.,0.),(0.,0.,0.)]
            endpoint = [(0.,0.,0.),(0.,0.,0.),(0.,0.,0.),(0.,0.,0.)]
            for i in range(4):
                try:
                    startpoint[i] = gluUnProject(x[i], y[i], 0., self.view_matrix, self.projection, self.viewport)
                    endpoint[i] = gluUnProject(x[i], y[i], 1., self.view_matrix, self.projection, self.viewport)
                except ValueError:
                    pass
                else:
                    ray_direction = (endpoint[i][0] - startpoint[i][0],
                                     endpoint[i][1] - startpoint[i][1],
                                     endpoint[i][2] - startpoint[i][2])
                    endpoint[i] = (startpoint[i][0] + ray_direction[0],
                                   startpoint[i][1] + ray_direction[1],
                                   startpoint[i][2] + ray_direction[2])
            P = np.zeros((8,3))
            P[0] = np.array([startpoint[0][0], startpoint[0][1], startpoint[0][2]]) # front top left
            P[1] = np.array([startpoint[1][0], startpoint[1][1], startpoint[1][2]]) # front top right
            P[2] = np.array([startpoint[2][0], startpoint[2][1], startpoint[2][2]]) # front bottom left
            P[3] = np.array([startpoint[3][0], startpoint[3][1], startpoint[3][2]]) # front bottom right
            P[4] = np.array([  endpoint[0][0],   endpoint[0][1],   endpoint[0][2]]) # back top left
            P[5] = np.array([  endpoint[1][0],   endpoint[1][1],   endpoint[1][2]]) # back top right
            P[6] = np.array([  endpoint[2][0],   endpoint[2][1],   endpoint[2][2]]) # back bottom left
            P[7] = np.array([  endpoint[3][0],   endpoint[3][1],   endpoint[3][2]]) # back bottom right
            Frustum = []
            Frustum.append(np.cross((P[5]-P[1]),(P[4]-P[0]))) # top plane normal vector
            Frustum.append(np.cross((P[7]-P[3]),(P[5]-P[1]))) # right plane normal vector
            Frustum.append(np.cross((P[6]-P[2]),(P[7]-P[3]))) # bottom plane normal vector
            Frustum.append(np.cross((P[4]-P[0]),(P[6]-P[2]))) # left plane normal vector
            nodes = {}
            # Always pick against all mesh nodes. mesh.external is only for
            # display-list filtering; using it here makes volume-element
            # selection impossible (every element node must be picked).
            meshnodes = self.currentDisplayList['mesh'].nodes
            skip_nodes, _skip_elms = self._meshPickSkip(self.currentDisplayList['mesh'])
            for node in meshnodes:
                if node in skip_nodes:
                    continue
                if self.modelCentered:
                    point_to_check = np.array([self.currentDisplayList['mesh'].nodes[node].coord[0][0]+self.coordSys0_centered.origin.x(),
                                               self.currentDisplayList['mesh'].nodes[node].coord[1][0]+self.coordSys0_centered.origin.y(),
                                               self.currentDisplayList['mesh'].nodes[node].coord[2][0]+self.coordSys0_centered.origin.z()])
                else:
                    point_to_check = np.array([self.currentDisplayList['mesh'].nodes[node].coord[0][0],
                                               self.currentDisplayList['mesh'].nodes[node].coord[1][0],
                                               self.currentDisplayList['mesh'].nodes[node].coord[2][0]])
                if np.dot(P[0]-point_to_check,Frustum[0]) < 0:
                    pass
                elif np.dot(P[1]-point_to_check,Frustum[1]) < 0:
                    pass
                elif np.dot(P[3]-point_to_check,Frustum[2]) < 0:
                    pass
                elif np.dot(P[2]-point_to_check,Frustum[3]) < 0:
                    pass
                else:
                    nodes[node] = self.currentDisplayList['mesh'].nodes[node]
            return nodes


    def drawRectangle(self):
        glLineWidth(2.0)
        glColor3f(0., 0., 0.)

        glEnable(GL_LINE_STIPPLE)
        factor = 3
        pattern = 0x5555
        glLineStipple(factor, pattern)
 
        glBegin(GL_LINE_LOOP)
        glVertex2f(self.selectionRectangleStart[0], self.selectionRectangleStart[1])
        glVertex2f(self.selectionRectangleEnd[0],   self.selectionRectangleStart[1])
        glVertex2f(self.selectionRectangleEnd[0],   self.selectionRectangleEnd[1])
        glVertex2f(self.selectionRectangleStart[0], self.selectionRectangleEnd[1])
        glEnd()

        glDisable(GL_LINE_STIPPLE)


    def drawGeometryTree(self):
        '''
    Write up a tree of geometries with
    mesh, nodes and elements.
    '''
        pass

        
    def drawMeshTree(self,mesh=None):
        '''
    Write up a tree of current mesh properties,
    with nodes, elements, section assignments,
    solutions, boundaries, constraints and loads.
    '''
        inset = 350
        if mesh != None and not hasattr(mesh,'is3D'):
            for solution in self.model.meshes[self.currentMesh].solutions:
                length = len(solution)+len(self.model.meshes[self.currentMesh].solutions[solution]['Type'])
                if length > 25:
                    inset = 400
                length = 1
                for boundary in self.model.meshes[self.currentMesh].solutions[solution]['Boundaries']:
                    length = len(boundary)+len(self.model.meshes[self.currentMesh].solutions[solution]['Boundaries'][boundary]['Type'])
                for constraint in self.model.meshes[self.currentMesh].solutions[solution]['Constraints']:
                    len2 = len(constraint)+len(self.model.meshes[self.currentMesh].solutions[solution]['Constraints'][constraint]['Type'])
                    if len2 > length:
                        length = len2
                for load in self.model.meshes[self.currentMesh].solutions[solution]['Loads']:
                    len2 = len(load)+len(self.model.meshes[self.currentMesh].solutions[solution]['Loads'][load]['Type'])
                    if len2 > length:
                        length = len2
                if length > 32:
                    inset = 540
                elif length > 24:
                    inset = 480
                elif length > 16:
                    inset = 420
                else:
                    pass
        h = int((self.height/2.)-180)
        w = int(self.width-inset)
#        glColor3f(1., 1., 1.)
        glColor3f(0., 0., 0.)
        if mesh == None:
            self.renderText(w, h, 'No mesh selected', QtGui.QFont( 'helvetica', 14 ))
        elif hasattr(mesh,'is3D') or self.currentMesh == 'None':
            self.renderText(w, h, 'Mesh from results:', QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h+20, 'Copy into a new mesh', QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h+40, 'by creating an element', QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h+60, 'set of this mesh in', QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h+80, 'order to use in a new', QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h+100, 'finite element analysis.', QtGui.QFont( 'helvetica', 14 ))
        elif len(self.model.meshes[self.currentMesh].elements) == 0:
            self.renderText(w, h, 'Mesh ['+self.currentMesh+']', QtGui.QFont( 'helvetica', 14 ))
        else:
            self.renderText(w, h, 'Mesh ['+self.currentMesh+']', QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h+22, '  |-- Nodes    [%d ... %d]' %       (min(mesh.nodes.keys()),max(mesh.nodes.keys())), QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h+34, '  -', QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h+46, '  |-- Elements [%d ... %d]' % (min(mesh.elements.keys()),max(mesh.elements.keys())), QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h+58, '  -', QtGui.QFont( 'helvetica', 14 ))
            h += 70
            if mesh.sections_applied:
                self.renderText(w, h, '  |-- Sections (Applied)',     QtGui.QFont( 'helvetica', 14 ))
            else:
                self.renderText(w, h, '  |-- Sections (Not Applied)', QtGui.QFont( 'helvetica', 14 ))
            for section in mesh.sections:
                h += 20
                self.renderText(w, h, '  |    |-- '+section, QtGui.QFont( 'helvetica', 14 ))
            h += 24
            self.renderText(w, h-12, '  -', QtGui.QFont( 'helvetica', 14 ))
            self.renderText(w, h, '  |-- Solutions', QtGui.QFont( 'helvetica', 14 ))
            sol_num = len(mesh.solutions)
            for solution in mesh.solutions:
                if sol_num == 1:
                    h += 20
                    self.renderText(w, h, '       |-- '+solution+' ('+mesh.solutions[solution]['Type']+')', QtGui.QFont( 'helvetica', 14 ))
                    h += 20
                    self.renderText(w, h, '            |-- boundaries', QtGui.QFont( 'helvetica', 14 ))
                    if len(mesh.solutions[solution]['Boundaries']) != 0:
                        for boundary in mesh.solutions[solution]['Boundaries']:
                            h += 20
                            self.renderText(w, h, '            |    |-- '+boundary+' ('+mesh.solutions[solution]['Boundaries'][boundary]['Type']+')', QtGui.QFont( 'helvetica', 14 ))
                    h += 20
                    self.renderText(w, h, '            |-- constraints', QtGui.QFont( 'helvetica', 14 ))
                    if len(mesh.solutions[solution]['Constraints']) != 0:
                        for constraint in mesh.solutions[solution]['Constraints']:
                            h += 20
                            self.renderText(w, h, '            |    |-- '+constraint+' ('+mesh.solutions[solution]['Constraints'][constraint]['Type']+')', QtGui.QFont( 'helvetica', 14 ))
                    h += 20
                    self.renderText(w, h, '            |-- loads', QtGui.QFont( 'helvetica', 14 ))
                    if len(mesh.solutions[solution]['Loads']) != 0:
                        for load in mesh.solutions[solution]['Loads']:
                            h += 20
                            self.renderText(w, h, '                 |-- '+load+' ('+mesh.solutions[solution]['Loads'][load]['Type']+')', QtGui.QFont( 'helvetica', 14 ))
                else:
                    sol_num -= 1
                    h += 20
                    self.renderText(w, h, '       |-- '+solution+' ('+mesh.solutions[solution]['Type']+')', QtGui.QFont( 'helvetica', 14 ))
                    h += 20
                    self.renderText(w, h, '       |    |-- boundaries', QtGui.QFont( 'helvetica', 14 ))
                    if len(mesh.solutions[solution]['Boundaries']) != 0:
                        for boundary in mesh.solutions[solution]['Boundaries']:
                            h += 20
                            self.renderText(w, h, '       |    |    |-- '+boundary+' ('+mesh.solutions[solution]['Boundaries'][boundary]['Type']+')', QtGui.QFont( 'helvetica', 14 ))
                    h += 20
                    self.renderText(w, h, '       |    |-- constraints', QtGui.QFont( 'helvetica', 14 ))
                    if len(mesh.solutions[solution]['Constraints']) != 0:
                        for constraint in mesh.solutions[solution]['Constraints']:
                            h += 20
                            self.renderText(w, h, '       |    |    |-- '+constraint+' ('+mesh.solutions[solution]['Constraints'][constraint]['Type']+')', QtGui.QFont( 'helvetica', 14 ))
                    h += 20
                    self.renderText(w, h, '       |    |-- loads', QtGui.QFont( 'helvetica', 14 ))
                    if len(mesh.solutions[solution]['Loads']) != 0:
                        for load in mesh.solutions[solution]['Loads']:
                            h += 20
                            self.renderText(w, h, '       |         |-- '+load+' ('+mesh.solutions[solution]['Loads'][load]['Type']+')', QtGui.QFont( 'helvetica', 14 ))


    def drawLegend(self,max_val,min_val,shear_bend=[False, False]):
        '''
    Draw legend using maximum and minimum values
    for the contour plot rendered. Displacements,
    Stresses, Strains or Nodeforces.
    '''
        glColor3f(1., 1., 1.)
        c1 = (self.width-220, int(self.height/2.)+200)
        c2 = (self.width-220, int(self.height/2.)-230)
        c3 = (self.width-20,  int(self.height/2.)-230)
        c4 = (self.width-20,  int(self.height/2.)+200)
        corners = (c1,c2,c3,c4)
        glRectf(c1[0], c1[1], c3[0], c3[1])
        glColor3f(0., 0., 0.)
        for i in range(4):
            glBegin(GL_LINES)
            glVertex2f(corners[i-1][0], corners[i-1][1])
            glVertex2f(corners[i][0], corners[i][1])
            glEnd()

        disp_colors = list(RAINBOW_COLORS)
        if shear_bend[0]:
            sc = (0.8, 0.4, 0.1)
            disp_colors = [ sc, sc, sc, sc, sc, sc, sc, sc, sc, sc, sc, sc, sc ]
        if shear_bend[1]:
            bc = (0.5, 0.1, 0.5)
            disp_colors = [ bc, bc, bc, bc, bc, bc, bc, bc, bc, bc, bc, bc, bc ]
        glColor3f(disp_colors[0][0], disp_colors[0][1], disp_colors[0][2])
        glRectf(self.width-80, int(self.height/2.)+180, self.width-40, int(self.height/2.)+150)
        glColor3f(disp_colors[1][0], disp_colors[1][1], disp_colors[1][2])
        glRectf(self.width-80, int(self.height/2.)+150, self.width-40, int(self.height/2.)+120)
        glColor3f(disp_colors[2][0], disp_colors[2][1], disp_colors[2][2])
        glRectf(self.width-80, int(self.height/2.)+120, self.width-40, int(self.height/2.)+ 90)
        glColor3f(disp_colors[3][0], disp_colors[3][1], disp_colors[3][2])
        glRectf(self.width-80, int(self.height/2.)+ 90, self.width-40, int(self.height/2.)+ 60)
        glColor3f(disp_colors[4][0], disp_colors[4][1], disp_colors[4][2])
        glRectf(self.width-80, int(self.height/2.)+ 60, self.width-40, int(self.height/2.)- 30)
        glColor3f(disp_colors[5][0], disp_colors[5][1], disp_colors[5][2])
        glRectf(self.width-80, int(self.height/2.)- 30, self.width-40, int(self.height/2.)-  0)
        glColor3f(disp_colors[6][0], disp_colors[6][1], disp_colors[6][2])
        glRectf(self.width-80, int(self.height/2.)-  0, self.width-40, int(self.height/2.)- 30)
        glColor3f(disp_colors[7][0], disp_colors[7][1], disp_colors[7][2])
        glRectf(self.width-80, int(self.height/2.)- 30, self.width-40, int(self.height/2.)- 60)
        glColor3f(disp_colors[8][0], disp_colors[8][1], disp_colors[8][2])
        glRectf(self.width-80, int(self.height/2.)- 60, self.width-40, int(self.height/2.)- 90)
        glColor3f(disp_colors[9][0], disp_colors[9][1], disp_colors[9][2])
        glRectf(self.width-80, int(self.height/2.)- 90, self.width-40, int(self.height/2.)-120)
        glColor3f(disp_colors[10][0], disp_colors[10][1], disp_colors[10][2])
        glRectf(self.width-80, int(self.height/2.)-120, self.width-40, int(self.height/2.)-150)
        glColor3f(disp_colors[11][0], disp_colors[11][1], disp_colors[11][2])
        glRectf(self.width-80, int(self.height/2.)-150, self.width-40, int(self.height/2.)-180)
        glColor3f(disp_colors[12][0], disp_colors[12][1], disp_colors[12][2])
        glRectf(self.width-80, int(self.height/2.)-180, self.width-40, int(self.height/2.)-210)

        # values
        glColor3f(0., 0., 0.)
        self.renderText(self.width-190, int(self.height/2.)-185, '%6.3E' % (max_val), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)-155, '%6.3E' % (min_val+(max_val-min_val)*11./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)-125, '%6.3E' % (min_val+(max_val-min_val)*10./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)- 95, '%6.3E' % (min_val+(max_val-min_val)*9./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)- 65, '%6.3E' % (min_val+(max_val-min_val)*8./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)- 35, '%6.3E' % (min_val+(max_val-min_val)*7./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)-  5, '%6.3E' % (min_val+(max_val-min_val)*6./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)+ 25, '%6.3E' % (min_val+(max_val-min_val)*5./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)+ 55, '%6.3E' % (min_val+(max_val-min_val)*4./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)+ 85, '%6.3E' % (min_val+(max_val-min_val)*3./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)+115, '%6.3E' % (min_val+(max_val-min_val)*2./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)+145, '%6.3E' % (min_val+(max_val-min_val)*1./12.), QtGui.QFont( 'helvetica', 13 ) )
        self.renderText(self.width-190, int(self.height/2.)+175, '%6.3E' % (min_val), QtGui.QFont( 'helvetica', 13 ) )


    def writeInfo(self,solution,result=None,subresult=None,info=None):
        '''
    Write info about current solution
    and/or result in a 2D overlay.
    '''
        glColor3f(1., 1., 1.)
        c1 = (int(self.width/3)-80, self.height-10)
        c2 = (int(self.width/3)-80, self.height-120)
        c3 = (int(self.width/3)+350, self.height-120)
        c4 = (int(self.width/3)+350, self.height-10)
        corners = (c1,c2,c3,c4)
        glRectf(c1[0], c1[1], c3[0], c3[1])
        glColor3f(0., 0., 0.)
        for i in range(4):
            glBegin(GL_LINES)
            glVertex2f(corners[i-1][0], corners[i-1][1])
            glVertex2f(corners[i][0], corners[i][1])
            glEnd()
        glColor3f(0., 0., 0.)
        self.renderText(int(self.width/3)-60, self.height-90, 'Solution: '+solution, QtGui.QFont( 'helvetica', 15 ) )
        if result == None:
            pass
        else:
            if subresult == None:
                self.renderText(int(self.width/3)-60, self.height-60, 'Result: '+result, QtGui.QFont( 'helvetica', 15 ) )
                self.renderText(int(self.width/3)-60, self.height-30, 'Deform scale factor: '+str(self.model.scale_factor), QtGui.QFont( 'helvetica', 15 ) )
            else:
                if self.viewAverage and result == 'stress':
                    self.renderText(int(self.width/3)-60, self.height-60, 'Result: '+result+', '+subresult+' (AVG)', QtGui.QFont( 'helvetica', 15 ) )
                elif result == 'energydensity':
                    self.renderText(int(self.width/3)-60, self.height-60, 'Result: Strain Energy Density, '+subresult, QtGui.QFont( 'helvetica', 15 ) )
                elif result == 'modeshapes':
                    self.renderText(int(self.width/3)-60, self.height-60, 'Result: Mode Shapes, '+subresult, QtGui.QFont( 'helvetica', 15 ) )
                else:
                    self.renderText(int(self.width/3)-60, self.height-60, 'Result: '+result+', '+subresult, QtGui.QFont( 'helvetica', 15 ) )
                self.renderText(int(self.width/3)-60, self.height-30, 'Deform scale factor: '+str(self.model.scale_factor), QtGui.QFont( 'helvetica', 15 ) )
                if info != None:
                    self.renderText(60, 60, info, QtGui.QFont( 'helvetica', 15 ) )
        









