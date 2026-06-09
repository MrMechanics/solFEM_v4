#
#
#   viewer.py
#  ---------------
#   This is the viewer module. It holds the viewer object,
#   which renders geometry, nodes, elements, constraints,
#   loads, boundary conditions, text, etc...
#   The viewer is interactive, letting the user select,
#   unselect, rotate, zoom and change views using keyboard
#   shortcuts.




from cameras import *
from geometries import *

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


import math

import numpy as np

_PICK_DRAG_PX = 12
# Qt wheel angleDelta is typically ±120 per notch; was 0.48 per unit (×3 = 1.44).
_WHEEL_ZOOM_PIXELS_PER_DELTA = 1.44
# Selected CAD faces in mesh mode (see-through volume mesh underneath).
_MESH_FACE_SELECT_ALPHA = 0.7


class Viewer(QGLWidget):
    '''
3D viewer for rendering the geometry
and mesh with or without contour plots,
animations, loads, etc.
'''
    def __init__(self, interface):
        QGLWidget.__init__(self, interface)
        
        self.interface = interface
        self.model = interface.model
        
        self.setMouseTracking(True)
        self.setFocusPolicy(QtCore.Qt.StrongFocus)
        self.setMinimumSize(500, 500)
        self.width = 100
        self.height = 100

        self.viewAssembly = False
        self.viewGeometry = True
        self.viewMesh = False
        self.viewBoundaries = False
        self.viewConstraints = False
        self.viewLoads = False
        self.viewSolutions = False
        self.viewResults = False
        self.viewOrigin = False
        self.viewNodes = False
        self.viewSeeds = False
        self.viewShaded = True
        self.viewWireframe = False
        self.viewAveraged = False
        self.viewMeshTree = True
        self.viewAnimate = True
        self.viewFrame = 0
        self.viewUndeformedReference = False
        self.veiwFrameRising = True
        self.viewAnimationSpeed = [0.05+(0.005**2)*math.sin((math.pi*i)/12) for i in range(7)]
        self.viewAnimationSpeed = self.viewAnimationSpeed[::-1]
        self.viewAnimationSpeed += self.viewAnimationSpeed[:0:-1]
        self._eigen_timer = QtCore.QTimer(self)
        self._eigen_timer.timeout.connect(self._on_eigen_animation_tick)
        # Rebuild heavy results display lists in paintGL where GL context
        # is already current; this avoids long makeCurrent stalls.
        self._defer_results_rebuild = False
        self._allow_sync_results_rebuild = False
        self._suspend_results_rebuild = False
        self.viewLoadingMessage = False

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
        # P (keyboard): show pick tolerance around the point-pick ray (see also Interface.keyPressEvent).
        self.debug_show_pick_volume = False
        self._debug_pick_mouse_xy = (None, None)
        self._pick_debug_quadric = None
        self._pick_debug_quadric_wire = None
        # instance_id -> 'normal' | 'wireframe' | 'hidden' (legacy pick-through)
        self._instance_pick_style = {}
        # Assembly instances drawn wireframe and skipped for CAD face/line/point picks.
        self._hidden_for_selection = set()

        self.colors = {'background_pre':    (0.73046875, 0.73046875, 0.73046875, 1.0),
                       'background_post':   (0.73046875, 0.73046875, 0.73046875, 1.0),
                       'boundaries':        (0.,         0.6328125,  0.90625,    1.0),
                       'boundaries_rot':    (0.59765625, 0.84765625, 0.9140625,  1.0),
                       'loads':             (0.92578125, 0.109375,   0.140625,   1.0),
                       'constraints':       (0.99609375, 0.49609375, 0.15234375, 1.0)}
        self.currentDisplayList = { 'part':          'None',
                                    'solution':      'None',
                                    'result':        'None',
                                    'subresult':     'None',
                                    'info':          'None',
                                    'avg_info':      'None',
                                    'max_val':         None,
                                    'min_val':         None,
                                    'avg_max_val':     None,
                                    'avg_min_val':     None,
                                    'view_radius':       2,
                                    'view_scope':   {'max': [ 1., 1., 1.],
                                                     'min': [-1.,-1.,-1.] },
                                    'displayLists': {'orientation':  None,
                                                     'nodes':        None,
                                                     'wireframe':    None,
                                                     'elements':     None,
                                                     'seeds':        None,
                                                     'lines':        None,
                                                     'faces':        None,
                                                     'average':      None }}

        self.camera = Camera()
        self.camera.setSceneRadius( self.currentDisplayList['view_radius'] )
        self.camera.reset()
        self.modelCentered = False

        self.coordSys0 = CoordSys3D(Point3D(0.,0.,0.),Vector3D(1.,0.,0.),Vector3D(0.,1.,0.))
        self.coordSys0_centered = self.coordSys0

    def keyPressEvent(self, e):
        if e.key() == QtCore.Qt.Key_P and e.modifiers() == QtCore.Qt.NoModifier:
            self._toggle_pick_debug_volume()
            e.accept()
            return
        super(Viewer, self).keyPressEvent(e)

    def _toggle_pick_debug_volume(self):
        self.debug_show_pick_volume = not bool(getattr(self, 'debug_show_pick_volume', False))
        state = 'ON' if self.debug_show_pick_volume else 'OFF'
        if self.debug_show_pick_volume:
            mx, my = getattr(self, '_debug_pick_mouse_xy', (None, None))
            if mx is None or my is None:
                self._debug_pick_mouse_xy = (max(self.width // 2, 0), max(self.height // 2, 0))
        print(f'[viewer] Point-pick debug volume: {state} (P). Follows cursor in Point mode + geometry on.')
        self.update()



    def _part_axis_aligned_bounds(self, part):
        '''Axis-aligned bounds for part/instance picking (mesh or CAD).'''
        if part is None:
            return None, None
        if part.mesh and part.mesh.nodes:
            pts = np.array(
                [n.coord[:3] for n in part.mesh.nodes.values()], dtype=np.float64)
            return np.min(pts, axis=0), np.max(pts, axis=0)
        if getattr(part, 'x_min', None) is not None:
            bmn = np.array([part.x_min, part.y_min, part.z_min], dtype=np.float64)
            bmx = np.array([part.x_max, part.y_max, part.z_max], dtype=np.float64)
            return bmn, bmx
        if part.lines:
            pts = []
            for line in part.lines.values():
                for p in line.points:
                    pts.append([p.x(), p.y(), p.z()])
            if pts:
                pts = np.array(pts, dtype=np.float64)
                return np.min(pts, axis=0), np.max(pts, axis=0)
        return None, None

    def _geometry_selection_active(self):
        '''True when CAD point/line/face selection should work or display.'''
        return self.viewGeometry or self.viewMesh

    def _mesh_transparent_face_selection(self):
        '''In mesh mode draw selected faces as translucent red over the volume mesh.'''
        return self.viewMesh and not self.viewGeometry

    def _gl_draw_face_triangles(self, face, alpha=1.0):
        '''Shaded triangles for one geometry face (part-local coordinates).'''
        gm = getattr(face, 'g_mesh', None) or {}
        nodes = gm.get('nodes')
        elms = gm.get('elements', {}) or {}
        if not nodes or not elms:
            return
        if alpha < 1.0:
            c = self.model.colors['selected_faces']
            glColor4f(c[0], c[1], c[2], float(alpha))
        for _e in elms:
            elm = elms[_e]
            glBegin(GL_TRIANGLES)
            glVertex3f(nodes[elm[0]][0], nodes[elm[0]][1], nodes[elm[0]][2])
            glVertex3f(nodes[elm[1]][0], nodes[elm[1]][1], nodes[elm[1]][2])
            glVertex3f(nodes[elm[2]][0], nodes[elm[2]][1], nodes[elm[2]][2])
            glEnd()
            glBegin(GL_TRIANGLES)
            glVertex3f(nodes[elm[2]][0], nodes[elm[2]][1], nodes[elm[2]][2])
            glVertex3f(nodes[elm[1]][0], nodes[elm[1]][1], nodes[elm[1]][2])
            glVertex3f(nodes[elm[0]][0], nodes[elm[0]][1], nodes[elm[0]][2])
            glEnd()

    def _draw_selected_faces_fill(self, transparent):
        '''Fill selected CAD faces (opaque in geometry mode, translucent in mesh mode).'''
        alpha = _MESH_FACE_SELECT_ALPHA if transparent else 1.0
        if transparent:
            glEnable(GL_BLEND)
            glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
            glEnable(GL_POLYGON_OFFSET_FILL)
            glPolygonOffset(-1.0, -1.0)
            glDepthMask(GL_FALSE)
        else:
            c = self.model.colors['selected_faces']
            glColor3f(c[0], c[1], c[2])
        for face in self.model.selected_faces.values():
            self._gl_draw_face_triangles(face, alpha=alpha)
        if transparent:
            glDepthMask(GL_TRUE)
            glDisable(GL_POLYGON_OFFSET_FILL)
            glDisable(GL_BLEND)

    def _draw_selected_geometry_overlay(self, transparent_faces):
        '''Red highlight for selected CAD points, lines, and faces (part-local).'''
        dl_pt = self.model.displayLists.get('selected_geometry_points')
        dl_ln = self.model.displayLists.get('selected_lines')
        dl_fc = self.model.displayLists.get('selected_faces')
        if self.model.selectOption == 'point' and dl_pt:
            glCallList(dl_pt)
        elif self.model.linesSelected and dl_ln:
            glCallList(dl_ln)
        elif self.model.facesSelected:
            if dl_ln:
                glCallList(dl_ln)
            if transparent_faces:
                self._draw_selected_faces_fill(transparent=True)
            elif dl_fc:
                glCallList(dl_fc)

    def paintGL(self):
        '''
    Draw all the graphics in the viewer.
    First the triad to show the current view angle,
    then the current pre-built 3D displaylists,
    and finally the 2D informational text overlay.
    '''
        # Render all 3D objects in viewer
        # -------------------------------
        self._bind_and_cache_main_view_matrices()

        bg_key = 'background_post' if self.viewResults else 'background_pre'
        bg = self.colors[bg_key]
        glClearColor(bg[0], bg[1], bg[2], bg[3])
        glClear( GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT )

        glDepthFunc( GL_LEQUAL )
        glEnable( GL_DEPTH_TEST )
        glEnable( GL_CULL_FACE )
        glFrontFace( GL_CCW )
        glEnable( GL_LIGHTING )
        glEnable( GL_LIGHT0 )
        glEnable( GL_NORMALIZE )
        glShadeModel( GL_SMOOTH )
        
        # for transparent shear and bending moment diagrams
        glEnable(GL_BLEND)
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)

        if self.viewOrigin:
            glLineWidth(5.0)
            glColor(1.0, 0.0, 0.0)
            glBegin(GL_LINES)
            glVertex(0.,0.,0.)
            glVertex(0.15*self.currentDisplayList['view_radius'], 0., 0.)
            glEnd()
            glColor(0.0, 1.0, 0.0)
            glBegin(GL_LINES)
            glVertex(0.,0.,0.)
            glVertex(0.,0.15*self.currentDisplayList['view_radius'], 0.)
            glEnd()
            glColor(0.0, 0.0, 1.0)
            glBegin(GL_LINES)
            glVertex(0.,0.,0.)
            glVertex(0., 0., 0.15*self.currentDisplayList['view_radius'])
            glEnd()



        # Render all of the 3D model
        # --------------------------
        cDL = self.currentDisplayList

        if self.viewGeometry:
            if self.viewAssembly and len(self.model.part_instances) > 0:
                self._draw_assembly_geometry()
            elif self.viewWireframe:
                self._safe_gl_call_list(cDL['displayLists']['lines'])
            else:
                if cDL['displayLists']['faces'] != None:
                    # Push filled faces slightly back so feature lines stay visible.
                    glEnable(GL_POLYGON_OFFSET_FILL)
                    glPolygonOffset(1.0, 1.0)
                    self._safe_gl_call_list(cDL['displayLists']['faces'])
                    glDisable(GL_POLYGON_OFFSET_FILL)
                glDisable(GL_LIGHTING)
                self._safe_gl_call_list(cDL['displayLists']['lines'])
                if self.viewSeeds:
                    self._safe_gl_call_list(cDL['displayLists']['seeds'])
                glEnable(GL_LIGHTING)

        if self.viewMesh:
            if self.viewAssembly and len(self.model.part_instances) > 0:
                self._draw_assembly_mesh()
            elif self.viewWireframe:
                self._safe_gl_call_list(cDL['displayLists']['wireframe'])
            else:
                if self.viewAveraged:
                    self._safe_gl_call_list(cDL['displayLists']['average'])
                else:
                    if cDL['displayLists']['elements'] != None:
                        glEnable(GL_POLYGON_OFFSET_FILL)
                        glPolygonOffset(1.0, 1.0)
                        self._safe_gl_call_list(cDL['displayLists']['elements'])
                        glDisable(GL_POLYGON_OFFSET_FILL)
                glDisable(GL_LIGHTING)
                self._safe_gl_call_list(cDL['displayLists']['wireframe'])
                if self.viewNodes:
                    self._safe_gl_call_list(cDL['displayLists']['nodes'])
                glEnable(GL_LIGHTING)
        
        if self.viewSolutions and self.viewBoundaries:
            self._draw_boundary_glyphs()
        
        if self.viewConstraints or self.viewAssembly or self.viewGeometry or self.viewMesh:
            self._draw_constraint_glyphs()
        
        if self.viewSolutions and self.viewLoads:
            self._draw_load_glyphs()
        
        if self.viewSolutions:
            pass
        
        if self.viewResults:
            session = getattr(self.model, 'out_results', None)
            if (not self._suspend_results_rebuild) and (
                    self._defer_results_rebuild or (
                    session is not None and getattr(session, '_display_dirty', False))):
                self._allow_sync_results_rebuild = True
                try:
                    self.updateDisplayList()
                finally:
                    self._allow_sync_results_rebuild = False
                    self._defer_results_rebuild = False
            self._draw_results_scene(cDL)

        # Render what is selected (local part coords; instance transform when in assembly)
        # --------------------------
        gid = getattr(self.model, 'selected_geometry_instance_id', None)
        mid = getattr(self.model, 'selected_mesh_instance_id', None)

        def _with_part_instance(instance_id, draw_fn):
            if instance_id is None:
                draw_fn()
                return
            inst = next((i for i in self.model.part_instances if i.id == instance_id), None)
            if inst is None:
                draw_fn()
                return
            glPushMatrix()
            glMultMatrixf(inst.transform.m)
            draw_fn()
            glPopMatrix()

        geom_overlay = (
            (self.model.selectOption == 'point' and self.model.displayLists.get('selected_geometry_points'))
            or (self.model.linesSelected and self.model.displayLists.get('selected_lines'))
            or self.model.facesSelected
        )
        if self._geometry_selection_active() and geom_overlay:
            glDisable(GL_LIGHTING)
            transparent_faces = self._mesh_transparent_face_selection()
            specs = getattr(self.model, '_selected_face_overlay_specs', None)
            iid_lines = self.model.selected_geometry_instance_id
            dl_pt = self.model.displayLists.get('selected_geometry_points')
            dl_ln = self.model.displayLists.get('selected_lines')

            if self.model.facesSelected and specs:
                if self.model.selectOption == 'point' and dl_pt:
                    _with_part_instance(gid, lambda: glCallList(dl_pt))
                elif self.model.linesSelected and dl_ln:
                    _with_part_instance(gid, lambda: glCallList(dl_ln))
                for iid, face in specs:
                    def draw_face_overlay(f=face, trans=transparent_faces):
                        if trans:
                            glEnable(GL_BLEND)
                            glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
                            glEnable(GL_POLYGON_OFFSET_FILL)
                            glPolygonOffset(-1.0, -1.0)
                            glDepthMask(GL_FALSE)
                            self._gl_draw_face_triangles(
                                f, alpha=_MESH_FACE_SELECT_ALPHA)
                            glDepthMask(GL_TRUE)
                            glDisable(GL_POLYGON_OFFSET_FILL)
                            glDisable(GL_BLEND)
                        else:
                            self._gl_draw_face_triangles(f)
                    _with_part_instance(iid, draw_face_overlay)
            elif (self.model.linesSelected and dl_ln and iid_lines
                  and self.viewAssembly and len(self.model.part_instances) > 0):
                _with_part_instance(iid_lines, lambda: glCallList(dl_ln))
            else:
                _with_part_instance(
                    gid,
                    lambda: self._draw_selected_geometry_overlay(transparent_faces))
            glEnable(GL_LIGHTING)

        mesh_overlay = (
            (self.model.nodesSelected and self.model.displayLists.get('selected_nodes'))
            or (self.model.elementsSelected and self.model.displayLists.get('selected_elements'))
        )
        if self.viewMesh and mesh_overlay:
            def _draw_mesh_sel():
                dl_n = self.model.displayLists.get('selected_nodes')
                dl_e = self.model.displayLists.get('selected_elements')
                if self.model.nodesSelected and dl_n:
                    glCallList(dl_n)
                if self.model.elementsSelected and dl_e:
                    glCallList(dl_e)

            glDisable(GL_LIGHTING)
            _with_part_instance(mid, _draw_mesh_sel)
            glEnable(GL_LIGHTING)

        if (getattr(self, 'debug_show_pick_volume', False) and self.viewGeometry
                and self.model.selectOption == 'point'):
            mx, my = getattr(self, '_debug_pick_mouse_xy', (None, None))
            if mx is not None and my is not None:
                glDisable(GL_LIGHTING)
                glDisable(GL_CULL_FACE)
                glEnable(GL_BLEND)
                glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
                glDepthMask(GL_FALSE)
                if self.viewAssembly and len(self.model.part_instances) > 0:
                    for inst in self.model.part_instances:
                        if not inst.visible:
                            continue
                        part = self.model.parts.get(inst.part_name)
                        if part is None:
                            continue
                        data = self._compute_debug_pick_volume_for_screen(mx, my, inst=inst)
                        if data is None:
                            continue
                        glPushMatrix()
                        glMultMatrixf(inst.transform.m)
                        self._draw_debug_pick_volume_shapes(data)
                        glPopMatrix()
                else:
                    data = self._compute_debug_pick_volume_for_screen(mx, my, inst=None)
                    if data is not None:
                        self._draw_debug_pick_volume_shapes(data)
                glDepthMask(GL_TRUE)
                glDisable(GL_BLEND)
                glEnable(GL_CULL_FACE)
                glEnable(GL_LIGHTING)

        # Draw RGB triad in left corner
        # -----------------------------
        glDisable(GL_LIGHTING)
        glViewport(0, 0, self.width//3, self.height//3)
        if self.modelCentered:
            glTranslatef((self.currentDisplayList['view_scope']['max'][0]+self.currentDisplayList['view_scope']['min'][0])/2.,
                         (self.currentDisplayList['view_scope']['max'][1]+self.currentDisplayList['view_scope']['min'][1])/2.,
                         (self.currentDisplayList['view_scope']['max'][2]+self.currentDisplayList['view_scope']['min'][2])/2.)

        view_length = -(self.camera.position - self.camera.target).length() * 0.5
        arm_world = abs(view_length) * 0.2
        fwd = self.camera.target - self.camera.position
        if fwd.length() > 1e-12:
            right = (fwd.normalized() ^ self.camera.up).normalized()
        else:
            right = Vector3D(1.0, 0.0, 0.0)

        glPushMatrix()
        glTranslatef(-right.x() * arm_world, -right.y() * arm_world, -right.z() * arm_world)

        _tri_x = (166 / 255.0, 55 / 255.0, 55 / 255.0)
        _tri_y = (62 / 255.0, 148 / 255.0, 69 / 255.0)
        _tri_z = (59 / 255.0, 114 / 255.0, 156 / 255.0)

        glLineWidth(5.0)
        glColor3f(_tri_x[0], _tri_x[1], _tri_x[2])
        # X-dir
        glBegin(GL_LINES)
        glVertex( self.camera.target.x(), self.camera.target.y(), self.camera.target.z())
        glVertex( self.camera.target.x() - 1.*view_length*0.2, self.camera.target.y(), self.camera.target.z())
        glEnd()
        glColor3f(_tri_y[0], _tri_y[1], _tri_y[2])
        # Y-dir
        glBegin(GL_LINES)
        glVertex( self.camera.target.x(), self.camera.target.y(), self.camera.target.z())
        glVertex( self.camera.target.x(), self.camera.target.y() - 1.*view_length*0.2, self.camera.target.z())
        glEnd()
        glColor3f(_tri_z[0], _tri_z[1], _tri_z[2])
        # Z-dir
        glBegin(GL_LINES)
        glVertex( self.camera.target.x(), self.camera.target.y(), self.camera.target.z())
        glVertex( self.camera.target.x(), self.camera.target.y(), self.camera.target.z() - 1.*view_length*0.2)
        glEnd()

        glLineWidth(2.0)
        glColor3f(_tri_x[0], _tri_x[1], _tri_x[2])
        # 3D-X
        glBegin(GL_LINES)
        glVertex( self.camera.target.x() - view_length*0.25, self.camera.target.y() - view_length*0.02, self.camera.target.z() + view_length*0.01)
        glVertex( self.camera.target.x() - view_length*0.21, self.camera.target.y() + view_length*0.02, self.camera.target.z() - view_length*0.01)
        glEnd()
        glBegin(GL_LINES)
        glVertex( self.camera.target.x() - view_length*0.21, self.camera.target.y() - view_length*0.02, self.camera.target.z() - view_length*0.01)
        glVertex( self.camera.target.x() - view_length*0.25, self.camera.target.y() + view_length*0.02, self.camera.target.z() + view_length*0.01)
        glEnd()
        glColor3f(_tri_y[0], _tri_y[1], _tri_y[2])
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
        glColor3f(_tri_z[0], _tri_z[1], _tri_z[2])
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

        glPopMatrix()

        glViewport(0, 0, self.width, self.height)
        
        
        
        # Render all 2D overlay
        # ---------------------
        glClear(GL_DEPTH_BUFFER_BIT)
        glMatrixMode(GL_PROJECTION)
        glLoadIdentity()
        gluOrtho2D(0, self.width, self.height, 0)
        glMatrixMode(GL_MODELVIEW)
        glLoadIdentity()


        # change views using left side buttons
        if self.viewAssembly:
            pass
        if self.viewGeometry:
            glColor3f(1., 1., 1.)
            if self.viewAssembly and len(self.model.part_instances) > 0:
                n = len(self.model.part_instances)
                aid = self.model.active_instance_id or ''
                self.renderText(40, self.height-40,
                                'Assembly  (%d instances)  active: %s' % (n, aid),
                                QtGui.QFont('helvetica', 18))
            elif self.model.currentPart != None:
                self.renderText(40, self.height-40, self.model.currentPart.name, QtGui.QFont( 'helvetica', 18 ) )
#            if self.viewMeshTree:
#                self.drawGeometryTree()
        elif self.viewMesh:
            pass
#            if self.viewMeshTree:
#                self.drawMeshTree()
        elif self.viewBoundaries:
            pass
        elif self.viewConstraints:
            pass
        elif self.viewLoads:
            pass            
        elif self.viewSolutions:
            pass
#            if self.viewMeshTree:
#                self.drawMeshTree()
#            if self.model.currentSolution != None:
#                self.writeInfo(self.currentSolution)
        elif self.viewResults:
            sol = self.model.currentResults.get('solution') or ''
            res = self.model.currentResults.get('result') or ''
            sf = getattr(self.model, 'scale_factor', 1.0)
            if res == 'modeshapes':
                from results import parse_mode_index
                sub = self.model.currentResults.get('subresult') or 'Mode1'
                info = ''
                session = getattr(self.model, 'out_results', None)
                if session is not None and session.is_eigenmodes(sol):
                    mode_idx = parse_mode_index(sub)
                    freqs = session.eigenfrequencies(sol)
                    hz = freqs[mode_idx] if 0 <= mode_idx < len(freqs) else 0.0
                    info = '%.4g Hz' % float(hz)
                if not info:
                    info = cDL.get('info') or ''
                overlay = 'Results: %s  |  %s  |  %s  |  scale %.3g' % (
                    sol, sub, info, sf)
            else:
                overlay = 'Results: %s  |  %s  |  scale %.3g' % (sol, res, sf)
            self.renderText(
                40, self.height - 40, overlay, QtGui.QFont('helvetica', 18))
            if res != 'modeshapes' and cDL.get('max_val') is not None:
                from results import draw_color_legend
                title = cDL.get('legend_title') or res
                base_h = min(220, max(160, int(self.height * 0.32)))
                bar_h = int(base_h * 1.5)
                vmin, vmax = cDL.get('min_val'), cDL.get('max_val')
                if res == 'stress' and self.viewAveraged:
                    avg_rng = getattr(self.model, 'results_avg_scalar_range', None)
                    if avg_rng:
                        vmin, vmax = avg_rng
                draw_color_legend(
                    self,
                    16,
                    88,
                    28,
                    bar_h,
                    vmin,
                    vmax,
                    title,
                    n_ticks=13,
                    show_underflow=bool(cDL.get('legend_underflow', False)),
                    show_overflow=bool(cDL.get('legend_overflow', False)),
                )
        else:
            pass


        # draw rectangle of selection
        if self.mouseButtonPressed == True:
            if self.activeSelection == True:
                self.drawRectangle()


        self.sync_eigen_animation_timer()

        # display loading message
        if self.viewLoadingMessage == True:
            glColor3f(1., 1., 1.)
            self.renderText(int(self.width/2.)-50, int(self.height/2.), 'Loading...', QtGui.QFont( 'helvetica', 16 ) )


        glFlush()
        
        


        
    def resizeGL(self, widthInPixels, heightInPixels):
        '''
    Resize the viewer.
    '''
        self.camera.setViewportDimensions(widthInPixels, heightInPixels)
        self.width = widthInPixels
        self.height = heightInPixels
        glViewport(0, 0, widthInPixels, heightInPixels)


    def initializeGL(self):
        '''
    Initialize the viewer.
    '''
        glClearColor(self.colors['background_pre'][0], 
                     self.colors['background_pre'][1], 
                     self.colors['background_pre'][2], 
                     self.colors['background_pre'][3])
        glClearDepth(1.0)
        glEnable(GL_LIGHT0)
        glLightfv(GL_LIGHT0, GL_POSITION, (0.6, 0.5, 1.0, 0.0))
        glLightfv(GL_LIGHT0, GL_DIFFUSE, (0.95, 0.95, 0.95, 1.0))
        glLightfv(GL_LIGHT0, GL_AMBIENT, (0.25, 0.25, 0.25, 1.0))
        glLightfv(GL_LIGHT0, GL_SPECULAR, (0.15, 0.15, 0.15, 1.0))
        glEnable(GL_COLOR_MATERIAL)
        glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE)




    def mouseMoveEvent(self, mouseEvent):
        '''
    FreeCAD-style CAD navigation:
    - Orbit: middle + left (or middle + right; middle may be released after right).
    - Pan: middle only.
    - Zoom: mouse wheel (toward cursor, SolidWorks-style); Ctrl+Shift+right drag (zoom mode).
    - Pan (alt): Ctrl+right drag. Rotate (alt): Shift+right drag.
        '''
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
            self.camera.orbit_trackball(self.oldx, self.oldy, nx, ny)
            self.activeSelection = False
        elif buttons == QtCore.Qt.MidButton:
            self.camera.translateSceneRightAndUp(delta_x, delta_y)
        elif self._rmb_zoom_mode and (buttons & QtCore.Qt.RightButton):
            self.camera.dollyCameraForward(3 * (delta_x + delta_y), False)
        elif self._rmb_pan_mode and (buttons & QtCore.Qt.RightButton):
            self.camera.translateSceneRightAndUp(delta_x, delta_y)
        elif self._rmb_rotate_mode and (buttons & QtCore.Qt.RightButton):
            self.camera.orbit_trackball(self.oldx, self.oldy, nx, ny)
        elif buttons & QtCore.Qt.LeftButton:
            self.activeSelection = True
            self.selectionRectangleEnd = [nx, ny]

        self._debug_pick_mouse_xy = (nx, ny)

        if buttons != QtCore.Qt.NoButton:
            self.update()
        self.oldx = nx
        self.oldy = ny

    def wheelEvent(self, e):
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
        '''
    Clear the model selection variables when the
    left mousebutton is doubble-clicked.
    '''
        def _ensure_dict(attr):
            cur = getattr(self.model, attr, None)
            if cur is None:
                setattr(self.model, attr, {})
            else:
                cur.clear()

        _ensure_dict('selected_nodes')
        _ensure_dict('selected_elements')
        _ensure_dict('selected_lines')
        _ensure_dict('selected_faces')
        _ensure_dict('selected_geometry_points')
        self.model.nodesSelected = False
        self.model.displayLists['selected_nodes'] = None
        self.model.elementsSelected = False
        self.model.displayLists['selected_elements'] = None
        self.model.linesSelected = False
        self.model.displayLists['selected_lines'] = None
        self.model.facesSelected = False
        self.model.displayLists['selected_faces'] = None
        self.model.displayLists['selected_geometry_points'] = None
        self.model.selected_geometry_instance_id = None
        self.model.selected_mesh_instance_id = None
        self.update()


    def mousePressEvent(self, e):
        '''
    Left alone: rectangle selection. Middle + left/right: orbit (FreeCAD CAD style).
        '''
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
                self._debug_pick_mouse_xy = (e.x(), e.y())
                self.activeSelection = True
                self.mouseButtonPressed = True


    def _gl_widget_pixel_size(self):
        '''Qt widget size used with ``glViewport`` (matches ``resizeGL``).'''
        w = int(self.width) if getattr(self, 'width', 0) else 0
        h = int(self.height) if getattr(self, 'height', 0) else 0
        if w < 1 or h < 1:
            w = max(int(self.width()), 1)
            h = max(int(self.height()), 1)
        return w, h

    def _point_on_view_plane_at_pixel(self, wx, wy, depth_world=None):
        '''
        World-space point under ``(wx, wy)`` on the view plane through the look-at
        target (SolidWorks-style zoom anchor). Uses ``gluProject`` depth of the
        target (or ``depth_world``) then ``gluUnProject`` at the cursor — same
        frame as the cached modelview (includes model centering when enabled).
        '''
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
        '''Fallback: ray vs plane through ``camera.target`` (view normal).'''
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
            float(far[0]) - near.x(), float(far[1]) - near.y(), float(far[2]) - near.z())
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

    def mouseReleaseEvent(self, e):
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

        dx = abs(self.selectionRectangleEnd[0] - self.selectionRectangleStart[0])
        dy = abs(self.selectionRectangleEnd[1] - self.selectionRectangleStart[1])
        small_drag = dx <= _PICK_DRAG_PX and dy <= _PICK_DRAG_PX
        pick_modes = ('point', 'part', 'lines', 'faces', 'nodes', 'elements')

        if small_drag and self.model.selectOption in pick_modes:
            ok = self.pick_at_pixel(self.selectionRectangleEnd[0], self.selectionRectangleEnd[1])
            self.model.selectedFeaturesDisplayList()
            self.updateSelected()
            if ok:
                self._report_selection('click')
            else:
                print(f'[click] No hit (mode={self.model.selectOption}, '
                      f'viewGeometry={self.viewGeometry}, viewMesh={self.viewMesh})')
            self.activeSelection = False
            self.update()
            return

        if (self._geometry_selection_active()
                and self.model.selectOption in ('point', 'lines', 'faces', 'volumes')):
            if self.model.selectOption == 'point':
                incoming_pts = self.select()
                if self.activeSHIFT:
                    self.model.selected_geometry_points.update(incoming_pts)
                elif self.activeCTRL:
                    for k in incoming_pts:
                        self.model.selected_geometry_points.pop(k, None)
                else:
                    self.model.selected_geometry_points = incoming_pts
                if len(self.model.selected_geometry_points) == 0:
                    self.model.displayLists['selected_geometry_points'] = None
            elif self.model.selectOption == 'faces':
                incoming_faces = self.select()
                if self.activeSHIFT:
                    self.model.selected_faces.update(incoming_faces)
                elif self.activeCTRL:
                    for k in incoming_faces:
                        self.model.selected_faces.pop(k, None)
                else:
                    self.model.selected_faces = incoming_faces
                self.model.facesSelected = len(self.model.selected_faces) > 0
                if len(self.model.selected_faces) == 0:
                    self.model.displayLists['selected_faces'] = None
            else:
                selected_lines = self.select()
                if self.activeSHIFT:
                    self.model.selected_lines.update(selected_lines)
                elif self.activeCTRL:
                    for k in selected_lines:
                        self.model.selected_lines.pop(k, None)
                else:
                    self.model.selected_lines = selected_lines
                self.model.linesSelected = len(self.model.selected_lines) > 0
                if self.model.selectOption == 'lines':
                    if len(self.model.selected_lines) == 0:
                        self.model.displayLists['selected_lines'] = None
                if self.model.selectOption == 'volumes':
                    if len(self.model.selected_volumes) == 0:
                        self.model.displayLists['selected_volumes'] = None

        if self.model.selectOption == 'nodes':
            selected_nodes = self.select()
            if self.activeSHIFT:
                self.model.selected_nodes.update(selected_nodes)
            elif self.activeCTRL:
                for k in selected_nodes:
                    if k in self.model.selected_nodes:
                        del self.model.selected_nodes[k]
            else:
                self.model.selected_nodes = selected_nodes
            if len(self.model.selected_nodes) == 0:
                self.model.displayLists['selected_nodes'] = None
            self.model.nodesSelected = len(self.model.selected_nodes) > 0
        elif self.model.selectOption == 'elements':
            selected_elements = self.select()
            if self.activeSHIFT:
                self.model.selected_elements.update(selected_elements)
            elif self.activeCTRL:
                for k in selected_elements:
                    if k in self.model.selected_elements:
                        del self.model.selected_elements[k]
            else:
                self.model.selected_elements = selected_elements
            if len(self.model.selected_elements) == 0:
                self.model.displayLists['selected_elements'] = None
            self.model.elementsSelected = len(self.model.selected_elements) > 0

        self.model.selectedFeaturesDisplayList()
        self.updateSelected()
        self._report_selection('box')
        self.activeSelection = False
        self.update()
        
        
    def updateSelected(self):
        '''
    Updates the status of all selected items in case
    user changed the selectOption before making the
    new selection.
    '''
        if self.model.selectOption != 'point':
            self.model.selected_geometry_points.clear()
            self.model.displayLists['selected_geometry_points'] = None
        if self.model.selectOption not in ('lines', 'part'):
            self.model.linesSelected = False
            self.model.displayLists['selected_lines'] = None
            self.model.selected_lines.clear()
        elif self.model.selectOption == 'part':
            self.model.selected_lines.clear()
            self.model.linesSelected = False
            self.model.displayLists['selected_lines'] = None
        if self.model.selectOption != 'faces':
            self.model.facesSelected = False
            self.model.displayLists['selected_faces'] = None
        if self.model.selectOption != 'volumes':
            self.model.volumesSelected = False
            self.model.displayLists['selected_volumes'] = None
        if self.model.selectOption != 'nodes':
            self.model.nodesSelected = False
            self.model.displayLists['selected_nodes'] = None
            if self.model.selected_nodes is not None:
                self.model.selected_nodes.clear()
        if self.model.selectOption != 'elements':
            self.model.elementsSelected = False
            self.model.displayLists['selected_elements'] = None
            if self.model.selected_elements is not None:
                self.model.selected_elements.clear()
        if self.model.selectOption not in ('point', 'lines', 'faces', 'part'):
            self.model.selected_geometry_instance_id = None
        if self.model.selectOption not in ('nodes', 'elements'):
            self.model.selected_mesh_instance_id = None
        self.update()


    def allInLargerList(self, smaller, larger):
        '''
    Helper function. Checks if all items in the 
    smaller list are present in the larger list.
    '''
        larger_set = set(larger)
        for item in smaller:
            if item not in larger_set:
                return False
        return True

    def _bind_and_cache_main_view_matrices(self):
        '''
        Set projection/modelview like the main 3D pass and cache matrices for
        gluUnProject / pick rays. Call from paintGL and at the start of pick_at_pixel
        so picks use the current camera even if paint has not run yet this frame.
        '''
        glViewport(0, 0, max(int(self.width), 1), max(int(self.height), 1))
        glMatrixMode(GL_PROJECTION)
        glLoadIdentity()
        self.camera.transform()
        glMatrixMode(GL_MODELVIEW)
        glLoadIdentity()
        if self.modelCentered:
            glTranslatef(-(self.currentDisplayList['view_scope']['max'][0]+self.currentDisplayList['view_scope']['min'][0])/2.,
                         -(self.currentDisplayList['view_scope']['max'][1]+self.currentDisplayList['view_scope']['min'][1])/2.,
                         -(self.currentDisplayList['view_scope']['max'][2]+self.currentDisplayList['view_scope']['min'][2])/2.)
        self.viewport = glGetIntegerv(GL_VIEWPORT)
        self.projection = glGetDoublev(GL_PROJECTION_MATRIX)
        self.view_matrix = glGetDoublev(GL_MODELVIEW_MATRIX)

    def _np16_from_gl(self, flat16):
        return np.array(flat16, dtype=np.float64).reshape((4, 4), order='F')

    def _center_transform_np(self):
        T = np.eye(4, dtype=np.float64)
        if not self.modelCentered:
            return T
        vs = self.currentDisplayList['view_scope']
        T[0, 3] = -(vs['max'][0] + vs['min'][0]) / 2.0
        T[1, 3] = -(vs['max'][1] + vs['min'][1]) / 2.0
        T[2, 3] = -(vs['max'][2] + vs['min'][2]) / 2.0
        return T

    def _screen_ray_world(self, sx, sy):
        vy = self.height - sy
        try:
            near = gluUnProject(sx, vy, 0.0, self.view_matrix, self.projection, self.viewport)
            far = gluUnProject(sx, vy, 1.0, self.view_matrix, self.projection, self.viewport)
        except ValueError:
            return None, None
        O = np.array(near[0:3], dtype=np.float64)
        F = np.array(far[0:3], dtype=np.float64)
        D = F - O
        ln = np.linalg.norm(D)
        if ln < 1e-12:
            return None, None
        return O, D / ln

    def _pick_tolerance_world(self):
        return max(self.currentDisplayList.get('view_radius', 2.0) * 0.015, 1e-4)

    def _pick_tolerance_for(self, opt, sx, sy, W_mv=None):
        '''
        World-space-ish radius for ray proximity tests. The ~10px chord uses the same
        modelview as the pick ray (``W_mv``); default ``None`` = centering only (legacy).
        Pass ``W`` from ``_instance_pick_matrix(inst)`` so assembly picks match the debug tube.
        '''
        vr = max(float(self.currentDisplayList.get('view_radius', 2.0)), 1e-6)
        tol = max(vr * 0.08, 8e-4)
        if opt in ('lines', 'point', 'nodes'):
            tol = max(tol, vr * 0.12)
        if opt == 'point':
            tol *= 1.35
        try:
            W0 = self._instance_pick_matrix(None) if W_mv is None else W_mv
            O0, _ = self._glu_unproject_ray_local(sx, sy, W0)
            sx2 = min(max(sx + 10, 0), max(0, self.width - 1))
            Ox, _ = self._glu_unproject_ray_local(sx2, sy, W0)
            if O0 is not None and Ox is not None:
                tol = max(tol, float(np.linalg.norm(O0 - Ox)) * 1.5)
        except (TypeError, ValueError, AttributeError):
            pass
        if opt == 'elements':
            tol *= 2.0
        return tol

    @staticmethod
    def _ray_triangle_t(ro, rd, v0, v1, v2, eps=1e-7):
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

    @staticmethod
    def _dist_ray_point(ro, rd, p):
        t = float(np.dot(p - ro, rd))
        t = max(0.0, t)
        q = ro + t * rd
        return float(np.linalg.norm(p - q)), t

    @staticmethod
    def _dist_ray_segment(ro, rd, p0, p1):
        '''
        Shortest distance from a ray (origin ``ro``, direction ``rd``, t >= 0) to a
        finite segment ``p0``–``p1``, and the segment point achieving it.

        When the ray is nearly parallel to a **long** segment, the skew-line system is
        ill-conditioned; the old branch forced the closest segment point to ``p0`` only,
        which made clicks near the **middle** of long edges miss while clicks near that
        end still hit. We take the best of: valid interior (sn,tn), both endpoints,
        and the perpendicular foot of ``ro`` onto the segment line (clamped).
        '''
        u = p1 - p0
        a = float(np.dot(u, u))
        if a < 1e-20:
            d, t = Viewer._dist_ray_point(ro, rd, p0)
            return d, t, np.asarray(p0, dtype=np.float64)
        c = float(np.dot(rd, rd))
        if c < 1e-24:
            p_mid = p0 + 0.5 * u
            return float(np.linalg.norm(p_mid - ro)), 0.0, p_mid
        inv_ln = 1.0 / math.sqrt(c)
        rd_u = rd * inv_ln
        w0 = ro - p0
        b = float(np.dot(u, rd_u))
        d = float(np.dot(u, w0))
        e = float(np.dot(rd_u, w0))
        denom = a - b * b
        candidates = []
        par_thresh = 1e-10 * max(1.0, a)
        if abs(denom) >= par_thresh:
            sn = (b * e - d) / denom
            tn = (a * e - b * d) / denom
            if 0.0 <= sn <= 1.0 and tn >= 0.0:
                p_int = p0 + sn * u
                q_int = ro + tn * rd_u
                di = float(np.linalg.norm(p_int - q_int))
                candidates.append((di, tn, p_int))

        def add_for_point(p):
            dst, tt = Viewer._dist_ray_point(ro, rd_u, p)
            candidates.append((dst, tt, np.asarray(p, dtype=np.float64)))

        add_for_point(p0)
        add_for_point(p1)
        s_along = max(0.0, min(1.0, d / a))
        add_for_point(p0 + s_along * u)

        best_d, best_t, best_p = min(candidates, key=lambda x: (x[0], x[1]))
        return best_d, best_t, best_p

    @staticmethod
    def _dist_px_segment(px, py, ax, ay, bx, by):
        '''Distance in pixels from (px,py) to the 2D segment (a)-(b).'''
        vx = bx - ax
        vy = by - ay
        wx = px - ax
        wy = py - ay
        l2 = vx * vx + vy * vy
        if l2 < 1e-18:
            return float(math.hypot(px - ax, py - ay))
        t = max(0.0, min(1.0, (wx * vx + wy * vy) / l2))
        qx = ax + t * vx
        qy = ay + t * vy
        return float(math.hypot(px - qx, py - qy))

    _GLU_IDENTITY_MV = np.eye(4, dtype=np.float64).flatten(order='F')

    def _world_to_qt_pixel(self, Pw):
        '''
        Map a scene-space point (same frame as ``_local_to_world_pt``) to Qt
        widget coordinates (origin top-left), or None if projection fails.
        '''
        if self.viewport is None or Pw is None:
            return None
        try:
            wx, wy, _wz = gluProject(
                float(Pw[0]), float(Pw[1]), float(Pw[2]),
                self._GLU_IDENTITY_MV, self.projection, self.viewport)
        except (ValueError, TypeError):
            return None
        qx = float(wx)
        qy = float(self.height) - float(wy)
        return qx, qy

    def _qt_pixel_dist_to_segment(self, sx, sy, W, p0, p1):
        '''
        Pixel distance from the pick point to the on-screen segment through ``p0``–``p1``
        (part-local endpoints). ``inf`` if projection fails.
        '''
        P0w = self._local_to_world_pt(W, p0)
        P1w = self._local_to_world_pt(W, p1)
        a = self._world_to_qt_pixel(P0w)
        b = self._world_to_qt_pixel(P1w)
        if a is None or b is None:
            return float('inf')
        return self._dist_px_segment(float(sx), float(sy), a[0], a[1], b[0], b[1])

    def _qt_pixel_dist_to_point(self, sx, sy, W, p_local):
        '''Pixel distance from pick point to the on-screen position of a mesh/geometry point.'''
        Pw = self._local_to_world_pt(W, np.asarray(p_local, dtype=np.float64).reshape(3))
        pix = self._world_to_qt_pixel(Pw)
        if pix is None:
            return float('inf')
        return float(math.hypot(float(sx) - pix[0], float(sy) - pix[1]))

    @staticmethod
    def _node_position_np(node):
        from nodes import node_xyz
        x, y, z = node_xyz(node)
        return np.array([x, y, z], dtype=np.float64)

    @staticmethod
    def _point_inside_pick_frustum(point, P, Frustum):
        if np.dot(P[0] - point, Frustum[0]) < 0:
            return False
        if np.dot(P[1] - point, Frustum[1]) < 0:
            return False
        if np.dot(P[3] - point, Frustum[2]) < 0:
            return False
        if np.dot(P[2] - point, Frustum[3]) < 0:
            return False
        return True

    def _iter_element_pick_triangles(self, el):
        '''Yield (v0, v1, v2) corner triangles for mesh element surface picking.'''
        try:
            coords = [self._node_position_np(n) for n in el.nodes]
        except (AttributeError, TypeError, IndexError):
            return
        n = len(coords)
        if n == 0:
            return
        et = str(getattr(el, 'type', '')).upper()
        if n >= 4 and (et.startswith('TET') or n in (4, 10)):
            corners = coords[:4]
            for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
                yield corners[a], corners[b], corners[c]
            return
        if n == 8 or et.startswith('HEX'):
            quads = (
                (0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4),
                (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7),
            )
            for i0, i1, i2, i3 in quads:
                yield coords[i0], coords[i1], coords[i2]
                yield coords[i0], coords[i2], coords[i3]
            return
        if n == 3:
            yield coords[0], coords[1], coords[2]
            return
        centroid = np.mean(coords, axis=0)
        for i in range(n):
            yield centroid, coords[i], coords[(i + 1) % n]

    @staticmethod
    def _ray_aabb_enter_t(ro, rd, bmin, bmax):
        tmin = 0.0
        tmax = float('inf')
        for i in range(3):
            if abs(rd[i]) < 1e-12:
                if ro[i] < bmin[i] or ro[i] > bmax[i]:
                    return None
            else:
                inv = 1.0 / rd[i]
                t1 = (bmin[i] - ro[i]) * inv
                t2 = (bmax[i] - ro[i]) * inv
                tmin = max(tmin, min(t1, t2))
                tmax = min(tmax, max(t1, t2))
        if tmax < max(tmin, 0.0):
            return None
        return tmin if tmin > 0 else tmax

    def _world_pick_transform(self, inst):
        Tc = self._center_transform_np()
        if inst is None:
            return Tc
        M = self._np16_from_gl(inst.transform.m)
        return Tc @ M

    def _instance_pick_matrix(self, inst):
        return self._world_pick_transform(inst)

    def _geometry_pick_instances(self):
        '''Yield (instance_or_None, part) for CAD box/click selection.'''
        if self.viewAssembly and len(self.model.part_instances) > 0:
            for inst in self.model.part_instances:
                if not inst.visible:
                    continue
                part = self.model.parts.get(inst.part_name)
                if part is not None:
                    yield inst, part
        elif self.model.currentPart is not None:
            yield None, self.model.currentPart

    def _instance_hidden_for_selection(self, inst):
        if inst is None:
            return False
        return inst.id in self._hidden_for_selection

    def set_instance_hidden_for_selection(self, instance_id, hidden=True):
        '''Wireframe an instance and skip its CAD face/line/point picks.'''
        if hidden:
            self._hidden_for_selection.add(str(instance_id))
        else:
            self._hidden_for_selection.discard(str(instance_id))
        self.update()

    def clear_hidden_for_selection(self):
        self._hidden_for_selection.clear()
        self.update()

    def _instance_draw_style(self, inst):
        if inst is None:
            return 'normal'
        if self._instance_hidden_for_selection(inst):
            return 'wireframe'
        return self._instance_pick_style.get(inst.id, 'normal')

    def _instance_skip_geometry_pick(self, inst):
        '''Skip face, line, and point selection on this assembly instance.'''
        return self._instance_hidden_for_selection(inst)

    def _instance_skip_solid_pick(self, inst):
        '''When wireframe/hidden, solid face picks pass through to instances behind.'''
        if self._instance_hidden_for_selection(inst):
            return True
        return self._instance_draw_style(inst) in ('wireframe', 'hidden')

    def _glu_unproject_ray_local(self, sx, sy, MV_np):
        '''
        Ray in part-local / instance-local space matching box-select ``select()``:
        same ``gluUnProject`` calls (winY = height - QtY), with modelview = MV_np
        (centering * instance). The old hand-built inv(P*MV) path was wrong because
        perspective depth is not linear in window z (cannot map winz with z_ndc=2*w-1).
        '''
        if self.viewport is None:
            return None, None
        vw = float(self.viewport[2])
        vh = float(self.viewport[3])
        if vw <= 1.0 or vh <= 1.0:
            return None, None
        win_x = float(sx)
        win_y = float(self.height) - float(sy)
        MVm = np.asarray(MV_np, dtype=np.float64).reshape(4, 4)
        mv_col = MVm.flatten(order='F')
        try:
            near = gluUnProject(win_x, win_y, 0.0, mv_col, self.projection, self.viewport)
            far = gluUnProject(win_x, win_y, 1.0, mv_col, self.projection, self.viewport)
        except ValueError:
            return None, None
        if near is None or far is None:
            return None, None
        On = np.array([near[0], near[1], near[2]], dtype=np.float64)
        Of = np.array([far[0], far[1], far[2]], dtype=np.float64)
        D = Of - On
        ln = np.linalg.norm(D)
        if ln < 1e-12:
            return None, None
        return On, D / ln

    def _pick_depth_along_view(self, Pw_world):
        cam = np.array([self.camera.position.x(), self.camera.position.y(), self.camera.position.z()], dtype=np.float64)
        tgt = np.array([self.camera.target.x(), self.camera.target.y(), self.camera.target.z()], dtype=np.float64)
        fwd = tgt - cam
        fn = np.linalg.norm(fwd)
        if fn < 1e-12:
            return float(np.linalg.norm(Pw_world - cam))
        fwd = fwd / fn
        t = float(np.dot(Pw_world - cam, fwd))
        return t if t > 1e-9 else float('inf')

    def _local_to_world_pt(self, W, Pl):
        return (W @ np.append(Pl, 1.0))[:3]

    def _compute_debug_pick_volume_for_screen(self, sx, sy, inst=None):
        '''
        Ray origin and direction in the same **part local** space as line.points and
        pick_at_pixel (MV = centering @ instance transform). Draw with the same GL
        modelview stack as geometry: Tc alone (single part) or Tc then instance matrix
        (assembly), so do **not** pre-multiply by Tc here — that was double-transforming.
        '''
        W = self._instance_pick_matrix(inst)
        try:
            tol = self._pick_tolerance_for('point', int(sx), int(sy), W)
        except (TypeError, ValueError):
            return None
        Ol, Dl = self._glu_unproject_ray_local(float(sx), float(sy), W)
        if Ol is None or Dl is None:
            return None
        dn = float(np.linalg.norm(Dl))
        if dn < 1e-12:
            return None
        Dn = Dl / dn
        L = max(2.0 * float(self.currentDisplayList.get('view_radius', 2.0)), float(tol) * 20.0)
        return (float(Ol[0]), float(Ol[1]), float(Ol[2]),
                float(Dn[0]), float(Dn[1]), float(Dn[2]),
                float(tol), float(L))

    def _draw_debug_pick_volume_shapes(self, data):
        '''
        Visualize point-pick tolerance in **part local** coords (current GL modelview
        must already include Tc and, if assembly, the instance matrix).
        Tube = constant-radius cylinder along +pick (into scene); orange wire cone for comparison.
        '''
        ox, oy, oz, dx, dy, dz, rad, length = data
        if self._pick_debug_quadric is None:
            self._pick_debug_quadric = gluNewQuadric()
            gluQuadricNormals(self._pick_debug_quadric, GLU_SMOOTH)
        if self._pick_debug_quadric_wire is None:
            self._pick_debug_quadric_wire = gluNewQuadric()

        z_ax = np.array([0.0, 0.0, 1.0], dtype=np.float64)
        d = np.array([dx, dy, dz], dtype=np.float64)
        glPushMatrix()
        glTranslatef(ox, oy, oz)
        ax = np.cross(z_ax, d)
        nax = float(np.linalg.norm(ax))
        if nax < 1e-8:
            if d[2] < 0.0:
                glRotatef(180.0, 1.0, 0.0, 0.0)
        else:
            ax = ax / nax
            ang = math.degrees(math.acos(float(np.clip(d[2], -1.0, 1.0))))
            glRotatef(ang, float(ax[0]), float(ax[1]), float(ax[2]))

        # Wireframe tube only: a filled cylinder along the view axis reads like a
        # telescope (you are looking *down* the pick ray). Hoops + grid show tolerance.
        gluQuadricDrawStyle(self._pick_debug_quadric, GLU_LINE)
        glLineWidth(2.0)
        glColor4f(1.0, 0.92, 0.15, 0.9)
        gluCylinder(self._pick_debug_quadric, rad, rad, length, 20, 4)

        gluQuadricDrawStyle(self._pick_debug_quadric_wire, GLU_LINE)
        glLineWidth(1.5)
        glColor4f(1.0, 0.35, 0.05, 0.75)
        gluCylinder(self._pick_debug_quadric_wire, 0.0, rad, length, 20, 2)

        def _hoop(z0, r, nseg=40):
            glBegin(GL_LINE_LOOP)
            for k in range(nseg):
                a = (2.0 * math.pi * k) / float(nseg)
                glVertex3f(r * math.cos(a), r * math.sin(a), float(z0))
            glEnd()

        glLineWidth(2.2)
        glColor4f(1.0, 0.95, 0.25, 0.95)
        _hoop(0.0, rad)
        _hoop(length, rad)
        glLineWidth(1.2)
        glColor4f(1.0, 0.95, 0.25, 0.55)
        for frac in (0.25, 0.5, 0.75):
            _hoop(length * frac, rad)

        glLineWidth(3.0)
        glColor4f(0.1, 0.85, 1.0, 0.95)
        glBegin(GL_LINES)
        glVertex3f(0.0, 0.0, 0.0)
        glVertex3f(0.0, 0.0, float(length))
        glEnd()

        glPopMatrix()

    def _iter_face_pick_triangles(self, face):
        gm = face.g_mesh
        nodes = gm.get('nodes')
        elms = gm.get('elements') or {}
        if not (nodes and elms) and hasattr(face, 'getFacePoints'):
            try:
                face.getFacePoints()
            except Exception:
                pass
        if nodes and elms:
            for _eid, tri in elms.items():
                try:
                    v0 = np.array(nodes[tri[0]][0:3], dtype=np.float64)
                    v1 = np.array(nodes[tri[1]][0:3], dtype=np.float64)
                    v2 = np.array(nodes[tri[2]][0:3], dtype=np.float64)
                except (KeyError, TypeError, IndexError):
                    continue
                yield v0, v1, v2
            return
        pts = getattr(face, 'points', None)
        if pts is None:
            return
        arr = np.asarray(pts, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[0] < 3 or arr.shape[1] < 3:
            return
        c = np.mean(arr[:, :3], axis=0)
        n = arr.shape[0]
        for i in range(n):
            yield c.copy(), arr[i, :3].copy(), arr[(i + 1) % n, :3].copy()

    def _ray_to_local(self, O_w, D_w, W_inv):
        Oh = np.array([O_w[0], O_w[1], O_w[2], 1.0], dtype=np.float64)
        Dh = np.array([D_w[0], D_w[1], D_w[2], 0.0], dtype=np.float64)
        Ol = (W_inv @ Oh)[:3]
        Dl = (W_inv @ Dh)[:3]
        dln = np.linalg.norm(Dl)
        if dln < 1e-12:
            return None, None
        return Ol, Dl / dln

    def _merge_pick_mapping(self, target, incoming):
        if not incoming:
            if not (self.activeSHIFT or self.activeCTRL):
                target.clear()
            return
        if self.activeSHIFT:
            target.update(incoming)
        elif self.activeCTRL:
            for k in incoming:
                if k in target:
                    del target[k]
        else:
            target.clear()
            target.update(incoming)

    def _report_selection(self, source):
        m = self.model
        opt = m.selectOption
        tag = f'[{source}]'
        if opt == 'point':
            keys = sorted(m.selected_geometry_points.keys(), key=lambda k: (k[0], k[1]))
            if not keys:
                print(f'{tag} Points selected: (none)')
            else:
                # One token per vertex: line_id:point_index along the polyline (0 = start, last = end).
                body = ', '.join(f'{lid}:{ix}' for lid, ix in keys)
                print(f'{tag} Points selected: {body}')
        elif opt in ('lines', 'part'):
            ids = sorted(m.selected_lines.keys()) if m.selected_lines else []
            body = ', '.join(str(i) for i in ids) if ids else '(none)'
            print(f'{tag} Lines selected: {body}')
            if opt == 'part' and m.active_instance_id is not None:
                print(f'{tag} Active instance id: {m.active_instance_id}')
        elif opt == 'faces':
            def _face_key_sort(k):
                if isinstance(k, tuple) and len(k) == 2:
                    return (k[0] or '', int(k[1]))
                return ('', int(k) if k is not None else 0)
            ids = sorted(m.selected_faces.keys(), key=_face_key_sort) if m.selected_faces else []
            tokens = []
            for k in ids:
                if isinstance(k, tuple) and len(k) == 2:
                    tokens.append('%s:f%s' % (k[0], k[1]))
                else:
                    tokens.append(str(k))
            body = ', '.join(tokens) if tokens else '(none)'
            print(f'{tag} Faces selected: {body}')
        elif opt == 'nodes':
            ids = sorted(m.selected_nodes.keys()) if m.selected_nodes else []
            body = ', '.join(str(i) for i in ids) if ids else '(none)'
            print(f'{tag} Nodes selected: {body}')
        elif opt == 'elements':
            ids = sorted(m.selected_elements.keys()) if m.selected_elements else []
            body = ', '.join(str(i) for i in ids) if ids else '(none)'
            print(f'{tag} Elements selected: {body}')

    def pick_at_pixel(self, sx, sy):
        self.makeCurrent()
        self._bind_and_cache_main_view_matrices()
        opt = self.model.selectOption

        if opt == 'part':
            if not (self.viewGeometry or self.viewMesh):
                return False
            best = None
            instances = []
            if self.viewAssembly and self.model.part_instances:
                instances = [i for i in self.model.part_instances if i.visible]
            elif self.model.currentPart is not None:
                instances = [None]
            if not instances:
                return False
            for inst in instances:
                if inst is None:
                    part = self.model.currentPart
                else:
                    part = self.model.parts.get(inst.part_name)
                if part is None:
                    continue
                W = self._instance_pick_matrix(inst)
                Ol, Dl = self._glu_unproject_ray_local(sx, sy, W)
                if Ol is None:
                    continue
                bmn, bmx = self._part_axis_aligned_bounds(part)
                if bmn is None:
                    continue
                t_hit = self._ray_aabb_enter_t(Ol, Dl, bmn, bmx)
                if t_hit is None or t_hit < 0:
                    continue
                Pl = Ol + t_hit * Dl
                Pw = self._local_to_world_pt(W, Pl)
                depth = self._pick_depth_along_view(Pw)
                cand = (depth, t_hit)
                if best is None or cand < best[:2]:
                    best = cand + (inst, part)
            if best is None:
                return False
            _, _, best_inst, part = best
            self.model.selectOption = 'part'
            if best_inst is not None:
                self.model.set_active_instance(best_inst.id)
            else:
                self.model.setCurrentPart(part.name)
                self.model.active_instance_id = None
                self.model.highlight_part_lines(part, None)
            self.model.selected_geometry_instance_id = (
                best_inst.id if best_inst is not None else None)
            return True

        def _geometry_instances():
            if self.viewAssembly and len(self.model.part_instances) > 0:
                for inst in self.model.part_instances:
                    if not inst.visible:
                        continue
                    p = self.model.parts.get(inst.part_name)
                    if p is not None:
                        yield inst, p
            elif self.model.currentPart is not None:
                yield None, self.model.currentPart

        if opt == 'point' and self._geometry_selection_active():
            # Endpoints only (same as box-select points): ignore interior polyline samples on arcs.
            # Tie-break: smallest perpendicular distance d to the pick ray, then smallest t_ray
            # (nearer along the ray when d ties). Avoids biasing toward foreground camera depth,
            # which made back edges hard to pick when a front feature was also loosely near the ray.
            best = None
            # (d, t_ray, inst, part, key, ptcpy, tol)
            closest_dbg = None
            any_ray = False
            for inst, part in _geometry_instances():
                if self._instance_skip_geometry_pick(inst):
                    continue
                W = self._instance_pick_matrix(inst)
                tol = self._pick_tolerance_for(opt, sx, sy, W)
                Ol, Dl = self._glu_unproject_ray_local(sx, sy, W)
                if Ol is None:
                    continue
                any_ray = True
                inst_id = inst.id if inst is not None else None
                for lid, line in part.lines.items():
                    pts = line.points
                    npts = len(pts)
                    if npts == 0:
                        continue
                    endpoint_ix = [0, npts - 1] if npts > 1 else [0]
                    for i in endpoint_ix:
                        pt = pts[i]
                        p_np = np.array([pt.x(), pt.y(), pt.z()], dtype=np.float64)
                        d, t_ray = self._dist_ray_point(Ol, Dl, p_np)
                        if closest_dbg is None or d < closest_dbg[0]:
                            closest_dbg = (d, tol, lid, i, inst_id, part.name, t_ray)
                        if d < tol:
                            cand = (d, t_ray)
                            if best is None or cand < (best[0], best[1]):
                                best = (d, t_ray, inst, part, (lid, i), pt.returnCopy(), tol)
            if best is None:
                self._merge_pick_mapping(self.model.selected_geometry_points, {})
                self.model.displayLists['selected_geometry_points'] = None
                self.model.selected_geometry_instance_id = None
                if closest_dbg is not None:
                    d0, tol0, lid0, i0, iid, pname, t0 = closest_dbg
                    ratio = d0 / tol0 if tol0 > 0 else float('inf')
                    print(f'[pick-debug] point miss: nearest {pname} line={lid0}:{i0} inst={iid} '
                          f'd={d0:.6g} tol={tol0:.6g} d/tol={ratio:.3f} t_ray={t0:.6g}')
                elif not any_ray:
                    print('[pick-debug] point miss: gluUnProject ray failed for all instances (Ol is None)')
                else:
                    print('[pick-debug] point miss: no line vertices tested (empty part.lines?)')
                return False
            _d, _t_hit, inst_hit, part, key, ptcpy, tol_hit = best
            ihit = inst_hit.id if inst_hit is not None else None
            if tol_hit and tol_hit > 0:
                print(f'[pick-debug] point hit: {part.name} line={key[0]}:{key[1]} inst={ihit} '
                      f'd={_d:.6g} tol={tol_hit:.6g} d/tol={_d/tol_hit:.3f} t_ray={_t_hit:.6g}')
            else:
                print(f'[pick-debug] point hit: {part.name} line={key[0]}:{key[1]} inst={ihit} '
                      f'd={_d:.6g} tol={tol_hit} t_ray={_t_hit:.6g}')
            self.model.setCurrentPart(part.name)
            self.model.selected_geometry_instance_id = inst_hit.id if inst_hit is not None else None
            self._merge_pick_mapping(self.model.selected_geometry_points, {key: ptcpy})
            return True

        if opt == 'lines' and self._geometry_selection_active():
            # Gate on world-space ray distance, then rank by on-screen segment distance,
            # then camera depth (foreground wins when lines stack in projection), then
            # ``d`` / ``t_ray``.
            best = None
            # (d_px, depth, d, t_ray, inst, part, lid)
            px_tol = max(8.0, float(_PICK_DRAG_PX) * 0.75)
            for inst, part in _geometry_instances():
                if self._instance_skip_geometry_pick(inst):
                    continue
                W = self._instance_pick_matrix(inst)
                tol = self._pick_tolerance_for(opt, sx, sy, W)
                Ol, Dl = self._glu_unproject_ray_local(sx, sy, W)
                if Ol is None:
                    continue
                for lid, line in part.lines.items():
                    for seg in range(len(line.points) - 1):
                        p0 = np.array([line.points[seg].x(), line.points[seg].y(), line.points[seg].z()], dtype=np.float64)
                        p1 = np.array([line.points[seg + 1].x(), line.points[seg + 1].y(), line.points[seg + 1].z()], dtype=np.float64)
                        d, t_ray, p_seg = self._dist_ray_segment(Ol, Dl, p0, p1)
                        d_px = self._qt_pixel_dist_to_segment(sx, sy, W, p0, p1)
                        # Long, near-parallel edges can have larger world-space d even when
                        # the cursor is visually on the line; allow a screen-space gate too.
                        if d < tol or d_px <= px_tol:
                            Pw = self._local_to_world_pt(W, p_seg)
                            depth = self._pick_depth_along_view(Pw)
                            cand = (d_px, depth, d, t_ray)
                            if best is None or cand < (best[0], best[1], best[2], best[3]):
                                best = (d_px, depth, d, t_ray, inst, part, lid)
            if best is None:
                self._merge_pick_mapping(self.model.selected_lines, {})
                self.model.displayLists['selected_lines'] = None
                self.model.selected_geometry_instance_id = None
                return False
            _, _, _, _, inst_hit, part, lid = best
            self.model.setCurrentPart(part.name)
            self.model.selected_geometry_instance_id = inst_hit.id if inst_hit is not None else None
            self._merge_pick_mapping(self.model.selected_lines, {lid: part.lines[lid]})
            self.model.linesSelected = len(self.model.selected_lines) > 0
            return True

        if opt == 'faces' and self._geometry_selection_active():
            best = (float('inf'), None, None, None)
            for inst, part in _geometry_instances():
                if self._instance_skip_solid_pick(inst):
                    continue
                W = self._instance_pick_matrix(inst)
                Ol, Dl = self._glu_unproject_ray_local(sx, sy, W)
                if Ol is None:
                    continue
                for fid, face in part.faces.items():
                    for v0, v1, v2 in self._iter_face_pick_triangles(face):
                        t_hit = self._ray_triangle_t(Ol, Dl, v0, v1, v2)
                        if t_hit is not None:
                            Pl = Ol + t_hit * Dl
                            Pw = self._local_to_world_pt(W, Pl)
                            depth = self._pick_depth_along_view(Pw)
                            if depth < best[0]:
                                best = (depth, inst, part, fid)
            if best[2] is None:
                self._merge_pick_mapping(self.model.selected_faces, {})
                self.model.displayLists['selected_faces'] = None
                self.model.selected_geometry_instance_id = None
                return False
            _, inst_hit, part, fid = best
            self.model.setCurrentPart(part.name)
            if inst_hit is not None:
                self.model.selected_geometry_instance_id = inst_hit.id
            else:
                self.model.selected_geometry_instance_id = None
            if self.viewAssembly and len(self.model.part_instances) > 0 and inst_hit is not None:
                fkey = (inst_hit.id, fid)
            else:
                fkey = fid
            self._merge_pick_mapping(self.model.selected_faces, {fkey: part.faces[fid]})
            self.model.facesSelected = len(self.model.selected_faces) > 0
            return True

        if opt == 'nodes' and self.viewMesh:
            best = None
            px_tol = max(8.0, float(_PICK_DRAG_PX) * 0.75)
            for inst, part in _geometry_instances():
                if not part.mesh or not part.mesh.nodes:
                    continue
                W = self._instance_pick_matrix(inst)
                tol = self._pick_tolerance_for(opt, sx, sy, W)
                Ol, Dl = self._glu_unproject_ray_local(sx, sy, W)
                if Ol is None:
                    continue
                for nid, node in part.mesh.nodes.items():
                    p_np = self._node_position_np(node)
                    d, t_ray = self._dist_ray_point(Ol, Dl, p_np)
                    d_px = self._qt_pixel_dist_to_point(sx, sy, W, p_np)
                    if d < tol or d_px <= px_tol:
                        Pw = self._local_to_world_pt(W, p_np)
                        depth = self._pick_depth_along_view(Pw)
                        cand = (d_px, depth, d, t_ray)
                        if best is None or cand < best[:4]:
                            best = cand + (inst, part, nid, node)
            if best is None:
                self._merge_pick_mapping(self.model.selected_nodes, {})
                self.model.displayLists['selected_nodes'] = None
                self.model.selected_mesh_instance_id = None
                return False
            _, _, _, _, inst_hit, part, nid, node = best
            self.model.setCurrentPart(part.name)
            self.model.selected_mesh_instance_id = inst_hit.id if inst_hit is not None else None
            self._merge_pick_mapping(self.model.selected_nodes, {nid: node})
            self.model.nodesSelected = len(self.model.selected_nodes) > 0
            return True

        if opt == 'elements' and self.viewMesh:
            best = None
            px_tol = max(10.0, float(_PICK_DRAG_PX))
            for inst, part in _geometry_instances():
                if not part.mesh or not part.mesh.elements:
                    continue
                W = self._instance_pick_matrix(inst)
                tol = self._pick_tolerance_for(opt, sx, sy, W)
                Ol, Dl = self._glu_unproject_ray_local(sx, sy, W)
                if Ol is None:
                    continue
                for eid, el in part.mesh.elements.items():
                    hit_tri = False
                    for v0, v1, v2 in self._iter_element_pick_triangles(el):
                        t_hit = self._ray_triangle_t(Ol, Dl, v0, v1, v2)
                        if t_hit is None:
                            continue
                        Pl = Ol + t_hit * Dl
                        Pw = self._local_to_world_pt(W, Pl)
                        depth = self._pick_depth_along_view(Pw)
                        pix = self._world_to_qt_pixel(Pw)
                        d_px = (float('inf') if pix is None else
                                math.hypot(float(sx) - pix[0], float(sy) - pix[1]))
                        cand = (d_px, depth, 0.0, t_hit)
                        if best is None or cand < best[:4]:
                            best = cand + (inst, part, eid, el)
                        hit_tri = True
                    if hit_tri:
                        continue
                    try:
                        coords = [self._node_position_np(n) for n in el.nodes]
                    except (AttributeError, TypeError):
                        continue
                    if not coords:
                        continue
                    c = np.mean(coords, axis=0)
                    d, t_ray = self._dist_ray_point(Ol, Dl, c)
                    d_px = self._qt_pixel_dist_to_point(sx, sy, W, c)
                    if d < tol * 1.5 or d_px <= px_tol:
                        Pw = self._local_to_world_pt(W, c)
                        depth = self._pick_depth_along_view(Pw)
                        cand = (d_px, depth, d, t_ray)
                        if best is None or cand < best[:4]:
                            best = cand + (inst, part, eid, el)
            if best is None:
                self._merge_pick_mapping(self.model.selected_elements, {})
                self.model.displayLists['selected_elements'] = None
                self.model.selected_mesh_instance_id = None
                return False
            _, _, _, _, inst_hit, part, eid, el = best
            self.model.setCurrentPart(part.name)
            self.model.selected_mesh_instance_id = inst_hit.id if inst_hit is not None else None
            self._merge_pick_mapping(self.model.selected_elements, {eid: el})
            self.model.elementsSelected = len(self.model.selected_elements) > 0
            return True

        return False

    def _iter_mesh_pick_parts(self):
        '''Yield (instance_or_None, part) for mesh node/element selection.'''
        if self.viewAssembly and len(self.model.part_instances) > 0:
            for inst in self.model.part_instances:
                if not inst.visible:
                    continue
                part = self.model.parts.get(inst.part_name)
                if part is not None:
                    yield inst, part
        elif self.model.currentPart is not None:
            yield None, self.model.currentPart

    def _build_box_pick_frustum(self, MV_np):
        '''
        Screen-drag frustum corners in the same local space as ``_glu_unproject_ray_local``
        (centering * optional instance transform).
        '''
        if self.viewport is None or self.projection is None:
            return None, None
        if self.selectionRectangleEnd[0] < self.selectionRectangleStart[0]:
            x = [self.selectionRectangleEnd[0], self.selectionRectangleStart[0],
                 self.selectionRectangleEnd[0], self.selectionRectangleStart[0]]
        else:
            x = [self.selectionRectangleStart[0], self.selectionRectangleEnd[0],
                 self.selectionRectangleStart[0], self.selectionRectangleEnd[0]]
        if self.selectionRectangleEnd[1] < self.selectionRectangleStart[1]:
            y = [self.height - self.selectionRectangleEnd[1],
                 self.height - self.selectionRectangleEnd[1],
                 self.height - self.selectionRectangleStart[1],
                 self.height - self.selectionRectangleStart[1]]
        else:
            y = [self.height - self.selectionRectangleStart[1],
                 self.height - self.selectionRectangleStart[1],
                 self.height - self.selectionRectangleEnd[1],
                 self.height - self.selectionRectangleEnd[1]]
        mv_col = np.asarray(MV_np, dtype=np.float64).reshape(4, 4).flatten(order='F')
        startpoint = [(0., 0., 0.)] * 4
        endpoint = [(0., 0., 0.)] * 4
        ok_corners = 0
        for i in range(4):
            try:
                startpoint[i] = gluUnProject(
                    x[i], y[i], 0., mv_col, self.projection, self.viewport)
                endpoint[i] = gluUnProject(
                    x[i], y[i], 1., mv_col, self.projection, self.viewport)
            except ValueError:
                continue
            ok_corners += 1
            ray_direction = (endpoint[i][0] - startpoint[i][0],
                             endpoint[i][1] - startpoint[i][1],
                             endpoint[i][2] - startpoint[i][2])
            endpoint[i] = (startpoint[i][0] + ray_direction[0],
                           startpoint[i][1] + ray_direction[1],
                           startpoint[i][2] + ray_direction[2])
        if ok_corners < 4:
            return None, None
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

    def select(self):
        '''
    Select nodes, elements, lines or faces by
    clicking the left mouse button and dragging
    a selection window encompassing what is to
    be selected.
    '''
        self.makeCurrent()
        self._bind_and_cache_main_view_matrices()

        if self.model.selectOption == 'nodes':
            selected_nodes = {}
            last_inst = None
            last_part = None
            for inst, part in self._iter_mesh_pick_parts():
                if part.mesh is None or len(part.mesh.nodes) == 0:
                    continue
                W = self._instance_pick_matrix(inst)
                P, Frustum = self._build_box_pick_frustum(W)
                if P is None:
                    continue
                meshnodes = part.mesh.nodes
                for nid, node in meshnodes.items():
                    if self._point_inside_pick_frustum(
                            self._node_position_np(node), P, Frustum):
                        selected_nodes[nid] = node
                        last_inst = inst
                        last_part = part
            if last_part is not None:
                self.model.setCurrentPart(last_part.name)
                self.model.selected_mesh_instance_id = (
                    last_inst.id if last_inst is not None else None)
            return selected_nodes

        if self.model.selectOption == 'elements':
            selected_elements = {}
            last_inst = None
            last_part = None
            for inst, part in self._iter_mesh_pick_parts():
                if part.mesh is None or len(part.mesh.elements) == 0:
                    continue
                W = self._instance_pick_matrix(inst)
                P, Frustum = self._build_box_pick_frustum(W)
                if P is None:
                    continue
                for eid, el in part.mesh.elements.items():
                    try:
                        coords = [self._node_position_np(n) for n in el.nodes]
                    except (AttributeError, TypeError):
                        continue
                    if not coords:
                        continue
                    centroid = np.mean(coords, axis=0)
                    if self._point_inside_pick_frustum(centroid, P, Frustum):
                        selected_elements[eid] = el
                        last_inst = inst
                        last_part = part
            if last_part is not None:
                self.model.setCurrentPart(last_part.name)
                self.model.selected_mesh_instance_id = (
                    last_inst.id if last_inst is not None else None)
            return selected_elements

        if self.model.selectOption == 'faces':
            selected_faces = {}
            last_inst = None
            for inst, part in self._geometry_pick_instances():
                if self._instance_skip_solid_pick(inst):
                    continue
                W = self._instance_pick_matrix(inst)
                P, Frustum = self._build_box_pick_frustum(W)
                if P is None:
                    continue
                for fid, face in part.faces.items():
                    if getattr(face, 'centroid_np', None) is None:
                        try:
                            face.getFacePoints()
                        except Exception:
                            continue
                    c = face.centroid_np
                    point_to_check = np.array([c[0], c[1], c[2]], dtype=np.float64)
                    if not self._point_inside_pick_frustum(point_to_check, P, Frustum):
                        continue
                    if inst is not None and self.viewAssembly and len(self.model.part_instances) > 0:
                        selected_faces[(inst.id, fid)] = face
                    else:
                        selected_faces[fid] = face
                    last_inst = inst
            if last_inst is not None:
                self.model.selected_geometry_instance_id = last_inst.id
            elif selected_faces:
                self.model.selected_geometry_instance_id = None
            return selected_faces

        if self.model.selectOption in ('lines', 'volumes'):
            selected_lines = {}
            last_inst = None
            last_part = None
            for inst, part in self._geometry_pick_instances():
                if self._instance_skip_geometry_pick(inst):
                    continue
                W = self._instance_pick_matrix(inst)
                P, Frustum = self._build_box_pick_frustum(W)
                if P is None:
                    continue
                for lid, pline in part.lines.items():
                    hit = False
                    for pt in pline.points:
                        point_to_check = np.array(
                            [pt.x(), pt.y(), pt.z()], dtype=np.float64)
                        if self._point_inside_pick_frustum(point_to_check, P, Frustum):
                            hit = True
                            break
                    if hit:
                        selected_lines[lid] = pline
                        last_inst = inst
                        last_part = part
            if last_part is not None:
                self.model.setCurrentPart(last_part.name)
                self.model.selected_geometry_instance_id = (
                    last_inst.id if last_inst is not None else None)
            return selected_lines

        if self.model.selectOption == 'point':
            selected_geometry_points = {}
            last_inst = None
            last_part = None
            for inst, part in self._geometry_pick_instances():
                if self._instance_skip_geometry_pick(inst):
                    continue
                W = self._instance_pick_matrix(inst)
                P, Frustum = self._build_box_pick_frustum(W)
                if P is None:
                    continue
                for lid, pline in part.lines.items():
                    pts = pline.points
                    n = len(pts)
                    if n == 0:
                        continue
                    endpoint_ix = [0, n - 1] if n > 1 else [0]
                    for ix in endpoint_ix:
                        pt = pts[ix]
                        point_to_check = np.array(
                            [pt.x(), pt.y(), pt.z()], dtype=np.float64)
                        if not self._point_inside_pick_frustum(
                                point_to_check, P, Frustum):
                            continue
                        selected_geometry_points[(lid, ix)] = pt.returnCopy()
                        last_inst = inst
                        last_part = part
            if last_part is not None:
                self.model.setCurrentPart(last_part.name)
                self.model.selected_geometry_instance_id = (
                    last_inst.id if last_inst is not None else None)
            return selected_geometry_points

        return {}


    def drawRectangle(self):
        '''
    Draw a rectangle from where in the viewer the 
    mouse pointer is clicked to where it is released.
    '''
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
        
        
        
        
    def _draw_load_glyphs(self):
        '''Draw load arrows on the instance each load was applied to.'''
        glDisable(GL_LIGHTING)
        cull_was_on = glIsEnabled(GL_CULL_FACE)
        glDisable(GL_CULL_FACE)
        active_sid = getattr(self.model, 'active_solution_id', None)
        active_sol = (self.model.fe_solutions or {}).get(active_sid, {})
        active_loads = set(active_sol.get('loads') or [])
        for ld in self.model.loads.values():
            if active_sid is not None and getattr(ld, 'name', None) not in active_loads:
                continue
            dl = getattr(ld, 'display_list', None)
            if dl is None:
                continue
            g = ld.geometry or {}
            pname = g.get('part_name')
            iid = g.get('instance_id') or self.model.instance_id_for_part(pname)
            if self.viewAssembly and len(self.model.part_instances) > 0:
                inst = None
                if iid:
                    inst = next(
                        (i for i in self.model.part_instances if i.id == iid), None)
                if inst is None and self.model.active_instance_id:
                    inst = next(
                        (i for i in self.model.part_instances
                         if i.id == self.model.active_instance_id), None)
                if inst is None and pname:
                    for cand in self.model.part_instances:
                        if cand.part_name == pname and cand.visible:
                            inst = cand
                            break
                if inst is None or not inst.visible:
                    continue
                glPushMatrix()
                glMultMatrixf(inst.transform.m)
                glCallList(dl)
                glPopMatrix()
            elif self.model.currentPart is not None:
                if pname == self.model.currentPart.name:
                    glCallList(dl)
        if cull_was_on:
            glEnable(GL_CULL_FACE)
        glEnable(GL_LIGHTING)

    def _draw_constraint_glyphs(self):
        '''Draw TouchLock markers (world-space orange points).'''
        dl = self.model.displayLists.get('constraints')
        if dl is None:
            return
        glDisable(GL_LIGHTING)
        glCallList(dl)
        glEnable(GL_LIGHTING)

    def _draw_boundary_glyphs(self):
        '''Draw displacement BC cones on the instance each boundary was applied to.'''
        glDisable(GL_LIGHTING)
        cull_was_on = glIsEnabled(GL_CULL_FACE)
        glDisable(GL_CULL_FACE)
        active_sid = getattr(self.model, 'active_solution_id', None)
        active_sol = (self.model.fe_solutions or {}).get(active_sid, {})
        active_boundaries = set(active_sol.get('boundaries') or [])

        for bc in self.model.boundaries.values():
            if getattr(bc, 'type', '') != 'Displacement':
                continue
            if active_sid is not None and getattr(bc, 'name', None) not in active_boundaries:
                continue
            dl = getattr(bc, 'display_list', None)
            if dl is None:
                continue
            entries = self.model._boundary_face_entries(bc.geometry or {})
            if not entries:
                continue
            pname = entries[0].get('part_name')
            iid = entries[0].get('instance_id')
            if iid is None and pname:
                iid = self.model.instance_id_for_part(pname)

            if self.viewAssembly and len(self.model.part_instances) > 0:
                if not iid:
                    continue
                inst = next(
                    (i for i in self.model.part_instances if i.id == iid), None)
                if inst is None or not inst.visible:
                    continue
                glPushMatrix()
                glMultMatrixf(inst.transform.m)
                glCallList(dl)
                glPopMatrix()
            elif self.model.currentPart is not None:
                if pname == self.model.currentPart.name:
                    glCallList(dl)

        if cull_was_on:
            glEnable(GL_CULL_FACE)
        glEnable(GL_LIGHTING)

    def _draw_assembly_geometry(self):
        for inst in self.model.part_instances:
            if not inst.visible:
                continue
            style = self._instance_draw_style(inst)
            if style == 'hidden':
                continue
            part = self.model.parts.get(inst.part_name)
            if part is None:
                continue
            glPushMatrix()
            glMultMatrixf(inst.transform.m)
            wire_only = self.viewWireframe or style == 'wireframe'
            if wire_only:
                self._safe_gl_call_list(part.displayLists['lines'])
            else:
                if part.displayLists['faces'] != None:
                    glEnable(GL_POLYGON_OFFSET_FILL)
                    glPolygonOffset(1.0, 1.0)
                    self._safe_gl_call_list(part.displayLists['faces'])
                    glDisable(GL_POLYGON_OFFSET_FILL)
                glDisable(GL_LIGHTING)
                self._safe_gl_call_list(part.displayLists['lines'])
                if self.viewSeeds:
                    self._safe_gl_call_list(part.displayLists['seeds'])
                glEnable(GL_LIGHTING)
            glPopMatrix()

    def _sync_results_display_lists_to_cdl(self, part):
        """Copy results part display list ids into currentDisplayList."""
        if part is None:
            return
        cDL = self.currentDisplayList
        dl = part.displayLists
        cDL['displayLists']['wireframe'] = dl.get('wireframe')
        cDL['displayLists']['elements'] = dl.get('elements')
        cDL['displayLists']['average'] = dl.get('average')
        cDL['displayLists']['wireframe_undeformed'] = dl.get(
            'wireframe_undeformed')

    def _on_eigen_animation_tick(self):
        cr = getattr(self.model, 'currentResults', None) or {}
        if not self.viewResults or not self.viewAnimate:
            return
        if cr.get('result') != 'modeshapes':
            return
        if self.viewFrame == 12:
            self.veiwFrameRising = False
            self.viewFrame = 11
        elif self.viewFrame == 0:
            self.veiwFrameRising = True
            self.viewFrame = 1
        else:
            if self.veiwFrameRising:
                self.viewFrame += 1
            else:
                self.viewFrame -= 1
        from results import parse_mode_index, ensure_eigenmode_runtime_cache

        part = getattr(self.model, 'results_part', None)
        session = getattr(self.model, 'out_results', None)
        if part is not None and session is not None:
            cr = getattr(self.model, 'currentResults', None) or {}
            sol = cr.get('solution') or session.active_solution
            mode_index = parse_mode_index(cr.get('subresult'))
            ensure_eigenmode_runtime_cache(
                session,
                session.mesh,
                sol,
                mode_index,
            )
            self._sync_results_display_lists_to_cdl(part)
        self.sync_eigen_animation_timer()
        self.update()

    def sync_eigen_animation_timer(self):
        cr = getattr(self.model, 'currentResults', None) or {}
        if (self.viewResults and self.viewAnimate
                and cr.get('result') == 'modeshapes'):
            idx = min(self.viewFrame, len(self.viewAnimationSpeed) - 1)
            ms = int(1000.0 * float(self.viewAnimationSpeed[idx]))
            self._eigen_timer.setInterval(max(16, ms))
            if not self._eigen_timer.isActive():
                self._eigen_timer.start()
        else:
            self._eigen_timer.stop()

    def _draw_results_scene(self, cDL):
        '''Draw deformed mesh and scalar contour from ``*.out`` results.'''
        if cDL.get('result') == 'modeshapes':
            self._draw_eigenmode_scene(cDL)
            return
        dl = cDL.get('displayLists') or {}
        ref = (dl.get('wireframe_undeformed')
               if self.viewUndeformedReference else None)

        if self.viewWireframe:
            glDisable(GL_LIGHTING)
            self._safe_gl_call_list(ref)
            self._safe_gl_call_list(dl.get('wireframe'))
            glEnable(GL_LIGHTING)
            self._draw_results_set_highlights()
            return

        if self.viewShaded:
            if cDL.get('result') == 'stress' and self.viewAveraged:
                contour = dl.get('average')
            else:
                contour = dl.get('elements') or dl.get('average')
            if contour:
                glDisable(GL_LIGHTING)
                glDisable(GL_CULL_FACE)
                self._safe_gl_call_list(contour)
                glEnable(GL_CULL_FACE)
                glEnable(GL_LIGHTING)

        glDisable(GL_LIGHTING)
        self._safe_gl_call_list(dl.get('wireframe'))
        self._safe_gl_call_list(ref)
        glEnable(GL_LIGHTING)
        self._draw_results_set_highlights()

    def _results_display_context(self):
        session = getattr(self.model, 'out_results', None)
        if session is None:
            return None, None, None, None, False
        cr = getattr(self.model, 'currentResults', None) or {}
        sol = cr.get('solution') or session.active_solution
        sf = float(getattr(self.model, 'scale_factor', 1.0))
        is_eigen = session.is_eigenmodes(sol) and cr.get('result') == 'modeshapes'
        return session, sol, sf, session.mesh, is_eigen

    def _results_node_position(self, mesh, node, sol, sf, is_eigen):
        if is_eigen:
            from nodes import node_xyz
            return node_xyz(node)
        from results import deformed_position
        return deformed_position(node, sol, sf, getattr(self.model, 'out_results', None))

    def _draw_results_set_highlights(self):
        """Red nodes / element wireframes for results-file nodesets and elementsets."""
        node_ids = getattr(self.model, 'results_highlight_nodes', None) or set()
        elem_ids = getattr(self.model, 'results_highlight_elements', None) or set()
        if not node_ids and not elem_ids:
            return
        session, sol, sf, mesh, is_eigen = self._results_display_context()
        if session is None or mesh is None or not mesh.nodes:
            return

        if elem_ids:
            self._draw_results_elementset_highlight(
                mesh, elem_ids, sol, sf, is_eigen)
        if node_ids:
            self._draw_results_nodeset_highlight(
                mesh, node_ids, sol, sf, is_eigen)

    def _draw_results_nodeset_highlight(self, mesh, node_ids, sol, sf, is_eigen):
        glDisable(GL_LIGHTING)
        glPointSize(9.0)
        glColor3f(1.0, 0.0, 0.0)
        glBegin(GL_POINTS)
        for nid in node_ids:
            node = mesh.nodes.get(int(nid))
            if node is None:
                continue
            x, y, z = self._results_node_position(mesh, node, sol, sf, is_eigen)
            glVertex3f(float(x), float(y), float(z))
        glEnd()
        glEnable(GL_LIGHTING)

    def _draw_results_elementset_highlight(self, mesh, elem_ids, sol, sf, is_eigen):
        tet_edges = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
        glDisable(GL_LIGHTING)
        glLineWidth(2.5)
        glColor3f(1.0, 0.0, 0.0)
        glBegin(GL_LINES)
        for eid in elem_ids:
            el = mesh.elements.get(int(eid))
            if el is None:
                continue
            nodes = getattr(el, 'nodes', None) or []
            if len(nodes) < 4:
                continue
            corners = nodes[:4]
            pts = []
            for nd in corners:
                nnum = int(getattr(nd, 'number', nd))
                node = mesh.nodes.get(nnum)
                if node is None:
                    pts = []
                    break
                pts.append(self._results_node_position(mesh, node, sol, sf, is_eigen))
            if len(pts) != 4:
                continue
            for i, j in tet_edges:
                p1, p2 = pts[i], pts[j]
                glVertex3f(float(p1[0]), float(p1[1]), float(p1[2]))
                glVertex3f(float(p2[0]), float(p2[1]), float(p2[2]))
        glEnd()
        glLineWidth(1.0)
        glEnable(GL_LIGHTING)

    def _draw_eigenmode_scene(self, cDL):
        '''Animated eigenmode wireframe and shaded skin from ``*.out`` results.'''
        from results import (
            ensure_eigenmode_runtime_cache,
            ensure_eigenmode_runtime_frame_lists,
            parse_mode_index,
        )
        dl = cDL.get('displayLists') or {}
        session = getattr(self.model, 'out_results', None)
        if session is None:
            return
        cr = getattr(self.model, 'currentResults', None) or {}
        sol = cr.get('solution') or session.active_solution
        mode_index = parse_mode_index(cr.get('subresult'))
        ensure_eigenmode_runtime_cache(session, session.mesh, sol, mode_index)
        frame_lists = ensure_eigenmode_runtime_frame_lists(
            session,
            session.mesh,
            sol,
            mode_index,
            float(getattr(self.model, 'scale_factor', 20.0)),
            self.viewFrame,
            getattr(self.model.results_part, 'colors', {}),
            bool(self.viewUndeformedReference),
            need_elements=bool(self.viewShaded),
        )
        if not frame_lists:
            return
        ref = frame_lists.get('wireframe_undeformed')
        wf = frame_lists.get('wireframe')
        el = frame_lists.get('elements')

        if self.viewWireframe:
            glDisable(GL_LIGHTING)
            self._safe_gl_call_list(ref)
            self._safe_gl_call_list(wf)
            glEnable(GL_LIGHTING)
            return

        if self.viewShaded:
            glDisable(GL_CULL_FACE)
            glEnable(GL_POLYGON_OFFSET_FILL)
            glPolygonOffset(1.0, 1.0)
            self._safe_gl_call_list(el)
            glDisable(GL_POLYGON_OFFSET_FILL)
            glEnable(GL_CULL_FACE)

        glDisable(GL_LIGHTING)
        self._safe_gl_call_list(wf)
        self._safe_gl_call_list(ref)
        glEnable(GL_LIGHTING)
        self._draw_results_set_highlights()

    def _draw_assembly_mesh(self):
        for inst in self.model.part_instances:
            if not inst.visible:
                continue
            if self._instance_draw_style(inst) == 'hidden':
                continue
            part = self.model.parts.get(inst.part_name)
            if part is None:
                continue
            glPushMatrix()
            glMultMatrixf(inst.transform.m)
            wire_only = self.viewWireframe or self._instance_draw_style(inst) == 'wireframe'
            if wire_only:
                self._safe_gl_call_list(part.displayLists['wireframe'])
            else:
                if self.viewAveraged:
                    self._safe_gl_call_list(part.displayLists.get('average'))
                else:
                    if part.displayLists['elements'] != None:
                        glEnable(GL_POLYGON_OFFSET_FILL)
                        glPolygonOffset(1.0, 1.0)
                        self._safe_gl_call_list(part.displayLists['elements'])
                        glDisable(GL_POLYGON_OFFSET_FILL)
                glDisable(GL_LIGHTING)
                self._safe_gl_call_list(part.displayLists['wireframe'])
                if self.viewNodes:
                    self._safe_gl_call_list(part.displayLists['nodes'])
                glEnable(GL_LIGHTING)
            glPopMatrix()

    def reset_scene_display(self):
        '''Clear cached OpenGL display list references after model replace/clear.'''
        cDL = self.currentDisplayList
        cDL['part'] = 'None'
        cDL['solution'] = 'None'
        cDL['result'] = 'None'
        cDL['subresult'] = 'None'
        cDL['view_radius'] = 2.0
        cDL['view_scope'] = {'max': [1., 1., 1.], 'min': [-1., -1., -1.]}
        for key in cDL['displayLists']:
            cDL['displayLists'][key] = None
        self.modelCentered = False
        self.camera.setSceneRadius(cDL['view_radius'])
        if self.model is not None:
            for part in self.model.parts.values():
                for key in part.displayLists:
                    part.displayLists[key] = None

    def _gl_list_valid(self, list_id):
        if list_id is None:
            return False
        try:
            return bool(glIsList(list_id))
        except Exception:
            return False

    def _safe_gl_call_list(self, list_id):
        if self._gl_list_valid(list_id):
            glCallList(list_id)

    def _rebuild_part_display_lists(self, part):
        '''Compile part display lists; must run with viewer GL context current.'''
        has_geo = bool(part.lines) or bool(part.faces)
        has_mesh = (
            part.mesh is not None
            and getattr(part.mesh, 'elements', None)
            and len(part.mesh.elements) > 0
        )
        if has_geo and not (
                self._gl_list_valid(part.displayLists.get('lines'))
                or self._gl_list_valid(part.displayLists.get('faces'))):
            part.generateDisplayLists('geometry')
        if has_mesh and not self._gl_list_valid(part.displayLists.get('elements')):
            part.generateDisplayLists('mesh')

    def rebuild_model_display_lists(self):
        if self.model is None:
            return
        self.makeCurrent()
        for part in self.model.parts.values():
            self._rebuild_part_display_lists(part)

    def apply_background_preset(self, preset='pre'):
        '''Set clear color on the viewer GL context (safe from UI callbacks).'''
        self.makeCurrent()
        key = 'background_pre' if preset == 'pre' else 'background_post'
        c = self.colors[key]
        glClearColor(c[0], c[1], c[2], c[3])
        glClearDepth(1.0)

    def updateDisplayList(self):
        '''
    Update the currentDisplayList variable to show the 
    current geometry or mesh with the selected loads and 
    boundary conditions, or the selected results.
    '''
        if getattr(self.model, '_display_needs_rebuild', False):
            self.rebuild_model_display_lists()
            self.model._display_needs_rebuild = False
        elif self.model.currentPart is not None:
            part = self.model.currentPart
            need = False
            if self.viewGeometry and (
                    bool(part.lines) or bool(part.faces)):
                need = not (
                    self._gl_list_valid(part.displayLists.get('lines'))
                    or self._gl_list_valid(part.displayLists.get('faces')))
            if self.viewMesh and part.mesh and getattr(part.mesh, 'elements', None):
                if not self._gl_list_valid(part.displayLists.get('elements')):
                    need = True
            if need:
                self.makeCurrent()
                self._rebuild_part_display_lists(part)

        cDL = self.currentDisplayList
        empty_scene = (
            not self.model.part_instances
            and self.model.currentPart is None
        )
        if empty_scene:
            self.reset_scene_display()
            self.update()
            return
        if self.viewGeometry:
            if self.viewAssembly and len(self.model.part_instances) > 0:
                scope, radius = self.model.compute_assembly_view_bounds()
                cDL['part'] = 'assembly'
                cDL['view_radius'] = radius
                cDL['view_scope'] = scope
                for k in ('orientation', 'nodes', 'wireframe', 'elements', 'average', 'seeds', 'lines', 'faces'):
                    cDL['displayLists'][k] = None
            elif self.model.currentPart != None:
                cDL['part'] = self.model.currentPart.name
                cDL['view_radius'] = self.model.currentPart.view_radius
                cDL['view_scope'] = self.model.currentPart.view_scope
                cDL['displayLists']['orientation'] = None
                cDL['displayLists']['nodes'] = None
                cDL['displayLists']['wireframe'] = None
                cDL['displayLists']['elements'] = None
                cDL['displayLists']['average'] = None
                cDL['displayLists']['seeds'] = self.model.currentPart.displayLists['seeds']
                cDL['displayLists']['lines'] = self.model.currentPart.displayLists['lines']
                cDL['displayLists']['faces'] = self.model.currentPart.displayLists['faces']

        elif self.viewResults:
            part = getattr(self.model, 'results_part', None)
            if part is None or getattr(self.model, 'out_results', None) is None:
                self.reset_scene_display()
                self.update()
                return
            from results import ensure_results_display_lists, rebuild_results_display_lists

            session = self.model.out_results
            current = self.model.currentResults or {}
            active_solution = current.get('solution') or session.active_solution
            if session.is_eigenmodes(active_solution):
                result_type = 'modeshapes'
                if current.get('result') != 'modeshapes':
                    current['result'] = 'modeshapes'
                    self.model.currentResults = current
            else:
                result_type = current.get('result') or 'displacement'
            if session._display_dirty:
                if result_type == 'modeshapes':
                    # Eigenmodes use runtime deformation rendering, not contour lists.
                    session._display_dirty = False
                    self._defer_results_rebuild = False
                if self._suspend_results_rebuild:
                    self._defer_results_rebuild = True
                    self.update()
                    return
                if result_type != 'modeshapes' and not self._allow_sync_results_rebuild:
                    self._defer_results_rebuild = True
                elif result_type != 'modeshapes':
                    meta = rebuild_results_display_lists(
                        self.model,
                        part,
                        result_type,
                        scale_factor=float(getattr(self.model, 'scale_factor', 20.0)),
                        viewer=self,
                    )
                    if meta:
                        cDL['result'] = meta.get('result')
                        cDL['solution'] = meta.get('solution')
                        cDL['legend_title'] = meta.get('legend_title')
                        cDL['info'] = meta.get('info')
                        cDL['subresult'] = meta.get('subresult')
                        cDL['legend_underflow'] = bool(meta.get('legend_underflow', False))
                        cDL['legend_overflow'] = bool(meta.get('legend_overflow', False))
                        if meta.get('vmin') is not None:
                            cDL['min_val'] = meta['vmin']
                            cDL['max_val'] = meta['vmax']
            elif result_type != 'modeshapes':
                ensure_results_display_lists(self.model, part, self)

            if result_type == 'modeshapes':
                # Eigenmodes are rendered from runtime cache in _draw_eigenmode_scene.
                pass

            cDL['part'] = part.name
            cDL['view_radius'] = part.view_radius
            cDL['view_scope'] = part.view_scope
            cDL['solution'] = self.model.currentResults.get('solution')
            cDL['result'] = result_type
            cDL['subresult'] = (self.model.currentResults or {}).get('subresult')
            cDL['legend_underflow'] = bool(cDL.get('legend_underflow', False))
            cDL['legend_overflow'] = bool(cDL.get('legend_overflow', False))
            if result_type == 'modeshapes':
                cDL['min_val'] = cDL['max_val'] = None
                cDL['legend_underflow'] = False
                cDL['legend_overflow'] = False
            rng = getattr(self.model, 'results_scalar_range', None)
            if rng is None:
                rng = getattr(self.model, 'results_stress_range', None)
            if result_type == 'stress' and self.viewAveraged:
                avg_rng = getattr(self.model, 'results_avg_scalar_range', None)
                if avg_rng:
                    rng = avg_rng
            if (cDL.get('min_val') is None or cDL.get('max_val') is None) and rng:
                cDL['min_val'], cDL['max_val'] = rng
            else:
                if cDL.get('min_val') is None or cDL.get('max_val') is None:
                    cDL['min_val'] = cDL['max_val'] = None
            if result_type != 'stress':
                cDL['legend_underflow'] = False
                cDL['legend_overflow'] = False
            self._sync_results_display_lists_to_cdl(part)
            for k in ('orientation', 'nodes', 'seeds', 'lines', 'faces'):
                cDL['displayLists'][k] = None

        elif self.viewMesh:
            if self.viewAssembly and len(self.model.part_instances) > 0:
                scope, radius = self.model.compute_assembly_view_bounds()
                cDL['part'] = 'assembly'
                cDL['view_radius'] = radius
                cDL['view_scope'] = scope
                for k in ('orientation', 'nodes', 'wireframe', 'elements', 'average', 'seeds', 'lines', 'faces'):
                    cDL['displayLists'][k] = None
            elif self.model.currentPart != None:
                cDL['part'] = self.model.currentPart.name
                cDL['view_radius'] = self.model.currentPart.view_radius
                cDL['view_scope'] = self.model.currentPart.view_scope
                cDL['displayLists']['orientation'] = None
                cDL['displayLists']['nodes'] = self.model.currentPart.displayLists['nodes']
                cDL['displayLists']['wireframe'] = self.model.currentPart.displayLists['wireframe']
                cDL['displayLists']['elements'] = self.model.currentPart.displayLists['elements']
                cDL['displayLists']['average'] = None
                cDL['displayLists']['seeds'] = None
                cDL['displayLists']['lines'] = None
                cDL['displayLists']['faces'] = None
            else:
                for k in ('orientation', 'nodes', 'wireframe', 'elements', 'average',
                          'seeds', 'lines', 'faces'):
                    cDL['displayLists'][k] = None
        else:
            for k in ('orientation', 'nodes', 'wireframe', 'elements', 'average',
                      'seeds', 'lines', 'faces'):
                cDL['displayLists'][k] = None

        self.camera.setSceneRadius( cDL['view_radius'] )
        self.update()
        
        