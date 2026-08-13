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
from contourplot import ColormapTextures, RAINBOW_COLORS
from resultfields import NODE_DOF_TREE_LABELS, FRF_PART_TREE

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
        self.setMinimumSize(500, 500)
        self.width = 100
        self.height = 100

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
                    elif sol.type == 'SteadyState':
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
        store = self._historyStore(sol, result)
        if not store:
            print('\n\tUnknown type of result for SteadyState solution:', result)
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
        part_key = part if part in ('REAL', 'IMAG', 'MAGN', 'PHASE') else 'MAGN'
        keys = [component] if component in store[item_id] else list(store[item_id].keys())
        use_loglog = part_key == 'MAGN'
        use_semilogx = part_key != 'MAGN'
        for key in keys:
            y = _complexPart(store[item_id][key], part_key)
            if y is None:
                continue
            name = _dofLabel(key) if not is_element else key
            part_lbl = _FRF_PART_LABELS.get(part_key, part_key)
            label = '%s: %s %s' % (subresult, name, part_lbl)
            _plotXy(sol.f, y, label, loglog=use_loglog, semilogx=use_semilogx, scatter=True)
        plt.xlabel('freq (Hz)')
        ylab = result
        if component:
            ylab = '%s %s' % (result, _dofLabel(component) if not is_element else component)
        plt.ylabel('%s %s' % (ylab, _FRF_PART_LABELS.get(part_key, part_key).lower()))
        plt.title('SteadyState FRF: ' + solution)
        plt.legend()
        plt.show()

    def paintGL(self):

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
                if '.step' in self.gui.new_file_import['file'] or \
                    '.stp' in self.gui.new_file_import['file']:
                    self.model.importGeometry(self.gui.new_file_import['file'])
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

        if self.viewNodes:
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

        if self.viewShaded:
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
        else:
            pass

        # Boundaries / constraints / loads must be drawn after the mesh, or the
        # wireframe/shaded geometry hides them via the depth buffer.
        if self.viewBoundaries or self.viewConstraints or self.viewLoads or self.viewSolutions:
            self.drawSolutionOverlays()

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


    def mouseMoveEvent(self, mouseEvent):
        if int(mouseEvent.buttons()) != QtCore.Qt.NoButton:
            # user is dragging
            delta_x = mouseEvent.x() - self.oldx
            delta_y = self.oldy - mouseEvent.y()
            if int(mouseEvent.buttons()) & QtCore.Qt.LeftButton:
                if (self.activeCTRL and self.activeALT):
                    self.camera.orbit(self.oldx,self.oldy,mouseEvent.x(),mouseEvent.y())
                else:
                    self.activeSelection = True
                    self.selectionRectangleEnd = [mouseEvent.x(), mouseEvent.y()]
            elif int(mouseEvent.buttons()) & QtCore.Qt.RightButton :
                self.camera.dollyCameraForward( 3*(delta_x+delta_y), False )
            elif int(mouseEvent.buttons()) & QtCore.Qt.MidButton :
                self.camera.translateSceneRightAndUp( delta_x, delta_y )
            self.update()
        self.oldx = mouseEvent.x()
        self.oldy = mouseEvent.y()


    def mouseDoubleClickEvent(self, mouseEvent):
        self.model.selected_elements.clear()
        self.model.elementsSelected = False
        self.model.selected_nodes.clear()
        self.model.nodesSelected = False
        self.update()


    def mousePressEvent(self, e):
        if self.mouseButtonPressed == False:
            self.selectionRectangleStart = [e.x(), e.y()]
        self.mouseButtonPressed = True


    def mouseReleaseEvent(self, e):
        self.mouseButtonPressed = False
        if self.activeSelection and self.viewGeometry:
            geom =  self.currentDisplayList['geometry']
            selected_lines = self.lineSelect()
            for line in geom['lines']:
                if line in selected_lines:
                    if self.activeCTRL:
                        if self.model.geoSelectOption == 'Lines':
                            if (line in self.model.selected_lines):
                                del self.model.selected_lines[line]
                    elif self.activeSHIFT:
                        self.model.selected_lines[line] = geom['lines'][line]
                    else:
                        self.model.selected_lines[line] = geom['lines'][line]
                else:
                    if self.activeCTRL:
                        pass
                    elif self.activeSHIFT:
                        pass
                    else:
                        if (line in self.model.selected_lines):
                            del self.model.selected_lines[line]
            if self.model.geoSelectOption == 'Lines':
                self.model.linesSelected = True
                self.model.facesSelected = False
                self.model.volumesSelected = False
                self.model.selectedGeometryDisplay(self.currentDisplayList['geometry'])
            elif self.model.geoSelectOption == 'Faces' and geom != None:
                for face in geom['faces']:
                    selected = True
                    for edge in geom['faces'][face]['edges']:
                        for line in geom['faces'][face]['edges'][edge]['lines']:
                            if line not in selected_lines:
                                selected = False
                                break
                    if selected:
                        if self.activeCTRL:
                            if (face in self.model.selected_faces):
                                del self.model.selected_faces[face]
                        elif self.activeSHIFT:
                            self.model.selected_faces[face] = geom['faces'][face]
                        else:
                            self.model.selected_faces[face] = geom['faces'][face]
                    else:
                        if self.activeCTRL:
                            pass
                        elif self.activeSHIFT:
                            pass
                        else:
                            if (face in self.model.selected_faces):
                                del self.model.selected_faces[face]
                self.model.linesSelected = False
                self.model.facesSelected = True
                self.model.volumesSelected = False
                self.model.selectedGeometryDisplay(self.currentDisplayList['geometry'])
            else:
                pass
            self.activeSelection = False
            self.update()

            
        elif self.activeSelection and self.currentDisplayList['mesh'] != None:
            nodes = self.nodeSelect()
            for node in self.currentDisplayList['mesh'].nodes:
                if node in nodes:
                    if self.activeCTRL:
                        if self.model.selectOption == 'Nodes':
                            if (node in self.model.selected_nodes):
                                del self.model.selected_nodes[node]
                    elif self.activeSHIFT:
                        self.model.selected_nodes[node] = self.currentDisplayList['mesh'].nodes[node]
                    else:
                        self.model.selected_nodes[node] = self.currentDisplayList['mesh'].nodes[node]
                else:
                    if self.activeCTRL:
                        pass
                    elif self.activeSHIFT:
                        pass
                    else:
                        if (node in self.model.selected_nodes):
                            del self.model.selected_nodes[node]
            if self.model.selectOption == 'Nodes':
                self.model.nodesSelected = True
                self.model.elementsSelected = False
            elif self.model.selectOption == 'Elements' and self.currentDisplayList['mesh'] != None:
                for elm in self.currentDisplayList['mesh'].elements:
                    selected = True
                    for node in self.currentDisplayList['mesh'].elements[elm].nodes:
                        if selected == False:
                            break
                        if node.number not in nodes:
                            selected = False
                    if selected == True:
                        if self.activeCTRL:
                            if (elm in self.model.selected_elements):
                                del self.model.selected_elements[elm]
                        elif self.activeSHIFT:
                            self.model.selected_elements[elm] = self.currentDisplayList['mesh'].elements[elm]
                        else:
                            self.model.selected_elements[elm] = self.currentDisplayList['mesh'].elements[elm]
                    else:
                        if self.activeCTRL:
                            pass
                        elif self.activeSHIFT:
                            pass
                        else:
                            if (elm in self.model.selected_elements):
                                del self.model.selected_elements[elm]
                self.model.nodesSelected = False
                self.model.elementsSelected = True
                self.model.selectedElementsDisplay(self.currentDisplayList['mesh'])
            else:
                pass
            self.activeSelection = False
            self.update()
        else:
            pass
        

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
            for node in meshnodes:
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
        









