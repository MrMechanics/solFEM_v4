#! /usr/bin/env python3
#
#
#	guiFEM.py
#  ------------
#
#	This is the guiFEM module. It generates the
#   graphical user interface for the solFEM_v3 CAE
#   using PyQt5.
#	






import os
import sys
import re
import pickle
from math import floor, ceil
from copy import deepcopy
import numpy as np
from scipy.spatial import Delaunay, cKDTree

sys.path.insert(1, '../Objects')
sys.path.insert(1, '../Modules')

from meshes import *
from nodes import *
from elements import *
from loads import *
from boundaries import *
from constraints import *
from materials import *
from sections import *
from geometry import *
from quaternion import *
from contourplot import *
from beamdisplay import *
from converter import *
from parts import import_step_file_as_parts, seed_line, ensurePartColor
from gmshmesh import (
    mesh_part_with_gmsh, geometry_pick_tolerance, nodes_on_face,
    nodes_on_line, nodes_on_vertex,
)

try:
    from OpenGL.GL import *
    from OpenGL.GLU import *
except:
    print(' Error PyOpenGL not installed properly!!')
    sys.exit()
    






class Model(object):
    '''
Class describing the 3D model to be
rendered by the viewer. Builds
OpenGL display lists from .out-files
or .sol-files.
'''
    def __init__(self, gui):

        self.gui = gui
        
        self.nodesets = {}
        self.elementsets = {}
        self.nodeset_names = {}
        self.elementset_names = {}
        # N-mm-tonne-s: E in N/mm^2 (MPa), density in tonne/mm^3.
        # Use gravity acceleration 9810 mm/s^2 so body forces stay in N.
        self.materials = {'aluminum':        {'Elasticity': 69000.,  'Poisson ratio': 0.33, 'Density': 2.70e-9},
                          'copper':          {'Elasticity': 110000., 'Poisson ratio': 0.34, 'Density': 8.96e-9},
                          'steel':           {'Elasticity': 210000., 'Poisson ratio': 0.30, 'Density': 7.85e-9},
                          'stainless_steel': {'Elasticity': 200000., 'Poisson ratio': 0.29, 'Density': 8.00e-9},
                          'titanium':        {'Elasticity': 110000., 'Poisson ratio': 0.34, 'Density': 4.50e-9},
                          'brass':           {'Elasticity': 100000., 'Poisson ratio': 0.34, 'Density': 8.50e-9}}
        self.sections = {}
        self.meshes = {}
        self.results = {}
        self.geometry = {}

        self.nodesSelected = False
        self.selected_nodes = {}
        self.elementsSelected = False
        self.selected_elements = {}
        self.selectOption = 'Nodes'
        
        self.linesSelected = False
        self.selected_lines = {}
        self.facesSelected = False
        self.selected_faces = {}
        self.verticesSelected = False
        self.selected_vertices = {}
        self.volumesSelected = False
        self.selected_volumes = {}
        self.geoSelectOption = 'Lines'

        self.scaleShearBendDiagram = 1.
        self.scale_factor = 20.
        self.displayLists = {}


    def clearModel(self):
        '''
    Clears out all data in model from
    current session.
    '''
        self.gui.viewer.currentGeometry = 'None'
        self.gui.viewer.currentMesh = 'None'
        self.gui.viewer.currentSolution = 'None'
        self.gui.viewer.currentResults = 'None'
        self.gui.current_results = {'Solution': 'None', 'Result': 'None', 'Subresult': 'None'}
        self.gui.viewer.viewShaded = False
        self.gui.viewer.viewWireframe = True
        self.gui.viewer.viewMeshLines = True
        if hasattr(self.gui, 'meshLinesAction'):
            self.gui.meshLinesAction.setChecked(True)
        self.gui.viewer.viewMesh = True
        self.gui.viewer.viewGeometry = False
        self.gui.viewer.viewBoundaries = False
        self.gui.viewer.viewConstraints = False
        self.gui.viewer.viewLoads = False
        self.gui.viewer.viewSolutions = False
        self.gui.viewer.viewResults = False
        self.gui.viewer.currentDisplayList = {  'mesh':			None,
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

        self.nodesSelected = False
        self.selected_nodes = {}
        self.elementsSelected = False
        self.selected_elements = {}

        self.linesSelected = False
        self.selected_lines = {}
        self.facesSelected = False
        self.selected_faces = {}
        self.verticesSelected = False
        self.selected_vertices = {}
        self.volumesSelected = False
        self.selected_volumes = {}

        self.nodesets.clear()
        self.elementsets.clear()
        self.nodeset_names.clear()
        self.elementset_names.clear()
        self.geometry.clear()
        self.results.clear()
        self.meshes.clear()
        # N-mm-tonne-s: E in N/mm^2 (MPa), density in tonne/mm^3.
        # Use gravity acceleration 9810 mm/s^2 so body forces stay in N.
        self.materials = {'aluminum':        {'Elasticity': 69000.,  'Poisson ratio': 0.33, 'Density': 2.70e-9},
                          'copper':          {'Elasticity': 110000., 'Poisson ratio': 0.34, 'Density': 8.96e-9},
                          'steel':           {'Elasticity': 210000., 'Poisson ratio': 0.30, 'Density': 7.85e-9},
                          'stainless_steel': {'Elasticity': 200000., 'Poisson ratio': 0.29, 'Density': 8.00e-9},
                          'titanium':        {'Elasticity': 110000., 'Poisson ratio': 0.34, 'Density': 4.50e-9},
                          'brass':           {'Elasticity': 100000., 'Poisson ratio': 0.34, 'Density': 8.50e-9}}
        self.sections.clear()
        self.displayLists.clear()
        self.gui.viewer.update()


    def deleteFromModel(self):
        '''
    Deletes selected items from self.model.
    '''
        if self.gui.new_deletion['---'] == 'none':
            pass
        elif self.gui.new_deletion['Delete...'] in ['Element(s)', 'Node(s)']:
            mesh = self.meshes[self.gui.viewer.currentMesh]
            if self.gui.new_deletion['Delete...'] == 'Element(s)':
                print('\n\tDeleting selected elements:',end=' ')
                if len(self.selected_elements) < 9:
                    print(sorted(self.selected_elements.keys()))
                else:
                    d = sorted(self.selected_elements.keys())
                    print('['+str(d[0])+', '+str(d[1])+', '+str(d[2])+', '+str(d[3])+', '+str(d[4])+ \
                            ', '+str(d[5])+', '+str(d[6])+', '+str(d[7])+', ...]')
                for element in self.selected_elements:
                    del_nodes = []
                    for node in range(len(mesh.elements[element].nodes)):
                        del_node = True
                        for elm in mesh.elements:
                            if elm != element and mesh.elements[element].nodes[node] in \
                                                                    mesh.elements[elm].nodes:
                                del_node = False
                        if del_node:
                            del_nodes.append(mesh.elements[element].nodes[node])
                    for node in mesh.elements[element].nodes:
                        if node in del_nodes:
                            del mesh.nodes[node.number]
                    del mesh.elements[element]
            else:
                print('\n\tDeleting selected nodes:',end=' ')
                if len(self.selected_nodes) < 9:
                    print(sorted(self.selected_nodes.keys()))
                else:
                    d = sorted(self.selected_nodes.keys())
                    print('['+str(d[0])+', '+str(d[1])+', '+str(d[2])+', '+str(d[3])+', '+str(d[4])+ \
                            ', '+str(d[5])+', '+str(d[6])+', '+str(d[7])+', ...]')
                for node in self.selected_nodes:
                    del_node = True
                    for element in mesh.elements:
                        if self.selected_nodes[node] in mesh.elements[element].nodes:
                            del_node = False
                    if del_node:
                        del mesh.nodes[node]
                    else:
                        print('\n\tCannot delete node', node, 'because it is attached to an element')

            self.nodesSelected = False
            self.selected_nodes.clear()
            self.elementsSelected = False
            self.selected_elements.clear()

            if len(mesh.nodes) != 0:
                x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
            else:
                x_max = x_min = y_max = y_min = z_max = z_min = 0
            mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
            mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
            self.buildDisplayList(mesh)
            self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
            self.elementOrientation()
            self.gui.viewer.update()
            
        elif self.gui.new_deletion['Delete...'] == 'Nodeset':
            ns_id = int(self.gui.new_deletion['---'])
            del self.nodesets[ns_id]
            self.nodeset_names.pop(ns_id, None)
            print('\n\tDeleting nodeset', self.gui.new_deletion['---'])
        elif self.gui.new_deletion['Delete...'] == 'Elementset':
            es_id = int(self.gui.new_deletion['---'])
            del self.elementsets[es_id]
            self.elementset_names.pop(es_id, None)
            print('\n\tDeleting elementset', self.gui.new_deletion['---'])
        elif self.gui.new_deletion['Delete...'] == 'Superelement':
            sid = int(self.gui.new_deletion['---'])
            removed = False
            for mesh_name, mesh_obj in self.meshes.items():
                ses = getattr(mesh_obj, 'superelements', None) or {}
                if sid in ses:
                    del mesh_obj.superelements[sid]
                    print('\n\tDeleting superelement', sid, 'from mesh', mesh_name)
                    removed = True
            if not removed:
                print('\n\tSuperelement', sid, 'was not found.')
            else:
                self.syncSuperelements()

        elif self.gui.new_deletion['Delete...'] == 'Material':
            del self.materials[self.gui.new_deletion['---']]
            print('\n\tDeleting material', self.gui.new_deletion['---'])
            sect_to_delete = []
            for section in self.sections:
                if self.sections[section]['Material'] == self.gui.new_deletion['---']:
                    sect_to_delete.append(section)
                    print('\n\tDeleting section', section, 'because it has material', self.gui.new_deletion['---'])
                    for mesh in self.meshes:
                        for element in self.meshes[mesh].elements:
                            if self.meshes[mesh].elements[element].section == section:
                                self.meshes[mesh].elements[element].section = None
            for sect in range(len(sect_to_delete)):
                del self.sections[sect_to_delete[sect]]
            for mesh in self.meshes:
                self.checkForSection(self.meshes[mesh])

        elif self.gui.new_deletion['Delete...'] == 'Section':
            print('\n\tDeleting section', self.gui.new_deletion['---'])
            for mesh in self.meshes:
                for element in self.meshes[mesh].elements:
                    if self.meshes[mesh].elements[element].section == self.gui.new_deletion['---']:
                        self.meshes[mesh].elements[element].section = None
            del self.sections[self.gui.new_deletion['---']]
            for mesh in self.meshes:
                self.checkForSection(self.meshes[mesh])

        elif self.gui.new_deletion['Delete...'] == 'Mesh':
            print('\n\tDeleting mesh', self.gui.new_deletion['---'])
            if self.gui.viewer.currentDisplayList['mesh'] == self.meshes[self.gui.new_deletion['---']]:
                self.gui.viewer.currentMesh = 'None'
                self.gui.viewer.currentDisplayList = {  'mesh':			None,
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
                                                        'displaylist':	{ 'nodes':		None,
                                                                          'wireframe':	None,
                                                                          'shaded':		None,
                                                                          'average':	None } }
            del self.meshes[self.gui.new_deletion['---']]

        elif self.gui.new_deletion['Delete...'] == 'Solution':
            for mesh in self.meshes:
                sols = self.meshes[mesh].solutionDefinitions()
                if self.gui.new_deletion['---'] not in sols:
                    continue
                print('\n\tDeleting solution', self.gui.new_deletion['---'], 'from mesh', mesh)
                del self.meshes[mesh].solutions[self.gui.new_deletion['---']]
                if 'solutions' in self.meshes[mesh].displayLists:
                    if self.gui.new_deletion['---'] in self.meshes[mesh].displayLists['solutions']:
                        del self.meshes[mesh].displayLists['solutions'][self.gui.new_deletion['---']]
                if self.gui.viewer.currentDisplayList['solution'] == self.gui.new_deletion['---']:
                    self.gui.viewer.currentDisplayList['solution'] = 'None'
        elif self.gui.new_deletion['Delete...'] == 'Boundary':
            for mesh in self.meshes:
                for solution, sol in self.meshes[mesh].solutionDefinitions().items():
                    del_from_solution = False
                    for boundary in sol['Boundaries']:
                        if boundary == self.gui.new_deletion['---']:
                            print('\n\tDeleting boundary', boundary, 'from solution', solution)
                            del_from_solution = True
                    if del_from_solution:
                        del sol['Boundaries'][self.gui.new_deletion['---']]
                        del self.meshes[mesh].displayLists['solutions'][solution]['boundaries'][self.gui.new_deletion['---']]
        elif self.gui.new_deletion['Delete...'] == 'Constraint':
            for mesh in self.meshes:
                for solution, sol in self.meshes[mesh].solutionDefinitions().items():
                    del_from_solution = False
                    for constraint in sol['Constraints']:
                        if constraint == self.gui.new_deletion['---']:
                            print('\n\tDeleting constraint', constraint, 'from solution', solution)
                            del_from_solution = True
                    if del_from_solution:
                        del sol['Constraints'][self.gui.new_deletion['---']]
                        del self.meshes[mesh].displayLists['solutions'][solution]['constraints'][self.gui.new_deletion['---']]
        elif self.gui.new_deletion['Delete...'] == 'Load':
            for mesh in self.meshes:
                for solution, sol in self.meshes[mesh].solutionDefinitions().items():
                    del_from_solution = False
                    for load in sol['Loads']:
                        if load == self.gui.new_deletion['---']:
                            print('\n\tDeleting load', load, 'from solution', solution)
                            del_from_solution = True
                    if del_from_solution:
                        del sol['Loads'][self.gui.new_deletion['---']]
                        del self.meshes[mesh].displayLists['solutions'][solution]['loads'][self.gui.new_deletion['---']]
        else:
            print('\n\tUnknown delete category:', self.gui.new_deletion['Delete...'])


    def removeSolutionOverlay(self, mesh_name, sol_name, kind, item_name):
        '''kind: boundaries | constraints | loads'''
        mesh = self.meshes.get(mesh_name)
        if mesh is None:
            return
        sols = mesh.solutionDefinitions()
        if sol_name not in sols:
            return
        bucket = {'boundaries': 'Boundaries', 'constraints': 'Constraints', 'loads': 'Loads'}[kind]
        if item_name in sols[sol_name][bucket]:
            del sols[sol_name][bucket][item_name]
        try:
            del mesh.displayLists['solutions'][sol_name][kind][item_name]
        except (KeyError, TypeError):
            pass


    def remapSetIdInSolutions(self, field_names, old_id, new_id):
        '''Update Nodeset / Elementset string fields that reference a set id.'''
        old_s, new_s = str(old_id), str(new_id)
        for mesh in self.meshes.values():
            for sol in mesh.solutionDefinitions().values():
                for bucket in ('Boundaries', 'Constraints', 'Loads'):
                    for item in sol.get(bucket, {}).values():
                        for fld in field_names:
                            if item.get(fld) == old_s:
                                item[fld] = new_s


    def remapNodeNumberInSets(self, old_num, new_num, node_obj):
        for ns_id, ns in self.nodesets.items():
            if old_num in ns:
                del ns[old_num]
                ns[new_num] = node_obj
        for mesh in self.meshes.values():
            if hasattr(mesh, 'nodesets'):
                for ns_id, nlist in list(mesh.nodesets.items()):
                    mesh.nodesets[ns_id] = [new_num if n == old_num else n for n in nlist]


    def remapElementNumberInSets(self, old_num, new_num, elm_obj):
        for es_id, es in self.elementsets.items():
            if old_num in es:
                del es[old_num]
                es[new_num] = elm_obj
        for mesh in self.meshes.values():
            if hasattr(mesh, 'elementsets'):
                for es_id, elist in list(mesh.elementsets.items()):
                    mesh.elementsets[es_id] = [new_num if e == old_num else e for e in elist]


    def editFromModel(self):
        '''
    Apply staged edit_context + dialog data (new_material, new_section, ...).
    Must run with a current OpenGL context when rebuilding overlays.
        '''
        ctx = getattr(self.gui, 'edit_context', None) or {}
        kind = ctx.get('kind')
        if not kind:
            return

        if kind == 'Node':
            self.editNode(ctx)
        elif kind == 'Element':
            self.editElement(ctx)
        elif kind == 'Nodeset':
            self.editNodeset(ctx)
        elif kind == 'Elementset':
            self.editElementset(ctx)
        elif kind == 'Material':
            self.editMaterial(ctx)
        elif kind == 'Section':
            self.editSection(ctx)
        elif kind == 'Mesh':
            self.editMesh(ctx)
        elif kind == 'Boundary':
            self.editBoundary(ctx)
        elif kind == 'Constraint':
            self.editConstraint(ctx)
        elif kind == 'Load':
            self.editLoad(ctx)
        else:
            print('\n\tUnknown edit kind:', kind)
        self.gui.edit_context = {}


    def editNode(self, ctx):
        mesh = self.meshes[self.gui.viewer.currentMesh]
        old = int(ctx['old_number'])
        if old not in mesh.nodes:
            print('\n\tNode', old, 'not found.')
            return
        try:
            new = int(self.gui.new_node['Number'])
            x = float(self.gui.new_node['x-coordinate'])
            y = float(self.gui.new_node['y-coordinate'])
            z = float(self.gui.new_node['z-coordinate'])
        except (ValueError, KeyError):
            print('\n\tInvalid node edit input.')
            return
        node = mesh.nodes[old]
        node.coord[0][0] = x
        node.coord[1][0] = y
        node.coord[2][0] = z
        if new != old:
            if new in mesh.nodes:
                print('\n\tNode number', new, 'already exists. Number not changed.')
            else:
                mesh.nodes[new] = node
                del mesh.nodes[old]
                node.number = new
                self.remapNodeNumberInSets(old, new, node)
                if old in self.selected_nodes:
                    del self.selected_nodes[old]
                    self.selected_nodes[new] = node
                print('\n\tNode', old, 'renumbered to', new)
        print('\n\tNode', node.number, 'updated. Coord:', x, y, z)
        self.buildDisplayList(mesh)
        self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
        self.elementOrientation()


    def editElement(self, ctx):
        mesh = self.meshes[self.gui.viewer.currentMesh]
        old = int(ctx['old_number'])
        if old not in mesh.elements:
            print('\n\tElement', old, 'not found.')
            return
        try:
            new = int(self.gui.new_edit_element['Number'])
        except (ValueError, KeyError):
            print('\n\tInvalid element number.')
            return
        if new == old:
            print('\n\tElement number unchanged.')
            return
        if new in mesh.elements:
            print('\n\tElement number', new, 'already exists.')
            return
        elm = mesh.elements[old]
        mesh.elements[new] = elm
        del mesh.elements[old]
        elm.number = new
        self.remapElementNumberInSets(old, new, elm)
        if old in self.selected_elements:
            del self.selected_elements[old]
            self.selected_elements[new] = elm
        print('\n\tElement', old, 'renumbered to', new)
        self.buildDisplayList(mesh)
        self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
        self.elementOrientation()


    def editNodeset(self, ctx):
        old_id = int(ctx['old_id'])
        if old_id not in self.nodesets:
            print('\n\tNodeset', old_id, 'not found.')
            return
        try:
            new_id = int(self.gui.new_edit_set['Number'])
        except (ValueError, KeyError):
            print('\n\tInvalid nodeset number.')
            return
        if len(self.selected_nodes) != 0:
            membership = dict(self.selected_nodes)
            print('\n\tNodeset membership replaced with', len(membership), 'selected node(s).')
        else:
            membership = dict(self.nodesets[old_id])
            print('\n\tNodeset membership kept (', len(membership), 'nodes).')
        if new_id != old_id:
            if new_id in self.nodesets:
                print('\n\tNodeset', new_id, 'already exists.')
                return
            self.nodesets[new_id] = membership
            del self.nodesets[old_id]
            self.nodeset_names[new_id] = self.nodeset_names.pop(old_id, '')
            for mesh in self.meshes.values():
                if hasattr(mesh, 'nodesets') and old_id in mesh.nodesets:
                    mesh.nodesets[new_id] = list(membership.keys())
                    del mesh.nodesets[old_id]
            self.remapSetIdInSolutions(('Nodeset', 'Nodeset1', 'Nodeset2'), old_id, new_id)
            print('\n\tNodeset', old_id, 'renumbered to', new_id)
        else:
            self.nodesets[old_id] = membership
            for mesh in self.meshes.values():
                if hasattr(mesh, 'nodesets') and old_id in mesh.nodesets:
                    mesh.nodesets[old_id] = list(membership.keys())
            print('\n\tNodeset', old_id, 'updated.')


    def editElementset(self, ctx):
        old_id = int(ctx['old_id'])
        if old_id not in self.elementsets:
            print('\n\tElementset', old_id, 'not found.')
            return
        try:
            new_id = int(self.gui.new_edit_set['Number'])
        except (ValueError, KeyError):
            print('\n\tInvalid elementset number.')
            return
        if len(self.selected_elements) != 0:
            membership = dict(self.selected_elements)
            print('\n\tElementset membership replaced with', len(membership), 'selected element(s).')
        else:
            membership = dict(self.elementsets[old_id])
            print('\n\tElementset membership kept (', len(membership), 'elements).')
        if new_id != old_id:
            if new_id in self.elementsets:
                print('\n\tElementset', new_id, 'already exists.')
                return
            self.elementsets[new_id] = membership
            del self.elementsets[old_id]
            self.elementset_names[new_id] = self.elementset_names.pop(old_id, '')
            for mesh in self.meshes.values():
                if hasattr(mesh, 'elementsets') and old_id in mesh.elementsets:
                    mesh.elementsets[new_id] = list(membership.keys())
                    del mesh.elementsets[old_id]
            self.remapSetIdInSolutions(('Elementset',), old_id, new_id)
            print('\n\tElementset', old_id, 'renumbered to', new_id)
        else:
            self.elementsets[old_id] = membership
            for mesh in self.meshes.values():
                if hasattr(mesh, 'elementsets') and old_id in mesh.elementsets:
                    mesh.elementsets[old_id] = list(membership.keys())
            print('\n\tElementset', old_id, 'updated.')


    def editMaterial(self, ctx):
        old = ctx['old_name']
        new = self.gui.new_material.get('Name', old)
        try:
            props = {}
            for prop in self.gui.new_material:
                if prop == 'Name':
                    continue
                props[prop] = float(self.gui.new_material[prop])
        except ValueError:
            print('\n\tInvalid material properties.')
            return
        if new != old:
            if new in self.materials:
                print('\n\tMaterial name', new, 'already exists.')
                return
            self.materials[new] = props
            del self.materials[old]
            for section in self.sections:
                if self.sections[section].get('Material') == old:
                    self.sections[section]['Material'] = new
            print('\n\tMaterial', old, 'renamed to', new)
        else:
            self.materials[old] = props
            print('\n\tMaterial', old, 'updated.')
        print('\t', self.materials[new if new in self.materials else old])


    def editSection(self, ctx):
        old = ctx['old_name']
        new = self.gui.new_section.get('Name', old)
        if self.gui.new_section.get('Material') not in self.materials:
            print('\n\tNo material by that name. Section not updated.')
            return
        try:
            props = {'Material': self.gui.new_section['Material']}
            for prop in self.gui.new_section:
                if prop in ('Name', 'Material'):
                    continue
                props[prop] = float(self.gui.new_section[prop])
        except ValueError:
            print('\n\tInvalid section properties.')
            return
        old_sec = self.sections[old]
        props['Number'] = old_sec.get('Number', len(self.sections))
        if 'Cross section' in old_sec:
            props['Cross section'] = old_sec['Cross section']
        if new != old:
            if new in self.sections:
                print('\n\tSection name', new, 'already exists.')
                return
            self.sections[new] = props
            del self.sections[old]
            for mesh in self.meshes.values():
                for elm in mesh.elements.values():
                    if elm.section == old:
                        elm.section = new
            for es in self.elementsets.values():
                for elm in es.values():
                    if getattr(elm, 'section', None) == old:
                        elm.section = new
            print('\n\tSection', old, 'renamed to', new, '(assignments kept).')
        else:
            self.sections[old].update(props)
            print('\n\tSection', old, 'updated.')
        for mesh in self.meshes:
            self.checkForSection(self.meshes[mesh])
        self.refreshMeshDisplayLists()


    def editMesh(self, ctx):
        old = ctx['old_name']
        new = self.gui.new_mesh.get('Name', old)
        if old not in self.meshes:
            print('\n\tMesh', old, 'not found.')
            return
        if new == old:
            print('\n\tMesh name unchanged.')
            return
        if new in self.meshes:
            print('\n\tMesh name', new, 'already exists.')
            return
        self.meshes[new] = self.meshes.pop(old)
        if self.gui.viewer.currentMesh == old:
            self.gui.viewer.currentMesh = new
        print('\n\tMesh', old, 'renamed to', new)
        self.gui.new_mesh_view = {'Mesh': new}


    def editBoundary(self, ctx):
        self.removeSolutionOverlay(ctx['old_mesh'], ctx['old_solution'], 'boundaries', ctx['old_name'])
        self.applyBoundary()
        print('\n\tBoundary updated.')


    def editConstraint(self, ctx):
        self.removeSolutionOverlay(ctx['old_mesh'], ctx['old_solution'], 'constraints', ctx['old_name'])
        self.applyConstraint()
        print('\n\tConstraint updated.')


    def editLoad(self, ctx):
        self.removeSolutionOverlay(ctx['old_mesh'], ctx['old_solution'], 'loads', ctx['old_name'])
        self.applyLoad()
        preserve = ctx.get('preserve_type')
        if preserve:
            mesh_name = self.gui.new_load.get('Mesh', ctx['old_mesh'])
            sol_name = self.gui.new_load.get('Solution', ctx['old_solution'])
            new_name = self.gui.new_load.get('Name', ctx['old_name'])
            try:
                load = self.meshes[mesh_name].solutions[sol_name]['Loads'][new_name]
                if load.get('Type') != preserve and preserve not in (
                        'Force', 'ForceConcentrated', 'ForceDistributed', 'Torque', 'Gravity', 'Dynamic'):
                    load['Type'] = preserve
            except KeyError:
                pass
        print('\n\tLoad updated.')


    def externalNodes(self,mesh):
        '''
    Loop through the mesh and find all the 
    external nodes so they can be used to
    create a displaylist of the mesh.
    '''
        nodes = mesh.nodes
        elements = mesh.elements
        if not hasattr(mesh,'external'):
            mesh.external = {}
        oneFaceOnly = list(mesh.nodes.keys())
        elementFaces = {}
        for j in elements:
            if elements[j].type in ['MASS1N', 'MASS1N2D', 'ROD2N2D', 'ROD2N', 'BEAM2N', 'BEAM2N2D',
                                    'TRI3N', 'SHELL3N', 'TRI6N', 'SHELL6N',
                                    'QUAD4N', 'SHELL4N', 'QUAD8N', 'SHELL8N']:
#				print('element type:', elements[j].type)
                for node in elements[j].nodes:
#					print('node number:', elements[j].nodes[node].number)
#					print('mesh.external:', mesh.external)
                    if node.number not in mesh.external:
#						print('adding node to mesh external')
                        mesh.external[node.number] = nodes[node.number]
            else:
                facenodes = []
                if elements[j].type == 'TET4N':
                    facenodes = [[0,1,3], [1,2,3], [2,0,3], [0,2,1]]
                elif elements[j].type == 'TET10N':
                    facenodes = [[0,4,7], [7,4,8], [8,4,1], [7,8,3], [1,5,8], [8,5,9], [9,3,8], [5,2,9],
                                 [2,6,9], [9,6,7], [6,0,7], [9,7,3], [5,6,2], [4,0,6], [6,5,4], [4,5,1]]
                elif elements[j].type == 'HEX8N':
                    facenodes = [[0,1,2,3], [0,1,4,5], [1,2,5,6], [2,3,6,7], [0,3,4,7], [4,5,6,7]]
                elif elements[j].type == 'HEX20N':
                    facenodes = [[0,1,2,3,8,9,10,11], [0,1,4,5,8,12,13,16], [1,2,5,6,9,13,14,17], 
                                 [2,3,6,7,10,14,15,18], [0,3,4,7,11,12,15,19], [4,5,6,7,16,17,18,19]]
                else:
                    print('Unknown element type:', elements[j].type)
                    continue
                for k in range(len(facenodes)):
                    face = []
                    if elements[j].type == 'HEX8N':
                        face = [elements[j].nodes[facenodes[k][0]].number,
                                elements[j].nodes[facenodes[k][1]].number,
                                elements[j].nodes[facenodes[k][2]].number,
                                elements[j].nodes[facenodes[k][3]].number]
                    elif elements[j].type == 'HEX20N':
                        face = [elements[j].nodes[facenodes[k][0]].number,
                                elements[j].nodes[facenodes[k][1]].number,
                                elements[j].nodes[facenodes[k][2]].number,
                                elements[j].nodes[facenodes[k][3]].number,
                                elements[j].nodes[facenodes[k][4]].number,
                                elements[j].nodes[facenodes[k][5]].number,
                                elements[j].nodes[facenodes[k][6]].number,
                                elements[j].nodes[facenodes[k][7]].number]
                    else:
                        face = [elements[j].nodes[facenodes[k][0]].number,
                                elements[j].nodes[facenodes[k][1]].number,
                                elements[j].nodes[facenodes[k][2]].number]
                    face = sorted(face)
                    face = tuple(face)
                    if face in elementFaces:
                        elementFaces[face] += 1
                    else:
                        elementFaces[face] = 1
        for face in elementFaces:
            if elementFaces[face] == 1:
                for n in range(len(face)):
                    if face[n] not in mesh.external:
                        mesh.external[face[n]] = nodes[face[n]]
#        print('External nodes:', list(mesh.external.keys())[:42])


    def edgeIsExternal(self, element, edge, allexternal):
        '''True if edge endpoints are all external (or filtering is off).'''
        if not allexternal:
            return True
        return set([element.nodes[edge[0]].number,
                    element.nodes[edge[1]].number]).issubset(allexternal)


    def faceIsExternal(self, element, face, allexternal):
        '''True if triangle face nodes are all external (or filtering is off).'''
        if not allexternal:
            return True
        return set([element.nodes[face[0]].number,
                    element.nodes[face[1]].number,
                    element.nodes[face[2]].number]).issubset(allexternal)

    
    def createNewNode(self):
        '''
    Creates a new node from user input.
    '''
        mesh = self.meshes[self.gui.viewer.currentMesh]
        if self.gui.viewer.currentMesh == 'None':
            print('\n\tNo mesh currently selected.')
            print('\tNew node not created.')
        elif int(self.gui.new_node['Number']) in mesh.nodes:
            print('\n\tNode number', self.gui.new_node['Number'], 'already exists.')
            print('\tNew node not created.')
        else:
            mesh.nodes[int(self.gui.new_node['Number'])] = \
                            Node(int(self.gui.new_node['Number']), float(self.gui.new_node['x-coordinate']), \
                                    float(self.gui.new_node['y-coordinate']), float(self.gui.new_node['z-coordinate']))
            self.buildDisplayList(mesh)
            self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
            print('\n\tNew node number: '+self.gui.new_node['Number'])
            print('\tCoord:', float(self.gui.new_node['x-coordinate']), float(self.gui.new_node['y-coordinate']), float(self.gui.new_node['z-coordinate']))

            x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
            x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
            y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
            y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
            z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
            z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
            mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
            mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
            self.buildDisplayList(mesh)
            self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
            self.elementOrientation()
            self.gui.viewer.update()


    def moveSelectedNodes(self,x=None,y=None,z=None):
        '''
    Moves the selected nodes in direction and
    distance given by user input.
    '''
        mesh = self.meshes[self.gui.viewer.currentMesh]
        try:
            if x == None:
                float(self.gui.new_node_movement['x-direction'])
                float(self.gui.new_node_movement['y-direction'])
                float(self.gui.new_node_movement['z-direction'])
        except ValueError:
            print('\n\tx-, y- and z-direction specified must be a number.')		
        else:
            if x == None:
                x_dir = float(self.gui.new_node_movement['x-direction'])
                y_dir = float(self.gui.new_node_movement['y-direction'])
                z_dir = float(self.gui.new_node_movement['z-direction'])
            else:
                x_dir = x
                y_dir = y
                z_dir = z
            for node in self.selected_nodes:
                mesh.nodes[node].coord[0][0] += x_dir
                mesh.nodes[node].coord[1][0] += y_dir
                mesh.nodes[node].coord[2][0] += z_dir
            self.nodesSelected = False
            self.selected_nodes.clear()

            x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
            x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
            y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
            y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
            z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
            z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
            mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
            mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
            self.buildDisplayList(mesh)
            self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
            self.elementOrientation()
            self.gui.viewer.update()


    def realMeshName(self):
        '''The model mesh, not the temporary mesh used while elements are hidden.'''
        name = self.gui.viewer.currentMesh
        reset = getattr(self.gui.viewer, 'currentMesh_reset', None)
        if name == 'tmpmesh' and reset in self.meshes:
            return reset
        return name


    def syncSuperelements(self):
        '''Keep the hidden-element view in step with the real mesh.'''
        real = self.realMeshName()
        if real not in self.meshes or 'tmpmesh' not in self.meshes or real == 'tmpmesh':
            return
        source = getattr(self.meshes[real], 'superelements', None) or {}
        self.meshes['tmpmesh'].superelements = dict(source)


    def nodesetName(self, ns_id):
        '''Optional display name for a nodeset. Default is an empty string.'''
        return str(self.nodeset_names.get(int(ns_id), '') or '')

    def elementsetName(self, es_id):
        '''Optional display name for an elementset. Default is an empty string.'''
        return str(self.elementset_names.get(int(es_id), '') or '')

    def renameNodeset(self, ns_id, name):
        ns_id = int(ns_id)
        if ns_id not in self.nodesets:
            return False
        self.nodeset_names[ns_id] = '' if name is None else str(name)
        return True

    def renameElementset(self, es_id, name):
        es_id = int(es_id)
        if es_id not in self.elementsets:
            return False
        self.elementset_names[es_id] = '' if name is None else str(name)
        return True

    def _nodesetIds(self, ns):
        group = self.nodesets.get(ns)
        if isinstance(group, dict):
            return list(group.keys())
        if group is None:
            return []
        return list(group)


    def _nodesAttachedToElementset(self, eset, mesh):
        '''Node numbers that belong to an element in this elementset.'''
        members = self.elementsets.get(eset)
        if isinstance(members, dict):
            items = list(members.items())
        else:
            items = [(eid, None) for eid in (members or [])]
        found = set()
        for eid, elm in items:
            if elm is None or not hasattr(elm, 'nodes'):
                elm = mesh.elements.get(eid)
            if elm is None or not hasattr(elm, 'nodes'):
                continue
            for nd in elm.nodes:
                found.add(nd.number if hasattr(nd, 'number') else int(nd))
        return found


    def applySuperelement(self):
        '''Store a superelement from the create/edit dialog on the current mesh.'''
        data = self.gui.new_superelement
        mesh_name = self.realMeshName()
        if mesh_name not in self.meshes:
            print('\n\tNo mesh currently selected.')
            return
        mesh = self.meshes[mesh_name]
        if not isinstance(getattr(mesh, 'superelements', None), dict):
            mesh.superelements = {}
        try:
            sid = int(str(data.get('Id', '')).strip())
            eset = int(str(data.get('Elementset', '')).strip())
            raw = str(data.get('Boundary nodesets', ''))
            bounds = [int(part.strip()) for part in raw.split(',') if part.strip()]
            zeta = float(str(data.get('Damping ratio', '0.02')).strip())
        except ValueError:
            print('\n\tSuperelement id, elementset and nodesets must be integers.')
            print('\tDamping ratio must be a number.')
            return
        if zeta < 0:
            print('\n\tDamping ratio must be zero or positive.')
            return
        if sid < 1:
            print('\n\tSuperelement id must be 1 or greater.')
            return
        if not bounds:
            print('\n\tA superelement needs at least one boundary nodeset.')
            return
        if eset not in self.elementsets:
            print('\n\tElementset', eset, 'does not exist.')
            return
        missing = [n for n in bounds if n not in self.nodesets]
        if missing:
            print('\n\tThese nodesets do not exist:', missing)
            return
        attached = self._nodesAttachedToElementset(eset, mesh)
        stray = []
        for ns in bounds:
            for nid in self._nodesetIds(ns):
                if nid not in attached:
                    stray.append(nid)
        if stray:
            shown = ', '.join(str(n) for n in stray[:12])
            if len(stray) > 12:
                shown += ', ...'
            print('\n\tSuperelement was not created.')
            print('\t%d node(s) are not on any element in elementset %d: %s' % (
                len(stray), eset, shown))
            return
        old_id = None
        ctx = getattr(self.gui, 'edit_context', None) or {}
        if ctx.get('kind') == 'Superelement':
            old_id = ctx.get('old_id')
        if old_id is not None and old_id != sid and old_id in mesh.superelements:
            del mesh.superelements[old_id]
        if old_id is None and sid in mesh.superelements:
            print('\n\tSuperelement', sid, 'already exists. Edit it from the mesh tree.')
            return
        mesh.superelements[sid] = {
            'id': sid,
            'elementset': eset,
            'boundaries': bounds,
            'damping': zeta,
        }
        print('\n\tSuperelement %d: elementset %d, external nodesets %s, damping ratio %g' % (
            sid, eset, ', '.join(str(n) for n in bounds), zeta))
        self.syncSuperelements()


    def createNewPointMass(self):
        '''
    Creates a new point mass as specified by
    user input.
    '''
        element_created = False
        mesh = self.meshes[self.gui.viewer.currentMesh]
        try:
            mx = float(self.gui.new_point_mass['mx'])
            my = float(self.gui.new_point_mass['my'])
            mz = float(self.gui.new_point_mass['mz'])
            mrx = float(self.gui.new_point_mass['mrx'])
            mry = float(self.gui.new_point_mass['mry'])
            mrz = float(self.gui.new_point_mass['mrz'])
        except ValueError:
            print('\n\tmass properties specified must be a number.')		
        else:
            element_number = max(mesh.elements) +1
            node_number = list(self.selected_nodes.keys())[0]
            self.nodesSelected = False
            self.selected_nodes.clear()
            
            sectname = 'pointmass-'+str(len(self.sections))
            sectnum = len(self.sections)
            self.sections[sectname] = {'Number': sectnum}
            for m in ['mx','my','mz','mrx','mry','mrz']:
                self.sections[sectname][m] = float(self.gui.new_point_mass[m])

            mesh.elements[element_number] = Element(element_number,sectname,[mesh.nodes[node_number]])
            mesh.elements[element_number].type = 'MASS1N'
            element_created = True

        if element_created:
            print('\n\tNew MASS1N element...')
            print('\tElement number:', element_number)
            print('\tElement nodes:', node_number)
            x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes)
            x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes)
            y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes)
            y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes)
            z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes)
            z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes)
            mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
            mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
            self.buildDisplayList(mesh)
            self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
            self.elementOrientation()
            for mesh in self.meshes:
                self.checkForSection(self.meshes[mesh])
            self.gui.viewer.update()


    def createNewElement(self):
        '''
    Creates new elements as specified by
    user input.
    '''
        nodes = []
        mesh = self.meshes[self.gui.viewer.currentMesh]
        if self.gui.new_elements['Node 1'] != '':
            if self.gui.new_elements['Node 1'].isdigit():
                if int(self.gui.new_elements['Node 1']) in mesh.nodes:
                    nodes.append(mesh.nodes[int(self.gui.new_elements['Node 1'])])
                else:
                    print('\n\tFirst node '+self.gui.new_elements['Node 1']+' does not exist, creating new one.')
            else:
                print('\n\tFirst node '+self.gui.new_elements['Node 1']+' is not a valid node number.')
        if self.gui.new_elements['Node 2'] != '' and len(nodes) != 0:
            if self.gui.new_elements['Node 2'].isdigit():
                if int(self.gui.new_elements['Node 2']) in mesh.nodes:
                    nodes.append(mesh.nodes[int(self.gui.new_elements['Node 2'])])
                else:
                    print('\n\tSecond node '+self.gui.new_elements['Node 2']+' does not exist, creating new one.')
            else:
                print('\n\tSecond node '+self.gui.new_elements['Node 2']+' is not a valid node number.')

        element_number = 1
        if len(mesh.elements) != 0:
            element_number = max(mesh.elements) +1

        element_size = 1.
        try:
            float(self.gui.new_elements['Element size'])
        except ValueError:
            print('\n\t'+self.gui.new_elements['Element size']+' is not a valid element size')
        else:
            is_3D = False
            element_created = True
            for node in nodes:
                mesh.nodes[node.number] = node
                if mesh.nodes[node.number].coord[2][0] != 0.:
                    is_3D = True
            element_size = float(self.gui.new_elements['Element size'])

            start_point = [0.,0.,0.]
            direction   = [1.,0.,0.]
            angle = 0.
            node_number = 1
            if len(mesh.nodes) != 0:
                node_number = max(mesh.nodes) +1
                start_point = [0.,0.,2.0*mesh.viewRadius]

            if len(nodes) == 1:
                start_point = [nodes[0].coord[0][0], nodes[0].coord[1][0], nodes[0].coord[2][0]]
                if len(mesh.nodes) != 0:
                    node_number = max(mesh.nodes)
                else:
                    node_number = nodes[0].number
                nodes.append(Node(node_number+1, start_point[0]+element_size*direction[0], start_point[1], start_point[2]))

            elif len(nodes) == 2:
                if self.gui.new_elements['Element type'] not in ['BEAM2N', 'BEAM2N2D', 'ROD2N', 'ROD2N2D']:
                    start_point = [nodes[0].coord[0][0],nodes[0].coord[1][0],nodes[0].coord[2][0]]
                    if len(mesh.nodes) != 0:
                        node_number = max(mesh.nodes)
                    else:
                        node_number = nodes[0].number
                    direction   = normalize([nodes[1].coord[0][0]-nodes[0].coord[0][0],
                                             nodes[1].coord[1][0]-nodes[0].coord[1][0],
                                             nodes[1].coord[2][0]-nodes[0].coord[2][0]])
                    rotation_axis_point2 = np.add(start_point,np.cross([1.,0.,0.],direction))
                    angle = np.arccos(np.dot([1.,0.,0.],direction))
                    element_size = np.sqrt((nodes[1].coord[0][0]-nodes[0].coord[0][0])**2 + \
                                           (nodes[1].coord[1][0]-nodes[0].coord[1][0])**2 + \
                                           (nodes[1].coord[2][0]-nodes[0].coord[2][0])**2)
                    nodes[1].coord[0][0] = start_point[0]+element_size
                    nodes[1].coord[1][0] = start_point[1]
                    nodes[1].coord[2][0] = start_point[2]
            else:
                nodes.append(Node(node_number,	 start_point[0],			  start_point[1], start_point[2]))
                nodes.append(Node(node_number+1, start_point[0]+element_size, start_point[1], start_point[2]))				

            if self.gui.new_elements['Element type'] == 'BEAM2N':
                print('\n\tNew BEAM2N element...')
                if angle != 0:
                    moved_nodes = []
                    for node in range(len(nodes)):
                        if nodes[node].number in moved_nodes:
                            pass
                        else:
                            moved_nodes.append(nodes[node].number)
                            point0 = [nodes[node].coord[0][0],
                                      nodes[node].coord[1][0],
                                      nodes[node].coord[2][0]]
                            point1 = rotatePointAboutAxis(point0,start_point,rotation_axis_point2,angle)
                            nodes[node].coord[0][0] = point1[0]
                            nodes[node].coord[1][0] = point1[1]
                            nodes[node].coord[2][0] = point1[2]
                for node in nodes:
                    mesh.nodes[node.number] = node
                mesh.elements[element_number] = Element(element_number,None,nodes)
                mesh.elements[element_number].type = 'BEAM2N'

            elif self.gui.new_elements['Element type'] == 'BEAM2N2D':
                if is_3D:
                    print('\n\tCannot create BEAM2N2D element with node that has a z-coordinate other than 0.')
                    element_created = False
                else:
                    print('\n\tNew BEAM2N2D element...')
                    if angle != 0:
                        moved_nodes = []
                        for node in range(len(nodes)):
                            if nodes[node].number in moved_nodes:
                                pass
                            else:
                                moved_nodes.append(nodes[node].number)
                                point0 = [nodes[node].coord[0][0],
                                          nodes[node].coord[1][0],
                                          nodes[node].coord[2][0]]
                                point1 = rotatePointAboutAxis(point0,start_point,rotation_axis_point2,angle)
                                nodes[node].coord[0][0] = point1[0]
                                nodes[node].coord[1][0] = point1[1]
                                nodes[node].coord[2][0] = point1[2]
                    for node in nodes:
                        mesh.nodes[node.number] = node
                    mesh.elements[element_number] = Element(element_number,None,nodes)
                    mesh.elements[element_number].type = 'BEAM2N2D'
                
            elif self.gui.new_elements['Element type'] == 'ROD2N':
                print('\n\tNew ROD2N element...')
                if angle != 0:
                    moved_nodes = []
                    for node in range(len(nodes)):
                        if nodes[node].number in moved_nodes:
                            pass
                        else:
                            moved_nodes.append(nodes[node].number)
                            point0 = [nodes[node].coord[0][0],
                                      nodes[node].coord[1][0],
                                      nodes[node].coord[2][0]]
                            point1 = rotatePointAboutAxis(point0,start_point,rotation_axis_point2,angle)
                            nodes[node].coord[0][0] = point1[0]
                            nodes[node].coord[1][0] = point1[1]
                            nodes[node].coord[2][0] = point1[2]
                for node in nodes:
                    mesh.nodes[node.number] = node
                mesh.elements[element_number] = Element(element_number,None,nodes)
                mesh.elements[element_number].type = 'ROD2N'

            elif self.gui.new_elements['Element type'] == 'ROD2N2D':
                if is_3D:
                    print('\n\tCannot create ROD2N2D element with node that has a z-coordinate other than 0.')
                    element_created = False
                else:
                    print('\n\tNew ROD2N2D element...')
                    if angle != 0:
                        moved_nodes = []
                        for node in range(len(nodes)):
                            if nodes[node].number in moved_nodes:
                                pass
                            else:
                                moved_nodes.append(nodes[node].number)
                                point0 = [nodes[node].coord[0][0],
                                          nodes[node].coord[1][0],
                                          nodes[node].coord[2][0]]
                                point1 = rotatePointAboutAxis(point0,start_point,rotation_axis_point2,angle)
                                nodes[node].coord[0][0] = point1[0]
                                nodes[node].coord[1][0] = point1[1]
                                nodes[node].coord[2][0] = point1[2]
                    for node in nodes:
                        mesh.nodes[node.number] = node
                    mesh.elements[element_number] = Element(element_number,None,nodes)
                    mesh.elements[element_number].type = 'ROD2N2D'

            elif self.gui.new_elements['Element type'] == 'QUAD4N':
                if is_3D:
                    print('\n\tCannot create QUAD4N element with node that has a z-coordinate other than 0.')
                    element_created = False
                else:
                    print('\n\tNew QUAD4N element...')
                    nodes.append(Node(node_number+2, start_point[0]+element_size, start_point[1]+element_size, start_point[2]))
                    nodes.append(Node(node_number+3, start_point[0],			  start_point[1]+element_size, start_point[2]))
                    if angle != 0:
                        moved_nodes = []
                        for node in range(len(nodes)):
                            if nodes[node].number in moved_nodes:
                                pass
                            else:
                                moved_nodes.append(nodes[node].number)
                                point0 = [nodes[node].coord[0][0],
                                          nodes[node].coord[1][0],
                                          nodes[node].coord[2][0]]
                                point1 = rotatePointAboutAxis(point0,start_point,rotation_axis_point2,angle)
                                nodes[node].coord[0][0] = point1[0]
                                nodes[node].coord[1][0] = point1[1]
                                nodes[node].coord[2][0] = point1[2]
                    for node in nodes:
                        mesh.nodes[node.number] = node
                    mesh.elements[element_number] = Element(element_number,None,nodes)
                    mesh.elements[element_number].type = 'QUAD4N'

            elif self.gui.new_elements['Element type'] == 'SHELL4N':
                if is_3D:
                    print('\n\tCannot create SHELL4N element with node that has a z-coordinate other than 0.')
                    element_created = False
                else:
                    print('\n\tNew SHELL4N element...')
                    nodes.append(Node(node_number+2, start_point[0]+element_size, start_point[1]+element_size, start_point[2]))
                    nodes.append(Node(node_number+3, start_point[0],			  start_point[1]+element_size, start_point[2]))
                    if angle != 0:
                        moved_nodes = []
                        for node in range(len(nodes)):
                            if nodes[node].number in moved_nodes:
                                pass
                            else:
                                moved_nodes.append(nodes[node].number)
                                point0 = [nodes[node].coord[0][0],
                                          nodes[node].coord[1][0],
                                          nodes[node].coord[2][0]]
                                point1 = rotatePointAboutAxis(point0,start_point,rotation_axis_point2,angle)
                                nodes[node].coord[0][0] = point1[0]
                                nodes[node].coord[1][0] = point1[1]
                                nodes[node].coord[2][0] = point1[2]
                    for node in nodes:
                        mesh.nodes[node.number] = node
                    mesh.elements[element_number] = Element(element_number,None,nodes)
                    mesh.elements[element_number].type = 'SHELL4N'

            elif self.gui.new_elements['Element type'] == 'HEX8N':
                print('\n\tNew HEX8N element...')

                nodes.append(Node(node_number+2, start_point[0]+element_size, start_point[1],			   start_point[2]-element_size))
                nodes.append(Node(node_number+3, start_point[0],			  start_point[1], 			   start_point[2]-element_size))
                nodes.append(Node(node_number+4, start_point[0],			  start_point[1]+element_size, start_point[2]))
                nodes.append(Node(node_number+5, start_point[0]+element_size, start_point[1]+element_size, start_point[2]))
                nodes.append(Node(node_number+6, start_point[0]+element_size, start_point[1]+element_size, start_point[2]-element_size))
                nodes.append(Node(node_number+7, start_point[0],			  start_point[1]+element_size, start_point[2]-element_size))
                if angle != 0:
                    moved_nodes = []
                    for node in range(len(nodes)):
                        if nodes[node].number in moved_nodes:
                            pass
                        else:
                            moved_nodes.append(nodes[node].number)
                            point0 = [nodes[node].coord[0][0],
                                      nodes[node].coord[1][0],
                                      nodes[node].coord[2][0]]
                            point1 = rotatePointAboutAxis(point0,start_point,rotation_axis_point2,angle)
                            nodes[node].coord[0][0] = point1[0]
                            nodes[node].coord[1][0] = point1[1]
                            nodes[node].coord[2][0] = point1[2]
                for node in nodes:
                    mesh.nodes[node.number] = node
                mesh.elements[element_number] = Element(element_number,None,nodes)
                mesh.elements[element_number].type = 'HEX8N'
    
            else:
                print('\n\tUnknown element type:', self.gui.new_elements['Element type'])

        if element_created:
            print('\tNew element:', element_number)
            print('\tElement nodes:', [mesh.elements[element_number].nodes[x].number for x in \
                                                            range(len(mesh.elements[element_number].nodes))])
            x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes)
            x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes)
            y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes)
            y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes)
            z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes)
            z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes)
            mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
            mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
            self.buildDisplayList(mesh)
            self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
            self.elementOrientation()
            for mesh in self.meshes:
                self.checkForSection(self.meshes[mesh])
            self.gui.viewer.update()


    def elementOrientation(self,newOrientation=False):
        '''
    Applies an orientation to the selected
    elements with input from user. Only applies
    to BEAM2N and BEAM2N2D elements.
    '''
        if self.gui.viewer.currentMesh != 'None':
            mesh = self.meshes[self.gui.viewer.currentMesh]
            if 'orientation' not in mesh.displayLists:
                mesh.displayLists['orientation'] = glGenLists(1)
            glNewList(mesh.displayLists['orientation'], GL_COMPILE)
            for element in mesh.elements:
                if mesh.elements[element].type in ['BEAM2N', 'BEAM2N2D']:
                    if element in self.selected_elements and newOrientation:
                        x = np.array([float(x.strip()) for x in self.gui.new_orientation['x-vector'].split(',')])
                        y = np.array([float(y.strip()) for y in self.gui.new_orientation['y-vector'].split(',')])

                        x21 = mesh.elements[element].nodes[1].coord[0][0]-mesh.elements[element].nodes[0].coord[0][0]
                        y21 = mesh.elements[element].nodes[1].coord[1][0]-mesh.elements[element].nodes[0].coord[1][0]
                        z21 = mesh.elements[element].nodes[1].coord[2][0]-mesh.elements[element].nodes[0].coord[2][0]

                        mesh.elements[element].length = sqrt(x21**2 + y21**2 + z21**2)

                        x1 = mesh.elements[element].nodes[0].coord[0][0]
                        x2 = mesh.elements[element].nodes[1].coord[0][0]
                        y1 = mesh.elements[element].nodes[0].coord[1][0]
                        y2 = mesh.elements[element].nodes[1].coord[1][0]
                        z1 = mesh.elements[element].nodes[0].coord[2][0]
                        z2 = mesh.elements[element].nodes[1].coord[2][0]

                        if x21 < 0. and x[0] < 0.:
                            xv = np.array([x21, y21, z21])
                        elif x21 > 0. and x[0] > 0.:
                            xv = np.array([x21, y21, z21])
                        else:
                            # if node order not alligned with beam orientation,
                            # switch nodes 1 and 2 to allign them
                            mesh.elements[element].nodes[0], mesh.elements[element].nodes[1] = mesh.elements[element].nodes[1], mesh.elements[element].nodes[0]
                            x21 = mesh.elements[element].nodes[1].coord[0][0]-mesh.elements[element].nodes[0].coord[0][0]
                            y21 = mesh.elements[element].nodes[1].coord[1][0]-mesh.elements[element].nodes[0].coord[1][0]
                            z21 = mesh.elements[element].nodes[1].coord[2][0]-mesh.elements[element].nodes[0].coord[2][0]
                            xv = np.array([x21, y21, z21])
                            x1 = mesh.elements[element].nodes[0].coord[0][0]
                            x2 = mesh.elements[element].nodes[1].coord[0][0]
                            y1 = mesh.elements[element].nodes[0].coord[1][0]
                            y2 = mesh.elements[element].nodes[1].coord[1][0]
                            z1 = mesh.elements[element].nodes[0].coord[2][0]
                            z2 = mesh.elements[element].nodes[1].coord[2][0]

                        xu = xv/mesh.elements[element].length
                        yu = y/np.sqrt(y[0]**2+y[1]**2+y[2]**2)
                        if xu.dot(yu) in [-1.,1.]:
                            print('\n\tWARNING!!! Element', mesh.elements[element].number)
                            print('\ty-vector cannot be the same as vector from node 1 to node 2.')
                            print('\tChanging it to be perpendicular to x-vector')
                            y = np.array([np.random.rand(),np.random.rand(),np.random.rand()]) 
                        n1_offset = np.array([x1,y1,z1]) + y
                        n2_offset = np.array([x2,y2,z2]) + y
                        n_offset = n1_offset + 0.5*(n2_offset-n1_offset)
                        ov = n_offset - np.array([x1,y1,z1])
                        yv = ov - np.dot(ov,xu)*xu
                        mag = sqrt(yv[0]**2 + yv[1]**2 + yv[2]**2)
                        if mag == 0.:
                            yu = yv
                        else:
                            yu = yv/mag
                        if mesh.elements[element].type == 'BEAM2N2D':
                            zu = np.array([0.,0.,1.])
                            yu = np.cross(zu, xu)
                        else:
                            zu = np.cross(xu, yu)
                        mesh.elements[element].orientation = {'x-vec': xu, 'y-vec': yu, 'z-vec': zu}

                    if hasattr(mesh.elements[element],'orientation'):
                        xu = mesh.elements[element].orientation['x-vec']
                        yu = mesh.elements[element].orientation['y-vec']
                        zu = mesh.elements[element].orientation['z-vec']
                        x0 = (mesh.elements[element].nodes[1].coord[0][0] + mesh.elements[element].nodes[0].coord[0][0])/2. + yu[0]*0.01*mesh.elements[element].length
                        y0 = (mesh.elements[element].nodes[1].coord[1][0] + mesh.elements[element].nodes[0].coord[1][0])/2. + yu[1]*0.01*mesh.elements[element].length
                        z0 = (mesh.elements[element].nodes[1].coord[2][0] + mesh.elements[element].nodes[0].coord[2][0])/2. + yu[2]*0.01*mesh.elements[element].length
                        scale = 0.15*mesh.elements[element].length
                        glColor(0.6, 0.01, 0.01)
                        glBegin(GL_LINES)
                        glVertex(x0,y0,z0)
                        glVertex(x0+xu[0]*scale,y0+xu[1]*scale,z0+xu[2]*scale)
                        glEnd()
                        glColor(0.15, 0.6, 0.01)
                        glBegin(GL_LINES)
                        glVertex(x0,y0,z0)
                        glVertex(x0+yu[0]*scale,y0+yu[1]*scale,z0+yu[2]*scale)
                        glEnd()
                        glColor(0.01, 0.24, 0.6)
                        glBegin(GL_LINES)
                        glVertex(x0,y0,z0)
                        glVertex(x0+zu[0]*scale,y0+zu[1]*scale,z0+zu[2]*scale)
                        glEnd()
            glEndList()
            self.gui.viewer.currentDisplayList['displaylist']['orientation'] = mesh.displayLists['orientation']
            # Also rebuild mesh solids so section + orientation cross-sections appear
            if newOrientation:
                self.buildDisplayList(mesh)
                self.gui.viewer.currentDisplayList['displaylist']['nodes'] = mesh.displayLists['nodes']
                self.gui.viewer.currentDisplayList['displaylist']['wireframe'] = mesh.displayLists['wireframe']
                self.gui.viewer.currentDisplayList['displaylist']['shaded'] = mesh.displayLists['shaded']
                self.gui.viewer.currentDisplayList['displaylist']['orientation'] = mesh.displayLists['orientation']
                print('\n\tMesh display list updated with beam orientation / cross-sections.')


    def fuseMeshNodes(self, mesh, tolerance=0.05, node_subset=None):
        '''
    Fuse coincident nodes in a mesh within the given tolerance.
    Nodes that both appear in the same element are never fused
    (that would collapse an edge). Updates element connectivity,
    nodesets, and deletes orphaned node entries.

    Returns the number of nodes deleted.
    '''
        if node_subset is None:
            node_list = sorted(mesh.nodes.keys())
        else:
            node_list = sorted(n for n in node_subset if n in mesh.nodes)
        if len(node_list) < 2 or tolerance <= 0.0:
            return 0

        coords = np.array([[mesh.nodes[n].coord[0][0],
                            mesh.nodes[n].coord[1][0],
                            mesh.nodes[n].coord[2][0]] for n in node_list], dtype=float)
        pairs = cKDTree(coords).query_pairs(r=float(tolerance))
        if not pairs:
            return 0

        # Pairs of nodes that share an element must not be fused
        forbidden = set()
        for elm in mesh.elements.values():
            nums = [nd.number for nd in elm.nodes]
            for i in range(len(nums)):
                for j in range(i + 1, len(nums)):
                    forbidden.add(tuple(sorted((nums[i], nums[j]))))

        parent = {n: n for n in node_list}
        members = {n: {n} for n in node_list}

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        def union(a, b):
            ra, rb = find(a), find(b)
            if ra == rb:
                return
            for x in members[ra]:
                for y in members[rb]:
                    if tuple(sorted((x, y))) in forbidden:
                        return
            if ra > rb:
                ra, rb = rb, ra
            parent[rb] = ra
            members[ra] |= members[rb]
            del members[rb]

        for i, j in pairs:
            union(node_list[i], node_list[j])

        # Map every node to the lowest-numbered survivor in its component
        remap = {}
        for root, group in members.items():
            keep = min(group)
            for n in group:
                if n != keep:
                    remap[n] = keep

        if not remap:
            return 0

        for elm in mesh.elements.values():
            for i, nd in enumerate(elm.nodes):
                if nd.number in remap:
                    elm.nodes[i] = mesh.nodes[remap[nd.number]]

        deleted = []
        for doomed, keep in sorted(remap.items()):
            if doomed not in mesh.nodes:
                continue
            self.remapNodeNumberInSets(doomed, keep, mesh.nodes[keep])
            del mesh.nodes[doomed]
            deleted.append(doomed)
            if doomed in self.selected_nodes:
                del self.selected_nodes[doomed]

        return len(deleted)


    def _spawnSplitElement(self, mesh, parent_id, node_indices, new_type):
        '''New element from a split, keeping the parent's section and elementsets.'''
        parent = mesh.elements[parent_id]
        number = max(mesh.elements) + 1
        newborn = Element(number, parent.section, [parent.nodes[i] for i in node_indices])
        newborn.type = new_type
        mesh.elements[number] = newborn
        for group in self.elementsets.values():
            if isinstance(group, dict) and parent_id in group:
                group[number] = newborn
        for group in (getattr(mesh, 'elementsets', None) or {}).values():
            if isinstance(group, dict) and parent_id in group:
                group[number] = newborn
            elif isinstance(group, list) and parent_id in group and number not in group:
                group.append(number)
        return newborn


    def elementConversion(self):
        '''
    Takes an element and converts it from one type
    to another type, or several of another type.
    Conversions: 1 HEX8N    --> 1 HEX20N
                 1 HEX8N    --> 4 TET4N
                 1 HEX8N    --> 4 TET10N
                 1 HEX20N   --> 4 TET10N
                 1 TET4N    --> 1 TET10N
                 1 QUAD4N   --> 1 QUAD8N
                 1 QUAD4N   --> 2 TRI3N
                 1 QUAD4N   --> 2 TRI6N
                 1 QUAD8N	--> 2 TRI6N
                 1 TRI4N    --> 1 TRI6N
                 1 SHELL3N  --> 1 SHELL6N
                 1 SHELL4N  --> 2 SHELL3N
                 1 SHELL4N  --> 1 SHELL8N
                 1 ROD2N    --> 1 BEAM2N
                 1 BEAM2N   --> 1 ROD2N
                 1 ROD2N2D  --> 1 BEAM2N2D
                 1 BEAM2N2D --> 1 ROD2N2D

    When mid-side nodes are created, coincident nodes are
    automatically fused (tol=0.05) so shared face/edge mids
    from adjacent elements stay continuous.
    '''
        mesh = self.meshes[self.gui.viewer.currentMesh]
        element_type = None
        new_element_type = self.gui.new_conversion['Element type']
        for element in self.selected_elements:
            element_type = mesh.elements[element].type
            break
        print('\n\tConverting selected elements from '+element_type+' to '+new_element_type+'...', end=' ')
        edge_nodes = []
        nodes_between = {}
        if element_type == 'HEX8N':
            if new_element_type == 'HEX20N':
                # (1,2) -->  9, (2,3) --> 10, (3,4) --> 11, (1,4) --> 12, (1,5) --> 13, (2,6) --> 14
                # (3,7) --> 15, (4,8) --> 16, (5,6) --> 17, (6,7) --> 18, (7,8) --> 19, (5,8) --> 20
                edge_nodes = [(0,1), (1,2), (2,3), (0,3), (0,4), (1,5),
                              (2,6), (3,7), (4,5), (5,6), (6,7), (4,7)]
            elif new_element_type == 'TET4N':
                # no edges divided
                edge_nodes = []
            else:
                # (1,2) -->  9, (2,3) --> 10, (3,4) --> 11, (1,4) --> 12, (1,5) --> 13, (2,6) --> 14
                # (3,7) --> 15, (4,8) --> 16, (5,6) --> 17, (6,7) --> 18, (7,8) --> 19, (5,8) --> 20
                # (1,3) --> 21, (1,6) --> 22, (3,6) --> 23, (3,8) --> 24, (1,8) --> 25, (6,8) --> 26
                edge_nodes = [(0,1), (1,2), (2,3), (0,3), (0,4), (1,5),
                              (2,6), (3,7), (4,5), (5,6), (6,7), (4,7),
                              (0,2), (0,5), (2,5), (2,7), (0,7), (5,7)]
        elif element_type == 'HEX20N':
            # (1,3) --> 21, (1,6) --> 22, (3,6) --> 23, (3,8) --> 24, (1,8) --> 25, (6,8) --> 26
            edge_nodes = [(0,2), (0,5), (2,5), (2,7), (0,7), (5,7)]
        elif element_type == 'TET4N':
            # (1,2) -->  5, (2,3) --> 6, (1,3) --> 7, (1,4) --> 8, (2,4) --> 9, (3,4) --> 10
            edge_nodes = [(0,1), (1,2), (0,2), (0,3), (1,3), (2,3)]
        elif element_type == 'QUAD4N':
            if new_element_type == 'QUAD8N':
                # (1,2) -->  5, (2,3) --> 6, (3,4) --> 7, (1,4) --> 8
                edge_nodes = [(0,1), (1,2), (2,3), (0,3)]
            elif new_element_type == 'TRI3N':
                # no edges divided
                edge_nodes = []
            else:
                # (1,2) -->  5, (2,3) --> 6, (3,4) --> 7, (1,4) --> 8, (2,4) --> 9
                edge_nodes = [(0,1), (1,2), (2,3), (0,3), (1,3)]
        elif element_type == 'QUAD8N':
            # (3,7) -->  9
            edge_nodes = [(2,6)]
        elif element_type == 'TRI3N':
            # (1,2) -->  4, (2,3) --> 5, (1,3) --> 6
            edge_nodes = [(0,1), (1,2), (0,2)]
        elif element_type == 'SHELL3N':
            # (1,2) -->  4, (2,3) --> 5, (1,3) --> 6
            edge_nodes = [(0,1), (1,2), (0,2)]
        elif element_type == 'SHELL4N':
            if new_element_type == 'SHELL8N':
                # corners then mids on edges 01,12,23,30
                edge_nodes = [(0,1), (1,2), (2,3), (0,3)]
            else:
                # two SHELL3N — no edges divided
                edge_nodes = []
        elif element_type in ['BEAM2N', 'BEAM2N2D', 'ROD2N', 'ROD2N2D']:
            pass
        else:
            print('\n\tFunctionality not written for this element type yet')

        for element in self.selected_elements:
            for edge in range(len(edge_nodes)):
                if tuple(sorted([mesh.elements[element].nodes[edge_nodes[edge][0]].number,
                                 mesh.elements[element].nodes[edge_nodes[edge][1]].number])) in nodes_between:
                    mesh.elements[element].nodes.append(mesh.nodes[nodes_between[tuple(sorted([mesh.elements[element].nodes[edge_nodes[edge][0]].number,
                                                                        mesh.elements[element].nodes[edge_nodes[edge][1]].number]))]])
                else:
                    mesh.nodes[max(mesh.nodes)+1] = Node(max(mesh.nodes)+1,
                     (mesh.elements[element].nodes[edge_nodes[edge][0]].coord[0][0]+mesh.elements[element].nodes[edge_nodes[edge][1]].coord[0][0])/2.,
                     (mesh.elements[element].nodes[edge_nodes[edge][0]].coord[1][0]+mesh.elements[element].nodes[edge_nodes[edge][1]].coord[1][0])/2.,
                     (mesh.elements[element].nodes[edge_nodes[edge][0]].coord[2][0]+mesh.elements[element].nodes[edge_nodes[edge][1]].coord[2][0])/2.)
                    nodes_between[tuple(sorted([mesh.elements[element].nodes[edge_nodes[edge][0]].number,
                                                mesh.elements[element].nodes[edge_nodes[edge][1]].number]))] = max(mesh.nodes)
                    mesh.elements[element].nodes.append(mesh.nodes[max(mesh.nodes)])
            if element_type in ['BEAM2N', 'ROD2N']:
                mesh.elements[element].type = new_element_type
            elif element_type in ['BEAM2N2D', 'ROD2N2D']:
                mesh.elements[element].type = new_element_type
            elif element_type == 'QUAD4N':
                if new_element_type == 'QUAD8N':
                    rearrange = [0,4,1,5,2,6,3,7]
                    mesh.elements[element].nodes = [mesh.elements[element].nodes[i] for i in rearrange]
                    mesh.elements[element].type = 'QUAD8N'
                else:
                    rearrange = []
                    if new_element_type == 'TRI3N':
                        rearrange = [[0,1,3],[1,2,3]]
                    else:
                        rearrange = [[0,1,3,4,8,7],[1,2,3,5,6,8]]
                    self._spawnSplitElement(mesh, element, rearrange[1], new_element_type)
                    mesh.elements[element].nodes = [mesh.elements[element].nodes[i] for i in rearrange[0]]
                    mesh.elements[element].type = new_element_type
            elif element_type == 'QUAD8N':
                rearrange = [[0,2,6,1,8,7],[2,4,6,3,5,8]]
                self._spawnSplitElement(mesh, element, rearrange[1], new_element_type)
                mesh.elements[element].nodes = [mesh.elements[element].nodes[i] for i in rearrange[0]]
                mesh.elements[element].type = new_element_type
            elif element_type == 'TRI3N':
                mesh.elements[element].type = 'TRI6N'
            elif element_type == 'SHELL3N':
                mesh.elements[element].type = 'SHELL6N'
            elif element_type == 'SHELL4N':
                if new_element_type == 'SHELL8N':
                    # nodes already [c0,c1,c2,c3,m01,m12,m23,m03]
                    mesh.elements[element].type = 'SHELL8N'
                else:
                    rearrange = [[0, 1, 3], [1, 2, 3]]
                    self._spawnSplitElement(mesh, element, rearrange[1], 'SHELL3N')
                    mesh.elements[element].nodes = [mesh.elements[element].nodes[i] for i in rearrange[0]]
                    mesh.elements[element].type = 'SHELL3N'
            elif element_type == 'HEX8N':
                if new_element_type == 'HEX20N':
                    mesh.elements[element].type = 'HEX20N'
                else:
                    rearrange = []
                    if new_element_type == 'TET4N':
                        rearrange = [[0,1,2,5],[0,2,3,7],[0,4,5,7],[2,5,6,7],[0,5,2,7]]
                    else:
                        rearrange = [[0,1,2,5,8,9,20,21,13,22],[0,2,3,7,20,10,11,24,23,15],
                                     [0,4,5,7,12,16,21,24,19,25],[2,5,6,7,22,17,14,23,25,18],
                                     [0,5,2,7,21,22,20,24,25,23]]
                    for elm in range(4):
                        self._spawnSplitElement(mesh, element, rearrange[elm+1], new_element_type)
                    mesh.elements[element].nodes = [mesh.elements[element].nodes[i] for i in rearrange[0]]
                    mesh.elements[element].type = new_element_type
            elif element_type == 'HEX20N':
                    rearrange = [[0,1,2,5,8,9,20,21,13,22],[0,2,3,7,20,10,11,24,23,15],
                                 [0,4,5,7,12,16,21,24,19,25],[2,5,6,7,22,17,14,23,25,18],
                                 [0,5,2,7,21,22,20,24,25,23]]
                    for elm in range(4):
                        self._spawnSplitElement(mesh, element, rearrange[elm+1], 'TET10N')
                    mesh.elements[element].nodes = [mesh.elements[element].nodes[i] for i in rearrange[0]]
                    mesh.elements[element].type = 'TET10N'
            elif element_type == 'TET4N':
                mesh.elements[element].type = 'TET10N'
            else:
                print('\n\tSOMETHING WENT WRONG!!!\n', element_type, 'cannot convert to', new_element_type)

        # Mid-side nodes on face/body diagonals from adjacent cells can land
        # on the same point with different IDs — fuse them for continuity.
        if edge_nodes:
            n_fused = self.fuseMeshNodes(mesh, tolerance=0.05)
            if n_fused:
                print('fused %d coincident node(s), ' % (n_fused), end='')

        self.buildDisplayList(mesh)
        self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
        self.elementOrientation()
        self.gui.viewer.update()
        print('finished.')


    def createNewExtrusion(self):
        '''
    Extrudes new elements from existing elements
    as specified by user input.
    '''
        elements = []
        mesh = self.meshes[self.gui.viewer.currentMesh]
        if self.gui.new_extrusion['Extrude direction'] == self.gui.new_extrusion['Extrude angle axis'] and self.gui.new_extrusion['Extrude scenario'] == 'angled':
            print('\n\tExtrude direction cannot be the same as Extrude angle axis')
        elif self.gui.new_extrusion['Element type'] in ['BEAM2N', 'BEAM2N2D', 'ROD2N', 'ROD2N2D', 'QUAD4N', 'SHELL4N', 'HEX8N']:
            print('\n\tExtruding new element(s):',end=' ')
            # first find the four nodes in each element
            # that lie furthest in the extrude direction
            # by using a coordinate system set in the
            # middle of the selected element
            # then create four new nodes from those four
            # nodes, or less if any of them have already
            # been extruded
            # finally create a new element with the first
            # four nodes and the four new nodes
            extr_dir = self.gui.new_extrusion['Extrude direction'].split(',')
            extr_dir = np.array([float(extr_dir[0]), float(extr_dir[1]), float(extr_dir[2])])
            extr_dir /= np.linalg.norm(extr_dir)
            x_axis = Vector3D(extr_dir[0],extr_dir[1],extr_dir[2])
            y_axis = Vector3D(0,0,0)
            r_angle = np.radians(float(self.gui.new_extrusion['Extrude angle']))/int(self.gui.new_extrusion['Extrude number'])
            r_axis = self.gui.new_extrusion['Extrude angle axis'].split(',')
            r_axis = np.array([float(r_axis[0]), float(r_axis[1]), float(r_axis[2])])
            r_axis /= np.linalg.norm(r_axis)
            if self.gui.new_extrusion['Element type'] in ['BEAM2N2D', 'ROD2N2D', 'QUAD4N', 'SHELL4N']:
                if r_axis[0] != 0. or r_axis[1] != 0:
                    r_axis = np.array([0,0,1])
                    print('\n\t2D elements can only rotate around z-axis,')
                    print('\tmeaning [0,0,-1] or [0,0,1]')
                    print('\tRotation axis changed to [0,0,1]')
            r_radius = float(self.gui.new_extrusion['Extrude angle radius'])
            rot_origin = False
            rot_axis_point0 = False
            rot_axis_point1 = False
            elm_size = None
            extr_num_check = None
            for extr_num in range(int(self.gui.new_extrusion['Extrude number'])):
                elm_extr_nodes = {}
                extruded_elements = {}
                for element in self.selected_elements:
                    elm_extr_nodes[element] = []
                    x_min = y_min = z_min = x_max = y_max = z_max = None
                    for node in mesh.elements[element].nodes:
                        if x_min == None:
                            x_min = node.coord[0][0]
                            y_min = node.coord[1][0]
                            z_min = node.coord[2][0]
                            x_max = node.coord[0][0]
                            y_max = node.coord[1][0]
                            z_max = node.coord[2][0]
                        else:
                            if x_min > node.coord[0][0]:
                                x_min = node.coord[0][0]
                            if x_max < node.coord[0][0]:
                                x_max = node.coord[0][0]
                            if y_min > node.coord[1][0]:
                                y_min = node.coord[1][0]
                            if y_max < node.coord[1][0]:
                                y_max = node.coord[1][0]
                            if z_min > node.coord[2][0]:
                                z_min = node.coord[2][0]
                            if z_max < node.coord[2][0]:
                                z_max = node.coord[2][0]
                    origin = Point3D(x_min+(x_max-x_min)/2., y_min+(y_max-y_min)/2., z_min+(z_max-z_min)/2.)
                    
                    if extr_num_check != extr_num:
                        extr_num_check = extr_num
                        quat_x_axis = Quaternion()
                        quat_x_axis.vectorToQuat(x_axis.coordinates)
                        r_quat = Quaternion()
                        r_quat.axisAngleToQuat(r_axis, r_angle)
                        quat_new_dir = r_quat.multi(quat_x_axis.multi(r_quat.conj()))
                        x_axis = np.array([quat_new_dir.i, quat_new_dir.j, quat_new_dir.k])
                        x_axis /= np.linalg.norm(extr_dir)
                        y_axis = np.random.randn(3)
                        y_axis -= y_axis.dot(x_axis)*x_axis
                        x_axis /= np.linalg.norm(x_axis)
                        x_axis = Vector3D(x_axis[0],x_axis[1],x_axis[2])
                        y_axis /= np.linalg.norm(y_axis)
                        y_axis = Vector3D(y_axis[0],y_axis[1],y_axis[2])
                    elm_center_csys = CoordSys3D(origin, x_axis, y_axis)
                    for node in mesh.elements[element].nodes:
                        if elm_center_csys.mapFrom(self.gui.viewer.coordSys0,Point3D(node.coord[0][0],node.coord[1][0],node.coord[2][0])).x() > 0:
                            elm_extr_nodes[element].append([node.number,mesh.elements[element].nodes.index(node)])
                            if float(self.gui.new_extrusion['Extrude angle']) != 0.:
                                if rot_origin == False:
                                    rot_origin = True
                                    radius_vect = np.cross(r_axis,extr_dir)
                                    radius_vect /= np.linalg.norm(radius_vect)
                                    rot_axis_point0 = [mesh.nodes[node.number].coord[0][0]+radius_vect[0]*r_radius,
                                                       mesh.nodes[node.number].coord[1][0]+radius_vect[1]*r_radius,
                                                       mesh.nodes[node.number].coord[2][0]+radius_vect[2]*r_radius]
                                    rot_axis_point1 = [rot_axis_point0[0]+r_axis[0],
                                                       rot_axis_point0[1]+r_axis[1],
                                                       rot_axis_point0[2]+r_axis[2]]
                extr_nodes = {}
                if float(self.gui.new_extrusion['Extrude angle']) == 0.:
                    for element in elm_extr_nodes:
                        if elm_size == None:
                            elm_size = np.sqrt((mesh.elements[element].nodes[1].coord[0][0] - mesh.elements[element].nodes[0].coord[0][0])**2 + \
                                               (mesh.elements[element].nodes[1].coord[1][0] - mesh.elements[element].nodes[0].coord[1][0])**2 + \
                                               (mesh.elements[element].nodes[1].coord[2][0] - mesh.elements[element].nodes[0].coord[2][0])**2)
                        elm_nodes = elm_extr_nodes[element]
                        for node in range(len(elm_extr_nodes[element])):
                            if elm_extr_nodes[element][node][0] not in extr_nodes:
                                extr_nodes[elm_extr_nodes[element][node][0]] = max(mesh.nodes)+1
                                mesh.nodes[extr_nodes[elm_extr_nodes[element][node][0]]] = Node(extr_nodes[elm_extr_nodes[element][node][0]],
                                                                                             mesh.nodes[elm_extr_nodes[element][node][0]].coord[0][0] + elm_size*extr_dir[0],
                                                                                             mesh.nodes[elm_extr_nodes[element][node][0]].coord[1][0] + elm_size*extr_dir[1],
                                                                                             mesh.nodes[elm_extr_nodes[element][node][0]].coord[2][0] + elm_size*extr_dir[2])
                                elm_nodes.append([extr_nodes[elm_extr_nodes[element][node][0]],elm_extr_nodes[element][node][1]])
                            else:
                                elm_nodes.append([extr_nodes[elm_extr_nodes[element][node][0]],elm_extr_nodes[element][node][1]])

                        if self.gui.new_extrusion['Element type'] == 'HEX8N':
                            new_node_internal = [elm_extr_nodes[element][i][1] for i in range(4)]
                            # index the nodes inside the element
                            # by using the fact that node X with
                            # index I in the old element will 
                            # extrude to node Y with index I in
                            # the new element. node X in the new
                            # element can only be extruded from
                            # one of three nodes on the old element,
                            # which means node X can only have one
                            # of three index locations in the new
                            # element. Two of these will be occupied
                            # already by the other extruded nodes,
                            # leaving one possible index location
                            # for node X in the new element.
                            for node in range(4):
                                internal = None
                                if elm_extr_nodes[element][node][1] == 0:
                                    # 1, 3 or 4
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 3 not in new_node_internal:
                                        internal = 3
                                    elif 4 not in new_node_internal:
                                        internal = 4								
                                if elm_extr_nodes[element][node][1] == 1:
                                    # 0, 2 or 5
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 2 not in new_node_internal:
                                        internal = 2
                                    elif 5 not in new_node_internal:
                                        internal = 5
                                if elm_extr_nodes[element][node][1] == 2:
                                    # 1, 3 or 6
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 3 not in new_node_internal:
                                        internal = 3
                                    elif 6 not in new_node_internal:
                                        internal = 6
                                if elm_extr_nodes[element][node][1] == 3:
                                    # 0, 2 or 7
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 2 not in new_node_internal:
                                        internal = 2
                                    elif 7 not in new_node_internal:
                                        internal = 7
                                if elm_extr_nodes[element][node][1] == 4:
                                    # 0, 5 or 7
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 5 not in new_node_internal:
                                        internal = 5
                                    elif 7 not in new_node_internal:
                                        internal = 7
                                if elm_extr_nodes[element][node][1] == 5:
                                    # 1, 4 or 6
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 4 not in new_node_internal:
                                        internal = 4
                                    elif 6 not in new_node_internal:
                                        internal = 6
                                if elm_extr_nodes[element][node][1] == 6:
                                    # 2, 5 or 7
                                    if 2 not in new_node_internal:
                                        internal = 2
                                    elif 5 not in new_node_internal:
                                        internal = 5
                                    elif 7 not in new_node_internal:
                                        internal = 7
                                if elm_extr_nodes[element][node][1] == 7:
                                    # 3, 4 or 6
                                    if 3 not in new_node_internal:
                                        internal = 3
                                    elif 4 not in new_node_internal:
                                        internal = 4
                                    elif 6 not in new_node_internal:
                                        internal = 6
                                elm_extr_nodes[element][node][1] = internal
                            new_node_order = {}
                            for node in range(8):
                                new_node_order[elm_extr_nodes[element][node][1]] = elm_extr_nodes[element][node][0]
                            for node in new_node_order:
                                elm_nodes[node] = mesh.nodes[new_node_order[node]]
                                                    
                            elm_num = max(mesh.elements)+1
                            elements.append(elm_num)
                            mesh.elements[elm_num] = Element(elm_num,None,elm_nodes)
                            mesh.elements[elm_num].type = 'HEX8N'
                            extruded_elements[elm_num] = mesh.elements[elm_num]

                        elif self.gui.new_extrusion['Element type'] in ['BEAM2N', 'BEAM2N2D', 'ROD2N', 'ROD2N2D']:
                            for node in range(2):
                                elm_nodes[node] = mesh.nodes[elm_nodes[node][0]]
                            elm_num = max(mesh.elements)+1
                            elements.append(elm_num)
                            mesh.elements[elm_num] = Element(elm_num,None,elm_nodes)
                            mesh.elements[elm_num].type = self.gui.new_extrusion['Element type']
                            extruded_elements[elm_num] = mesh.elements[elm_num]
                        
                        else:
                            new_node_internal = [elm_extr_nodes[element][i][1] for i in range(2)]
                            # index the nodes inside the element
                            # by using the fact that node A with
                            # index I in the old element will 
                            # extrude to node B with index I in
                            # the new element. node A in the new
                            # element can only be extruded from
                            # one of two nodes on the old element,
                            # which means node B can only have one
                            # of two index locations in the new
                            # element. One of these will be occupied
                            # already by the other extruded node,
                            # leaving one possible index location
                            # for node A in the new element.
                            for node in range(2):
                                internal = None
                                if elm_extr_nodes[element][node][1] == 0:
                                    # 2 or 4
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 3 not in new_node_internal:
                                        internal = 3								
                                if elm_extr_nodes[element][node][1] == 1:
                                    # 1 or 3
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 2 not in new_node_internal:
                                        internal = 2
                                if elm_extr_nodes[element][node][1] == 2:
                                    # 2 or 4
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 3 not in new_node_internal:
                                        internal = 3
                                if elm_extr_nodes[element][node][1] == 3:
                                    # 1 or 3
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 2 not in new_node_internal:
                                        internal = 2
                                elm_extr_nodes[element][node][1] = internal
                            new_node_order = {}
                            for node in range(4):
                                new_node_order[elm_extr_nodes[element][node][1]] = elm_extr_nodes[element][node][0]
                            for node in new_node_order:
                                elm_nodes[node] = mesh.nodes[new_node_order[node]]

                            elm_num = max(mesh.elements)+1
                            elements.append(elm_num)
                            mesh.elements[elm_num] = Element(elm_num,None,elm_nodes)
                            mesh.elements[elm_num].type = self.gui.new_extrusion['Element type']
                            extruded_elements[elm_num] = mesh.elements[elm_num]
                            
                else:
                    # extrude with angle
                    # recalculate extrude direction
                    # for every increment
                    quat_extr_dir = Quaternion()
                    quat_extr_dir.vectorToQuat(extr_dir)

                    r_quat = Quaternion()
                    r_quat.axisAngleToQuat(r_axis, r_angle)
                    quat_new_dir = r_quat.multi(quat_extr_dir.multi(r_quat.conj()))
                    extr_dir = np.array([quat_new_dir.i, quat_new_dir.j, quat_new_dir.k])
                    extr_dir /= np.linalg.norm(extr_dir)
                    for element in elm_extr_nodes:
                        if elm_size == None:
                            elm_size = np.sqrt((mesh.elements[element].nodes[1].coord[0][0] - mesh.elements[element].nodes[0].coord[0][0])**2 + \
                                               (mesh.elements[element].nodes[1].coord[1][0] - mesh.elements[element].nodes[0].coord[1][0])**2 + \
                                               (mesh.elements[element].nodes[1].coord[2][0] - mesh.elements[element].nodes[0].coord[2][0])**2)
                        elm_nodes = elm_extr_nodes[element]
                        for node in range(len(elm_extr_nodes[element])):
                            if elm_extr_nodes[element][node][0] not in extr_nodes:
                                # use quaternions to create new nodes by
                                # rotating the old nodes around the radius
                                # and rotation axis specified by the user
                                # (rot_axis_point0 and rot_axis_point1)
                                extr_nodes[elm_extr_nodes[element][node][0]] = max(mesh.nodes)+1
                                point0 = [mesh.nodes[elm_extr_nodes[element][node][0]].coord[0][0],
                                          mesh.nodes[elm_extr_nodes[element][node][0]].coord[1][0],
                                          mesh.nodes[elm_extr_nodes[element][node][0]].coord[2][0]]
                                point1 = rotatePointAboutAxis(point0,rot_axis_point0,rot_axis_point1,r_angle)
                                mesh.nodes[extr_nodes[elm_extr_nodes[element][node][0]]] = Node(extr_nodes[elm_extr_nodes[element][node][0]], point1[0], point1[1], point1[2])
                                elm_nodes.append([extr_nodes[elm_extr_nodes[element][node][0]],elm_extr_nodes[element][node][1]])
                            else:
                                elm_nodes.append([extr_nodes[elm_extr_nodes[element][node][0]],elm_extr_nodes[element][node][1]])

                        if self.gui.new_extrusion['Element type'] == 'HEX8N':
                            new_node_internal = [elm_extr_nodes[element][i][1] for i in range(4)]
                            # index the nodes inside the element
                            # by using the fact that node X with
                            # index I in the old element will 
                            # extrude to node Y with index I in
                            # the new element. node X in the new
                            # element can only be extruded from
                            # one of three nodes on the old element,
                            # which means node X can only have one
                            # of three index locations in the new
                            # element. Two of these will be occupied
                            # already by the other extruded nodes,
                            # leaving one possible index location
                            # for node X in the new element.
                            for node in range(4):
                                internal = None
                                if elm_extr_nodes[element][node][1] == 0:
                                    # 1, 3 or 4
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 3 not in new_node_internal:
                                        internal = 3
                                    elif 4 not in new_node_internal:
                                        internal = 4								
                                if elm_extr_nodes[element][node][1] == 1:
                                    # 0, 2 or 5
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 2 not in new_node_internal:
                                        internal = 2
                                    elif 5 not in new_node_internal:
                                        internal = 5
                                if elm_extr_nodes[element][node][1] == 2:
                                    # 1, 3 or 6
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 3 not in new_node_internal:
                                        internal = 3
                                    elif 6 not in new_node_internal:
                                        internal = 6
                                if elm_extr_nodes[element][node][1] == 3:
                                    # 0, 2 or 7
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 2 not in new_node_internal:
                                        internal = 2
                                    elif 7 not in new_node_internal:
                                        internal = 7
                                if elm_extr_nodes[element][node][1] == 4:
                                    # 0, 5 or 7
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 5 not in new_node_internal:
                                        internal = 5
                                    elif 7 not in new_node_internal:
                                        internal = 7
                                if elm_extr_nodes[element][node][1] == 5:
                                    # 1, 4 or 6
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 4 not in new_node_internal:
                                        internal = 4
                                    elif 6 not in new_node_internal:
                                        internal = 6
                                if elm_extr_nodes[element][node][1] == 6:
                                    # 2, 5 or 7
                                    if 2 not in new_node_internal:
                                        internal = 2
                                    elif 5 not in new_node_internal:
                                        internal = 5
                                    elif 7 not in new_node_internal:
                                        internal = 7
                                if elm_extr_nodes[element][node][1] == 7:
                                    # 3, 4 or 6
                                    if 3 not in new_node_internal:
                                        internal = 3
                                    elif 4 not in new_node_internal:
                                        internal = 4
                                    elif 6 not in new_node_internal:
                                        internal = 6
                                elm_extr_nodes[element][node][1] = internal
                            new_node_order = {}
                            for node in range(8):
                                new_node_order[elm_extr_nodes[element][node][1]] = elm_extr_nodes[element][node][0]
                            for node in new_node_order:
                                elm_nodes[node] = mesh.nodes[new_node_order[node]]

                            elm_num = max(mesh.elements)+1
                            elements.append(elm_num)
                            mesh.elements[elm_num] = Element(elm_num,None,elm_nodes)
                            mesh.elements[elm_num].type = 'HEX8N'
                            extruded_elements[elm_num] = mesh.elements[elm_num]


                        elif self.gui.new_extrusion['Element type'] in ['BEAM2N', 'BEAM2N2D', 'ROD2N', 'ROD2N2D']:
                            for node in range(2):
                                elm_nodes[node] = mesh.nodes[elm_nodes[node][0]]
                            elm_num = max(mesh.elements)+1
                            elements.append(elm_num)
                            mesh.elements[elm_num] = Element(elm_num,None,elm_nodes)
                            mesh.elements[elm_num].type = self.gui.new_extrusion['Element type']
                            extruded_elements[elm_num] = mesh.elements[elm_num]
                        
                        else:
                            new_node_internal = [elm_extr_nodes[element][i][1] for i in range(2)]
                            # index the nodes inside the element
                            # by using the fact that node A with
                            # index I in the old element will 
                            # extrude to node B with index I in
                            # the new element. node A in the new
                            # element can only be extruded from
                            # one of two nodes on the old element,
                            # which means node B can only have one
                            # of two index locations in the new
                            # element. One of these will be occupied
                            # already by the other extruded node,
                            # leaving one possible index location
                            # for node A in the new element.
                            for node in range(2):
                                internal = None
                                if elm_extr_nodes[element][node][1] == 0:
                                    # 2 or 4
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 3 not in new_node_internal:
                                        internal = 3								
                                if elm_extr_nodes[element][node][1] == 1:
                                    # 1 or 3
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 2 not in new_node_internal:
                                        internal = 2
                                if elm_extr_nodes[element][node][1] == 2:
                                    # 2 or 4
                                    if 1 not in new_node_internal:
                                        internal = 1
                                    elif 3 not in new_node_internal:
                                        internal = 3
                                if elm_extr_nodes[element][node][1] == 3:
                                    # 1 or 3
                                    if 0 not in new_node_internal:
                                        internal = 0
                                    elif 2 not in new_node_internal:
                                        internal = 2
                                elm_extr_nodes[element][node][1] = internal
                            new_node_order = {}
                            for node in range(4):
                                new_node_order[elm_extr_nodes[element][node][1]] = elm_extr_nodes[element][node][0]
                            for node in new_node_order:
                                elm_nodes[node] = mesh.nodes[new_node_order[node]]

                            elm_num = max(mesh.elements)+1
                            elements.append(elm_num)
                            mesh.elements[elm_num] = Element(elm_num,None,elm_nodes)
                            mesh.elements[elm_num].type = self.gui.new_extrusion['Element type']
                            extruded_elements[elm_num] = mesh.elements[elm_num]

                self.selected_elements = extruded_elements
                
        else:
            print('\n\tCannot extrude this element type:', self.gui.new_extrusion['Element type'])

        x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
        x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
        y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
        y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
        z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
        z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
        mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
        mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
        self.buildDisplayList(mesh)
#		self.externalNodes(mesh)
        self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
        self.elementOrientation()
        for mesh in self.meshes:
            self.checkForSection(self.meshes[mesh])
        self.gui.viewer.update()

        if len(elements) == 0:
            pass
        elif len(elements) < 9:
            print(elements)
        else:
            print('['+str(elements[0])+', ... '+str(elements[-1])+']')


    def moveElements(self):
        '''
    Moves all elements in specified elementset
    to new position given by user input.
    '''
        if self.gui.viewer.currentMesh == 'None':
            print('\n\tNo mesh currently selected.')
        elif self.elementsSelected:
            mesh = self.meshes[self.gui.viewer.currentMesh]
            try:
                x = float(self.gui.new_position['x-direction'])
                y = float(self.gui.new_position['y-direction'])
                z = float(self.gui.new_position['z-direction'])
            except ValueError:
                print('\n\tx, y and z directions must be floats')
            else:
                self.selected_nodes.clear()
                for element in self.selected_elements:
                    for node in self.selected_elements[element].nodes:
                        if node.number not in self.selected_nodes:
                            self.selected_nodes[node.number] = node
                self.nodesSelected = True
                self.moveSelectedNodes(x, y, z)
                self.elementsSelected = False
                self.selected_elements.clear()
                self.gui.viewer.update()
        else:
            print('\n\tNo elements currently selected.')


    def rotateElements(self):
        '''
    Rotates all elements in specified elementset
    around axis given by user input to new position.
    '''
        if self.gui.viewer.currentMesh == 'None':
            print('\n\tNo mesh currently selected.')
            print('\tNo elements moved.')
        elif self.elementsSelected:
            try:
                node1 = int(self.gui.new_rotation['Rotation axis node 1\n(uses only this if 2D elements)'])
                angle = np.radians(float(self.gui.new_rotation['Angle']))
            except ValueError:
                print('\n\tRotation axis node 1 must be an integer')
                print('\tand the angle must be float.')
            else:
                is2d = False
                for element in self.selected_elements:
                    if self.selected_elements[element].type in ['ROD2N2D', 'BEAM2N2D', 'TRI3N', 'SHELL3N', 'TRI6N', 'SHELL6N', 'QUAD4N', 'SHELL4N', 'QUAD8N', 'SHELL8N']:
                        is2d = True
                        break

                mesh = self.meshes[self.gui.viewer.currentMesh]
                if is2d:
                    if node1 in mesh.nodes:
                        node1_coord = [mesh.nodes[node1].coord[0][0],
                                       mesh.nodes[node1].coord[1][0],
                                       mesh.nodes[node1].coord[2][0]]
                        node2_coord = [mesh.nodes[node1].coord[0][0],
                                       mesh.nodes[node1].coord[1][0],
                                       mesh.nodes[node1].coord[2][0]+1]
                        moved_nodes = []
                        for element in self.selected_elements:
                            for node in range(len(mesh.elements[element].nodes)):
                                if mesh.elements[element].nodes[node].number in moved_nodes:
                                    pass
                                else:
                                    moved_nodes.append(mesh.elements[element].nodes[node].number)
                                    point0 = [mesh.elements[element].nodes[node].coord[0][0],
                                              mesh.elements[element].nodes[node].coord[1][0],
                                              mesh.elements[element].nodes[node].coord[2][0]]
                                    point1 = rotatePointAboutAxis(point0,node1_coord,node2_coord,angle)
                                    mesh.elements[element].nodes[node].coord[0][0] = point1[0]
                                    mesh.elements[element].nodes[node].coord[1][0] = point1[1]
                                    mesh.elements[element].nodes[node].coord[2][0] = point1[2]

                        x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                        x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                        y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                        y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                        z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                        z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                        mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
                        mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
                        self.buildDisplayList(mesh)
                        self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
                        self.elementOrientation()
                        self.gui.viewer.update()
                        print('\n\tElements', end=' ')
                        for i, element in enumerate(self.selected_elements):
                            print(str(element)+', ', end='')
                            if i > 7:
                                break
                        print('... rotated around node', node1_coord, float(self.gui.new_rotation['Angle']), 'degrees.')
                    else:
                        print('\n\tNo node by that number:', node1)
                
                else:
                    try:
                        node2 = int(self.gui.new_rotation['Rotation axis node 2'])
                    except ValueError:
                        print('\n\tRotation axis node 2 must be an integer')
                    else:
                        if node1 in mesh.nodes and node2 in mesh.nodes:
                            node1_coord = [mesh.nodes[node1].coord[0][0],
                                           mesh.nodes[node1].coord[1][0],
                                           mesh.nodes[node1].coord[2][0]]
                            node2_coord = [mesh.nodes[node2].coord[0][0],
                                           mesh.nodes[node2].coord[1][0],
                                           mesh.nodes[node2].coord[2][0]]
                            moved_nodes = []
                            for element in self.selected_elements:
                                for node in range(len(mesh.elements[element].nodes)):
                                    if mesh.elements[element].nodes[node].number in moved_nodes:
                                        pass
                                    else:
                                        moved_nodes.append(mesh.elements[element].nodes[node].number)
                                        point0 = [mesh.elements[element].nodes[node].coord[0][0],
                                                  mesh.elements[element].nodes[node].coord[1][0],
                                                  mesh.elements[element].nodes[node].coord[2][0]]
                                        point1 = rotatePointAboutAxis(point0,node1_coord,node2_coord,angle)
                                        mesh.elements[element].nodes[node].coord[0][0] = point1[0]
                                        mesh.elements[element].nodes[node].coord[1][0] = point1[1]
                                        mesh.elements[element].nodes[node].coord[2][0] = point1[2]

                            x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                            x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                            y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                            y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                            z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                            z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                            mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
                            mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
                            self.buildDisplayList(mesh)
                            self.gui.new_mesh_view = {'Mesh': self.gui.viewer.currentMesh}
                            self.elementOrientation()
                            self.gui.viewer.update()
                            print('\n\tElements', end=' ')
                            for i, element in enumerate(self.selected_elements):
                                print(str(element)+', ', end='')
                                if i > 7:
                                    break
                            print('... rotated around axis', node1_coord, node2_coord, float(self.gui.new_rotation['Angle']), 'degrees.')
                        else:
                            print('\n\tNo node(s) by that number:', node1, node2)
        else:
            print('\n\tNo elements selected.')


    def meshForStepImport(self):
        '''
    Use the current mesh, or create an empty one the same way
    Create Mesh does when nothing is current.
        '''
        name = self.gui.viewer.currentMesh
        mesh = self.meshes.get(name) if name not in (None, 'None') else None
        if mesh is not None and not hasattr(mesh, 'is3D'):
            if not hasattr(mesh, 'parts'):
                mesh.parts = {}
            return mesh, name, False
        meshnum = 1
        for existing in self.meshes:
            if isinstance(existing, str) and existing[:5] == 'mesh-' and existing[5:].isdigit():
                meshnum = max(meshnum, int(existing[5:]) + 1)
        name = 'mesh-' + str(meshnum)
        mesh = Mesh({}, {})
        mesh.parts = {}
        mesh.nodesets = {}
        mesh.elementsets = {}
        mesh.materials = {}
        mesh.solutions = {}
        mesh.viewScope = {'max': [1., 1., 1.], 'min': [-1., -1., -1.]}
        mesh.viewRadius = 2.
        mesh.displayLists = {'solutions': {}}
        self.meshes[name] = mesh
        self.buildDisplayList(mesh)
        print('\n\tCreated new mesh %s for STEP geometry.' % name)
        return mesh, name, True


    def importStepAssembly(self, filename):
        '''
    Import every solid in a STEP file onto the current mesh,
    or onto a newly created mesh when none is current.
        '''
        self.linesSelected = False
        self.facesSelected = False
        self.verticesSelected = False
        self.volumesSelected = False
        self.selected_lines.clear()
        self.selected_faces.clear()
        self.selected_vertices.clear()
        self.selected_volumes.clear()
        mesh, mesh_name, created = self.meshForStepImport()
        parts = import_step_file_as_parts(filename)
        if not parts:
            print('\n\tNo solids were imported.')
            return
        for part in parts:
            if part.name in mesh.parts:
                i = 2
                base = part.name
                while '%s-%d' % (base, i) in mesh.parts:
                    i += 1
                part.name = '%s-%d' % (base, i)
            mesh.parts[part.name] = part
            ensurePartColor(part, len(mesh.parts) - 1)
            print('\tPart %s: %d faces, %d lines, %d vertices' % (
                part.name, len(part.faces), len(part.lines), len(part.vertices)))
        self.rebuildPartGeometryDisplay(mesh_name)
        self.gui.viewer.currentMesh = mesh_name
        self.gui.new_geometry_view = {'Geometry': mesh_name}
        self.gui.refreshMeshTree()
        where = 'new mesh' if created else 'current mesh'
        print('\n\tImported %d part%s into %s %s.' % (
            len(parts), '' if len(parts) == 1 else 's', where, mesh_name))


    def rebuildPartGeometryDisplay(self, mesh_name):
        '''
    Build the shaded faces, edge lines and seed points for every
    part on this mesh. OpenGL context must be current.
        '''
        mesh = self.meshes[mesh_name]
        parts = getattr(mesh, 'parts', None) or {}
        geom = self.geometry.get(mesh_name)
        if geom is None or not geom.get('is_parts'):
            geom = {
                'name': mesh_name,
                'is_parts': True,
                'mesh_name': mesh_name,
                'lines': {},
                'faces': {},
                'vertices': {},
                'volumes': {},
                'displayLists': {
                    'nodes': None,
                    'wireframe': None,
                    'shaded': None,
                    'selected lines': None,
                    'selected faces': None,
                    'selected vertices': None,
                    'selected volumes': None,
                },
            }
            self.geometry[mesh_name] = geom
        else:
            for key in ('nodes', 'wireframe', 'shaded'):
                old = geom['displayLists'].get(key)
                if old:
                    glDeleteLists(old, 1)
        geom['lines'].clear()
        geom['faces'].clear()
        geom['vertices'].clear()
        geom['volumes'].clear()
        xs, ys, zs = [], [], []
        part_list = list(parts.items())
        for pname, part in part_list:
            geom['volumes'][pname] = part
            for lid, line in part.lines.items():
                geom['lines'][(pname, lid)] = line
                for p in line.points:
                    xs.append(p.x())
                    ys.append(p.y())
                    zs.append(p.z())
            for fid, face in part.faces.items():
                geom['faces'][(pname, fid)] = face
            for vid, vert in part.vertices.items():
                geom['vertices'][(pname, vid)] = vert
        if xs:
            view = {'max': [max(xs), max(ys), max(zs)], 'min': [min(xs), min(ys), min(zs)]}
        else:
            view = {'max': [1., 1., 1.], 'min': [-1., -1., -1.]}
        dx = view['max'][0] - view['min'][0]
        dy = view['max'][1] - view['min'][1]
        dz = view['max'][2] - view['min'][2]
        geom['viewScope'] = view
        geom['viewRadius'] = 1.25 * max(dx, dy, dz, 1e-6) / 2.
        if len(mesh.nodes) == 0:
            mesh.viewScope = view
            mesh.viewRadius = geom['viewRadius']

        hidden = set(getattr(mesh, 'hidden_parts', None) or ())
        geom['displayLists']['shaded'] = glGenLists(1)
        glNewList(geom['displayLists']['shaded'], GL_COMPILE)
        glDisable(GL_CULL_FACE)
        for index, (pname, part) in enumerate(part_list):
            if pname in hidden:
                continue
            rgb = ensurePartColor(part, index)
            for face in part.faces.values():
                nodes = (face.g_mesh or {}).get('nodes') or {}
                tris = (face.g_mesh or {}).get('elements') or {}
                if not tris:
                    continue
                glColor3f(rgb[0], rgb[1], rgb[2])
                glBegin(GL_TRIANGLES)
                for tri in tris.values():
                    if any(n not in nodes for n in tri[:3]):
                        continue
                    p0, p1, p2 = nodes[tri[0]], nodes[tri[1]], nodes[tri[2]]
                    emitFlatNormal(p0, p1, p2)
                    glVertex3f(p0[0], p0[1], p0[2])
                    glVertex3f(p1[0], p1[1], p1[2])
                    glVertex3f(p2[0], p2[1], p2[2])
                glEnd()
        glEnable(GL_CULL_FACE)
        glEndList()

        geom['displayLists']['wireframe'] = glGenLists(1)
        glNewList(geom['displayLists']['wireframe'], GL_COMPILE)
        glLineWidth(2.0)
        glColor3f(0.12, 0.16, 0.12)
        for pname, part in parts.items():
            if pname in hidden:
                continue
            for line in part.lines.values():
                if len(line.points) < 2:
                    continue
                glBegin(GL_LINE_STRIP)
                for p in line.points:
                    glVertex3f(p.x(), p.y(), p.z())
                glEnd()
        glEndList()

        geom['displayLists']['nodes'] = glGenLists(1)
        glNewList(geom['displayLists']['nodes'], GL_COMPILE)
        glPointSize(5.0)
        glBegin(GL_POINTS)
        glColor3f(0.15, 0.55, 0.25)
        for pname, part in parts.items():
            if pname in hidden:
                continue
            for line in part.lines.values():
                for seed in line.seeds:
                    glVertex3f(seed[0], seed[1], seed[2])
            for vert in part.vertices.values():
                if vert.element_size:
                    glVertex3f(vert.point.x(), vert.point.y(), vert.point.z())
            for face in part.faces.values():
                if face.element_size and face.centroid_np is not None:
                    c = face.centroid_np
                    glVertex3f(c[0], c[1], c[2])
        glEnd()
        glEndList()

        viewer = self.gui.viewer
        if viewer.currentGeometry == mesh_name or viewer.currentDisplayList.get('geometry') is geom:
            viewer.currentDisplayList['geometry'] = geom
            if viewer.viewGeometry:
                self.gui.updateDisplayList(True, False, False)


    def seedPartEntities(self, element_size, kind):
        '''
    Seed the current geometry selection.
    kind is 'lines', 'vertices', 'faces', 'volumes' or 'all'.
        '''
        geom = self.geometry.get(self.gui.viewer.currentGeometry)
        if geom is None or not geom.get('is_parts'):
            print('\n\tNo STEP geometry is current.')
            return 0
        mesh_name = geom['mesh_name']
        count = 0
        if kind == 'lines':
            for line in self.selected_lines.values():
                if isinstance(line, dict):
                    continue
                seed_line(line, element_size)
                count += 1
        elif kind == 'vertices':
            for vert in self.selected_vertices.values():
                vert.element_size = float(element_size)
                count += 1
        elif kind == 'faces':
            for face in self.selected_faces.values():
                if isinstance(face, dict):
                    continue
                face.element_size = float(element_size)
                count += 1
        elif kind == 'volumes':
            for part in self.selected_volumes.values():
                for line in part.lines.values():
                    seed_line(line, element_size)
                    count += 1
        elif kind == 'all':
            for part in self.meshes[mesh_name].parts.values():
                for line in part.lines.values():
                    seed_line(line, element_size)
                    count += 1
        print('\n\tSeeded %d %s with element size %s.' % (count, kind, element_size))
        self.gui.pending_geometry_rebuild = mesh_name
        return count


    def partsToMesh(self):
        '''Part names the Mesh Geometry dialog should mesh.'''
        mesh_name = self.realMeshName()
        mesh = self.meshes.get(mesh_name) if mesh_name not in (None, 'None') else None
        if mesh is None or not getattr(mesh, 'parts', None):
            geom = self.geometry.get(self.gui.viewer.currentGeometry)
            if geom is not None and geom.get('is_parts'):
                mesh_name = geom.get('mesh_name', mesh_name)
                mesh = self.meshes.get(mesh_name)
        if mesh is None or not getattr(mesh, 'parts', None):
            return mesh_name, []
        if self.volumesSelected and self.selected_volumes:
            names = [n for n in self.selected_volumes if n in mesh.parts]
            if names:
                return mesh_name, names
        picked = []
        for key in list(self.selected_lines) + list(self.selected_faces) + list(self.selected_vertices):
            if isinstance(key, tuple) and key[0] in mesh.parts and key[0] not in picked:
                picked.append(key[0])
        if picked:
            return mesh_name, picked
        return mesh_name, list(mesh.parts.keys())


    def meshStepParts(self, mesh_name, part_names, element_type, global_size, progress_cb=None):
        '''
    Gmsh each named part and merge the elements into the parent mesh.
    Each part keeps the ids of its own nodes and elements, and gets
    an elementset so a section can be applied to it.
        '''
        mesh = self.meshes[mesh_name]
        order = 2 if element_type == 'TET10N' else 1
        done = []
        errors = []
        for name in part_names:
            part = mesh.parts.get(name)
            if part is None:
                print('\n\tNo part named %s on mesh %s.' % (name, mesh_name))
                continue
            try:
                part_mesh = mesh_part_with_gmsh(
                    part, element_order=order, global_element_size=global_size, progress_cb=progress_cb)
                n_nodes, n_elems, eset = self.attachPartMesh(mesh, part, part_mesh)
            except Exception as exc:
                errors.append((name, exc))
                print('\n\tMeshing %s failed: %s' % (name, exc))
                continue
            done.append(name)
            n_geom = tuple(
                sum(1 for obj in group.values() if getattr(obj, 'node_ids', None))
                for group in (part.vertices, part.lines, part.faces))
            print('\t%s attached to %s: %d nodes, %d %s elements, elementset %s.' % (
                name, mesh_name, n_nodes, n_elems, element_type, eset))
            print('\t  Mesh nodes recorded on %d vertices, %d lines, %d faces.' % n_geom)
        if not done:
            if errors:
                raise errors[0][1]
            return
        self.updateMeshViewBounds(mesh)
        if not hasattr(mesh, 'displayLists') or mesh.displayLists is None:
            mesh.displayLists = {'solutions': {}}
        # Same skin as an imported mesh: only faces that belong to one element.
        mesh.external = {}
        self.externalNodes(mesh)
        self.buildDisplayList(mesh)
        self.gui.viewer.currentMesh = mesh_name
        self.gui.new_mesh_view = {'Mesh': mesh_name}
        print('\n\tMeshed %d part%s into %s.' % (len(done), '' if len(done) == 1 else 's', mesh_name))


    def attachPartMesh(self, mesh, part, part_mesh):
        '''Replace this part's old elements and append the new ones to the mesh.'''
        old_elements = set(getattr(part, 'element_ids', None) or [])
        old_nodes = set(getattr(part, 'node_ids', None) or [])
        for eid in old_elements:
            mesh.elements.pop(eid, None)
        for nid in old_nodes:
            node = mesh.nodes.get(nid)
            if node is None:
                continue
            used = False
            for element in mesh.elements.values():
                for attached in element.nodes:
                    if attached is node or attached.number == nid:
                        used = True
                        break
                if used:
                    break
            if not used:
                mesh.nodes.pop(nid, None)

        next_node = (max(mesh.nodes) + 1) if mesh.nodes else 1
        next_elem = (max(mesh.elements) + 1) if mesh.elements else 1
        part.node_ids = set()
        part.element_ids = set()
        for old_id in list(part_mesh.nodes.keys()):
            node = part_mesh.nodes[old_id]
            node.number = next_node
            mesh.nodes[next_node] = node
            part.node_ids.add(next_node)
            next_node += 1
        self._commitGeometryNodeIds(part)
        for old_id in list(part_mesh.elements.keys()):
            element = part_mesh.elements[old_id]
            element.number = next_elem
            mesh.elements[next_elem] = element
            part.element_ids.add(next_elem)
            next_elem += 1

        if part.elementset_id not in self.elementsets:
            eset = 1
            while eset in self.elementsets:
                eset += 1
            part.elementset_id = eset
        eset = part.elementset_id
        self.elementsets[eset] = {eid: mesh.elements[eid] for eid in sorted(part.element_ids)}
        if not hasattr(mesh, 'elementsets') or mesh.elementsets is None:
            mesh.elementsets = {}
        mesh.elementsets[eset] = self.elementsets[eset]
        return len(part.node_ids), len(part.element_ids), eset


    def _commitGeometryNodeIds(self, part):
        '''Store the renumbered mesh node ids on the part's geometry.'''
        for group in (part.vertices, part.lines, part.faces):
            for obj in group.values():
                pending = getattr(obj, '_mesh_nodes', None)
                if pending is None:
                    continue
                obj.node_ids = {int(node.number) for node in pending}
                del obj._mesh_nodes


    def partElementColors(self, mesh):
        '''Map element id to the RGB colour of the STEP part that owns it.'''
        colors = {}
        parts = getattr(mesh, 'parts', None) or {}
        for index, part in enumerate(parts.values()):
            rgb = ensurePartColor(part, index)
            for eid in getattr(part, 'element_ids', None) or ():
                colors[int(eid)] = rgb
        return colors

    def setPartColor(self, mesh_name, part_name, color_name):
        '''Store a matplotlib CSS colour on a STEP part.'''
        mesh = self.meshes.get(mesh_name)
        part = (getattr(mesh, 'parts', None) or {}).get(part_name) if mesh is not None else None
        if part is None:
            return False
        from parts import cssColorRGB
        rgb = cssColorRGB(color_name)
        if rgb is None:
            return False
        part.color_name = str(color_name)
        part.color = rgb
        return True

    def renamePart(self, mesh_name, old_name, new_name):
        '''Rename a STEP part. Geometry display lists are rebuilt by the caller.'''
        mesh = self.meshes.get(mesh_name)
        if mesh is None or old_name not in (getattr(mesh, 'parts', None) or {}):
            return False
        if new_name in mesh.parts:
            return False
        part = mesh.parts.pop(old_name)
        part.name = new_name
        mesh.parts[new_name] = part
        hidden = getattr(mesh, 'hidden_parts', None)
        if hidden and old_name in hidden:
            hidden.remove(old_name)
            hidden.add(new_name)
        if old_name in self.selected_volumes:
            self.selected_volumes[new_name] = self.selected_volumes.pop(old_name)
        return True


    def deletePart(self, mesh_name, name):
        '''
        Remove a STEP part, its elements, and nodes that no remaining
        element uses. Returns the removed part, or None.
        '''
        mesh = self.meshes.get(mesh_name)
        if mesh is None:
            return None
        part = (getattr(mesh, 'parts', None) or {}).get(name)
        if part is None:
            return None
        old_elements = set(getattr(part, 'element_ids', None) or [])
        old_nodes = set(getattr(part, 'node_ids', None) or [])
        for eid in old_elements:
            mesh.elements.pop(eid, None)
        removed_nodes = set()
        for nid in old_nodes:
            node = mesh.nodes.get(nid)
            if node is None:
                continue
            used = False
            for element in mesh.elements.values():
                for attached in element.nodes:
                    if attached is node or getattr(attached, 'number', None) == nid:
                        used = True
                        break
                if used:
                    break
            if not used:
                mesh.nodes.pop(nid, None)
                removed_nodes.add(nid)
        for group in self.elementsets.values():
            if isinstance(group, dict):
                for eid in old_elements:
                    group.pop(eid, None)
        eset = getattr(part, 'elementset_id', None)
        group = self.elementsets.get(eset)
        if isinstance(group, dict) and not group:
            del self.elementsets[eset]
            self.elementset_names.pop(eset, None)
        mesh_sets = getattr(mesh, 'elementsets', None) or {}
        mesh_group = mesh_sets.get(eset)
        if isinstance(mesh_group, dict):
            for eid in old_elements:
                mesh_group.pop(eid, None)
            if not mesh_group and eset in mesh_sets:
                del mesh.elementsets[eset]
        elif eset in mesh_sets:
            del mesh.elementsets[eset]
        for group in self.nodesets.values():
            if isinstance(group, dict):
                for nid in removed_nodes:
                    group.pop(nid, None)
        mesh.parts.pop(name, None)
        hidden = getattr(mesh, 'hidden_parts', None)
        if hidden:
            hidden.discard(name)
        self.selected_volumes.pop(name, None)
        if name in self.selected_elements or old_elements.intersection(self.selected_elements):
            for eid in old_elements:
                self.selected_elements.pop(eid, None)
        if not self.selected_volumes:
            self.volumesSelected = False
        return part


    def visiblePartMesh(self, mesh):
        '''
        A view mesh with the elements of hidden parts left out.
        Returns None when no meshed part is hidden. Element objects
        are shared with the real mesh.
        '''
        hidden_ids = set()
        parts = getattr(mesh, 'parts', None) or {}
        for pname in getattr(mesh, 'hidden_parts', None) or ():
            part = parts.get(pname)
            if part is None:
                continue
            hidden_ids.update(getattr(part, 'element_ids', None) or ())
        if not hidden_ids:
            return None
        nodes = {}
        elements = {}
        for eid, element in mesh.elements.items():
            if eid in hidden_ids:
                continue
            elements[eid] = element
            for node in element.nodes:
                if node.number not in nodes:
                    nodes[node.number] = node
        tmp = Mesh(nodes, elements)
        self.checkForSection(tmp)
        if hasattr(mesh, 'is3D'):
            tmp.is3D = True
        tmp.superelements = dict(getattr(mesh, 'superelements', {}) or {})
        tmp.solutions = mesh.solutions
        tmp.viewScope = getattr(mesh, 'viewScope', {'max': [1., 1., 1.], 'min': [-1., -1., -1.]})
        tmp.viewRadius = getattr(mesh, 'viewRadius', 2.)
        tmp.displayLists = {'solutions': {}}
        tmp.parts = mesh.parts
        return tmp


    def _part_for_geometry(self, mesh, obj):
        for part in (getattr(mesh, 'parts', None) or {}).values():
            if obj in part.faces.values() or obj in part.lines.values() or obj in part.vertices.values():
                return part
        return None

    def _nodes_for_geometry(self, mesh, obj):
        part = self._part_for_geometry(mesh, obj)
        if part is not None and part.node_ids:
            return [mesh.nodes[nid] for nid in part.node_ids if nid in mesh.nodes]
        return list(mesh.nodes.values())

    def _recover_geometry_nodes(self, mesh, obj):
        '''Find mesh nodes on a vertex, line or face when meshing did not record them.'''
        nodes = self._nodes_for_geometry(mesh, obj)
        if not nodes:
            return []
        points = []
        for node in nodes:
            points.append((node.coord[0][0], node.coord[1][0], node.coord[2][0]))
        tol = geometry_pick_tolerance(points)
        if hasattr(obj, 'g_mesh'):
            return nodes_on_face(obj, nodes, tol)
        if hasattr(obj, 'points') and hasattr(obj, 'seeds'):
            return nodes_on_line(obj, nodes, tol)
        if hasattr(obj, 'point'):
            return nodes_on_vertex(obj, nodes, tol)
        return []

    def _nodesetPoints(self, nodeset_id):
        '''Node ids, node objects and xyz rows for one nodeset.'''
        group = self.nodesets.get(nodeset_id)
        mesh = None
        name = self.realMeshName()
        if name in self.meshes:
            mesh = self.meshes[name]
        ids = []
        nodes = []
        xyz = []
        if isinstance(group, dict):
            items = group.items()
        elif group is None:
            items = []
        else:
            items = [(nid, None) for nid in group]
        for nid, member in items:
            nid = int(nid)
            node = member if hasattr(member, 'coord') else None
            if node is None and mesh is not None:
                node = mesh.nodes.get(nid)
            if node is None:
                continue
            ids.append(nid)
            nodes.append(node)
            xyz.append((
                float(node.coord[0][0]),
                float(node.coord[1][0]),
                float(node.coord[2][0]),
            ))
        if not xyz:
            return ids, nodes, np.zeros((0, 3))
        return ids, nodes, np.asarray(xyz, dtype=float)

    def _nodesNearOtherSet(self, src_id, other_id, tolerance):
        '''Nodes of src_id that lie closer than tolerance to any node of other_id.'''
        src_ids, src_nodes, src_xyz = self._nodesetPoints(src_id)
        _other_ids, _other_nodes, other_xyz = self._nodesetPoints(other_id)
        kept = {}
        if len(src_xyz) == 0 or len(other_xyz) == 0 or tolerance <= 0.0:
            return kept
        tree = cKDTree(other_xyz)
        if src_id == other_id:
            if len(src_xyz) < 2:
                return kept
            dist, _idx = tree.query(src_xyz, k=2)
            nearest = dist[:, 1]
        else:
            nearest, _idx = tree.query(src_xyz, k=1)
        for nid, node, dist in zip(src_ids, src_nodes, nearest):
            if float(dist) < float(tolerance):
                kept[nid] = node
        return kept

    def _nodeXYZ(self, node):
        return np.array([
            float(node.coord[0][0]),
            float(node.coord[1][0]),
            float(node.coord[2][0]),
        ], dtype=float)

    def _pairMesh(self):
        name = self.realMeshName()
        if name in self.meshes:
            return self.meshes[name]
        return None

    def _elementCorners(self, elm):
        etype = getattr(elm, 'type', '')
        nodes = list(getattr(elm, 'nodes', []) or [])
        counts = {
            'TET4N': 4, 'TET10N': 4,
            'HEX8N': 8, 'HEX20N': 8,
            'TRI3N': 3, 'TRI6N': 3,
            'QUAD4N': 4, 'QUAD8N': 4,
            'SHELL3N': 3, 'SHELL6N': 3,
            'SHELL4N': 4, 'SHELL8N': 4,
            'ROD2N': 2, 'ROD2N2D': 2,
            'BEAM2N': 2, 'BEAM2N2D': 2,
        }
        n = counts.get(etype, len(nodes))
        return nodes[:n]

    def _edgeLengths(self, pts, edges):
        lengths = []
        for i, j in edges:
            lengths.append(float(np.linalg.norm(pts[i] - pts[j])))
        return lengths

    def _angleDeg(self, a, b, c):
        v1 = a - b
        v2 = c - b
        n1 = np.linalg.norm(v1)
        n2 = np.linalg.norm(v2)
        if n1 <= 0.0 or n2 <= 0.0:
            return 0.0
        cosang = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
        return float(np.degrees(np.arccos(cosang)))

    def _polygonMinAngle(self, pts):
        n = len(pts)
        if n < 3:
            return 0.0
        angles = []
        for i in range(n):
            angles.append(self._angleDeg(pts[(i - 1) % n], pts[i], pts[(i + 1) % n]))
        return min(angles) if angles else 0.0

    def _tetVolume(self, pts):
        return float(np.dot(pts[1] - pts[0], np.cross(pts[2] - pts[0], pts[3] - pts[0])) / 6.0)

    def _tetMinDihedral(self, pts):
        faces = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
        normals = []
        for i, j, k in faces:
            normals.append(np.cross(pts[j] - pts[i], pts[k] - pts[i]))
        # Face pairs that share each edge of a tet.
        shared = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
        angles = []
        for a, b in shared:
            n1 = normals[a]
            n2 = normals[b]
            l1 = np.linalg.norm(n1)
            l2 = np.linalg.norm(n2)
            if l1 <= 0.0 or l2 <= 0.0:
                return 0.0
            cosang = float(np.clip(np.dot(n1, n2) / (l1 * l2), -1.0, 1.0))
            # Interior dihedral is 180 deg minus the angle between outward normals
            # only if both normals point outward. Use the smaller angle between
            # the planes, which is the usual tet quality dihedral.
            ang = float(np.degrees(np.arccos(cosang)))
            angles.append(min(ang, 180.0 - ang))
        return min(angles) if angles else 0.0

    def _sampleJacobians(self, elm):
        '''Return sampled Jacobian/area values used by the solver, if available.'''
        etype = getattr(elm, 'type', '')
        values = []
        try:
            if etype == 'TET4N':
                invdetJ, _B = elm.calcStrainDisplacementMatrix()
                values.append(1.0 / (6.0 * float(invdetJ)) if invdetJ != 0.0 else 0.0)
            elif etype == 'TET10N':
                gauss = getattr(elm, 'gaussPnts', None) or []
                for i in range(max(len(gauss) - 1, 0)):
                    z1, z2, z3, z4 = gauss[i]
                    invdetJ, _B = elm.calcStrainDisplacementMatrix(z1, z2, z3, z4)
                    values.append(1.0 / (6.0 * float(invdetJ)) if invdetJ != 0.0 else 0.0)
            elif etype == 'TRI3N':
                area, _B = elm.calcStrainDisplacementMatrix()
                values.append(float(area))
            elif etype == 'TRI6N':
                for z1, z2, z3 in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0),
                                   (0.5, 0.5, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5)):
                    detJ, _B = elm.calcStrainDisplacementMatrix(z1, z2, z3)
                    values.append(float(detJ))
            elif etype in ('QUAD4N', 'QUAD8N', 'SHELL4N', 'SHELL8N'):
                samples = ((-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0), (0.0, 0.0))
                if etype in ('QUAD4N', 'QUAD8N'):
                    for ksi, eta in samples:
                        detJ, _B = elm.calcStrainDisplacementMatrix(ksi, eta)
                        values.append(float(detJ))
                elif hasattr(elm, 'shapeDerivs'):
                    for ksi, eta in samples:
                        detJ, _N, _dN = elm.shapeDerivs(ksi, eta)
                        values.append(float(detJ))
            elif etype in ('HEX8N', 'HEX20N'):
                for ksi in (-1.0, 1.0):
                    for eta in (-1.0, 1.0):
                        for zeta in (-1.0, 1.0):
                            detJ, _B = elm.calcStrainDisplacementMatrix(zeta, eta, ksi)
                            values.append(float(detJ))
                detJ, _B = elm.calcStrainDisplacementMatrix(0.0, 0.0, 0.0)
                values.append(float(detJ))
            elif etype in ('SHELL3N', 'SHELL6N'):
                pts = [self._nodeXYZ(n) for n in self._elementCorners(elm)]
                if len(pts) >= 3:
                    values.append(0.5 * float(np.linalg.norm(np.cross(pts[1] - pts[0], pts[2] - pts[0]))))
        except Exception:
            values.append(0.0)
        return values

    def elementQuality(self, elm):
        '''
        Typical quality measures for one element.

        status is 'fail' if the element is inverted or degenerate,
        'warn' if it is usable but poorly shaped, otherwise 'ok'.
        '''
        etype = getattr(elm, 'type', '')
        result = {
            'number': int(getattr(elm, 'number', 0)),
            'type': etype,
            'status': 'ok',
            'reasons': [],
            'jacobian': None,
            'aspect': None,
            'min_angle': None,
        }
        if etype in ('MASS1N', 'MASS1N2D'):
            return result

        corners = self._elementCorners(elm)
        if len(corners) < 2:
            result['status'] = 'fail'
            result['reasons'].append('too few nodes')
            return result
        pts = [self._nodeXYZ(n) for n in corners]
        ids = [int(n.number) for n in corners]
        if len(set(ids)) != len(ids):
            result['status'] = 'fail'
            result['reasons'].append('repeated nodes')

        if etype in ('TET4N', 'TET10N'):
            edges = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
        elif etype in ('HEX8N', 'HEX20N'):
            edges = ((0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
                     (0, 4), (1, 5), (2, 6), (3, 7))
        elif etype in ('QUAD4N', 'QUAD8N', 'SHELL4N', 'SHELL8N'):
            edges = ((0, 1), (1, 2), (2, 3), (3, 0))
        elif etype in ('TRI3N', 'TRI6N', 'SHELL3N', 'SHELL6N'):
            edges = ((0, 1), (1, 2), (2, 0))
        else:
            edges = tuple((i, i + 1) for i in range(len(pts) - 1))

        lengths = self._edgeLengths(pts, edges) if len(pts) >= 2 else []
        if lengths:
            min_len = min(lengths)
            max_len = max(lengths)
            result['aspect'] = (max_len / min_len) if min_len > 0.0 else float('inf')
            if min_len <= 1.0e-12:
                result['status'] = 'fail'
                result['reasons'].append('zero-length edge')
            elif result['aspect'] > 10.0 and result['status'] != 'fail':
                result['status'] = 'warn'
                result['reasons'].append('aspect ratio %.3g' % result['aspect'])

        jacobians = self._sampleJacobians(elm)
        if etype in ('TET4N', 'TET10N') and len(pts) == 4:
            vol = self._tetVolume(pts)
            if not jacobians:
                jacobians = [vol]
            result['min_angle'] = self._tetMinDihedral(pts)
        elif etype in ('TRI3N', 'TRI6N', 'QUAD4N', 'QUAD8N', 'SHELL3N', 'SHELL4N', 'SHELL6N', 'SHELL8N'):
            result['min_angle'] = self._polygonMinAngle(pts)

        if jacobians:
            result['jacobian'] = min(jacobians)
            if min(jacobians) <= 0.0:
                result['status'] = 'fail'
                result['reasons'].append('non-positive Jacobian')
            elif max(jacobians) > 0.0:
                scaled = min(jacobians) / max(jacobians)
                if scaled < 0.05 and result['status'] != 'fail':
                    result['status'] = 'warn'
                    result['reasons'].append('Jacobian ratio %.3g' % scaled)

        if result['min_angle'] is not None and result['status'] != 'fail':
            limit = 10.0 if etype in ('TET4N', 'TET10N') else 15.0
            if result['min_angle'] < limit:
                result['status'] = 'warn'
                result['reasons'].append('min angle %.3g deg' % result['min_angle'])
        return result

    def checkElementQuality(self, elements=None, verbose=True, make_sets=True):
        '''
        Check element quality and optionally print a report.

        Failed elements are stored as a new elementset, and their
        nodes are stored as a new nodeset. Returns the failed
        element numbers.
        '''
        mesh = self._pairMesh()
        if mesh is None or not getattr(mesh, 'elements', None):
            if verbose:
                print('\n\tThere is no mesh to check.')
            return []

        if elements is None:
            if self.selected_elements:
                chosen = []
                for eid in self.selected_elements:
                    elm = mesh.elements.get(eid, self.selected_elements[eid])
                    if elm is not None:
                        chosen.append(elm)
            else:
                chosen = [mesh.elements[eid] for eid in sorted(mesh.elements)]
                if verbose:
                    print('\n\tNo elements selected. Checking all %d elements.' % len(chosen))
        else:
            chosen = []
            for item in elements:
                if hasattr(item, 'nodes'):
                    chosen.append(item)
                elif mesh is not None and item in mesh.elements:
                    chosen.append(mesh.elements[item])

        failed = []
        warned = []
        jacobians = []
        aspects = []
        angles = []
        failed_nodes = {}
        failed_elms = {}
        for elm in chosen:
            quality = self.elementQuality(elm)
            if quality['jacobian'] is not None:
                jacobians.append(quality['jacobian'])
            if quality['aspect'] is not None and np.isfinite(quality['aspect']):
                aspects.append(quality['aspect'])
            if quality['min_angle'] is not None:
                angles.append(quality['min_angle'])
            if quality['status'] == 'fail':
                failed.append(quality['number'])
                failed_elms[quality['number']] = elm
                for node in elm.nodes:
                    failed_nodes[int(node.number)] = node
            elif quality['status'] == 'warn':
                warned.append(quality['number'])

        failed = sorted(set(failed))
        warned = sorted(set(warned))
        if verbose:
            print('\n\tCheck Element Quality')
            print('\tChecked %d elements.' % len(chosen))
            print('\tFailed: %d' % len(failed))
            print('\tWarned: %d' % len(warned))
            if jacobians:
                print('\tJacobian/volume/area: min %g, max %g' % (min(jacobians), max(jacobians)))
            if aspects:
                print('\tAspect ratio: min %g, max %g' % (min(aspects), max(aspects)))
            if angles:
                print('\tMinimum angle: min %g deg, max %g deg' % (min(angles), max(angles)))
            if failed:
                print('\tFailed elements: %s' % ', '.join(str(n) for n in failed))
            if warned:
                shown = warned[:20]
                extra = '' if len(warned) <= 20 else ', ...'
                print('\tWarned elements: %s%s' % (', '.join(str(n) for n in shown), extra))
            if make_sets and failed:
                next_es = max(self.elementsets) + 1 if self.elementsets else 1
                next_ns = max(self.nodesets) + 1 if self.nodesets else 1
                self.elementsets[next_es] = dict(failed_elms)
                self.nodesets[next_ns] = dict(failed_nodes)
                print('\tElementset %d created from %d failed elements.' % (next_es, len(failed_elms)))
                print('\tNodeset %d created from nodes of failed elements, %d nodes.' % (
                    next_ns, len(failed_nodes)))
            elif not failed:
                print('\tNo elements failed the quality check.')
        return failed

    def _uniqueNodePairs(self, nodeset1, nodeset2, tolerance):
        '''
        Unique 1-to-1 pairs between two nodesets.

        A node may pair with only one node of the other set.
        Returns (pairs, warnings).
        '''
        ids1, nodes1, xyz1 = self._nodesetPoints(nodeset1)
        ids2, nodes2, xyz2 = self._nodesetPoints(nodeset2)
        warnings = []
        pairs = []
        if len(xyz1) == 0 or len(xyz2) == 0:
            return pairs, warnings
        tree1 = cKDTree(xyz1)
        tree2 = cKDTree(xyz2)
        near1 = []
        near2 = []
        for i, p in enumerate(xyz1):
            hits = []
            for j in tree2.query_ball_point(p, r=float(tolerance)):
                if float(np.linalg.norm(xyz2[j] - p)) < float(tolerance):
                    hits.append(j)
            near1.append(hits)
            if len(hits) > 1:
                warnings.append(
                    'Node %d in nodeset %d is within tolerance of nodes %s in nodeset %d. '
                    'A node can only be paired with one other node.' % (
                        ids1[i], nodeset1, ', '.join(str(ids2[j]) for j in hits), nodeset2))
        for j, p in enumerate(xyz2):
            hits = []
            for i in tree1.query_ball_point(p, r=float(tolerance)):
                if float(np.linalg.norm(xyz1[i] - p)) < float(tolerance):
                    hits.append(i)
            near2.append(hits)
            if len(hits) > 1:
                warnings.append(
                    'Node %d in nodeset %d is within tolerance of nodes %s in nodeset %d. '
                    'A node can only be paired with one other node.' % (
                        ids2[j], nodeset2, ', '.join(str(ids1[i]) for i in hits), nodeset1))
        if warnings:
            return pairs, warnings
        used2 = set()
        for i, hits in enumerate(near1):
            if len(hits) != 1:
                continue
            j = hits[0]
            if len(near2[j]) != 1 or near2[j][0] != i:
                warnings.append(
                    'Node %d in nodeset %d and node %d in nodeset %d are not a unique pair.' % (
                        ids1[i], nodeset1, ids2[j], nodeset2))
                continue
            if j in used2:
                continue
            used2.add(j)
            pairs.append((ids1[i], nodes1[i], ids2[j], nodes2[j]))
        return pairs, warnings

    def _setNodeXYZ(self, mesh, nid, xyz):
        node = None
        if mesh is not None:
            node = mesh.nodes.get(int(nid))
        if node is None:
            return
        node.coord[0][0] = float(xyz[0])
        node.coord[1][0] = float(xyz[1])
        node.coord[2][0] = float(xyz[2])

    def _rebuildMovedMesh(self, mesh):
        if mesh is None:
            return
        self.updateMeshViewBounds(mesh)
        self.buildDisplayList(mesh)
        if getattr(self, 'gui', None) is not None and getattr(self.gui, 'viewer', None) is not None:
            self.gui.viewer.update()

    def alignPairedNodes(self, nodeset1, nodeset2, tolerance):
        '''
        Move uniquely paired nodes to the midpoint of their
        original coordinates. Restores the mesh if connected
        elements fail the quality check.
        '''
        info = {
            'aligned': False,
            'moved_pairs': 0,
            'warnings': [],
            'failed_elements': [],
            'quality_failed': False,
        }
        if nodeset1 == nodeset2:
            info['warnings'].append('Mesh alignment needs two different nodesets.')
            return info
        mesh = self._pairMesh()
        if mesh is None or not getattr(mesh, 'nodes', None):
            info['warnings'].append('There is no mesh to adjust.')
            return info
        pairs, warnings = self._uniqueNodePairs(nodeset1, nodeset2, tolerance)
        if warnings:
            info['warnings'].extend(warnings)
            info['warnings'].append('Mesh was not adjusted because node pairing is not unique.')
            return info
        if not pairs:
            info['warnings'].append('No unique node pairs were found within the tolerance.')
            return info

        saved = {}
        moved = set()
        for nid1, _n1, nid2, _n2 in pairs:
            node1 = mesh.nodes.get(int(nid1))
            node2 = mesh.nodes.get(int(nid2))
            if node1 is None or node2 is None:
                continue
            p1 = self._nodeXYZ(node1)
            p2 = self._nodeXYZ(node2)
            if int(nid1) not in saved:
                saved[int(nid1)] = p1.copy()
            if int(nid2) not in saved:
                saved[int(nid2)] = p2.copy()
            mid = 0.5 * (p1 + p2)
            self._setNodeXYZ(mesh, nid1, mid)
            self._setNodeXYZ(mesh, nid2, mid)
            moved.add(int(nid1))
            moved.add(int(nid2))
        info['moved_pairs'] = len(pairs)
        if not moved:
            info['warnings'].append('Paired nodes were not found in the current mesh.')
            return info

        affected = []
        for elm in mesh.elements.values():
            if any(int(node.number) in moved for node in elm.nodes):
                affected.append(elm)
        failed = self.checkElementQuality(affected, verbose=False, make_sets=False)
        if failed:
            for nid, xyz in saved.items():
                self._setNodeXYZ(mesh, nid, xyz)
            self._rebuildMovedMesh(mesh)
            info['quality_failed'] = True
            info['failed_elements'] = failed
            return info

        self._rebuildMovedMesh(mesh)
        info['aligned'] = True
        return info

    def pairNodesets(self, nodeset1, nodeset2, tolerance, align=False):
        '''
        Build two new nodesets from nodeset1 and nodeset2.

        Each new set keeps only the nodes that lie closer than
        tolerance to at least one node of the other original set.
        If align is true, uniquely paired nodes are moved to
        their midpoint when the surrounding elements stay valid.
        Returns a result dict with the new nodeset ids.
        '''
        kept1 = self._nodesNearOtherSet(nodeset1, nodeset2, tolerance)
        kept2 = self._nodesNearOtherSet(nodeset2, nodeset1, tolerance)
        next_id = max(self.nodesets) + 1 if self.nodesets else 1
        new_id1 = next_id
        new_id2 = next_id + 1
        self.nodesets[new_id1] = kept1
        self.nodesets[new_id2] = kept2
        result = {
            'new_id1': new_id1,
            'new_id2': new_id2,
            'aligned': False,
            'moved_pairs': 0,
            'warnings': [],
            'failed_elements': [],
            'quality_failed': False,
        }
        if align:
            aligned = self.alignPairedNodes(nodeset1, nodeset2, tolerance)
            result.update(aligned)
        return result

    def geometryNodesetMembers(self, mesh, entities):
        '''Mesh nodes recorded on the selected vertices, lines or faces.'''
        found = {}
        if mesh is None:
            return found
        for obj in entities:
            recorded = []
            for nid in getattr(obj, 'node_ids', None) or []:
                node = mesh.nodes.get(int(nid))
                if node is not None:
                    recorded.append(node)
            if not recorded:
                recorded = self._recover_geometry_nodes(mesh, obj)
                if recorded:
                    obj.node_ids = {int(node.number) for node in recorded}
            for node in recorded:
                found[int(node.number)] = node
        return found


    def updateMeshViewBounds(self, mesh):
        if not mesh.nodes:
            return
        xs = [mesh.nodes[i].coord[0][0] for i in mesh.nodes]
        ys = [mesh.nodes[i].coord[1][0] for i in mesh.nodes]
        zs = [mesh.nodes[i].coord[2][0] for i in mesh.nodes]
        mesh.viewScope = {'max': [max(xs), max(ys), max(zs)], 'min': [min(xs), min(ys), min(zs)]}
        dx = mesh.viewScope['max'][0] - mesh.viewScope['min'][0]
        dy = mesh.viewScope['max'][1] - mesh.viewScope['min'][1]
        dz = mesh.viewScope['max'][2] - mesh.viewScope['min'][2]
        mesh.viewRadius = 1.25 * max(dx, dy, dz, 1e-6) / 2.


    def importGeometry(self,filename):
        '''
    Imports geometry from step file and
    generates a displaylist to be shown
    in the viewer.
    '''
        self.linesSelected = False
        self.selected_lines.clear()
        self.facesSelected = False
        self.selected_faces.clear()
        self.volumesSelected = False
        self.selected_volumes.clear()
        not_with_path = True
        for i in range(len(filename)):
            if filename[-i-1] == '/' or filename[-i-1] == '\\':
                shortname = filename[-i:]
                not_with_path = False
                break
        if not_with_path:
            shortname = filename
        if '.step' in shortname:
            shortname = shortname[:-5]
        else:
            shortname = shortname[:-4]

        self.geometry[shortname] = {'name': shortname}
        geom = self.geometry[shortname]

        # Initialize dictionaries to store data
        geom['ADVANCED_BREP_SHAPE_REPRESENTATION'] = {}
        geom['AXIS2_PLACEMENT_2D'] = {}
        geom['AXIS2_PLACEMENT_3D'] = {}
        geom['CARTESIAN_POINT'] = {}
        geom['DIRECTION'] = {}
        geom['MANIFOLD_SOLID_BREP'] = {}
        geom['CLOSED_SHELL'] = {}
        geom['ADVANCED_FACE'] = {}
        geom['FACE_BOUND'] = {}
        geom['EDGE_LOOP'] = {}
        geom['ORIENTED_EDGE'] = {}
        geom['EDGE_CURVE'] = {}
        geom['VERTEX_POINT'] = {}
        geom['SURFACE_CURVE'] = {}
        geom['SEAM_CURVE'] = {}
        geom['LINE'] = {}
        geom['PCURVE'] = {}
        geom['CIRCLE'] = {}
        geom['PLANE'] = {}

        # Open the STEP file
        with open(filename, 'r') as f:
            readData = False
            delimiters = " ", "(", ",", ")"
            regex_pattern = '|'.join(map(re.escape, delimiters))
            # Read through the file line by line
            for line in f:
                if not readData:
                    if line[:4] == 'DATA':
                        readData = True
                else:
                    if line[:6] == 'ENDSEC':
                        break
                    # Split the line into a list of fields
                    fields = re.split(regex_pattern,line)
                    print(fields)
                    if '#' not in fields[0]:
                        # add to last entry
                        pass
                    
                    elif 'ADVANCED_BREP_SHAPE_REPRESENTATION' == fields[2]:
                        absr_id = int(fields[0][1:])
                        axis_id = int(fields[5][1:])
                        manifold_id = int(fields[6][1:])
                        geom['ADVANCED_BREP_SHAPE_REPRESENTATION'][absr_id] = (axis_id, manifold_id)

                    elif 'AXIS2_PLACEMENT_2D' == fields[2]:
                        axis_id = int(fields[0][1:])
                        origin = int(fields[4][1:])
                        direction1 = int(fields[5][1:])
                        geom['AXIS2_PLACEMENT_2D'][axis_id] = (origin, direction1)

                    elif 'AXIS2_PLACEMENT_3D' == fields[2]:
                        axis_id = int(fields[0][1:])
                        origin = int(fields[4][1:])
                        direction1 = int(fields[5][1:])
                        direction2 = int(fields[6][1:])
                        geom['AXIS2_PLACEMENT_3D'][axis_id] = (origin, direction1, direction2)

                    elif 'CARTESIAN_POINT' == fields[2]:
                        point_id = int(fields[0][1:])
                        x = float(fields[5])
                        y = float(fields[6])
                        if fields[7] != '':
                            z = float(fields[7])
                            geom['CARTESIAN_POINT'][point_id] = (x, y, z)
                        else:
                            geom['CARTESIAN_POINT'][point_id] = (x, y)
        
                    elif 'DIRECTION' == fields[2]:
                        direction_id = int(fields[0][1:])
                        x = float(fields[5])
                        y = float(fields[6])
                        if fields[7] != '':
                            z = float(fields[7])
                            geom['DIRECTION'][direction_id] = (x, y, z)
                        else:
                            geom['DIRECTION'][direction_id] = (x, y)

                    elif 'VERTEX_POINT' == fields[2]:
                        vertex_id = int(fields[0][1:])
                        cartesian_id = int(fields[4][1:])
                        geom['VERTEX_POINT'][vertex_id] = cartesian_id
        
                    elif 'ADVANCED_FACE' == fields[2]:
                        face_id = int(fields[0][1:])
                        boundary_ids = []
                        for i in range(len(fields)-3):
                            if fields[i+3][1:].isdigit():
                                boundary_ids.append(int(fields[i+3][1:]))
                        geom['ADVANCED_FACE'][face_id] = tuple(boundary_ids)
        
                    elif 'FACE_BOUND' == fields[2]:
                        boundary_id = int(fields[0][1:])
                        edge_id = int(fields[4][1:])
                        geom['FACE_BOUND'][boundary_id] = (edge_id)
        
                    elif 'EDGE_LOOP' == fields[2]:
                        edge_id = int(fields[0][1:])
                        orient_ids = []
                        for i in range(len(fields)-3):
                            if fields[i+3][1:].isdigit():
                                orient_ids.append(int(fields[i+3][1:]))
                        geom['EDGE_LOOP'][edge_id] = tuple(orient_ids)
        
                    elif 'ORIENTED_EDGE' == fields[2]:
                        orient_id = int(fields[0][1:])
                        edge_curve_id = int(fields[6][1:])
                        geom['ORIENTED_EDGE'][orient_id] = (edge_curve_id)
        
                    elif 'EDGE_CURVE' == fields[2]:
                        edge_id = int(fields[0][1:])
                        vertex1_id = int(fields[4][1:])
                        vertex2_id = int(fields[5][1:])
                        s_curve_id = int(fields[6][1:])
                        geom['EDGE_CURVE'][edge_id] = (vertex1_id, vertex2_id, s_curve_id)
        
                    elif 'SURFACE_CURVE' == fields[2]:
                        curve_id = int(fields[0][1:])
                        geometry_id = int(fields[4][1:])
                        pcurve1_id = int(fields[6][1:])
                        if fields[7] != '':
                            pcurve2_id = int(fields[7][1:])
                        else:
                            pcurve2_id = 0
                        geom['SURFACE_CURVE'][curve_id] = (geometry_id, pcurve1_id, pcurve2_id)
        
                    elif 'SEAM_CURVE' == fields[2]:
                        curve_id = int(fields[0][1:])
                        geometry_id = int(fields[4][1:])
                        pcurve1_id = int(fields[6][1:])
                        pcurve2_id = int(fields[7][1:])
                        geom['SEAM_CURVE'][curve_id] = (geometry_id, pcurve1_id, pcurve2_id)
        
                    elif 'CIRCLE' == fields[2]:
                        circle_id = int(fields[0][1:])
                        axis_id = int(fields[4][1:])
                        radius = float(fields[5])
                        geom['CIRCLE'][circle_id] = (axis_id, radius)
        
                    # Read line data
                    elif 'LINE' == fields[2]:
                        line_id = int(fields[0][1:])
                        cartesian_id = int(fields[4][1:])
                        vector_id = int(fields[5][1:])
                        geom['LINE'][line_id] = (cartesian_id, vector_id)
                    
                    else:
                        pass

#		print('ADVANCED_FACE:', geom['ADVANCED_FACE'])
#		print('FACE_BOUND:', geom['FACE_BOUND'])
#		print('ORIENTED_EDGE:', geom['ORIENTED_EDGE'])
#		print('EDGE_LOOP:', geom['EDGE_LOOP'])
#		print('EDGE_CURVE:', geom['EDGE_CURVE'])
#		print('SURFACE_CURVE:', geom['SURFACE_CURVE'])
#		print('LINE:', geom['LINE'])

        n_circles = 0

        # Draw up the points, lines and faces
        geom['displayLists'] = {'nodes': 	 glGenLists(1),
                                'wireframe': glGenLists(1),
                                'shaded':	 glGenLists(1)}
        geom['lines'] = {}
        geom['faces'] = {}
        geom['volume'] = {}
        geom['mesh_size'] = None
        
        nodes = {}
        elements = {}
        self.meshes[shortname] = Mesh(nodes,elements)
        mesh = self.meshes[shortname]
        geom['mesh'] = mesh
        geom['mesh_name'] = shortname


        for face in geom['ADVANCED_FACE']:
            geom['faces'][face] = {}
            geom['faces'][face]['edges'] = {}
            face_bounds = geom['ADVANCED_FACE'][face][:-1]
            for bound in face_bounds:
                edge = geom['FACE_BOUND'][bound]
                geom['faces'][face]['edges'][edge] = {}
                geom['faces'][face]['edges'][edge]['lines'] = []
                for line in geom['EDGE_LOOP'][geom['FACE_BOUND'][bound]]:
                    if geom['EDGE_CURVE'][geom['ORIENTED_EDGE'][line]][2] in geom['SURFACE_CURVE']:
                        geom['faces'][face]['edges'][edge]['lines'].append(geom['SURFACE_CURVE'][geom['EDGE_CURVE'][geom['ORIENTED_EDGE'][line]][2]][0])
                    elif geom['EDGE_CURVE'][geom['ORIENTED_EDGE'][line]][2] in geom['SEAM_CURVE']:
                        geom['faces'][face]['edges'][edge]['lines'].append(geom['SEAM_CURVE'][geom['EDGE_CURVE'][geom['ORIENTED_EDGE'][line]][2]][0])
                    else:
                        pass
            
#		print('faces:')
#		for face in geom['faces']:
#			print('\n\n', face, '\n - edges:', end='')
#			for edge in geom['faces'][face]['edges']:
#				print('\n\t', edge, '- lines: ', end='')
#				for line in geom['faces'][face]['edges'][edge]['lines']:
#					print(line, end=' ')
        

        # wireframe mode, original model, lines only
        glNewList(geom['displayLists']['wireframe'], GL_COMPILE)

        glLineWidth(3.0)
        for i in geom['EDGE_CURVE']:
            # draw straight lines
            if geom['EDGE_CURVE'][i][2] in geom['SURFACE_CURVE']:
                primitive = geom['SURFACE_CURVE'][geom['EDGE_CURVE'][i][2]][0]
            elif geom['EDGE_CURVE'][i][2] in geom['SEAM_CURVE']:
                primitive = geom['SEAM_CURVE'][geom['EDGE_CURVE'][i][2]][0]
            else:
                primitive = 0
            if primitive in geom['LINE']:
                geom['lines'][primitive] = {}
                geom['lines'][primitive]['points'] = []
                geom['lines'][primitive]['n_seed'] = 0
                geom['lines'][primitive]['seeds'] = []
                glBegin(GL_LINES)
                glColor3f(0.05, 0.1, 0.05)
                coord1 = geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][geom['EDGE_CURVE'][i][0]]]
                geom['lines'][primitive]['points'].append(coord1)
                glVertex3f(coord1[0],coord1[1],coord1[2])
                coord2 = geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][geom['EDGE_CURVE'][i][1]]]
                geom['lines'][primitive]['points'].append(coord2)
                glVertex3f(coord2[0],coord2[1],coord2[2])
                glEnd()
                geom['lines'][primitive]['length'] = np.sqrt((coord2[0]-coord1[0])**2 + \
                                                             (coord2[1]-coord1[1])**2 + \
                                                             (coord2[2]-coord1[2])**2)
                geom['lines'][primitive]['seeds'].append(geom['lines'][primitive]['points'][0])
                geom['lines'][primitive]['seeds'].append(geom['lines'][primitive]['points'][-1])

            # draw circles
            elif primitive in geom['CIRCLE']:
                geom['lines'][primitive] = {}
                geom['lines'][primitive]['points'] = []
                geom['lines'][primitive]['n_seed'] = 0
                geom['lines'][primitive]['seeds'] = []
                if geom['CIRCLE'][primitive][0] in geom['AXIS2_PLACEMENT_3D']:
                    radi = geom['CIRCLE'][primitive][1]
                    geom['lines'][primitive]['radius'] = radi
                    orig = geom['CARTESIAN_POINT'][geom['AXIS2_PLACEMENT_3D'][geom['CIRCLE'][primitive][0]][0]]
                    geom['lines'][primitive]['center'] = orig
                    zvec = geom['DIRECTION'][geom['AXIS2_PLACEMENT_3D'][geom['CIRCLE'][primitive][0]][1]]
                    xvec = geom['DIRECTION'][geom['AXIS2_PLACEMENT_3D'][geom['CIRCLE'][primitive][0]][2]]
                    yvec = np.cross(zvec,xvec)
                    geom['lines'][primitive]['x_vect'] = xvec
                    geom['lines'][primitive]['y_vect'] = yvec
                    pnts = 36
                    pnt1 = geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][geom['EDGE_CURVE'][i][0]]]
                    pnt2 = geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][geom['EDGE_CURVE'][i][1]]]
                    n_circles += 1
                    vrts = []
                    if pnt1 == pnt2:
                        geom['lines'][primitive]['length'] = 2*np.pi*radi
                        for v in range(pnts):
                            d = pnts/(v+1)
                            vc = np.cos(2*np.pi/d)
                            vs = np.sin(2*np.pi/d)
                            vrts.append((orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                                         orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                                         orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi))
                        geom['lines'][primitive]['angle1'] = 0
                        geom['lines'][primitive]['angle2'] = 2*np.pi
                        geom['lines'][primitive]['d_angle'] = 2*np.pi
                        for v in range(pnts):
                            glBegin(GL_LINES)
                            glColor3f(0.05, 0.1, 0.05)
                            coord1 = vrts[v-1]
                            geom['lines'][primitive]['points'].append(coord1)
                            glVertex3f(coord1[0],coord1[1],coord1[2])
                            coord2 = vrts[v]
                            geom['lines'][primitive]['points'].append(coord2)
                            glVertex3f(coord2[0],coord2[1],coord2[2])
                            glEnd()
                    else:
                        print()
                        print('line:', primitive)
#						print('xvec:', xvec)
#						print('yvec:', yvec)
#						print('zvec:', zvec)
#						print('yvec X zvec:', np.cross(yvec,zvec))
#						print('zvec X yvec:', np.cross(zvec,yvec))
                        # calculate angles
                        pnt0 = (orig[0]+xvec[0]*radi, orig[1]+xvec[1]*radi, orig[2]+xvec[2]*radi)
                        v0 = [pnt0[0]-orig[0],pnt0[1]-orig[1],pnt0[2]-orig[2]]
                        v0 = v0 / np.linalg.norm(v0)
#						print('v0:', v0)
                        v1 = [pnt1[0]-orig[0],pnt1[1]-orig[1],pnt1[2]-orig[2]]
                        v1 = v1 / np.linalg.norm(v1)
#						print('v1:', v1)
                        v2 = [pnt2[0]-orig[0],pnt2[1]-orig[1],pnt2[2]-orig[2]]
                        v2 = v2 / np.linalg.norm(v2)
#						print('v2:', v2)
                        dot_product1 = np.dot(v0,v1)
#						print('dot_product1:', dot_product1)
                        dot_product1 = np.clip(dot_product1,-1,1)
#						print('dot_product1:', dot_product1)
                        ang1 = np.arccos(dot_product1)
                        dot_product2 = np.dot(v0,v2)
#						print('dot_product2:', dot_product2)
                        dot_product2 = np.clip(dot_product2,-1,1)
#						print('dot_product2:', dot_product2)
                        ang2 = np.arccos(dot_product2)

                        print()
                        print('v0:', v0)
                        print('v1:', v1)
                        print('v2:', v2)
                        print()
                        print('v0 X yvec:', np.cross(v0,yvec))
                        print('v0 X v1:', np.cross(v0,v1))
                        print('v0 X v2:', np.cross(v0,v2))
                        print()
                        
                        # check if angles are larger than 180 degrees
                        v0_test = np.cross(v0,yvec)/np.linalg.norm(np.cross(v0,yvec))
                        print('v0_test:', v0_test)
                        print()
                        print('v0==v1:', v0==v1)
                        if not np.all(np.cross(v0,v1) == 0):
                            v1_test = np.cross(v0,v1)/np.linalg.norm(np.cross(v0,v1))
                        else:
                            v1_test = v0_test
                        print('v1_test:', v1_test)
                        print()
                        print('v0==v2:', v0==v2)
                        if not np.all(np.cross(v0,v2) == 0):
                            v2_test = np.cross(v0,v2)/np.linalg.norm(np.cross(v0,v2))
                        else:
                            v2_test = v0_test
                        print('v2_test:', v2_test)

                        check1 = (v0_test == v1_test)
                        print('check1:', check1)
                        if not np.all(check1 == True):
                            ang1 = 2*np.pi-ang1
                            
                        check2 = (v0_test == v2_test)
                        print('check2:', check2)
                        if not np.all(check2 == True):
                            ang2 = 2*np.pi-ang2
                                

                        d_ang = ang2-ang1
                        if ang1 > ang2:
                            d_ang = (2*np.pi-ang1)+ang2
                        geom['lines'][primitive]['length'] = abs(d_ang)*radi
                        geom['lines'][primitive]['angle1'] = ang1
                        geom['lines'][primitive]['angle2'] = ang2
                        geom['lines'][primitive]['d_angle'] = d_ang
                        pnts = abs(floor((18/(np.pi))*d_ang))
                        if pnts == 0:
                            pnts = 2
                        print('pnts:', pnts)
                        print('radius:', radi)
                        print('length:', geom['lines'][primitive]['length'])
                        print('ang1:', ang1)
                        print('ang2:', ang2)
                        vc = np.cos(ang1)
                        vs = np.sin(ang1)
                        vrts.append((orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                                     orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                                     orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi))
                        for v in range(pnts):
                            d = pnts/(v+1)
                            vc = np.cos(ang1 + (d_ang)/d)
                            vs = np.sin(ang1 + (d_ang)/d)
                            if v == pnts-1:
                                vc = np.cos(ang2)
                                vs = np.sin(ang2)
                            vrts.append((orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                                         orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                                         orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi))
                        for v in range(pnts):
                            glBegin(GL_LINES)
                            glColor3f(0.05, 0.1, 0.05)
                            coord1 = vrts[v]
                            geom['lines'][primitive]['points'].append(coord1)
                            glVertex3f(coord1[0],coord1[1],coord1[2])
                            coord2 = vrts[v+1]
                            geom['lines'][primitive]['points'].append(coord2)
                            glVertex3f(coord2[0],coord2[1],coord2[2])
                            glEnd()
                    geom['lines'][primitive]['seeds'].append(geom['lines'][primitive]['points'][0])
                    geom['lines'][primitive]['seeds'].append(geom['lines'][primitive]['points'][-1])


            else:
                geom['lines'][primitive] = {}
                geom['lines'][primitive]['points'] = []
                geom['lines'][primitive]['n_seed'] = 0
                geom['lines'][primitive]['seeds'] = []
                glBegin(GL_LINES)
                glColor3f(0.05, 0.1, 0.05)
                coord1 = geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][geom['EDGE_CURVE'][i][0]]]
                geom['lines'][primitive]['points'].append(coord1)
                glVertex3f(coord1[0],coord1[1],coord1[2])
                coord2 = geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][geom['EDGE_CURVE'][i][1]]]
                geom['lines'][primitive]['points'].append(coord2)
                glVertex3f(coord2[0],coord2[1],coord2[2])
                glEnd()
                geom['lines'][primitive]['length'] = np.sqrt((coord2[0]-coord1[0])**2 + \
                                                             (coord2[1]-coord1[1])**2 + \
                                                             (coord2[2]-coord1[2])**2)
                geom['lines'][primitive]['seeds'].append(geom['lines'][primitive]['points'][0])
                geom['lines'][primitive]['seeds'].append(geom['lines'][primitive]['points'][-1])

        glEndList()

        # seeds
        glNewList(geom['displayLists']['nodes'], GL_COMPILE)

        glPointSize(8.0)
        glBegin(GL_POINTS)
        glColor3f(0.4, 0.65, 0.4)
        for i in geom['VERTEX_POINT']:
            coord = geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][i]]
            glVertex3f(coord[0],coord[1],coord[2])
        glEnd()
        glEndList()

        vpts = []
        for i in geom['VERTEX_POINT']:
            vpts.append(i)


        glNewList(geom['displayLists']['shaded'], GL_COMPILE)

        for face in geom['faces']:
            for edge in geom['faces'][face]['edges']:
                facepoints = []
                if len(geom['faces'][face]['edges'][edge]['lines']) == 1:
                    for line in geom['faces'][face]['edges'][edge]['lines']:
                        for p in geom['lines'][line]['points']:
                            facepoints.append(p)
                else:
                    for line in geom['faces'][face]['edges'][edge]['lines']:
                        for p in geom['lines'][line]['points']:
                            facepoints.append(p)
                            break

                glBegin(GL_TRIANGLES)
                glColor3f(0.32, 0.43, 0.49)
                p0 = facepoints[0]
                p1 = facepoints[1]
                p2 = facepoints[2]
                emitFlatNormal(p0, p1, p2)
                glVertex3f(p0[0], p0[1], p0[2])
                glVertex3f(p1[0], p1[1], p1[2])
                glVertex3f(p2[0], p2[1], p2[2])
                glEnd()
                
        glEndList()


        x_max = max(geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][i]][0] for i in geom['VERTEX_POINT'] )
        x_min = min(geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][i]][0] for i in geom['VERTEX_POINT'] )
        y_max = max(geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][i]][1] for i in geom['VERTEX_POINT'] )
        y_min = min(geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][i]][1] for i in geom['VERTEX_POINT'] )
        z_max = max(geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][i]][2] for i in geom['VERTEX_POINT'] )
        z_min = min(geom['CARTESIAN_POINT'][geom['VERTEX_POINT'][i]][2] for i in geom['VERTEX_POINT'] )
        geom['viewScope'] = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
        mesh.viewScope = geom['viewScope']
        geom['viewRadius'] = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
        mesh.viewRadius = geom['viewRadius']
        mesh.displayLists = {'nodes': 		None,
                             'wireframe': 	None,
                             'shaded':		None}

        self.gui.new_geometry_view = {'Geometry': shortname}
        self.gui.viewer.update()


    def seedLine(self,line_num,weight=None):
        '''
    Calculate the coordinates of the
    mesh seeds on the specified line.
    '''
        geom = self.geometry[self.gui.viewer.currentGeometry]
#		geom['lines'][line_num]['seeds'].clear()

        length = geom['lines'][line_num]['length']
        points = geom['lines'][line_num]['points']
        n_seed = geom['lines'][line_num]['n_seed']
        seeds  = geom['lines'][line_num]['seeds']

        seeds.clear()
        if n_seed <= 2:
            seeds.append(points[0])
            seeds.append(points[-1])
            geom['lines'][line_num]['n_seed'] = 2
        else:
            if len(points) == 2:
                if weight == None:
                    seeds.append(points[0])
                    n_split = n_seed-1
                    for i in range(n_seed-2):
                        seeds.append((points[0][0]+(i+1)*(points[1][0]-points[0][0])/n_split,
                                      points[0][1]+(i+1)*(points[1][1]-points[0][1])/n_split,
                                      points[0][2]+(i+1)*(points[1][2]-points[0][2])/n_split))
                    seeds.append(points[-1])
                else:
                    flip = False
                    if weight < 0:
                        weight = abs(weight)
                        flip = True
                    n_splits = [(x**weight)*(1/(n_seed**weight)) for x in range(n_seed)]
                    if flip:
                        n_splits = [1-x for x in n_splits]
                    seeds.append(points[0])
                    for i in range(n_seed-2):
                        seeds.append((points[0][0]+(points[1][0]-points[0][0])*n_splits[i+1],
                                      points[0][1]+(points[1][1]-points[0][1])*n_splits[i+1],
                                      points[0][2]+(points[1][2]-points[0][2])*n_splits[i+1]))
                    seeds.append(points[-1])
            else:
                print('length:', length)
                print('n_seed:', n_seed)

                orig = geom['lines'][line_num]['center']
                xvec = geom['lines'][line_num]['x_vect']
                yvec = geom['lines'][line_num]['y_vect']
                radi = geom['lines'][line_num]['radius']
                ang1 = geom['lines'][line_num]['angle1']
                ang2 = geom['lines'][line_num]['angle2']
                d_ang = geom['lines'][line_num]['d_angle']
                vc = np.cos(ang1)
                vs = np.sin(ang1)
                seeds.append((orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                              orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                              orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi))
                if d_ang == 2*np.pi:
                    for v in range(n_seed-1):
                        d = n_seed/(v+1)
                        vc = np.cos(ang1 + (d_ang)/d)
                        vs = np.sin(ang1 + (d_ang)/d)
                        if v == n_seed-1:
                            vc = np.cos(ang2)
                            vs = np.sin(ang2)
                        seeds.append((orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                                      orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                                      orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi))
                else:
                    for v in range(n_seed-2):
                        d = (n_seed-1)/(v+1)
                        vc = np.cos(ang1 + (d_ang)/d)
                        vs = np.sin(ang1 + (d_ang)/d)
                        if v == n_seed-1:
                            vc = np.cos(ang2)
                            vs = np.sin(ang2)
                        seeds.append((orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                                      orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                                      orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi))

#				for i in range(n_seed-2):
#					if n_points%(n_seed-1) == 0:
#						p1 = int((i+1)*n_points/(n_seed-1))
#						p2 = 0
#						seeds.append(points[p1])
#						print('seed at point', p1)
#					else:
#						p1 = floor((i+1)*n_points/(n_seed-1))
#						p2 = ceil((i+1)*n_points/(n_seed-1))
#						if p1 == p2:
#							seeds.append(points[p1])
#							print('seed at point', p1)
#						else:
#							print('seed between points:', p1, p2)
#							seeds.append((points[p1][0]+(i+1)*(points[p2][0]-points[p1][0])/2,
#										  points[p1][1]+(i+1)*(points[p2][1]-points[p1][1])/2,
#										  points[p1][2]+(i+1)*(points[p2][2]-points[p1][2])/2))
            print('seeds:', seeds)

        geom['displayLists']['nodes'] = glGenLists(1)
        glNewList(geom['displayLists']['nodes'], GL_COMPILE)

        glPointSize(8.0)
        glBegin(GL_POINTS)
        glColor3f(0.4, 0.65, 0.4)
        for line in geom['lines']:
            for i in range(len(geom['lines'][line]['seeds'])):
                coord = geom['lines'][line]['seeds'][i]
                glVertex3f(coord[0],coord[1],coord[2])
        glEnd()
        glEndList()
        self.gui.viewer.currentDisplayList['displaylist']['nodes'] = geom['displayLists']['nodes']
        self.gui.viewer.update()


    def meshFaces(self):
        '''
    Mesh currently selected faces with 
    a triangular 2D mesh.
    '''
        geom = self.geometry[self.gui.viewer.currentGeometry]
        mesh = geom['mesh']
        if len(geom['lines']) != len(self.selected_lines):
            print('\n\tYou must select the face you want to mesh.')
            print('\n\n\tMeshing faces is only for 2D geometry at this point.')
            print('\tTo mesh 3D geometry use the "Mesh Geometry" functionality.')
        else:
            # generate sample points that will be used
            # as input for Delaunay triangulation			
            all_seeds = []
            for line in geom['lines']:
                all_seeds += geom['lines'][line]['seeds']
            all_seeds = np.array(all_seeds)
            all_seeds = np.unique(all_seeds, axis=0)
            all_seeds = self.remove_duplicate_points(all_seeds[:,:2])
            outside_point = np.array([np.min(all_seeds, axis=None)-1,np.min(all_seeds, axis=None)-1])
            outside_point[0] -= np.pi

            poisson_sample_points = self.poisson_disk_sampling(all_seeds, outside_point, geom, geom['mesh_size'])
            all_points_poisson = np.array(poisson_sample_points.tolist()+all_seeds.tolist())
            all_points_poisson = np.unique(all_points_poisson, axis=0)

            tri = Delaunay(all_points_poisson, qhull_options='Qt QJ')
            all_triangles = self.keep_internal_triangles(geom, outside_point, all_points_poisson, all_seeds, tri.simplices)

            print('\n\tClearing all existing nodes and elements from geometry')
            print('\tand generating a new mesh...', end=' ')
            mesh.nodes.clear()
            mesh.elements.clear()
            deletable_nodes = [x+1 for x in range(len(all_points_poisson))]
            for n in range(len(all_points_poisson)):
                mesh.nodes[n+1] = Node(n+1,all_points_poisson[n][0],all_points_poisson[n][1])
            elem = 1
            for t in range(len(all_triangles)):
                if all_triangles[t][0]+1 in deletable_nodes:
                    deletable_nodes.pop(deletable_nodes.index(all_triangles[t][0]+1))
                if all_triangles[t][1]+1 in deletable_nodes:
                    deletable_nodes.pop(deletable_nodes.index(all_triangles[t][1]+1))
                if all_triangles[t][2]+1 in deletable_nodes:
                    deletable_nodes.pop(deletable_nodes.index(all_triangles[t][2]+1))
                mesh.elements[elem] = Element(elem,None,[mesh.nodes[all_triangles[t][0]+1],
                                                         mesh.nodes[all_triangles[t][1]+1],
                                                         mesh.nodes[all_triangles[t][2]+1]])
                mesh.elements[elem].type = 'TRI3N'
                elem += 1
            for node in deletable_nodes:
                del mesh.nodes[node]
            mesh.nodesets = {}
            mesh.elementsets = {}
            mesh.materials = {}
            mesh.solutions = {}
            mesh.displayLists = {'solutions': {}}
            x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
            x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
            y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
            y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
            z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
            z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
            mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
            mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
            mesh.sections_applied = False
            self.checkForSection(mesh)
            self.buildDisplayList(mesh)
            self.gui.new_mesh_view = {'Mesh': geom['mesh_name']}
        

    def poisson_disk_sampling(self, all_seeds, outside_point, geometry, r_max):
        samples = all_seeds
        samples = self.remove_duplicate_points(samples)
        boundary_samples = samples
        previous_samples = []
        
        # first layer of points inside boundary
        for p in range(len(samples)-1):
            current_point = samples[p]
            current_rad = self.get_rad(p, samples, r_max)
            new_points = self.get_new_points(current_point, current_rad, samples)
            for n in new_points:
                if self.keep_point(n, current_rad, samples, geometry, outside_point):
                    previous_samples.append(n)
                    samples = np.vstack((samples,np.array(n)))
        previous_samples = np.array(previous_samples)
        
        # add more layers of points inside until no more space
        for n in range(10):
            new_samples = []
            for p in range(len(previous_samples)-1):
                current_point = previous_samples[p]
                current_rad = self.get_rad(p, previous_samples, r_max)
                new_points = self.get_new_points(current_point, current_rad, previous_samples)
                for n in new_points:
                    if self.keep_point(n, current_rad, samples, geometry, outside_point):
                        new_samples.append(n)
                        samples = np.vstack((samples,np.array(n)))
            if len(new_samples) == 0:
                break
            previous_samples = np.array(new_samples)
        
        # add one layer of points outside boundary
        for p in range(len(boundary_samples)-1):
            current_point = boundary_samples[p]
            current_rad = self.get_rad(p, boundary_samples, r_max)
            new_points = self.get_new_points(current_point, current_rad, boundary_samples)
            for n in new_points:
                if self.keep_point(n, current_rad, samples, geometry, outside_point, outside=True):
                    samples = np.vstack((samples,np.array(n)))
            
        return samples
    
    
    def get_rad(self, index, samples, r_max):
        r1 = 1.1*np.linalg.norm(samples[index-1] - samples[index])
        r2 = 1.1*np.linalg.norm(samples[index] - samples[index+1])
        return min(r_max, min(r1,r2))
    
    
    def get_new_points(self, point, radius, samples):
        new_points = []
        for t in range(12):
            theta = (t/12.)*2*np.pi
            x = point[0] + radius*np.cos(theta)
            y = point[1] + radius*np.sin(theta)
            new_points.append([x,y])
        return new_points
    
    
    def keep_point(self, point, radius, samples, geometry, outside_point, outside=False):
        if not outside:
            if not self.is_within_boundary(point, geometry, outside_point):
                return False
        else:
            if self.is_within_boundary(point, geometry, outside_point):
                return False
        # check if the point intersects any other points
        for s in samples:
            if np.linalg.norm(point - s) < radius:
                return False
        return True
        
    
    def is_on_boundary(self, point, all_seeds):
        for s in all_seeds:
            if np.linalg.norm(point - s) < 0.1:
                return True
    
    
    def is_within_boundary(self, point, geometry, outside_point):
#		outside_point = np.array([np.min(part['all_lines'], axis=None)-1,np.min(part['all_lines'], axis=None)-1])
#		outside_point[0] -= np.pi
        intersections = 0
        for line in geometry['lines']:
            for p in range(len(geometry['lines'][line]['points'])-1):
                line_segment = np.array([geometry['lines'][line]['points'][p],geometry['lines'][line]['points'][p+1]])
                if self.does_intersect(point, outside_point, line_segment):
                    intersections += 1
        return intersections % 2 == 1
    
    
    def does_intersect(self, p1, p2, line_segment):
        if self.intersect(p1, p2, line_segment[0], line_segment[1]):
            return True
        return False
    
    
    def intersect(self, p1, p2, p3, p4):
        d = (p2[0] - p1[0]) * (p4[1] - p3[1]) - (p2[1] - p1[1]) * (p4[0] - p3[0])
        if d == 0:
            return False
        u = ((p3[0] - p1[0]) * (p4[1] - p3[1]) - (p3[1] - p1[1]) * (p4[0] - p3[0])) / d
        v = ((p3[0] - p1[0]) * (p2[1] - p1[1]) - (p3[1] - p1[1]) * (p2[0] - p1[0])) / d
        if u >= 0 and u <= 1 and v >= 0 and v <= 1:
            return True
        return False
    
    
    def keep_internal_triangles(self, geometry, outside_point, all_points, all_seeds, simplices):
        internal_triangles = []
        for simplex in simplices:
            keep_simplex = True
            for p in simplex:
                if not self.is_within_boundary(all_points[p], geometry, outside_point):
                    if not self.is_on_boundary(all_points[p], all_seeds):
                        keep_simplex = False
                        break
            if keep_simplex:
                internal_triangles.append(simplex)
        return np.array(internal_triangles)
    
    
    def remove_duplicate_points(self, boundary_points, tolerance=0.1):
        arr_rounded = np.round(boundary_points/tolerance)*tolerance
        unique_rounded, indices = np.unique(arr_rounded, axis=0, return_index=True)
        print('removing', len(boundary_points)-len(indices), 'points...')
        return boundary_points[indices]


    def importMesh(self,filename):
        '''
    Imports mesh from file. If importing mesh
    from Gmsh as *.bdf file, first convert and
    create a *.sol file before importing.
    '''
        if filename[-4:] == '.bdf':
            print('\n\tConverting bdf-file to sol-file for import ...')
            mesh = ConvertMesh(filename,'.bdf')
            mesh.writeSol(filename[:-4])
            filename = filename[:-4]+'.sol'
        if filename[-4:] == '.inp':
            print('\n\tConverting inp-file to sol-file for import ...')
            mesh = ConvertMesh(filename,'.inp')
            mesh.writeSol(filename[:-4])
            filename = filename[:-4]+'.sol'
        if filename[-4:] == '.dat':
            print('\n\tConverting dat-file to sol-file for import ...')
            mesh = ConvertMesh(filename,'.dat')
            mesh.writeSol(filename[:-4])
            filename = filename[:-4]+'.sol'
        try:
            if filename[-4:] == '.sol':
                fobj = open(filename, 'r')
        except OSError as e:
            print('\n\n  *** ERROR!!!', e)
        else:
            for i in range(len(filename)):
                if filename[-i-1] == '/' or filename[-i-1] == '\\':
                    filename = filename[-i:-4]
                    break
            print('\n\tImporting mesh from', filename+'.sol')
            
            # find first node and element number
            # for renumbering if one or no solutions
            first_node = 1
            first_element = 1
            for mesh_num in self.meshes:
                if len(self.meshes[mesh_num].nodes) > 0:
                    if first_node < max(self.meshes[mesh_num].nodes):
                        first_node = max(self.meshes[mesh_num].nodes)+1
                if len(self.meshes[mesh_num].elements) > 0:
                    if first_element < max(self.meshes[mesh_num].elements):
                        first_element = max(self.meshes[mesh_num].elements)+1

            meshes = {}

            solutions = {}
            currentsol = 'none'
            elementsets = {}
            nodesets = {}
            boundaries = {}
            constraints = {}
            loads = {}

            materials = {}
            sections = {}
            beamorients = {}

            nodes = {}
            elements = {}

            for eachLine in fobj:
                tmpline = [x.strip() for x in eachLine.split(',')]
                if tmpline[0][0] == '#':
                    pass
                # solutions
                elif tmpline[0] == 'SOLUTION':
                    solutions[tmpline[1]] = {'Type': tmpline[2],
                                             'Boundaries': {},
                                             'Constraints': {},
                                             'Loads': {},
                                             'Results': []}
                    currentsol = tmpline[1]
                elif tmpline[0] == 'MESHES':
                    meshname = filename+'-'+str(len(meshes)+1)
                    meshes[meshname] = [int(x) for x in tmpline[1:]]
                    if currentsol != 'none':
                        solutions[currentsol]['mesh'] = meshname
                elif tmpline[0] == 'BOUNDARIES':
                    if currentsol != 'none':
                        solutions[currentsol]['Boundaries'][tmpline[1]] = {}
                elif tmpline[0] == 'CONSTRAINTS':
                    if currentsol != 'none':
                        solutions[currentsol]['Constraints'][tmpline[1]] = {}
                elif tmpline[0] == 'LOADS':
                    if currentsol != 'none':
                        solutions[currentsol]['Loads'][tmpline[1]] = {}
#				elif tmpline[0] == 'DAMPINGS':
#					if currentsol != 'none':
#						solutions[currentsol]['Dampings'][tmpline[1]] = {}
                # results
                elif tmpline[0] == 'RESULTS':
                    currentsol = tmpline[1]
                elif tmpline[0] == 'DISPLACEMENT':
                    if currentsol != 'none':
                        solutions[currentsol]['Results'].append('disp')
                elif tmpline[0] == 'NODEFORCE':
                    if currentsol != 'none':
                        solutions[currentsol]['Results'].append('nodf')
                elif tmpline[0] == 'ELEMENTFORCE':
                    if currentsol != 'none':
                        solutions[currentsol]['Results'].append('elmf')
                elif tmpline[0] == 'STRESS':
                    if currentsol != 'none':
                        solutions[currentsol]['Results'].append('strs')
                elif tmpline[0] == 'STRAIN':
                    if currentsol != 'none':
                        solutions[currentsol]['Results'].append('strn')
                elif tmpline[0] == 'MODESHAPES':
                    if currentsol != 'none':
                        solutions[currentsol]['Results'].append('modes')
                elif tmpline[0] == 'ENERGYDENSITY':
                    if currentsol != 'none':
                        solutions[currentsol]['Results'].append('sed')
                elif tmpline[0] == 'ACCELERATION':
                    if currentsol != 'none':
                        solutions[currentsol]['Results'].append('accl')
                elif tmpline[0] == 'VELOCITY':
                    if currentsol != 'none':
                        solutions[currentsol]['Results'].append('velc')
                # nodesets
                elif tmpline[0] == 'SET_NODES':
                    setnum = int(tmpline[1])
                    nodesets[setnum] = {}
                    tmpnodeset = tmpline[2:]
                    for n in tmpnodeset:
                        try:
                            nodesets[setnum][int(n)] = True
                        except ValueError:
                            m = n.split('-')
                            for i in range(int(m[1])-int(m[0])+1):
                                nodesets[setnum][int(m[0])+i] = True
                # elementsets
                elif tmpline[0] == 'SET_ELEMENTS':
                    setnum = int(tmpline[1])
                    elementsets[setnum] = {}
                    tmpelementset = tmpline[2:]
                    for n in tmpelementset:
                        try:
                            elementsets[setnum][int(n)] = True
                        except ValueError:
                            m = n.split('-')
                            for i in range(int(m[1])-int(m[0])+1):
                                elementsets[setnum][int(m[0])+i] = True
                # materials
                elif tmpline[0] == 'MATERIAL':
                    materials[tmpline[2]] = {'Elasticity': float(tmpline[3]),
                                             'Poisson ratio': float(tmpline[4])}
                    if len(tmpline) > 5:
                        materials[tmpline[2]]['Density'] = float(tmpline[5])
                    else:
                        materials[tmpline[2]]['Density'] = 1.
                elif tmpline[0] == 'SECTION':
                    sections['sect-'+tmpline[2]] = {'Number': int(tmpline[2]),
                                                    'Material': tmpline[3]}
                    if tmpline[1] in ['RodSect', 'BeamSect']:
                        sections['sect-'+tmpline[2]]['Area (Rod or Beam)'] = float(tmpline[4])
                        if tmpline[1] == 'BeamSect':
                            sections['sect-'+tmpline[2]]['Izz (Beam)'] = float(tmpline[5])
                        if len(tmpline) > 6 and tmpline[5] != 'CrossSection':
                            sections['sect-'+tmpline[2]]['Iyy (Beam 3D)'] = float(tmpline[5])
                        if 'CrossSection' in tmpline:
                            cs_index = tmpline.index('CrossSection')
                            if 'Rectangle' in tmpline:
                                sections['sect-'+tmpline[2]]['Cross section'] = { 'Type': 'Rectangle',
                                                                                  'width, w': float(tmpline[cs_index+2]),
                                                                                  'height, h': float(tmpline[cs_index+3]),
                                                                                  'inner width, iw': float(tmpline[cs_index+4]),
                                                                                  'inner height, ih': float(tmpline[cs_index+5]) }
                            elif 'Circle' in tmpline:
                                sections['sect-'+tmpline[2]]['Cross section'] = { 'Type': 'Circle',
                                                                                  'radius, r': float(tmpline[cs_index+2]),
                                                                                  'inner radius, ir': float(tmpline[cs_index+3]) }
                            elif 'I-Beam' in tmpline:
                                sections['sect-'+tmpline[2]]['Cross section'] = { 'Type': 'I-Beam',
                                                                                  'top width, tw': float(tmpline[cs_index+2]),
                                                                                  'top thickness, tt': float(tmpline[cs_index+3]),
                                                                                  'middle thickness, mt': float(tmpline[cs_index+4]),
                                                                                  'bottom width, bw': float(tmpline[cs_index+5]),
                                                                                  'bottom thickness, bt': float(tmpline[cs_index+6]),
                                                                                  'height, h': float(tmpline[cs_index+7])}
                            elif 'C-Beam' in tmpline:
                                sections['sect-'+tmpline[2]]['Cross section'] = { 'Type': 'C-Beam',
                                                                                  'top width, tw': float(tmpline[cs_index+2]),
                                                                                  'top thickness, tt': float(tmpline[cs_index+3]),
                                                                                  'middle thickness, mt': float(tmpline[cs_index+4]),
                                                                                  'bottom width, bw': float(tmpline[cs_index+5]),
                                                                                  'bottom thickness, bt': float(tmpline[cs_index+6]),
                                                                                  'height, h': float(tmpline[cs_index+7])}
                            elif 'T-Beam' in tmpline:
                                sections['sect-'+tmpline[2]]['Cross section'] = { 'Type': 'T-Beam',
                                                                                  'top width, tw': float(tmpline[cs_index+2]),
                                                                                  'top thickness, tt': float(tmpline[cs_index+3]),
                                                                                  'middle thickness, mt': float(tmpline[cs_index+4]),
                                                                                  'height, h': float(tmpline[cs_index+5])}
                            elif 'L-Beam' in tmpline:
                                sections['sect-'+tmpline[2]]['Cross section'] = { 'Type': 'L-Beam',
                                                                                  'side thickness, st': float(tmpline[cs_index+2]),
                                                                                  'bottom width, bw': float(tmpline[cs_index+3]),
                                                                                  'bottom thickness, bt': float(tmpline[cs_index+4]),
                                                                                  'height, h': float(tmpline[cs_index+5])}
                            else:
                                print('\n\tUnknown cross section type for section sect-', tmpline[2])
                    elif tmpline[1] in ['PlaneSect', 'ShellSect']:
                        sections['sect-'+tmpline[2]]['Thickness'] = float(tmpline[4])
                    else:
                        pass
                # maybe later
                elif tmpline[0] == 'BEAMORIENT':
                    pass
                elif tmpline[0] == 'DAMPING':
                    pass
                elif tmpline[0] == 'TABLE':
                    pass
                # boundaries
                elif tmpline[0] == 'BOUNDARY':
                    for sol in solutions:
                        if tmpline[2] in solutions[sol]['Boundaries']:
                            solutions[sol]['Boundaries'][tmpline[2]] = {'Type': tmpline[1],
                                                                        'Nodeset': tmpline[3],
                                                                        'DOFs': [int(x) for x in tmpline[5:]]}
                            if tmpline[1] == 'Displacement':
                                solutions[sol]['Boundaries'][tmpline[2]]['Displacement'] = tmpline[4]
                # constraints
                elif tmpline[0] == 'CONSTRAINT':
                    for sol in solutions:
                        if tmpline[2] in solutions[sol]['Constraints']:
                            solutions[sol]['Constraints'][tmpline[2]] = {'Type': tmpline[1],
                                                                         'Nodeset1': tmpline[3],
                                                                         'Nodeset2': tmpline[4]}
                            if tmpline[1] == 'TouchLock':
                                solutions[sol]['Constraints'][tmpline[2]]['Tolerance'] = tmpline[5]
                                solutions[sol]['Constraints'][tmpline[2]]['DOFs'] = [int(x) for x in tmpline[6:]]
                            else:
                                solutions[sol]['Constraints'][tmpline[2]]['DOFs'] = [int(x) for x in tmpline[5:]]
                # loads
                elif tmpline[0] == 'LOAD':
                    for sol in solutions:
                        if tmpline[2] in solutions[sol]['Loads']:
                            solutions[sol]['Loads'][tmpline[2]] = {'Type': tmpline[1],
                                                                   'x-vector': tmpline[5],
                                                                   'y-vector': tmpline[6]}
                            if len(tmpline) > 7:
                                solutions[sol]['Loads'][tmpline[2]]['z-vector'] = tmpline[7]
                            else:
                                solutions[sol]['Loads'][tmpline[2]]['z-vector'] = 0.
                            if tmpline[1] in ['Force','ForceConcentrated','ForceDynamic','Acceleration']:
                                solutions[sol]['Loads'][tmpline[2]]['Force'] = tmpline[4]
                                solutions[sol]['Loads'][tmpline[2]]['Nodeset'] = tmpline[3]
                            if tmpline[1] == 'Torque':
                                solutions[sol]['Loads'][tmpline[2]]['Torque'] = tmpline[4]
                                solutions[sol]['Loads'][tmpline[2]]['Nodeset'] = tmpline[3]
                            if tmpline[1] == 'ForceDistributed':
                                solutions[sol]['Loads'][tmpline[2]]['Force/Length'] = tmpline[4]
                                solutions[sol]['Loads'][tmpline[2]]['Elementset'] = tmpline[3]
                            if tmpline[1] == 'Gravity':
                                solutions[sol]['Loads'][tmpline[2]]['Acceleration'] = tmpline[4]
                                solutions[sol]['Loads'][tmpline[2]]['Elementset'] = tmpline[3]
                            if tmpline[1] == 'ForceDistributed':
                                solutions[sol]['Loads'][tmpline[2]]['Force'] = tmpline[4]
                                solutions[sol]['Loads'][tmpline[2]]['Elementset'] = tmpline[3]
                            else:
                                pass								

                elif tmpline[0] == 'NODE':
                    nodes[int(tmpline[1])] = Node(int(tmpline[1]),float(tmpline[2]),float(tmpline[3]))
                    if len(tmpline) > 4:
                        nodes[int(tmpline[1])].coord[2][0] = float(tmpline[4])

                elif tmpline[0] == 'ELEMENT':
                    elmnodes = [nodes[int(x)] for x in tmpline[4:]]
                    elmsect = 'sect-'+tmpline[3]
                    if elmsect not in sections:
                        elmsect = None
                    elements[int(tmpline[2])] = Element(int(tmpline[2]),elmsect,elmnodes)
                    elements[int(tmpline[2])].type = tmpline[1]
                else:
                    pass

            # create elementset 999 with all elements
            elementsets[999] = {}
            for element in elements:
                elementsets[999][elements[element].number] = elements[element]
            # if not 'mesh' in solution add mesh
            if len(meshes) == 0:
                meshes[filename] = [999]
            for sol in solutions:
                if 'mesh' not in solutions[sol]:
                    solutions[sol]['mesh'] = filename

            # insert nodes and elements into
            # nodesets and elementsets
            for nset in nodesets:
                for node in nodesets[nset]:
                    if node in nodes:
                        nodesets[nset][node] = nodes[node]
            for elmset in elementsets:
                for elm in elementsets[elmset]:
                    if elm in elements:
                        elementsets[elmset][elm] = elements[elm]

            for nodeset in nodesets:
                self.nodesets[nodeset] = nodesets[nodeset]
            for elementset in elementsets:
                self.elementsets[elementset] = elementsets[elementset]
            for material in materials:
                self.materials[material] = materials[material]
            for section in sections:
                self.sections[section] = sections[section]

            filename = str(filename)
            print('\tCreating new mesh(es): ', end='')
            for meshname in meshes:
                print(meshname+', ', end='')
                meshnodes = {}
                meshelements = {}
                for elmset in meshes[meshname]:
                    for elm in elementsets[elmset]:
                        if elm not in meshelements:
                            meshelements[elm] = elements[elm]
                            for node in elements[elm].nodes:
                                if node.number not in meshnodes:
                                    meshnodes[node.number] = node
                self.meshes[meshname] = Mesh(meshnodes,meshelements)
                self.meshes[meshname].nodesets = {}
                self.meshes[meshname].elementsets = {}
                self.meshes[meshname].materials = {}
                self.meshes[meshname].solutions = {}
                self.meshes[meshname].displayLists = {'solutions': {}}
                for sol in solutions:
                    if solutions[sol]['mesh'] == meshname:
                        self.meshes[meshname].solutions[sol] = solutions[sol]
                        self.meshes[meshname].displayLists['solutions'][sol] = {'boundaries': {},
                                                                                'constraints': {},
                                                                                'loads': {}}
                x_max = max(self.meshes[meshname].nodes[i].coord[0][0] for i in self.meshes[meshname].nodes )
                x_min = min(self.meshes[meshname].nodes[i].coord[0][0] for i in self.meshes[meshname].nodes )
                y_max = max(self.meshes[meshname].nodes[i].coord[1][0] for i in self.meshes[meshname].nodes )
                y_min = min(self.meshes[meshname].nodes[i].coord[1][0] for i in self.meshes[meshname].nodes )
                z_max = max(self.meshes[meshname].nodes[i].coord[2][0] for i in self.meshes[meshname].nodes )
                z_min = min(self.meshes[meshname].nodes[i].coord[2][0] for i in self.meshes[meshname].nodes )
                self.meshes[meshname].viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
                self.meshes[meshname].viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
                self.externalNodes(self.meshes[meshname])
                self.buildDisplayList(self.meshes[meshname])
                self.gui.new_mesh_view = {'Mesh': meshname}
                self.elementOrientation()
                for solution in self.meshes[meshname].solutions:
                    sol = self.meshes[meshname].solutions[solution]
                    for boundary in sol['Boundaries']:
                        self.gui.new_boundary = {'Mesh':		 meshname,
                                                 'Name':		 boundary,
                                                 'Solution':	 solution,
                                                 'Type':		 sol['Boundaries'][boundary]['Type'],
                                                 'Nodeset':		 sol['Boundaries'][boundary]['Nodeset'],
                                                 'Displacement': sol['Boundaries'][boundary]['Displacement'],
                                                 'DOFs':		 str(sol['Boundaries'][boundary]['DOFs'])[1:-1] }
                        self.applyBoundary()
                        self.gui.new_boundary.clear()
                    for constraint in sol['Constraints']:
                        self.gui.new_constraint = {'Mesh':		meshname,
                                                   'Name':	 	constraint,
                                                   'Solution':	solution,
                                                   'Type':	 	sol['Constraints'][constraint]['Type'],
                                                   'Nodeset1':	sol['Constraints'][constraint]['Nodeset1'],
                                                   'Nodeset2':	sol['Constraints'][constraint]['Nodeset2'],
                                                   'DOFs':		sol['Constraints'][constraint]['DOFs'] }
                        if 'Tolerance' in sol['Constraints'][constraint]:
                            self.gui.new_constraint['Tolerance'] = sol['Constraints'][constraint]['Tolerance']
                        self.applyConstraint()
                        self.gui.new_constraint.clear()
                    for load in sol['Loads']:
                        self.gui.new_load = {'Mesh':	 meshname,
                                             'Name':	 load,
                                             'Solution': solution,
                                             'Type':	 sol['Loads'][load]['Type'],
                                             'x-vector': sol['Loads'][load]['x-vector'],
                                             'y-vector': sol['Loads'][load]['y-vector'],
                                             'z-vector': sol['Loads'][load]['z-vector'] }
                        if 'Nodeset' in sol['Loads'][load]:
                            self.gui.new_load['Nodeset'] = sol['Loads'][load]['Nodeset']
                        if 'Elementset' in sol['Loads'][load]:
                            self.gui.new_load['Elementset'] = sol['Loads'][load]['Elementset']
                        if 'Force' in sol['Loads'][load]:
                            self.gui.new_load['Force'] = sol['Loads'][load]['Force']
                        if 'Force/Length' in sol['Loads'][load]:
                            self.gui.new_load['Force/Length'] = sol['Loads'][load]['Force/Length']
                        if 'Torque' in sol['Loads'][load]:
                            self.gui.new_load['Torque'] = sol['Loads'][load]['Torque']
                            self.gui.new_load['mx-vector'] = sol['Loads'][load]['x-vector']
                            self.gui.new_load['my-vector'] = sol['Loads'][load]['y-vector']
                            self.gui.new_load['mz-vector'] = sol['Loads'][load]['z-vector']
                        if 'Acceleration' in sol['Loads'][load]:
                            self.gui.new_load['Acceleration'] = sol['Loads'][load]['Acceleration']
                        self.applyLoad()
                        self.gui.new_load.clear()

                if len(meshes) == 1:
                    if len(self.meshes) > 1:
                        if len(solutions) == 0:
                            self.gui.viewer.currentMesh = meshname
                            self.selected_nodes = {}
                            for n in self.meshes[meshname].nodes:
                                self.selected_nodes[n] = self.meshes[meshname].nodes[n]
                            self.nodesSelected = True
                            if first_node in self.selected_nodes:
                                first_node = max(self.selected_nodes)+1
                            self.gui.renumberNodes(first_node)
                            self.selected_nodes.clear()
                            self.nodesSelected = False
                            self.selected_elements = {}
                            for e in self.meshes[meshname].elements:
                                self.selected_elements[e] = self.meshes[meshname].elements
                            self.elementsSelected = True
                            if first_element in self.selected_elements:
                                first_element = max(self.selected_elements)+1
                            self.gui.renumberElements(first_element)						
                            self.selected_elements.clear()
                            self.elementsSelected = False

#			print('...')
        for mesh in self.meshes:
            self.checkForSection(self.meshes[mesh])


    def loadModel(self,filename):
        '''
    Loads *.mesh file and creates new current
    session with model from that file.
    '''
        modelfile = ''
        for i in range(len(filename)):
            if filename[-i-1] == '/' or filename[-i-1] == '\\':
                modelfile = str(filename[-i:-4])
                break
        print('\n\n\tOpening file', modelfile+'.mdl')

        tmpmodel = pickle.load(open(filename,'rb'))[0]

        self.clearModel()
        self.nodesets	  = tmpmodel.nodesets
        self.elementsets  = tmpmodel.elementsets
        self.nodeset_names = dict(getattr(tmpmodel, 'nodeset_names', {}) or {})
        self.elementset_names = dict(getattr(tmpmodel, 'elementset_names', {}) or {})
        self.materials 	  = tmpmodel.materials
        self.sections 	  = tmpmodel.sections
        self.meshes 	  = tmpmodel.meshes
        self.displayLists = tmpmodel.displayLists
        for mesh in self.meshes:
            self.buildDisplayList(self.meshes[mesh])
            if getattr(self.meshes[mesh], 'parts', None):
                self.rebuildPartGeometryDisplay(mesh)
            self.gui.new_mesh_view = {'Mesh': mesh}
            self.elementOrientation()
            for solution in self.meshes[mesh].solutions:
                sol = self.meshes[mesh].solutions[solution]
                for boundary in sol['Boundaries']:
                    self.gui.new_boundary = {'Mesh':		 mesh,
                                             'Name':		 boundary,
                                             'Solution':	 solution,
                                             'Type':		 sol['Boundaries'][boundary]['Type'],
                                             'Nodeset':		 sol['Boundaries'][boundary]['Nodeset'],
                                             'Displacement': sol['Boundaries'][boundary]['Displacement'],
                                             'DOFs':		 str(sol['Boundaries'][boundary]['DOFs'])[1:-1] }
                    self.applyBoundary()
                    self.gui.new_boundary.clear()
                for constraint in sol['Constraints']:
                    self.gui.new_constraint = {'Mesh':		mesh,
                                               'Name':	 	constraint,
                                               'Solution':	solution,
                                               'Type':	 	sol['Constraints'][constraint]['Type'],
                                               'Nodeset1':	sol['Constraints'][constraint]['Nodeset1'],
                                               'Nodeset2':	sol['Constraints'][constraint]['Nodeset2'],
                                               'DOFs':		sol['Constraints'][constraint]['DOFs'] }
                    if 'Tolerance' in sol['Constraints'][constraint]:
                        self.gui.new_constraint['Tolerance'] = sol['Constraints'][constraint]['Tolerance']
                    self.applyConstraint()
                    self.gui.new_constraint.clear()
                for load in sol['Loads']:
                    self.gui.new_load = {'Mesh':	 mesh,
                                         'Name':	 load,
                                         'Solution': solution,
                                         'Type':	 sol['Loads'][load]['Type'],
                                         'x-vector': sol['Loads'][load]['x-vector'],
                                         'y-vector': sol['Loads'][load]['y-vector'],
                                         'z-vector': sol['Loads'][load]['z-vector'] }
                    if 'Nodeset' in sol['Loads'][load]:
                        self.gui.new_load['Nodeset'] = sol['Loads'][load]['Nodeset']
                    if 'Elementset' in sol['Loads'][load]:
                        self.gui.new_load['Elementset'] = sol['Loads'][load]['Elementset']
                    if 'Force' in sol['Loads'][load]:
                        self.gui.new_load['Force'] = sol['Loads'][load]['Force']
                    if 'Force/Length' in sol['Loads'][load]:
                        self.gui.new_load['Force/Length'] = sol['Loads'][load]['Force/Length']
                    if 'Torque' in sol['Loads'][load]:
                        self.gui.new_load['Torque'] = sol['Loads'][load]['Torque']
                        self.gui.new_load['mx-vector'] = sol['Loads'][load]['x-vector']
                        self.gui.new_load['my-vector'] = sol['Loads'][load]['y-vector']
                        self.gui.new_load['mz-vector'] = sol['Loads'][load]['z-vector']
                    if 'Acceleration' in sol['Loads'][load]:
                        self.gui.new_load['Acceleration'] = sol['Loads'][load]['Acceleration']
                    self.applyLoad()
                    self.gui.new_load.clear()
        self.gui.shadedView()
        self.gui.wireframeView()


    def readResults(self,filename):
        '''
    Opens .out-file and reads in the results
    so they can be accessed by the viewer.
    '''
        newResults = 'None'
        for i in range(len(filename)):
            if filename[-i-1] == '/' or filename[-i-1] == '\\':
                newResults = str(filename[-i:-4])
                break
        print('\n\n\tOpening file', newResults+'.out')
        print('\t--------------------------------',end=' ')
        self.results[newResults] = pickle.load(open(filename,'rb'))[0]
        from jointsolve import ensure_superelement_skins
        ensure_superelement_skins(self.results[newResults])

        # Fresh results mesh must not keep a stale selection display state
        self.nodesSelected = False
        self.selected_nodes.clear()
        self.elementsSelected = False
        self.selected_elements.clear()

        print('\n\tNew meshes available...')
        for mesh in self.results[newResults].meshes:
            x_max = max(self.results[newResults].meshes[mesh].nodes[i].coord[0][0] for i in self.results[newResults].meshes[mesh].nodes )
            x_min = min(self.results[newResults].meshes[mesh].nodes[i].coord[0][0] for i in self.results[newResults].meshes[mesh].nodes )
            y_max = max(self.results[newResults].meshes[mesh].nodes[i].coord[1][0] for i in self.results[newResults].meshes[mesh].nodes )
            y_min = min(self.results[newResults].meshes[mesh].nodes[i].coord[1][0] for i in self.results[newResults].meshes[mesh].nodes )
            z_max = max(self.results[newResults].meshes[mesh].nodes[i].coord[2][0] for i in self.results[newResults].meshes[mesh].nodes )
            z_min = min(self.results[newResults].meshes[mesh].nodes[i].coord[2][0] for i in self.results[newResults].meshes[mesh].nodes )
            self.results[newResults].meshes[mesh].viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
            self.results[newResults].meshes[mesh].viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
            self.results[newResults].meshes[mesh].displayLists = {}

            for element in self.results[newResults].meshes[mesh].elements:
                self.results[newResults].meshes[mesh].elements[element].section = None
            self.checkForSection(self.results[newResults].meshes[mesh])

            # Build exterior including point-mass nodes before display lists
            self.results[newResults].meshes[mesh].external = {}
            self.externalNodes(self.results[newResults].meshes[mesh])

            print('\t'+newResults+'_mesh-'+str(mesh+1))
            self.meshes[newResults+'_mesh-'+str(mesh+1)] = self.results[newResults].meshes[mesh]
            self.buildDisplayList(self.results[newResults].meshes[mesh])

        print('\n\tNew results available from solutions...',end=' ')
        for solution in self.results[newResults].solutions:
            print('\n\t', solution+':',end=' ')
            toprint = []
            for result in self.results[newResults].solutions[solution].results:
                if (result == 'modeshapes') or (result == 'displacement') or (result == 'energydensity'):
                    toprint.append(result)
                elif 'plot' in self.results[newResults].solutions[solution].results[result]:
                    toprint.append(result)
                else:
                    pass
            i = 0
            for result in toprint:
                if i == 0:
                    print(result,end=' ')
                    i += 1
                else:
                    print('-', result,end=' ')
        print('\n')
        for mesh in self.meshes:
            self.checkForSection(self.meshes[mesh])


    def createNewMesh(self):
        '''
    Creates a new mesh.
    '''
        print('\n\tCreating new Mesh ('+self.gui.new_mesh['Name']+')')
        nodes = {}
        elements = {}
        try:
            elmsets = [int(x.strip()) for x in self.gui.new_mesh['Elementsets'].split(',')]
        except ValueError:
            print('\n\tElement sets must be integers (separated by commas).')
            print('\tExample: 2, 3, 5, 9')
        else:
            start_node_num = 0
            start_elm_num  = 0
            for elmset in elmsets:
                if elmset in self.elementsets:
                    if max(self.elementsets[elmset]) > start_elm_num:
                        start_elm_num = max(self.elementsets[elmset])
                    for elm in self.elementsets[elmset]:
                        elements[elm] = Element(deepcopy(self.elementsets[elmset][elm].number), None,
                                                [None for i in range(len(self.elementsets[elmset][elm].nodes))])
                        elements[elm].type = deepcopy(self.elementsets[elmset][elm].type)
                        for node in range(len(self.elementsets[elmset][elm].nodes)):
                            nodenum = deepcopy(self.elementsets[elmset][elm].nodes[node].number)
                            if nodenum > start_node_num:
                                start_node_num = nodenum
                            if nodenum not in nodes:
                                nodes[nodenum] = deepcopy(self.elementsets[elmset][elm].nodes[node])
                                elements[elm].nodes[node] = nodes[nodenum]
                            else:
                                elements[elm].nodes[node] = nodes[nodenum]
                else:
                    print('\tElementset', elmset, 'not found. Not applied to mesh.')

            new_elements = {}
            for e, element in enumerate(elements):
                new_elements[start_elm_num+1+e] = elements[element]
                new_elements[start_elm_num+1+e].number = start_elm_num+1+e
            new_nodes = {}
            for n, node in enumerate(nodes):
                new_nodes[start_node_num+1+n] = nodes[node]
                new_nodes[start_node_num+1+n].number = start_node_num+1+n
            elements = new_elements
            nodes = new_nodes

            print('\tNodes:',end=' ')
            toprint = nodes.keys()
            toprint = sorted(toprint)
            if len(toprint) > 8:
                print('[',end=' ')
                for i in range(4):
                    print(str(toprint[i])+',',end=' ')
                print('...',end=' ')
                print(str(toprint[-3])+',',end=' ')
                print(str(toprint[-2])+',',end=' ')
                print(str(toprint[-1])+' ]')
            else:
                print(str(toprint))
            print('\tElements:',end=' ')
            toprint = elements.keys()
            toprint = sorted(toprint)
            if len(toprint) > 8:
                print('[',end=' ') 
                for i in range(4):
                    print(str(toprint[i])+',',end=' ')
                print('...',end=' ')
                print(str(toprint[-3])+',',end=' ')
                print(str(toprint[-2])+',',end=' ')
                print(str(toprint[-1])+' ]')
            else:
                print(str(toprint))

            self.meshes[self.gui.new_mesh['Name']] = Mesh(nodes,elements)
            mesh = self.meshes[self.gui.new_mesh['Name']]
            mesh.nodesets = {}
            mesh.elementsets = {}
            mesh.materials = {}
            mesh.solutions = {}
            for elmset in elmsets:
                if elmset in self.elementsets:
                    mesh.elementsets[elmset] = self.elementsets[elmset]
            if len(mesh.elementsets) != 0:
                x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
                mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
            else:
                mesh.viewScope = {'max': [1., 1., 1.], 'min': [1., 1., 1.]}
                mesh.viewRadius = 2.
            mesh.displayLists = {'solutions': {}}
            self.buildDisplayList(mesh)
            self.gui.new_mesh_view = {'Mesh': self.gui.new_mesh['Name']}
            self.elementOrientation()
            for mesh in self.meshes:
                self.checkForSection(self.meshes[mesh])


    def createMaterial(self):
        '''
    Creates a new material.
    '''
        self.materials[self.gui.new_material['Name']] = {}
        for prop in self.gui.new_material:
            if prop == 'Name':
                pass
            else:
                self.materials[self.gui.new_material['Name']][prop] = float(self.gui.new_material[prop])
        print('\n\tNew material created:\n\t', self.materials[self.gui.new_material['Name']], '\n\t')
        print('\tAll materials:')
        for material in self.materials:
            print('\t', material, '-', self.materials[material])


    def createSection(self):
        '''
    Creates a new section.
    '''
        sectnum = len(self.sections)
        self.sections[self.gui.new_section['Name']] = {}
        if self.gui.new_section['Material'] in self.materials:
            for prop in self.gui.new_section:
                if prop == 'Name':
                    self.sections[self.gui.new_section['Name']]['Number'] = sectnum
                elif prop == 'Material':
                    self.sections[self.gui.new_section['Name']][prop] = self.gui.new_section[prop]
                else:
                    self.sections[self.gui.new_section['Name']][prop] = float(self.gui.new_section[prop])
            print('\n\tNew section created:\n\t', self.sections[self.gui.new_section['Name']], '\n\t')
            print('\tAll sections:')
            for section in self.sections:
                print('\t', section, '-', self.sections[section])
        else:
            print('\n\tNo material by that name ('+self.gui.new_section['Material']+'). Section not created...')


    def applySection(self):
        '''
    Applies a selected section to specified elementsets.
    '''
        elmsets = []
        current = ''
        count = 0
        for i in self.gui.new_section_assignment['Elementsets']:
            if i == ',':
                elmsets.append(int(current))
                current = ''
                count += 1
            elif count == (len(self.gui.new_section_assignment['Elementsets'])-1):
                current += i
                elmsets.append(int(current))
            else:
                current += i
                count += 1
        for elmset in elmsets:
            if elmset in self.elementsets:
                for element in self.elementsets[elmset]:
                    self.elementsets[elmset][element].section = self.gui.new_section_assignment['Section']
                print('\n\tSection', self.gui.new_section_assignment['Section'], 'applied to elementset', elmset)
            else:
                print('\n\tNo elementset by that number ('+str(elmset)+').')
                print('\tNo section applied there...')
        for mesh in self.meshes:
            self.checkForSection(self.meshes[mesh])
        # Rebuild mesh display lists so beam cross-sections become visible
        self.refreshMeshDisplayLists()


    def checkForSection(self,mesh):
        '''
    Checks what sections are applied to elements
    in mesh and if all elements have been
    applied a section.
    '''
        mesh.sections = []
        mesh.sections_applied = True
        for element in mesh.elements:
            if mesh.elements[element].section != None:
                for section in self.sections:
                    if mesh.elements[element].section == section:
                        if section not in mesh.sections:
                            mesh.sections.append(section)
            else:
                mesh.sections_applied = False


    def refreshMeshDisplayLists(self, mesh_name=None):
        '''
    Rebuild undeformed mesh display lists (including beam
    cross-section solids) and orientation overlays, then
    point the viewer at the new list IDs.
    Must be called with a current OpenGL context.
    '''
        if mesh_name is None or mesh_name == 'None':
            names = [name for name in self.meshes if name != 'tmpmesh']
        else:
            names = [mesh_name] if mesh_name in self.meshes else []

        saved_mesh = self.gui.viewer.currentMesh
        for name in names:
            mesh = self.meshes[name]
            self.buildDisplayList(mesh)
            self.gui.viewer.currentMesh = name
            self.elementOrientation(False)

        self.gui.viewer.currentMesh = saved_mesh

        # Update viewer to use the newly generated display-list IDs
        cm = self.gui.viewer.currentMesh
        if cm in self.meshes and self.gui.viewer.currentDisplayList.get('mesh') is self.meshes[cm]:
            orient = None
            if 'orientation' in self.meshes[cm].displayLists:
                orient = self.meshes[cm].displayLists['orientation']
            self.gui.viewer.currentDisplayList['displaylist'] = {
                'nodes': self.meshes[cm].displayLists.get('nodes'),
                'wireframe': self.meshes[cm].displayLists.get('wireframe'),
                'shaded': self.meshes[cm].displayLists.get('shaded'),
                'average': None,
                'orientation': orient if orient is not None else self.gui.viewer.currentDisplayList['displaylist'].get('orientation'),
            }
            print('\n\tMesh display lists rebuilt (beam cross-sections / orientation).')


    def createSolution(self):
        '''
    Create a new solution.
    '''
        if self.gui.new_solution['Mesh'] in self.meshes:
            if hasattr(self.meshes[self.gui.new_solution['Mesh']], 'is3D'):
                print('\n\tCannot use mesh that already has results to create')
                print('\tnew solutions. User must create a new mesh from an')
                print('\telementset of this mesh and then create new solutions')
                print('\twith the new mesh.')
                return
            spec = self.gui.new_solution
            new_name = spec['Name']
            new_mesh = self.meshes[spec['Mesh']]
            ctx = getattr(self.gui, 'edit_context', None) or {}
            editing = ctx.get('kind') == 'Solution'
            old_name = ctx.get('old_name')
            old_mesh_name = ctx.get('old_mesh')
            if editing and old_mesh_name in self.meshes and old_name in self.meshes[old_mesh_name].solutionDefinitions():
                if new_name != old_name and new_name in new_mesh.solutionDefinitions():
                    print('\n\tA solution named', new_name, 'already exists on that mesh.')
                    return
                stored = self.meshes[old_mesh_name].solutions.pop(old_name)
                old_lists = self.meshes[old_mesh_name].displayLists.setdefault('solutions', {})
                display = old_lists.pop(old_name, {'constraints': {}, 'boundaries': {}, 'loads': {}})
            else:
                if new_name in new_mesh.solutionDefinitions():
                    print('\n\tA solution named', new_name, 'already exists on that mesh.')
                    return
                stored = {'Type': spec['Type'], 'Boundaries': {}, 'Loads': {}, 'Constraints': {}}
                display = {'constraints': {}, 'boundaries': {}, 'loads': {}}
            stored['Type'] = spec['Type']
            stored['Results'] = []
            new_mesh.solutions[new_name] = stored
            new_mesh.displayLists.setdefault('solutions', {})
            new_mesh.displayLists['solutions'][new_name] = display

            results = []
            current = ''
            count = 0
            for i in self.gui.new_solution['Results']:
                if i == ',':
                    results.append(current)
                    current = ''
                    count += 1
                elif i == ' ':
                    count += 1
                elif count == (len(self.gui.new_solution['Results'])-1):
                    current += i
                    results.append(current)
                else:
                    current += i
                    count += 1

            wrong_input = False
            for result in results:
                if result in ['disp', 'velc', 'accl', 'strs', 'strn', 'nodf', 'elmf', 'modes', 'sed']:
                    self.meshes[self.gui.new_solution['Mesh']].solutions[self.gui.new_solution['Name']]['Results'].append(result)
                else:
                    wrong_input = True
            if self.gui.new_solution['Type'] == 'ModalDynamic':
                self.meshes[self.gui.new_solution['Mesh']].solutions[self.gui.new_solution['Name']]['Results'].append('modes')
                self.meshes[self.gui.new_solution['Mesh']].solutions[self.gui.new_solution['Name']]['Results'].append('dampratio')
                self.meshes[self.gui.new_solution['Mesh']].solutions[self.gui.new_solution['Name']]['Results'].append('forcetable')
            if self.gui.new_solution['Type'] == 'SteadyState':
                self.meshes[self.gui.new_solution['Mesh']].solutions[self.gui.new_solution['Name']]['Results'].append('modes')
                self.meshes[self.gui.new_solution['Mesh']].solutions[self.gui.new_solution['Name']]['Results'].append('dampratio')
                if all(k in self.gui.new_solution for k in ('Fmin', 'Fmax', 'N points', 'Bias')):
                    freq = '%s, %s, %s, %s' % (
                        self.gui.new_solution['Fmin'],
                        self.gui.new_solution['Fmax'],
                        self.gui.new_solution['N points'],
                        self.gui.new_solution['Bias'])
                elif 'Frequency' in self.gui.new_solution:
                    freq = self.gui.new_solution['Frequency']
                else:
                    freq = '0.0, 100.0, 20, 3'
                self.meshes[self.gui.new_solution['Mesh']].solutions[self.gui.new_solution['Name']]['Frequency'] = freq
            if self.gui.new_solution['Type'] == 'JointHarmonic':
                freq = '%s, %s, %s, %s' % (
                    self.gui.new_solution.get('Fmin', '1.0'),
                    self.gui.new_solution.get('Fmax', '500.0'),
                    self.gui.new_solution.get('N points', '12'),
                    self.gui.new_solution.get('Bias', '1'))
                stored = self.meshes[self.gui.new_solution['Mesh']].solutions[self.gui.new_solution['Name']]
                stored['Frequency'] = freq
                stored['Joint'] = {
                    'Base set': self.gui.new_solution.get('Base set', ''),
                    'Base dof': self.gui.new_solution.get('Base dof', '2'),
                    'Base accel': self.gui.new_solution.get('Base accel', '1.0'),
                    'Levels': self.gui.new_solution.get('Levels', '1'),
                    'Modes': self.gui.new_solution.get('Modes', '10'),
                    'Harmonics': self.gui.new_solution.get('Harmonics', '5'),
                    'Connections': list(self.gui.new_solution.get('Connections') or []),
                }
            if wrong_input == True:
                print('\tWrong input requested for solution.')
                print('\tAcceptable inputs are:')
                print('\tdisp  - node displacements')
                print('\tvelc  - node velocities')
                print('\taccl  - node accelerations')
                print('\tstrs  - element stresses')
                print('\tstrn  - element strains')
                print('\tnodf  - node forces')
                print('\telmf  - element forces')
                print('\tmodes - eigenmodes')
                print('\tsed   - strain energy density (eigenmodes)')
            verb = 'Updating' if editing else 'Creating new'
            print('\n\t'+verb+' '+self.gui.new_solution['Type']+' solution ('+self.gui.new_solution['Name']+')')
            print('\t', self.meshes[self.gui.new_solution['Mesh']].solutions[self.gui.new_solution['Name']])
        else:
            print('\n\tNo mesh by that name ('+self.gui.new_solution['Mesh']+').')
            print('\tNo solution created...')

        
    def applyConstraint(self):
        '''
    Applies lagrangian multiplier constraints
    between nodes specified in two nodesets.
    '''
        if self.gui.new_constraint['Nodeset1'].isdigit() and \
            self.gui.new_constraint['Nodeset2'].isdigit():
            if (int(self.gui.new_constraint['Nodeset1']) in self.nodesets) and \
                (int(self.gui.new_constraint['Nodeset2']) in self.nodesets):
                nodecheck = True
                for node in self.nodesets[int(self.gui.new_constraint['Nodeset1'])]:
                    if node not in self.meshes[self.gui.new_constraint['Mesh']].nodes:
                        nodecheck = False
                for node in self.nodesets[int(self.gui.new_constraint['Nodeset2'])]:
                    if node not in self.meshes[self.gui.new_constraint['Mesh']].nodes:
                        nodecheck = False
                if nodecheck == True:
                    self.meshes[self.gui.new_constraint['Mesh']].nodesets[int(self.gui.new_constraint['Nodeset1'])] = \
                                                                        list(self.nodesets[int(self.gui.new_constraint['Nodeset1'])].keys())
                    self.meshes[self.gui.new_constraint['Mesh']].nodesets[int(self.gui.new_constraint['Nodeset2'])] = \
                                                                        list(self.nodesets[int(self.gui.new_constraint['Nodeset2'])].keys())
                    self.meshes[self.gui.new_constraint['Mesh']].solutions[self.gui.new_constraint['Solution']] \
                        ['Constraints'][self.gui.new_constraint['Name']] = { 'Nodeset1': self.gui.new_constraint['Nodeset1'],
                            'Nodeset2': self.gui.new_constraint['Nodeset2'], 'Type': self.gui.new_constraint['Type'] }
                    if self.gui.new_constraint['Type'] == 'TouchLock':
                        self.meshes[self.gui.new_constraint['Mesh']].solutions[self.gui.new_constraint['Solution']] \
                        ['Constraints'][self.gui.new_constraint['Name']]['Tolerance'] = self.gui.new_constraint['Tolerance']
                    DOFs = []
                    dof = str(self.gui.new_constraint['DOFs'])
                    dof = dof.replace('[','')
                    dof = dof.replace(']','')
                    dof = dof.split(',')
                    for i in range(len(dof)):
                        DOFs.append(int(dof[i]))
                    self.meshes[self.gui.new_constraint['Mesh']].solutions[self.gui.new_constraint['Solution']] \
                        ['Constraints'][self.gui.new_constraint['Name']]['DOFs'] = DOFs
                    print('\n\t'+self.gui.new_constraint['Type']+' constraint applied to nodesets',end=' ')
                    print(int(self.gui.new_constraint['Nodeset1']), 'and', int(self.gui.new_constraint['Nodeset2']),end=' ')
                    print('in', self.gui.new_constraint['Mesh'])
                    print('\tConstraints in ('+self.gui.new_constraint['Mesh']+'):')
                    print('\t', self.meshes[self.gui.new_constraint['Mesh']].solutions[self.gui.new_constraint['Solution']]['Constraints'])
                    self.meshes[self.gui.new_constraint['Mesh']].displayLists['solutions'][self.gui.new_constraint['Solution']] \
                                                                    ['constraints'][self.gui.new_constraint['Name']] = glGenLists(1)
                    glNewList(self.meshes[self.gui.new_constraint['Mesh']].displayLists['solutions'][self.gui.new_constraint['Solution']] \
                                                                            ['constraints'][self.gui.new_constraint['Name']], GL_COMPILE)
                    glPointSize(13.0)
                    glBegin(GL_POINTS)
                    glColor3f(8.0, 0.4, 0.0)
                    for node in self.nodesets[int(self.gui.new_constraint['Nodeset1'])]:
                        glVertex3f(self.nodesets[int(self.gui.new_constraint['Nodeset1'])][node].coord[0][0], 
                                   self.nodesets[int(self.gui.new_constraint['Nodeset1'])][node].coord[1][0], 
                                   self.nodesets[int(self.gui.new_constraint['Nodeset1'])][node].coord[2][0])
                    for node in self.nodesets[int(self.gui.new_constraint['Nodeset2'])]:
                        glVertex3f(self.nodesets[int(self.gui.new_constraint['Nodeset2'])][node].coord[0][0], 
                                   self.nodesets[int(self.gui.new_constraint['Nodeset2'])][node].coord[1][0], 
                                   self.nodesets[int(self.gui.new_constraint['Nodeset2'])][node].coord[2][0])
                    glEnd()
                    glLineWidth(9.0)
                    if self.gui.new_constraint['Type'] == 'NodeLock':
                        for node2 in self.nodesets[int(self.gui.new_constraint['Nodeset2'])]:
                            for node1 in self.nodesets[int(self.gui.new_constraint['Nodeset1'])]:
                                glBegin(GL_LINES)
                                glColor3f(8.0, 0.4, 0.0)
                                glVertex3f(self.nodesets[int(self.gui.new_constraint['Nodeset1'])][node1].coord[0][0],
                                           self.nodesets[int(self.gui.new_constraint['Nodeset1'])][node1].coord[1][0], 
                                           self.nodesets[int(self.gui.new_constraint['Nodeset1'])][node1].coord[2][0])
                                glVertex3f(self.nodesets[int(self.gui.new_constraint['Nodeset2'])][node2].coord[0][0],
                                           self.nodesets[int(self.gui.new_constraint['Nodeset2'])][node2].coord[1][0], 
                                           self.nodesets[int(self.gui.new_constraint['Nodeset2'])][node2].coord[2][0])
                                glEnd()
                    glEndList()
                else:
                    print('\n\tThere are nodes in the nodesets that are not in the selected mesh')
                    print('\tNo constraint applied...')
            else:
                print('\n\tNo nodeset by that number ('+self.gui.new_constraint['Nodeset1']+' and/or ',end=' ')
                print(self.gui.new_constraint['Nodeset1']+').',end=' ')
                print('\tNo constraint applied...')
        else:
            print('\n\t'+self.gui.new_constraint['Nodeset1'], 'and/or', self.gui.new_constraint['Nodeset1'],end=' ')
            print('is not an acceptable input for Nodeset.')
            print('\tNodesets need to be specified as an integer.')
            print('\tNo constraint applied...')


    def applyBoundary(self):
        '''
    Applies boundary to a selected set of nodes.
    '''
        if self.gui.new_boundary['Nodeset'].isdigit():
            if int(self.gui.new_boundary['Nodeset']) in self.nodesets:
                nodecheck = True
                for node in self.nodesets[int(self.gui.new_boundary['Nodeset'])]:
                    if node not in self.meshes[self.gui.new_boundary['Mesh']].nodes:
                        nodecheck = False
                if nodecheck == True:
                    self.meshes[self.gui.new_boundary['Mesh']].nodesets[int(self.gui.new_boundary['Nodeset'])] = \
                                                                        list(self.nodesets[int(self.gui.new_boundary['Nodeset'])].keys())
                    self.meshes[self.gui.new_boundary['Mesh']].solutions[self.gui.new_boundary['Solution']] \
                        ['Boundaries'][self.gui.new_boundary['Name']] = { 'Nodeset': self.gui.new_boundary['Nodeset'],
                            'Displacement': self.gui.new_boundary['Displacement'], 'Type': self.gui.new_boundary['Type']}
                    DOFs = []
                    current = ''
                    count = 0
                    for i in self.gui.new_boundary['DOFs']:
                        if i == ',':
                            DOFs.append(int(current))
                            current = ''
                            count += 1
                        elif count == (len(self.gui.new_boundary['DOFs'])-1):
                            current += i
                            DOFs.append(int(current))
                        else:
                            current += i
                            count += 1
                    self.meshes[self.gui.new_boundary['Mesh']].solutions[self.gui.new_boundary['Solution']] \
                        ['Boundaries'][self.gui.new_boundary['Name']]['DOFs'] = DOFs
                    print('\n\tDisplacement boundary applied to nodeset',end=' ')
                    print(int(self.gui.new_boundary['Nodeset']), 'in', self.gui.new_boundary['Mesh'])
                    print('\tBoundaries in ('+self.gui.new_boundary['Mesh']+'):')
                    print('\t', self.meshes[self.gui.new_boundary['Mesh']].solutions[self.gui.new_boundary['Solution']]['Boundaries'])
                    self.meshes[self.gui.new_boundary['Mesh']].displayLists['solutions'][self.gui.new_boundary['Solution']] \
                                                                    ['boundaries'][self.gui.new_boundary['Name']] = glGenLists(1)
                    glNewList(self.meshes[self.gui.new_boundary['Mesh']].displayLists['solutions'][self.gui.new_boundary['Solution']] \
                                                                            ['boundaries'][self.gui.new_boundary['Name']], GL_COMPILE)
                    glPointSize(13.0)
                    glBegin(GL_POINTS)
                    glColor3f(0.2, 0.4, 0.6)
                    for node in self.nodesets[int(self.gui.new_boundary['Nodeset'])]:
                        glVertex3f(self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[0][0], 
                                   self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[1][0], 
                                   self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[2][0])
                    glEnd()
                    glLineWidth(9.0)
                    for DOF in DOFs:
                        for node in self.nodesets[int(self.gui.new_boundary['Nodeset'])]:
                            glBegin(GL_LINES)
                            glColor3f(0.2, 0.4, 0.6)
                            glVertex3f(self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[0][0],
                                       self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[1][0], 
                                       self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[2][0])
                            if DOF == 1:
                                glVertex3f(self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[0][0] \
                                            +0.07*self.meshes[self.gui.new_boundary['Mesh']].viewRadius, 
                                           self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[1][0], 
                                           self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[2][0])
                            elif DOF == 2:
                                glVertex3f(self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[0][0],
                                           self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[1][0] \
                                            +0.07*self.meshes[self.gui.new_boundary['Mesh']].viewRadius, 
                                           self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[2][0])
                            elif DOF == 3:
                                glVertex3f(self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[0][0],
                                           self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[1][0], 
                                           self.nodesets[int(self.gui.new_boundary['Nodeset'])][node].coord[2][0] \
                                            +0.07*self.meshes[self.gui.new_boundary['Mesh']].viewRadius)
                            else:
                                pass
                            glEnd()
                    glEndList()
                else:
                    print('\n\tThere are nodes in the nodeset that are not in the selected mesh')
                    print('\tNo boundary applied...')
            else:
                print('\n\tNo nodeset by that number ('+self.gui.new_boundary['Nodeset']+').',end=' ')
                print('\tNo boundary applied...')
        else:
            print('\n\t'+self.gui.new_boundary['Nodeset'], 'is not an acceptable input for Nodeset.')
            print('\tNodeset needs to be specified as an integer.')
            print('\tNo boundary applied...')


    def applyLoad(self):
        '''
    Applies load to a selected set of nodes or elements.
    '''
        if self.gui.new_load['Type'] in ['Force', 'ForceConcentrated', 'Dynamic']:
            if self.gui.new_load['Nodeset'].isdigit():
                if int(self.gui.new_load['Nodeset']) in self.nodesets:
                    nodecheck = True
                    for node in self.nodesets[int(self.gui.new_load['Nodeset'])]:
                        if node not in self.meshes[self.gui.new_load['Mesh']].nodes:
                            nodecheck = False
                    if nodecheck == True:
                        self.meshes[self.gui.new_load['Mesh']].nodesets[int(self.gui.new_load['Nodeset'])] = \
                                                                            list(self.nodesets[int(self.gui.new_load['Nodeset'])].keys())
                        if self.gui.new_load['Type'] == 'Dynamic':
                            self.gui.new_load['Force'] = self.gui.new_load['Force/Acceleration']
                            self.gui.new_load['Type'] = self.gui.new_load['Load Type']
                        self.meshes[self.gui.new_load['Mesh']].solutions[self.gui.new_load['Solution']] \
                            ['Loads'][self.gui.new_load['Name']] = {'Nodeset': self.gui.new_load['Nodeset'],
                                'Force': self.gui.new_load['Force'], 'x-vector': self.gui.new_load['x-vector'],
                                'y-vector': self.gui.new_load['y-vector'], 'z-vector': self.gui.new_load['z-vector'],
                                'Type': self.gui.new_load['Type']}
                        print('\n\t', self.gui.new_load['Type'], 'load applied to nodeset',end=' ')
                        print(int(self.gui.new_load['Nodeset']), 'in', self.gui.new_load['Mesh'])
                        print('\tLoads in ('+self.gui.new_load['Mesh']+'):')
                        print('\t', self.meshes[self.gui.new_load['Mesh']].solutions[self.gui.new_load['Solution']]['Loads'])

                        self.meshes[self.gui.new_load['Mesh']].displayLists['solutions'][self.gui.new_load['Solution']] \
                                                                        ['loads'][self.gui.new_load['Name']] = glGenLists(1)
                        glNewList(self.meshes[self.gui.new_load['Mesh']].displayLists['solutions'][self.gui.new_load['Solution']] \
                                                                                ['loads'][self.gui.new_load['Name']], GL_COMPILE)
                        glLineWidth(9.0)
                        for node in self.nodesets[int(self.gui.new_load['Nodeset'])]:
                            glBegin(GL_LINES)
                            glColor3f(0.7, 0.15, 0.15)
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0],
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0], 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0])
                            x = float(self.gui.new_load['x-vector'])
                            y = float(self.gui.new_load['y-vector'])
                            z = float(self.gui.new_load['z-vector'])
                            max_xyz = max(abs(x),abs(y),abs(z))
                            if max_xyz == 0.:
                                max_xyz = 0.1
                            x = -x/max_xyz
                            y = -y/max_xyz
                            z = -z/max_xyz
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0] \
                                        +x*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0] \
                                        +y*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0] \
                                        +z*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                            glEnd()
                            angle = np.pi/4
                            if (x == 0) and (y == 0):
                                x_arrow = x*np.cos(angle) - z*np.sin(angle)
                                y_arrow = y
                                z_arrow = x*np.sin(angle) + z*np.cos(angle)
                            else:
                                x_arrow = x*np.cos(angle) - y*np.sin(angle)
                                y_arrow = x*np.sin(angle) + y*np.cos(angle)
                                z_arrow = z
                            glBegin(GL_LINES)
                            glColor3f(0.7, 0.15, 0.15)
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0],
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0], 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0])
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0] \
                                        +x_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0] \
                                        +y_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0] \
                                        +z_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                            glEnd()
                            angle = -np.pi/4
                            if (x == 0) and (y == 0):
                                x_arrow = x*np.cos(angle) - z*np.sin(angle)
                                y_arrow = y
                                z_arrow = x*np.sin(angle) + z*np.cos(angle)
                            else:
                                x_arrow = x*np.cos(angle) - y*np.sin(angle)
                                y_arrow = x*np.sin(angle) + y*np.cos(angle)
                                z_arrow = z
                            glBegin(GL_LINES)
                            glColor3f(0.7, 0.15, 0.15)
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0],
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0], 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0])
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0] \
                                        +x_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0] \
                                        +y_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0] \
                                        +z_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                            glEnd()
                        glEndList()
                    else:
                        print('\n\tThere are nodes in the nodeset that are not in the selected mesh')
                        print('\tNo load applied...')
                else:
                    print('\n\tNo nodeset by that number ('+self.gui.new_load['Nodeset']+').',end=' ')
                    print('\tNo load applied...')
            else:
                print('\n\t'+self.gui.new_load['Nodeset'], 'is not an acceptable input for Nodeset.')
                print('\tNodeset needs to be specified as an integer.')
                print('\tNo load applied...')

        elif self.gui.new_load['Type'] == 'ForceDistributed':
            if self.gui.new_load['Elementset'].isdigit():
                if int(self.gui.new_load['Elementset']) in self.elementsets:
                    elementcheck = True
                    elementtypecheck = True
                    for element in self.elementsets[int(self.gui.new_load['Elementset'])]:
                        if element not in self.meshes[self.gui.new_load['Mesh']].elements:
                            elementcheck = False
                        else:
                            if self.meshes[self.gui.new_load['Mesh']].elements[element].type not in ['BEAM2N2D', 'BEAM2N']:
                                elementtypecheck = False
                    if elementcheck == True:
                        if elementtypecheck == True:
                            self.meshes[self.gui.new_load['Mesh']].elementsets[int(self.gui.new_load['Elementset'])] = \
                                                                                list(self.elementsets[int(self.gui.new_load['Elementset'])].keys())
                            self.meshes[self.gui.new_load['Mesh']].solutions[self.gui.new_load['Solution']] \
                                ['Loads'][self.gui.new_load['Name']] = {'Elementset': self.gui.new_load['Elementset'],
                                 'Force/Length': self.gui.new_load['Force/Length'], 'x-vector': self.gui.new_load['x-vector'],
                                 'y-vector': self.gui.new_load['y-vector'], 'z-vector': self.gui.new_load['z-vector'],
                                 'Type': self.gui.new_load['Type']}
                            print('\n\t', self.gui.new_load['Type'], 'load applied to elementset',end=' ')
                            print(int(self.gui.new_load['Elementset']), 'in', self.gui.new_load['Mesh'])
                            print('\tLoads in ('+self.gui.new_load['Mesh']+'):')
                            print('\t', self.meshes[self.gui.new_load['Mesh']].solutions[self.gui.new_load['Solution']]['Loads'])

                            self.meshes[self.gui.new_load['Mesh']].displayLists['solutions'][self.gui.new_load['Solution']] \
                                                                            ['loads'][self.gui.new_load['Name']] = glGenLists(1)
                            glNewList(self.meshes[self.gui.new_load['Mesh']].displayLists['solutions'][self.gui.new_load['Solution']] \
                                                                                    ['loads'][self.gui.new_load['Name']], GL_COMPILE)
                            glLineWidth(9.0)
                            glColor3f(0.7, 0.15, 0.15)
                            for element in self.elementsets[int(self.gui.new_load['Elementset'])]:
                                n1 = []
                                n2 = []
                                for i, node in enumerate(self.meshes[self.gui.new_load['Mesh']].elements[element].nodes):
                                    glBegin(GL_LINES)
                                    glVertex3f(node.coord[0][0], node.coord[1][0], node.coord[2][0])
                                    x = float(self.gui.new_load['x-vector'])
                                    y = float(self.gui.new_load['y-vector'])
                                    z = float(self.gui.new_load['z-vector'])
                                    max_xyz = max(abs(x),abs(y),abs(z))
                                    if max_xyz == 0.:
                                        max_xyz = 0.1
                                    x = -x/max_xyz
                                    y = -y/max_xyz
                                    z = -z/max_xyz
                                    glVertex3f(node.coord[0][0] + x*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               node.coord[1][0] + y*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               node.coord[2][0] + z*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                                    glEnd()
                                    angle = np.pi/4
                                    if (x == 0) and (y == 0):
                                        x_arrow = x*np.cos(angle) - z*np.sin(angle)
                                        y_arrow = y
                                        z_arrow = x*np.sin(angle) + z*np.cos(angle)
                                    else:
                                        x_arrow = x*np.cos(angle) - y*np.sin(angle)
                                        y_arrow = x*np.sin(angle) + y*np.cos(angle)
                                        z_arrow = z
                                    glBegin(GL_LINES)
                                    glVertex3f(node.coord[0][0], node.coord[1][0], node.coord[2][0])
                                    glVertex3f(node.coord[0][0] + x_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               node.coord[1][0] + y_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               node.coord[2][0] + z_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                                    glEnd()
                                    angle = -np.pi/4
                                    if (x == 0) and (y == 0):
                                        x_arrow = x*np.cos(angle) - z*np.sin(angle)
                                        y_arrow = y
                                        z_arrow = x*np.sin(angle) + z*np.cos(angle)
                                    else:
                                        x_arrow = x*np.cos(angle) - y*np.sin(angle)
                                        y_arrow = x*np.sin(angle) + y*np.cos(angle)
                                        z_arrow = z
                                    glBegin(GL_LINES)
                                    glVertex3f(node.coord[0][0], node.coord[1][0], node.coord[2][0])
                                    glVertex3f(node.coord[0][0] + x_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               node.coord[1][0] + y_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               node.coord[2][0] + z_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                                    glEnd()
                                    if i == 0:
                                        n1 = [node.coord[0][0] + x*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                              node.coord[1][0] + y*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                              node.coord[2][0] + z*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius]
                                    else:
                                        n2 = [node.coord[0][0] + x*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                              node.coord[1][0] + y*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                              node.coord[2][0] + z*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius]
                                glBegin(GL_LINES)
                                glVertex3f(n1[0], n1[1], n1[2])
                                glVertex3f(n2[0], n2[1], n2[2])
                                glEnd()
                            glEndList()
                        else:
                            print('\n\tThere are elements in the elementset which are not BEAM2N or BEAM2N2D elements.')
                            print('\tNo load applied...')
                    else:
                        print('\n\tThere are elements in the nodeset which are not in the selected mesh')
                        print('\tNo load applied...')
                else:
                    print('\n\tNo elementset by that number ('+self.gui.new_load['Elementset']+').',end=' ')
                    print('\tNo load applied...')
            else:
                print('\n\t'+self.gui.new_load['Elementset'], 'is not an acceptable input for Elementset.')
                print('\tElementset needs to be specified as an integer.')
                print('\tNo load applied...')

        elif self.gui.new_load['Type'] == 'Torque':
            if self.gui.new_load['Nodeset'].isdigit():
                if int(self.gui.new_load['Nodeset']) in self.nodesets:
                    nodecheck = True
                    for node in self.nodesets[int(self.gui.new_load['Nodeset'])]:
                        if node not in self.meshes[self.gui.new_load['Mesh']].nodes:
                            nodecheck = False
                    if nodecheck == True:
                        self.meshes[self.gui.new_load['Mesh']].nodesets[int(self.gui.new_load['Nodeset'])] = \
                                                                            list(self.nodesets[int(self.gui.new_load['Nodeset'])].keys())
                        self.meshes[self.gui.new_load['Mesh']].solutions[self.gui.new_load['Solution']] \
                            ['Loads'][self.gui.new_load['Name']] = {'Nodeset': self.gui.new_load['Nodeset'],
                                'Torque': self.gui.new_load['Torque'], 'x-vector': self.gui.new_load['mx-vector'],
                                'y-vector': self.gui.new_load['my-vector'], 'z-vector': self.gui.new_load['mz-vector'],
                                'Type': self.gui.new_load['Type']}
                        print('\n\t', self.gui.new_load['Type'], 'load applied to nodeset',end=' ')
                        print(int(self.gui.new_load['Nodeset']), 'in', self.gui.new_load['Mesh'])
                        print('\tLoads in ('+self.gui.new_load['Mesh']+'):')
                        print('\t', self.meshes[self.gui.new_load['Mesh']].solutions[self.gui.new_load['Solution']]['Loads'])

                        self.meshes[self.gui.new_load['Mesh']].displayLists['solutions'][self.gui.new_load['Solution']] \
                                                                        ['loads'][self.gui.new_load['Name']] = glGenLists(1)
                        glNewList(self.meshes[self.gui.new_load['Mesh']].displayLists['solutions'][self.gui.new_load['Solution']] \
                                                                                ['loads'][self.gui.new_load['Name']], GL_COMPILE)
                        glLineWidth(9.0)
                        for node in self.nodesets[int(self.gui.new_load['Nodeset'])]:

                            origin = [ self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0],
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0], 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0] ]
                            length = np.sqrt((float(self.gui.new_load['mx-vector'])**2) + \
                                             (float(self.gui.new_load['my-vector'])**2) + \
                                             (float(self.gui.new_load['mz-vector'])**2))
                            mx = float(self.gui.new_load['mx-vector'])
                            my = float(self.gui.new_load['my-vector'])
                            mz = float(self.gui.new_load['mz-vector'])

                            if abs(mx) < 0.001 and abs(my) > 0.001:
                                n1_offset = np.array([origin[0]-1, origin[1], origin[2]])
                                n2_offset = np.array([origin[0]+mx-1, origin[1]+my, origin[2]+mz])
                            else:
                                n1_offset = np.array([origin[0], origin[1]+1, origin[2]])
                                n2_offset = np.array([origin[0]+mx, origin[1]+my+1, origin[2]+mz])
                            mv = np.array([mx, my, mz])
                            xu = mv/length
                            n_offset = n1_offset + 0.5*(n2_offset-n1_offset)
                            ov = n_offset - np.array([origin[0],origin[1],origin[2]])
                            yv = ov - np.dot(ov,xu)*xu
                            mag = sqrt(yv[0]**2 + yv[1]**2 + yv[2]**2)
                            if mag == 0.:
                                yu = yv
                            else:
                                yu = yv/mag
                            zu = np.cross(xu, yu)

                            scale = 0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius
                            vertices = []
                            arrow = []
                            for v in range(18):
                                d = 24/(v+1)
                                vc = np.cos(2*np.pi/d)
                                vs = np.sin(2*np.pi/d)
                                vertices.append([ origin[0]+vs*yu[0]*scale+vc*zu[0]*scale,
                                                  origin[1]+vs*yu[1]*scale+vc*zu[1]*scale,
                                                  origin[2]+vs*yu[2]*scale+vc*zu[2]*scale ])
                                if v == 1:
                                    arrow.append([ origin[0]+vs*yu[0]*1.3*scale+vc*zu[0]*1.3*scale,
                                                   origin[1]+vs*yu[1]*1.3*scale+vc*zu[1]*1.3*scale,
                                                   origin[2]+vs*yu[2]*1.3*scale+vc*zu[2]*1.3*scale ])
                                    arrow.append([ origin[0]+vs*yu[0]*0.7*scale+vc*zu[0]*0.7*scale,
                                                   origin[1]+vs*yu[1]*0.7*scale+vc*zu[1]*0.7*scale,
                                                   origin[2]+vs*yu[2]*0.7*scale+vc*zu[2]*0.7*scale ])
                            glColor3f(0.7, 0.15, 0.15)
                            for v in range(17):
                                glBegin(GL_LINES)
                                glVertex3f(vertices[v][0],vertices[v][1],vertices[v][2])
                                glVertex3f(vertices[v+1][0],vertices[v+1][1],vertices[v+1][2])
                                glEnd()
                            glBegin(GL_LINES)
                            glVertex3f(vertices[0][0],vertices[0][1],vertices[0][2])
                            glVertex3f(arrow[0][0],arrow[0][1],arrow[0][2])
                            glEnd()
                            glBegin(GL_LINES)
                            glVertex3f(vertices[0][0],vertices[0][1],vertices[0][2])
                            glVertex3f(arrow[1][0],arrow[1][1],arrow[1][2])
                            glEnd()

                            glBegin(GL_LINES)
                            glColor3f(0.7, 0.15, 0.15)
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0],
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0], 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0])
                            x = float(self.gui.new_load['mx-vector'])
                            y = float(self.gui.new_load['my-vector'])
                            z = float(self.gui.new_load['mz-vector'])
                            max_xyz = max(abs(x),abs(y),abs(z))
                            if max_xyz == 0.:
                                max_xyz = 0.1
                            x = -x/max_xyz
                            y = -y/max_xyz
                            z = -z/max_xyz
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0] \
                                        +x*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0] \
                                        +y*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0] \
                                        +z*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                            glEnd()
                            angle = np.pi/4
                            if (x == 0) and (y == 0):
                                x_arrow = x*np.cos(angle) - z*np.sin(angle)
                                y_arrow = y
                                z_arrow = x*np.sin(angle) + z*np.cos(angle)
                            else:
                                x_arrow = x*np.cos(angle) - y*np.sin(angle)
                                y_arrow = x*np.sin(angle) + y*np.cos(angle)
                                z_arrow = z
                            glBegin(GL_LINES)
                            glColor3f(0.7, 0.15, 0.15)
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0],
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0], 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0])
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0] \
                                        +x_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0] \
                                        +y_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0] \
                                        +z_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                            glEnd()
                            angle = np.pi/4
                            if (x == 0) and (y == 0):
                                x_arrow = x*np.cos(angle) - z*np.sin(angle)
                                y_arrow = y
                                z_arrow = x*np.sin(angle) + z*np.cos(angle)
                            else:
                                x_arrow = x*np.cos(angle) - y*np.sin(angle)
                                y_arrow = x*np.sin(angle) + y*np.cos(angle)
                                z_arrow = z
                            glBegin(GL_LINES)
                            glColor3f(0.7, 0.15, 0.15)
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0] \
                                        +x*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0] \
                                        +y*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0] \
                                        +z*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                            glVertex3f(self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[0][0] \
                                        +x*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius \
                                        +x_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[1][0] \
                                        +y*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius \
                                        +y_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                       self.nodesets[int(self.gui.new_load['Nodeset'])][node].coord[2][0] \
                                        +z*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius \
                                        +z_arrow*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                            glEnd()
                        glEndList()
                    else:
                        print('\n\tThere are nodes in the nodeset that are not in the selected mesh')
                        print('\tNo load applied...')
                else:
                    print('\n\tNo nodeset by that number ('+self.gui.new_load['Nodeset']+').',end=' ')
                    print('\tNo load applied...')
            else:
                print('\n\t'+self.gui.new_load['Nodeset'], 'is not an acceptable input for Nodeset.')
                print('\tNodeset needs to be specified as an integer.')
                print('\tNo load applied...')

        elif self.gui.new_load['Type'] == 'Gravity':
            if self.gui.new_load['Elementset'].isdigit():
                if int(self.gui.new_load['Elementset']) in self.elementsets:
                    elementcheck = True
                    for element in self.elementsets[int(self.gui.new_load['Elementset'])]:
                        if element not in self.meshes[self.gui.new_load['Mesh']].elements:
                            elementcheck = False
                    if elementcheck == True:
                        self.meshes[self.gui.new_load['Mesh']].elementsets[int(self.gui.new_load['Elementset'])] = \
                                                                            list(self.elementsets[int(self.gui.new_load['Elementset'])].keys())
                        self.meshes[self.gui.new_load['Mesh']].solutions[self.gui.new_load['Solution']] \
                            ['Loads'][self.gui.new_load['Name']] = {'Elementset': self.gui.new_load['Elementset'],
                                'Acceleration': self.gui.new_load['Acceleration'], 'x-vector': self.gui.new_load['x-vector'],
                                'y-vector': self.gui.new_load['y-vector'], 'z-vector': self.gui.new_load['z-vector'],
                                'Type': self.gui.new_load['Type']}
                        print('\n\t', self.gui.new_load['Type'], 'load applied to elementset',end=' ')
                        print(int(self.gui.new_load['Elementset']), 'in', self.gui.new_load['Mesh'])
                        print('\tLoads in ('+self.gui.new_load['Mesh']+'):')
                        print('\t', self.meshes[self.gui.new_load['Mesh']].solutions[self.gui.new_load['Solution']]['Loads'])

                        self.meshes[self.gui.new_load['Mesh']].displayLists['solutions'][self.gui.new_load['Solution']] \
                                                                        ['loads'][self.gui.new_load['Name']] = glGenLists(1)
                        glNewList(self.meshes[self.gui.new_load['Mesh']].displayLists['solutions'][self.gui.new_load['Solution']] \
                                                                                ['loads'][self.gui.new_load['Name']], GL_COMPILE)
                        number_of_elements = len(self.elementsets[int(self.gui.new_load['Elementset'])])
                        number_of_load_arrows = 0
                        all_elements = False
                        if number_of_elements < 12:
                            all_elements = True
                        else:
                            number_of_load_arrows = number_of_elements/4
                        glLineWidth(9.0)
                        glColor3f(0.7, 0.15, 0.15)
                        count = 0
                        for element in self.elementsets[int(self.gui.new_load['Elementset'])]:
                            if count == number_of_load_arrows:
                                if self.elementsets[int(self.gui.new_load['Elementset'])][element].type in ['ROD2N','ROD2N2D','BEAM2N','BEAM2N2D']:
                                    start_vector = [self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[1].coord[0][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0])/2., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[1].coord[1][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0])/2., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[1].coord[2][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0])/2.]
                                elif self.elementsets[int(self.gui.new_load['Elementset'])][element].type in ['TRI3N','TRI6N']:
                                    start_vector = [self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[1].coord[0][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0])/3. + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[2].coord[0][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0])/3., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[1].coord[1][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0])/3. + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[2].coord[1][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0])/3., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[1].coord[2][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0])/3. + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[2].coord[2][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0])/3.]
                                elif self.elementsets[int(self.gui.new_load['Elementset'])][element].type in ['TET4N','TET10N']:
                                    start_vector = [self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[1].coord[0][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0])/3. + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[2].coord[0][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0])/3. + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[3].coord[0][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0])/3., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[1].coord[1][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0])/3. + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[2].coord[1][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0])/3. + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[3].coord[1][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0])/3., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[1].coord[2][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0])/3. + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[2].coord[2][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0])/3. + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[3].coord[2][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0])/3.]
                                elif self.elementsets[int(self.gui.new_load['Elementset'])][element].type == 'QUAD4N':
                                    start_vector = [self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[2].coord[0][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0])/2., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[2].coord[1][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0])/2., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[2].coord[2][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0])/2.]
                                elif self.elementsets[int(self.gui.new_load['Elementset'])][element].type == 'QUAD8N':
                                    start_vector = [self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[4].coord[0][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0])/2., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[4].coord[1][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0])/2., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[4].coord[2][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0])/2.]
                                elif self.elementsets[int(self.gui.new_load['Elementset'])][element].type in ['HEX8N','HEX20N']:
                                    start_vector = [self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[6].coord[0][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[0][0])/2., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[6].coord[1][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[1][0])/2., 
                                                   self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0] + \
                                                    (self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[6].coord[2][0] - \
                                                     self.elementsets[int(self.gui.new_load['Elementset'])][element].nodes[0].coord[2][0])/2.]
                                else:
                                    pass

                                glBegin(GL_LINES)
                                glColor3f(0.7, 0.15, 0.15)
                                glVertex3f(start_vector[0], start_vector[1], start_vector[2])
                                x = float(self.gui.new_load['x-vector'])
                                y = float(self.gui.new_load['y-vector'])
                                z = float(self.gui.new_load['z-vector'])
                                max_xyz = max(abs(x),abs(y),abs(z))
                                if max_xyz == 0.:
                                    max_xyz = 0.1
                                x = -x/max_xyz
                                y = -y/max_xyz
                                z = -z/max_xyz
                                glVertex3f(start_vector[0] - x*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                           start_vector[1] - y*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                           start_vector[2] - z*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                                glEnd()
                                angle = [np.pi/4, -np.pi/4]
                                if (x == 0) and (y == 0):
                                    x_arrow = [x*np.cos(angle[0]) - z*np.sin(angle[0]), x*np.cos(angle[1]) - z*np.sin(angle[1])]
                                    y_arrow = [y, y]
                                    z_arrow = [x*np.sin(angle[0]) + z*np.cos(angle[0]), x*np.sin(angle[1]) + z*np.cos(angle[1])]
                                else:
                                    x_arrow = [x*np.cos(angle[0]) - y*np.sin(angle[0]), x*np.cos(angle[1]) - y*np.sin(angle[1])]
                                    y_arrow = [x*np.sin(angle[0]) + y*np.cos(angle[0]), x*np.sin(angle[0]) + y*np.cos(angle[0])]
                                    z_arrow = [z, z]
                                for i in range(2):
                                    glBegin(GL_LINES)
                                    glColor3f(0.7, 0.15, 0.15)
                                    glVertex3f(start_vector[0] - x*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               start_vector[1] - y*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               start_vector[2] - z*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                                    glVertex3f(start_vector[0] - x*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius \
                                                +x_arrow[i]*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               start_vector[1] - y*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius \
                                                +y_arrow[i]*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius, 
                                               start_vector[2] - z*0.1*self.meshes[self.gui.new_load['Mesh']].viewRadius \
                                                +z_arrow[i]*0.02*self.meshes[self.gui.new_load['Mesh']].viewRadius)
                                    glEnd()
                                if all_elements:
                                    number_of_load_arrows += 1
                                else:
                                    number_of_load_arrows += 4
                            else:
                                pass
                            count += 1
                        glEndList()
                    else:
                        print('\n\tThere are elements in the elementset that are not in the selected mesh')
                        print('\tNo load applied...')
                else:
                    print('\n\tNo elementset by that number ('+self.gui.new_load['Elementset']+').',end=' ')
                    print('\tNo load applied...')
            else:
                print('\n\t'+self.gui.new_load['Elementset'], 'is not an acceptable input for Elementset.')
                print('\tElementset needs to be specified as an integer.')
                print('\tNo load applied...')
            
        else:
            pass


    def writeSolFile(self,mesh):
        '''
    Writes *.sol-file for the solFEM module.
    '''
        if not self.meshes[mesh].sections_applied:
            print('\n\tMust apply section to all elements in mesh.')
            print('\tNo *.sol-file written.')
            return

        # check elements for specified beam orientation and
        # create new element sets for the ones that have one
        beam_orients = {}
        for element in self.meshes[mesh].elements:
            if hasattr(self.meshes[mesh].elements[element],'orientation'):
                if len(beam_orients) == 0:
                    beam_orients['beams-'+str(len(beam_orients)+1)] = {'elements': {element: self.meshes[mesh].elements[element]},
                                                                       'x-vec': self.meshes[mesh].elements[element].orientation['x-vec'],
                                                                       'y-vec': self.meshes[mesh].elements[element].orientation['y-vec'],
                                                                       'type': self.meshes[mesh].elements[element].type}
                else:
                    same = False
                    for beams in beam_orients:
                        if beam_orients[beams]['x-vec'].dot(self.meshes[mesh].elements[element].orientation['x-vec']) in [-1., 1.] and \
                                beam_orients[beams]['y-vec'].dot(self.meshes[mesh].elements[element].orientation['y-vec']) in [-1., 1.] and \
                                self.meshes[mesh].elements[element].type == beam_orients[beams]['type']:
                            beam_orients[beams]['elements'][element] = self.meshes[mesh].elements[element]
                            same = True
                    if not same:
                        beam_orients['beams-'+str(len(beam_orients)+1)] = {'elements': {element: self.meshes[mesh].elements[element]},
                                                                           'x-vec': self.meshes[mesh].elements[element].orientation['x-vec'],
                                                                           'y-vec': self.meshes[mesh].elements[element].orientation['y-vec'],
                                                                           'type': self.meshes[mesh].elements[element].type}
        for beams in beam_orients:
            beam_orients[beams]['elementset'] = max(self.elementsets)+1
            self.elementsets[max(self.elementsets)+1] = beam_orients[beams]['elements']

        nodeset_all = self.meshes[mesh].nodes.keys()
        nodeset_all = sorted(nodeset_all)
        nodeset_all_number = 999
        nodeset_all_exists = False
        for nodeset in self.nodesets:
            tmpset = self.nodesets[nodeset].keys()
            if nodeset_all == sorted(tmpset):
                nodeset_all_number = nodeset
                nodeset_all_exists = True
        if not nodeset_all_exists:
            self.nodesets[999] = {}
            for node in self.meshes[mesh].nodes:
                self.nodesets[999][node] = self.meshes[mesh].nodes[node]

        elementset_all = self.meshes[mesh].elements.keys()
        elementset_all = sorted(elementset_all)
        elementset_all_number = 999
        elementset_all_exists = False
        for elementset in self.elementsets:
            tmpset = self.elementsets[elementset].keys()
            if elementset_all == sorted(tmpset):
                elementset_all_number = elementset
                elementset_all_exists = True
        if not elementset_all_exists:
            self.elementsets[999] = {}
            for element in self.meshes[mesh].elements:
                self.elementsets[999][element] = self.meshes[mesh].elements[element]


        # start writing to file
        if os.path.exists(self.gui.new_solfile['Name']+'.sol'):
            print('\n\tOverwriting solution file '+self.gui.new_solfile['Name']+'.sol\n')
        else:
            print('\n\tWriting solfile: '+self.gui.new_solfile['Name']+'.sol')
        fobj = open(self.gui.new_solfile['Name']+'.sol', 'w')

        n_damp = 1
        dampings = {}
        # Write in all the solutions
        for solution in self.gui.new_solfile['Solution']:
            fobj.write('#\n#\n#------------------------------------\n')
            fobj.write('SOLUTION, '+solution+', '+self.meshes[mesh].solutions[solution]['Type']+'\n')
            fobj.write('#------------------------------------\n')
            fobj.write('\tMESHES, '+str(elementset_all_number)+'\n')
            for load in self.meshes[mesh].solutions[solution]['Loads']:
                fobj.write('\tLOADS, '+load+'\n')
            for boundary in self.meshes[mesh].solutions[solution]['Boundaries']:
                fobj.write('\tBOUNDARIES, '+boundary+'\n')
            for constraint in self.meshes[mesh].solutions[solution]['Constraints']:
                fobj.write('\tCONSTRAINTS, '+constraint+'\n')
            if self.meshes[mesh].solutions[solution]['Type'] in ['ModalDynamic', 'SteadyState', 'JointHarmonic']:
                fobj.write('\tDAMPINGS, damp_'+str(n_damp)+'\n')
                dampings[solution] = n_damp
                n_damp += 1
            if self.meshes[mesh].solutions[solution]['Type'] == 'SteadyState':
                freq = self.gui.new_solfile['Solution'][solution].get('frequency')
                if not freq:
                    freq = self.meshes[mesh].solutions[solution].get('Frequency', '0.0, 100.0, 20, 3')
                fobj.write('\tFREQUENCY, '+str(freq)+'\n')
            if self.meshes[mesh].solutions[solution]['Type'] == 'JointHarmonic':
                freq = self.meshes[mesh].solutions[solution].get('Frequency', '1.0, 500.0, 12, 1')
                fobj.write('\tFREQUENCY, '+str(freq)+'\n')
                joint = self.meshes[mesh].solutions[solution].get('Joint', {})
                ses = getattr(self.meshes[mesh], 'superelements', {}) or {}
                if not ses and joint.get('Retain'):
                    fobj.write('\tRETAIN, '+str(joint['Retain'])+'\n')
                if joint.get('Modes'):
                    fobj.write('\tMODES, '+str(joint['Modes'])+'\n')
                if joint.get('Harmonics'):
                    fobj.write('\tHARMONICS, '+str(joint['Harmonics'])+'\n')
                if ses:
                    for se_id in sorted(ses):
                        se = ses[se_id]
                        bounds = ', '.join(str(n) for n in se.get('boundaries') or [])
                        if not bounds:
                            continue
                        fallback = self.meshes[mesh].solutions[solution].get('Zeta', 0.02)
                        fobj.write('\tZETA, %s, %s\n' % (
                            se.get('id', se_id), se.get('damping', fallback)))
                        fobj.write('\tSUPERELEMENT, %s, %s, %s\n' % (
                            se.get('id', se_id), se.get('elementset'), bounds))
                else:
                    zeta = self.meshes[mesh].solutions[solution].get('Zeta', '0.02')
                    fobj.write('\tZETA, '+str(zeta)+'\n')
                conns = joint.get('Connections') or []
                if conns:
                    for i, conn in enumerate(conns, start=1):
                        tol = conn.get('tolerance', '0.1')
                        if conn.get('bolt_a') and conn.get('bolt_b'):
                            fobj.write('\tBOLT, %s, %s, %s, %s, %d\n' % (
                                conn['bolt_a'], conn['bolt_b'], tol,
                                conn.get('preload', '0'), i))
                        if conn.get('contact_a') and conn.get('contact_b'):
                            fobj.write('\tCONTACT, %s, %s, %s, %s, %d\n' % (
                                conn['contact_a'], conn['contact_b'], tol,
                                conn.get('penalty', '1e5'), i))
                else:
                    if joint.get('Bolt A') and joint.get('Bolt B'):
                        fobj.write('\tBOLT, %s, %s, %s, %s\n' % (
                            joint['Bolt A'], joint['Bolt B'],
                            joint.get('Tolerance', '1e-4'), joint.get('Preload', '0')))
                    if joint.get('Contact A') and joint.get('Contact B'):
                        fobj.write('\tCONTACT, %s, %s, %s, %s\n' % (
                            joint['Contact A'], joint['Contact B'],
                            joint.get('Tolerance', '1e-4'), joint.get('Penalty', '1e6')))
                if joint.get('Base set'):
                    fobj.write('\tBASE, '+str(joint['Base set'])+', '+str(joint.get('Base dof', '2'))+', '+str(joint.get('Base accel', '1.0'))+'\n')
                if joint.get('Levels'):
                    fobj.write('\tLEVELS, '+str(joint['Levels'])+'\n')
            fobj.write('#------------------------------------\n')
            fobj.write('RESULTS, '+solution+'\n')
            fobj.write('#------------------------------------')
            for result in self.gui.new_solfile['Solution'][solution]:
                if result in ['disp', 'velc', 'accl', 'nodf']:
                    towrite = ''
                    if result == 'disp':
                        towrite += '\n\tDISPLACEMENT'
                    if result == 'velc':
                        towrite += '\n\tVELOCITY'
                    if result == 'accl':
                        towrite += '\n\tACCELERATION'
                    if result == 'nodf':
                        towrite += '\n\tNODEFORCE'
                    if 'plot' in self.gui.new_solfile['Solution'][solution][result]:
                        if self.gui.new_solfile['Solution'][solution][result]['plot'] == 'All':
                            towrite += ', plot, '+str(nodeset_all_number)
                        else:
                            towrite += ', plot, '+str(self.gui.new_solfile['Solution'][solution][result]['plot'])
                    if 'text' in self.gui.new_solfile['Solution'][solution][result]:
                        if self.gui.new_solfile['Solution'][solution][result]['text'] == 'All':
                            towrite += ', text, '+str(nodeset_all_number)
                        else:
                            towrite += ', text, '+str(self.gui.new_solfile['Solution'][solution][result]['text'])
                    if ',' in towrite:
                        fobj.write(towrite)
                if result in ['elmf', 'strs', 'strn']:
                    towrite = ''
                    if result == 'elmf':
                        towrite += '\n\tELEMENTFORCE'
                    if result == 'strs':
                        towrite += '\n\tSTRESS'
                    if result == 'strn':
                        towrite += '\n\tSTRAIN'
                    if 'plot' in self.gui.new_solfile['Solution'][solution][result]:
                        if self.gui.new_solfile['Solution'][solution][result]['plot'] == 'All':
                            towrite += ', plot, '+str(elementset_all_number)
                        else:
                            towrite += ', plot, '+str(self.gui.new_solfile['Solution'][solution][result]['plot'])
                    if 'text' in self.gui.new_solfile['Solution'][solution][result]:
                        if self.gui.new_solfile['Solution'][solution][result]['text'] == 'All':
                            towrite += ', text, '+str(elementset_all_number)
                        else:
                            towrite += ', text, '+str(self.gui.new_solfile['Solution'][solution][result]['text'])
                    if ',' in towrite:
                        fobj.write(towrite)
                if result == 'modes':
                    fobj.write('\n\tMODESHAPES, '+str(self.gui.new_solfile['Solution'][solution][result]['plot']))
                if result == 'sed':
                    fobj.write('\n\tENERGYDENSITY')
            fobj.write('\n#\n#\n')
        fobj.write('#\n#\n#\n')

        # Define materials
        materials = {}
        for section in self.meshes[mesh].sections:
            if 'Material' in self.sections[section]:
                materials[self.sections[section]['Material']] = self.materials[self.sections[section]['Material']]
        for material in materials:
            fobj.write('MATERIAL, Isotropic, '+material+', '+str(self.materials[material]['Elasticity'])+', '+ \
                        str(self.materials[material]['Poisson ratio'])+', '+str(self.materials[material]['Density'])+'\n')
        fobj.write('#\n#\n#\n')

        # Define sections
        for element in self.meshes[mesh].elements:
            elm = self.meshes[mesh].elements[element]
            if elm.section not in self.sections:
                print('\n\tElement', element, 'has no section. It was skipped when writing the sol file.')
                continue
            if elm.type in ['ROD2N', 'ROD2N2D']:
                self.sections[elm.section]['Type'] = 'RodSect'
            elif self.meshes[mesh].elements[element].type in ['BEAM2N', 'BEAM2N2D']:
                self.sections[self.meshes[mesh].elements[element].section]['Type'] = 'BeamSect'
            elif self.meshes[mesh].elements[element].type in ['TRI3N', 'TRI6N', 'QUAD4N', 'QUAD8N']:
                self.sections[self.meshes[mesh].elements[element].section]['Type'] = 'PlaneSect'
            elif self.meshes[mesh].elements[element].type in ['SHELL3N', 'SHELL4N', 'SHELL6N', 'SHELL8N']:
                self.sections[self.meshes[mesh].elements[element].section]['Type'] = 'ShellSect'
            elif self.meshes[mesh].elements[element].type in ['TET4N', 'TET10N', 'HEX8N', 'HEX20N']:
                self.sections[self.meshes[mesh].elements[element].section]['Type'] = 'SolidSect'
            elif self.meshes[mesh].elements[element].type in ['MASS1N', 'MASS1N2D']:
                self.sections[self.meshes[mesh].elements[element].section]['Type'] = 'MassSect'
            else:
                print('\n\tSection:', self.meshes[mesh].elements[element].section, 'applied to unknown type of element.')

        for section in self.sections:
            if 'Type' in self.sections[section]:
                fobj.write('SECTION, '+str(self.sections[section]['Type'])+', '+ \
                            str(self.sections[section]['Number']))
                if self.sections[section]['Type'] == 'MassSect':
                    fobj.write(', '+str(self.sections[section]['mx']))
                    fobj.write(', '+str(self.sections[section]['my']))
                    fobj.write(', '+str(self.sections[section]['mz']))
                    fobj.write(', '+str(self.sections[section]['mrx']))
                    fobj.write(', '+str(self.sections[section]['mry']))
                    fobj.write(', '+str(self.sections[section]['mrz']))
                else:
                    fobj.write(', '+str(self.sections[section]['Material']))
                if self.sections[section]['Type'] == 'SolidSect':
                    pass
                elif self.sections[section]['Type'] == 'RodSect':
                    fobj.write(', '+str(self.sections[section]['Area (Rod or Beam)']))
                    if 'Cross section' in self.sections[section]:
                        fobj.write(', CrossSection, '+str(self.sections[section]['Cross section']['Type']))
                        if self.sections[section]['Cross section']['Type'] == 'Rectangle':
                            fobj.write(', '+str(self.sections[section]['Cross section']['width, w']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['inner width, iw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['inner height, ih']))
                        elif self.sections[section]['Cross section']['Type'] == 'Circle':
                            fobj.write(', '+str(self.sections[section]['Cross section']['radius, r']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['inner radius, ir']))
                        elif self.sections[section]['Cross section']['Type'] == 'L-Beam':
                            fobj.write(', '+str(self.sections[section]['Cross section']['side thickness, st']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom width, bw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom thickness, bt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                        elif self.sections[section]['Cross section']['Type'] == 'I-Beam':
                            fobj.write(', '+str(self.sections[section]['Cross section']['top width, tw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['top thickness, tt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['middle thickness, mt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom width, bw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom thickness, bt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                        elif self.sections[section]['Cross section']['Type'] == 'C-Beam':
                            fobj.write(', '+str(self.sections[section]['Cross section']['top width, tw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['top thickness, tt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['middle thickness, mt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom width, bw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom thickness, bt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                        elif self.sections[section]['Cross section']['Type'] == 'T-Beam':
                            fobj.write(', '+str(self.sections[section]['Cross section']['top width, tw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['top thickness, tt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['middle thickness, mt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                elif self.sections[section]['Type'] == 'BeamSect':
                    fobj.write(', '+str(self.sections[section]['Area (Rod or Beam)'])+', '+ \
                            str(self.sections[section]['Izz (Beam)'])+', '+str(self.sections[section]['Iyy (Beam 3D)']))
                    if 'Cross section' in self.sections[section]:
                        fobj.write(', CrossSection, '+str(self.sections[section]['Cross section']['Type']))
                        if self.sections[section]['Cross section']['Type'] == 'Rectangle':
                            fobj.write(', '+str(self.sections[section]['Cross section']['width, w']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['inner width, iw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['inner height, ih']))
                        elif self.sections[section]['Cross section']['Type'] == 'Circle':
                            fobj.write(', '+str(self.sections[section]['Cross section']['radius, r']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['inner radius, ir']))
                        elif self.sections[section]['Cross section']['Type'] == 'L-Beam':
                            fobj.write(', '+str(self.sections[section]['Cross section']['side thickness, st']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom width, bw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom thickness, bt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                        elif self.sections[section]['Cross section']['Type'] == 'I-Beam':
                            fobj.write(', '+str(self.sections[section]['Cross section']['top width, tw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['top thickness, tt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['middle thickness, mt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom width, bw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom thickness, bt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                        elif self.sections[section]['Cross section']['Type'] == 'C-Beam':
                            fobj.write(', '+str(self.sections[section]['Cross section']['top width, tw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['top thickness, tt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['middle thickness, mt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom width, bw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['bottom thickness, bt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                        elif self.sections[section]['Cross section']['Type'] == 'T-Beam':
                            fobj.write(', '+str(self.sections[section]['Cross section']['top width, tw']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['top thickness, tt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['middle thickness, mt']))
                            fobj.write(', '+str(self.sections[section]['Cross section']['height, h']))
                elif self.sections[section]['Type'] in ['PlaneSect', 'ShellSect']:
                    thick = self.sections[section].get('Thickness',
                                                       self.sections[section].get('Thickness (2D)', 0.))
                    fobj.write(', '+str(thick))
                else:
                    pass
                fobj.write('\n')
        fobj.write('#\n#\n#\n')

        # Define beam orientations
        for beams in beam_orients:
            fobj.write('BEAMORIENT, '+beam_orients[beams]['type']+', '+beams+', '+str(beam_orients[beams]['elementset'])+ \
                        ', '+str(beam_orients[beams]['x-vec'][0])+', '+str(beam_orients[beams]['x-vec'][1])+', '+str(beam_orients[beams]['x-vec'][2])+ \
                        ', '+str(beam_orients[beams]['y-vec'][0])+', '+str(beam_orients[beams]['y-vec'][1])+', '+str(beam_orients[beams]['y-vec'][2]))
            fobj.write('\n')
        fobj.write('#\n#\n#\n')

        # Define constraints
        for solution in self.gui.new_solfile['Solution']:
            for constraint in self.meshes[mesh].solutions[solution]['Constraints']:
                fobj.write('CONSTRAINT, '+self.meshes[mesh].solutions[solution]['Constraints'][constraint]['Type']+', '+constraint)
                fobj.write(', '+str(self.meshes[mesh].solutions[solution]['Constraints'][constraint]['Nodeset1'])+', '+ \
                            str(self.meshes[mesh].solutions[solution]['Constraints'][constraint]['Nodeset2']))
                if self.meshes[mesh].solutions[solution]['Constraints'][constraint]['Type'] == 'TouchLock':
                    fobj.write(', '+str(self.meshes[mesh].solutions[solution]['Constraints'][constraint]['Tolerance']))
                for dof in self.meshes[mesh].solutions[solution]['Constraints'][constraint]['DOFs']:
                    fobj.write(', '+str(dof))
                fobj.write('\n')
        fobj.write('#\n#\n#\n')

        # Define boundaries
        for solution in self.gui.new_solfile['Solution']:
            for boundary in self.meshes[mesh].solutions[solution]['Boundaries']:
                fobj.write('BOUNDARY, '+self.meshes[mesh].solutions[solution]['Boundaries'][boundary]['Type']+', '+ \
                 boundary+', '+str(self.meshes[mesh].solutions[solution]['Boundaries'][boundary]['Nodeset'])+', '+ \
                 str(self.meshes[mesh].solutions[solution]['Boundaries'][boundary]['Displacement']))
                for DOF in range(len(self.meshes[mesh].solutions[solution]['Boundaries'][boundary]['DOFs'])):
                    fobj.write(', '+str(self.meshes[mesh].solutions[solution]['Boundaries'][boundary]['DOFs'][DOF]))
                fobj.write('\n')
        fobj.write('#\n#\n#\n')

        # Define loads
        for solution in self.gui.new_solfile['Solution']:
            for load in self.meshes[mesh].solutions[solution]['Loads']:
                fobj.write('LOAD, '+self.meshes[mesh].solutions[solution]['Loads'][load]['Type']+', '+load)
                if self.meshes[mesh].solutions[solution]['Loads'][load]['Type'] == 'Gravity':
                    fobj.write(', '+str(self.meshes[mesh].solutions[solution]['Loads'][load]['Elementset'])+', '+ \
                                str(self.meshes[mesh].solutions[solution]['Loads'][load]['Acceleration'])+', ')
                elif self.meshes[mesh].solutions[solution]['Loads'][load]['Type'] == 'ForceDistributed':
                    fobj.write(', '+str(self.meshes[mesh].solutions[solution]['Loads'][load]['Elementset'])+', '+ \
                                str(self.meshes[mesh].solutions[solution]['Loads'][load]['Force/Length'])+', ')
                elif self.meshes[mesh].solutions[solution]['Loads'][load]['Type'] == 'Torque':
                    fobj.write(', '+str(self.meshes[mesh].solutions[solution]['Loads'][load]['Nodeset'])+', '+ \
                                str(self.meshes[mesh].solutions[solution]['Loads'][load]['Torque'])+', ')
                else:
                    fobj.write(', '+str(self.meshes[mesh].solutions[solution]['Loads'][load]['Nodeset'])+', '+ \
                                str(self.meshes[mesh].solutions[solution]['Loads'][load]['Force'])+', ')
                fobj.write(str(self.meshes[mesh].solutions[solution]['Loads'][load]['x-vector'])+', '+ \
                            str(self.meshes[mesh].solutions[solution]['Loads'][load]['y-vector'])+', '+ \
                            str(self.meshes[mesh].solutions[solution]['Loads'][load]['z-vector']))
                fobj.write('\n')
        fobj.write('#\n#\n#\n')
        
        # Dampings if ModalDynamic / SteadyState / JointHarmonic
        n_damp = 1
        t_damp = {}
        for solution in self.gui.new_solfile['Solution']:
            sol_type = self.meshes[mesh].solutions[solution]['Type']
            if sol_type in ['ModalDynamic', 'SteadyState', 'JointHarmonic']:
                fobj.write('DAMPING')
                if sol_type == 'JointHarmonic':
                    ses = getattr(self.meshes[mesh], 'superelements', {}) or {}
                    if ses:
                        first = ses[sorted(ses)[0]]
                        zeta = first.get('damping', self.meshes[mesh].solutions[solution].get('Zeta', '0.02'))
                    else:
                        zeta = self.meshes[mesh].solutions[solution].get('Zeta', '0.02')
                    fobj.write(', Viscous, damp_'+str(dampings[solution])+', '+str(zeta)+'\n')
                    continue
                try:
                    float(self.gui.new_solfile['Solution'][solution]['dampratio'])
                except ValueError:
                    fobj.write(', Frequency, damp_'+str(dampings[solution])+'\n')
                    t_damp[solution] = self.gui.new_solfile['Solution'][solution]['dampratio']
                except KeyError:
                    fobj.write(', Viscous, damp_'+str(dampings[solution])+', 0.02\n')
                else:
                    fobj.write(', Viscous, damp_'+str(dampings[solution])+', '+self.gui.new_solfile['Solution'][solution]['dampratio']+'\n')
        fobj.write('#\n#\n#\n')

        # Tables if ModalDynamic (time histories); SteadyState only needs damping tables
        tab_num = 1
        for solution in self.gui.new_solfile['Solution']:
            if self.meshes[mesh].solutions[solution]['Type'] in ['ModalDynamic', 'SteadyState']:
                if solution in t_damp:
                    fobj.write('TABLE, DampingRatio, '+str(tab_num)+', damp_'+str(dampings[solution])+', '+t_damp[solution]+'\n')
                    tab_num += 1
            if self.meshes[mesh].solutions[solution]['Type'] == 'ModalDynamic':
                for load in self.meshes[mesh].solutions[solution]['Loads']:
                    fobj.write('TABLE, '+self.meshes[mesh].solutions[solution]['Loads'][load]['Type']+', '+str(tab_num))
                    fobj.write(', '+load+', '+self.gui.new_solfile['Solution'][solution]['forcetable']+'\n')
                    tab_num += 1
        fobj.write('#\n#\n#\n')

        # List up all nodesets and element sets
        for nodeset in self.nodesets:
            fobj.write('SET_NODES, '+str(nodeset))
            previous = None
            preprevious = None
            summing = False
            stripe = False
            nodes = self.nodesets[nodeset].keys()
            nodes = sorted(nodes)
            for node in nodes:
                if (node-1) == previous:
                    if summing == False:
                        if node == nodes[-1]:
                            fobj.write(', '+str(node))
                        else:
                            summing = True
                    else:
                        if (node-2) == preprevious:
                            if stripe == False:
                                fobj.write(' - ')
                                stripe = True
                                if node == nodes[-1]:
                                    fobj.write(str(node))
                            elif node == nodes[-1]:
                                fobj.write(str(node))
                            else:
                                pass
                        elif node == nodes[-1]:
                            fobj.write(str(node))
                        else:
                            pass
                else:
                    if summing == True:
                        summing = False
                        if (node-2) != preprevious:
                            if stripe == True:
                                fobj.write(str(previous)+', '+str(node))
                            if stripe == False:
                                fobj.write(', '+str(previous)+', '+str(node))
                        stripe = False
                    else:
                        fobj.write(', '+str(node))
                preprevious = previous
                previous = node
            fobj.write('\n')
        fobj.write('#\n#\n#\n')

        for elementset in self.elementsets:
            fobj.write('SET_ELEMENTS, '+str(elementset))
            previous = None
            preprevious = None
            summing = False
            stripe = False
            elements = self.elementsets[elementset].keys()
            elements = sorted(elements)
            for element in elements:
                if (element-1) == previous:
                    if summing == False:
                        if element == elements[-1]:
                            fobj.write(', '+str(element))
                        else:
                            summing = True
                    else:
                        if (element-2) == preprevious:
                            if stripe == False:
                                fobj.write(' - ')
                                stripe = True
                                if element == elements[-1]:
                                    fobj.write(str(element))
                            elif element == elements[-1]:
                                fobj.write(str(element))
                            else:
                                pass
                        elif element == elements[-1]:
                            fobj.write(str(element))
                        else:
                            pass
                else:
                    if summing == True:
                        summing = False
                        if (element-2) != preprevious:
                            if stripe == True:
                                fobj.write(str(previous)+', '+str(element))
                            if stripe == False:
                                fobj.write(', '+str(previous)+', '+str(element))
                        stripe = False
                    else:
                        fobj.write(', '+str(element))
                preprevious = previous
                previous = element
            fobj.write('\n')
        fobj.write('#\n#\n#\n')

        # Write up all nodes 
        for node in nodeset_all:
            fobj.write('NODE, '+str(node)+', '+str(self.meshes[mesh].nodes[node].coord[0][0])+', '+ \
                                               str(self.meshes[mesh].nodes[node].coord[1][0])+', '+ \
                                               str(self.meshes[mesh].nodes[node].coord[2][0])+'\n')
        fobj.write('#\n#\n#\n')

        # Write up all elements
        for element in elementset_all:
            fobj.write('ELEMENT, '+self.meshes[mesh].elements[element].type+', '+str(element)+', '+ \
                                   str(self.sections[self.meshes[mesh].elements[element].section]['Number']))
            for node in self.meshes[mesh].elements[element].nodes:
                fobj.write(', '+str(node.number))
            fobj.write('\n')
        fobj.write('#\n#\n#\n')

        fobj.close()


    def _peakNormalizedEigenvector(self, solobj, mesh, mode):
        '''Return eigenvector scaled so max |component| = 1 (for visual amplitude).'''
        vect_max = 0.
        for DOF in range(mesh.nDOFs):
            a = abs(solobj.eigenvectors[DOF, mode])
            if a > vect_max:
                vect_max = a
        if vect_max < 1.0e-30:
            vect_max = 1.0
        return [solobj.eigenvectors[DOF, mode] / vect_max for DOF in range(mesh.nDOFs)]


    def buildEigenmodeAnimation(self, solution, result, subresult):
        '''
    Lazily build 13 solid-green animation frames for one eigenmode.
    Called the first time Play is pressed for that mode/result.
    '''
        if solution not in self.displayLists:
            return False
        if result not in self.displayLists[solution]:
            return False
        if subresult not in self.displayLists[solution][result]:
            return False
        entry = self.displayLists[solution][result][subresult]
        if entry.get('animation_ready'):
            return True

        newResult = None
        for key in self.results:
            if solution in self.results[key].solutions:
                newResult = key
                break
        if newResult is None:
            return False

        solobj = self.results[newResult].solutions[solution]
        mesh = solobj.mesh
        elements = mesh.elements
        if not hasattr(mesh, 'external'):
            self.externalNodes(mesh)
        nodes = mesh.nodes
        allexternal = set(mesh.external.keys()) if hasattr(mesh, 'external') else set()
        mode = int(subresult[4:]) - 1
        is3D = solobj.mesh.is3D
        eigenvector = self._peakNormalizedEigenvector(solobj, mesh, mode)

        print('\n\tBuilding animation for %s / %s / %s ...' % (solution, result, subresult))
        for frame in range(13):
            entry[frame] = {
                'nodes': glGenLists(1),
                'wireframe': glGenLists(1),
                'shaded': glGenLists(1),
            }
            move = (frame - 6) * 0.1 * self.scale_factor

            glNewList(entry[frame]['nodes'], GL_COMPILE)
            glPointSize(5.0)
            glBegin(GL_POINTS)
            glColor3f(0.0, 0.2, 0.0)
            for i in nodes:
                x, y, z = modeDeformedCoord(nodes, mesh, i, eigenvector, move, is3D)
                glVertex3f(x, y, z)
            glEnd()
            glEndList()

            glNewList(entry[frame]['wireframe'], GL_COMPILE)
            drawModeWireframe(elements, nodes, allexternal, mesh, eigenvector, move, is3D)
            glEndList()

            glNewList(entry[frame]['shaded'], GL_COMPILE)
            drawModeSolidGreenFaces(elements, nodes, allexternal, mesh, eigenvector, move, is3D)
            drawModeshapeBeamCrossSections(elements, nodes, mesh, eigenvector, move, is3D)
            glEndList()

        entry['animation_ready'] = True
        print('\tAnimation ready.')
        return True


    def selectedGeometryDisplay(self,geom):
        '''
    Create a displaylist for the currently selected
    lines, faces or volumes.
    '''
        if geom is not None and geom.get('is_parts'):
            self._selectedPartGeometryDisplay(geom)
            return

        lines = self.selected_lines
        faces = self.selected_faces
        volumes = self.selected_volumes
        
        glLineWidth(5.0)
        if self.linesSelected:
            geom['displayLists']['selected lines'] = glGenLists(1)
            glNewList(geom['displayLists']['selected lines'], GL_COMPILE)
            for line in lines:
                for point in range(len(lines[line]['points'])-1):
                    glBegin(GL_LINES)
                    glColor3f(1.0, 0.0, 0.0)
                    coord = self.selected_lines[line]['points'][point]
                    glVertex3f(coord[0],coord[1],coord[2])
                    coord = self.selected_lines[line]['points'][point+1]
                    glVertex3f(coord[0],coord[1],coord[2])
                    glEnd()
            
        elif self.facesSelected:
            geom['displayLists']['selected faces'] = glGenLists(1)
            glNewList(geom['displayLists']['selected faces'], GL_COMPILE)
            for face in faces:
                for edge in faces[face]['edges']:
                    for line in lines:
                        if line in faces[face]['edges'][edge]['lines']:
                            for point in range(len(lines[line]['points'])-1):
                                glBegin(GL_LINES)
                                glColor3f(1.0, 0.0, 0.0)
                                coord = self.selected_lines[line]['points'][point]
                                glVertex3f(coord[0],coord[1],coord[2])
                                coord = self.selected_lines[line]['points'][point+1]
                                glVertex3f(coord[0],coord[1],coord[2])
                                glEnd()

        elif self.volumesSelected:
            pass
        else:
            pass

        glEndList()


    def _selectedPartGeometryDisplay(self, geom):
        '''Red overlay for the STEP entity that is selected.'''
        lists = geom['displayLists']
        for key, flag, draw in (
                ('selected lines', self.linesSelected, self._drawSelectedPartLines),
                ('selected faces', self.facesSelected, self._drawSelectedPartFaces),
                ('selected vertices', self.verticesSelected, self._drawSelectedPartVertices),
                ('selected volumes', self.volumesSelected, self._drawSelectedPartVolumes),
                ):
            if not flag:
                continue
            old = lists.get(key)
            if old:
                glDeleteLists(old, 1)
            lists[key] = glGenLists(1)
            glNewList(lists[key], GL_COMPILE)
            draw(geom)
            glEndList()


    def _drawSelectedPartLines(self, geom):
        glLineWidth(4.0)
        glColor3f(0.85, 0.1, 0.1)
        for line in self.selected_lines.values():
            if isinstance(line, dict) or len(getattr(line, 'points', [])) < 2:
                continue
            glBegin(GL_LINE_STRIP)
            for p in line.points:
                glVertex3f(p.x(), p.y(), p.z())
            glEnd()


    def _drawSelectedPartFaces(self, geom):
        glDisable(GL_CULL_FACE)
        glColor3f(0.85, 0.15, 0.12)
        for face in self.selected_faces.values():
            if isinstance(face, dict):
                continue
            nodes = (face.g_mesh or {}).get('nodes') or {}
            tris = (face.g_mesh or {}).get('elements') or {}
            glBegin(GL_TRIANGLES)
            for tri in tris.values():
                if any(n not in nodes for n in tri[:3]):
                    continue
                p0, p1, p2 = nodes[tri[0]], nodes[tri[1]], nodes[tri[2]]
                glVertex3f(p0[0], p0[1], p0[2])
                glVertex3f(p1[0], p1[1], p1[2])
                glVertex3f(p2[0], p2[1], p2[2])
            glEnd()
        glEnable(GL_CULL_FACE)


    def _drawSelectedPartVertices(self, geom):
        glPointSize(12.0)
        glBegin(GL_POINTS)
        glColor3f(0.9, 0.1, 0.1)
        for vert in self.selected_vertices.values():
            glVertex3f(vert.point.x(), vert.point.y(), vert.point.z())
        glEnd()


    def _drawSelectedPartVolumes(self, geom):
        glDisable(GL_CULL_FACE)
        glDisable(GL_DEPTH_TEST)
        glLineWidth(4.0)
        glColor3f(0.9, 0.05, 0.05)
        for part in self.selected_volumes.values():
            for line in part.lines.values():
                if len(line.points) < 2:
                    continue
                glBegin(GL_LINE_STRIP)
                for p in line.points:
                    glVertex3f(p.x(), p.y(), p.z())
                glEnd()
        glEnable(GL_DEPTH_TEST)
        glEnable(GL_CULL_FACE)


    def selectedElementsDisplay(self,mesh):
        '''
    Create a displaylist for the currently selected elements.
    '''
        mesh.displayLists['selected elements'] = glGenLists(1)

        elements = self.selected_elements

        glNewList(mesh.displayLists['selected elements'], GL_COMPILE)

        glLineWidth(5.0)
        for j in elements:
            nodelines = []
            if elements[j].type in ['MASS1N', 'MASS1N2D']:
                glPointSize(16.0)
                glBegin(GL_POINTS)
                glColor3f(1.0, 0.0, 0.0)
                nd = elements[j].nodes[0]
                glVertex3f(nd.coord[0][0], nd.coord[1][0], nd.coord[2][0])
                glEnd()
                continue
            if elements[j].type == 'ROD2N2D':
                glLineWidth(8.0)
                nodelines = [[0,1]]
            if elements[j].type == 'ROD2N':
                glLineWidth(8.0)
                nodelines = [[0,1]]
            if elements[j].type == 'BEAM2N2D':
                glLineWidth(8.0)
                nodelines = [[0,1]]
            if elements[j].type == 'BEAM2N':
                glLineWidth(8.0)
                nodelines = [[0,1]]
            if elements[j].type in ['TRI3N', 'SHELL3N']:
                nodelines = [[0,1], [1,2], [2,0]]
            if elements[j].type in ['TRI6N', 'SHELL6N']:
                nodelines = [[0,3], [3,1], [1,4], [4,2], [2,5], [5,0]]
            if elements[j].type in ['QUAD4N', 'SHELL4N']:
                nodelines = [[0,1], [1,2], [2,3], [0,3]]
            if elements[j].type == 'QUAD8N':
                nodelines = [[0,1], [1,2], [2,3], [3,4], [4,5], [5,6], [6,7], [7,0]]
            if elements[j].type == 'SHELL8N':
                nodelines = [[0,4], [4,1], [1,5], [5,2], [2,6], [6,3], [3,7], [7,0]]
            if elements[j].type == 'TET4N':
                nodelines = [[0,1], [1,2], [0,2], [0,3], [1,3], [2,3]]
            if elements[j].type == 'TET10N':
                nodelines = [[0,4], [1,4], [1,5], [2,5], [0,6], [2,6], [0,7], [3,7], [1,8], [3,8], [2,9], [3,9]]
            if elements[j].type == 'HEX8N':
                nodelines = [[0,1], [1,2], [2,3], [0,3], [0,4], [1,5], [2,6], [3,7], [4,5], [5,6], [6,7], [4,7]]
            if elements[j].type == 'HEX20N':
                nodelines = [[ 0, 8], [ 8, 1], [ 1, 9], [ 9, 2], [ 2,10], [10, 3], [ 3,11], [11, 0], 
                             [ 0,12], [12, 4], [ 1,13], [13, 5], [ 2,14], [14, 6], [ 3,15], [15, 7],
                             [ 4,16], [16, 5], [ 5,17], [17, 6], [ 6,18], [18, 7], [ 7,19], [19, 4]]

            for k in range(len(nodelines)):
                nd0 = elements[j].nodes[nodelines[k][0]]
                nd1 = elements[j].nodes[nodelines[k][1]]
                glBegin(GL_LINES)
                glColor3f(1.0, 0.0, 0.0)
                glVertex3f(nd0.coord[0][0], nd0.coord[1][0], nd0.coord[2][0])
                glVertex3f(nd1.coord[0][0], nd1.coord[1][0], nd1.coord[2][0])
                glEnd()

        glEndList()		


    def _surface_outline_coords(self, surf, mesh=None):
        '''Boundary edges of the filled superelement surface.'''
        edges = surf.get('edges')
        nodes = getattr(mesh, 'nodes', None) if mesh is not None else None
        if edges and nodes:
            lines = []
            for a, b in edges:
                na = nodes.get(a)
                nb = nodes.get(b)
                if na is None or nb is None:
                    continue
                lines.append((
                    (na.coord[0][0], na.coord[1][0], na.coord[2][0]),
                    (nb.coord[0][0], nb.coord[1][0], nb.coord[2][0]),
                ))
            return lines
        counts = {}
        corners = surf.get('corners') or []
        triangles = surf.get('triangles') or []
        if corners and len(corners) == len(triangles):
            coord = {}
            for tri, (ia, ib, ic) in zip(triangles, corners):
                coord[ia] = tri[0]
                coord[ib] = tri[1]
                coord[ic] = tri[2]
            for ia, ib, ic in corners:
                for a, b in ((ia, ib), (ib, ic), (ic, ia)):
                    key = (a, b) if a <= b else (b, a)
                    counts[key] = counts.get(key, 0) + 1
            return [(coord[a], coord[b]) for (a, b), n in counts.items() if n == 1 and a in coord and b in coord]
        for tri in triangles:
            for i in range(3):
                a = tri[i]
                b = tri[(i + 1) % 3]
                key = (a, b) if a <= b else (b, a)
                counts[key] = counts.get(key, 0) + 1
        return [key for key, n in counts.items() if n == 1]


    def drawSuperelementSurfaces(self, mesh, wireframe=False):
        '''
        Filled surface (or hull) through each superelement's external nodes.
        Drawn with the mesh so an opened .out file shows the reduced parts.
        '''
        surfaces = getattr(mesh, 'superelement_surfaces', None)
        if not surfaces:
            return
        from jointsolve import refresh_superelement_surfaces
        refresh_superelement_surfaces(mesh)
        if wireframe:
            glLineWidth(2.5)
            for surf in surfaces:
                red, green, blue = surf['color']
                glColor3f(red, green, blue)
                glBegin(GL_LINES)
                for p0, p1 in self._surface_outline_coords(surf, mesh):
                    glVertex3f(p0[0], p0[1], p0[2])
                    glVertex3f(p1[0], p1[1], p1[2])
                glEnd()
            return
        glDisable(GL_CULL_FACE)
        glEnable(GL_POLYGON_OFFSET_FILL)
        glPolygonOffset(-2.0, -2.0)
        glEnable(GL_BLEND)
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
        for surf in surfaces:
            red, green, blue = surf['color']
            glColor4f(red, green, blue, 0.55)
            for p0, p1, p2 in surf['triangles']:
                glBegin(GL_TRIANGLES)
                emitFlatNormal(p0, p1, p2)
                glVertex3f(p0[0], p0[1], p0[2])
                glVertex3f(p1[0], p1[1], p1[2])
                glVertex3f(p2[0], p2[1], p2[2])
                glEnd()
        glDisable(GL_BLEND)
        glDisable(GL_POLYGON_OFFSET_FILL)
        glEnable(GL_CULL_FACE)


    def buildDisplayList(self,mesh,withResults=[None,None,None]):
        '''
    Draw nodes, edges and faces (tri or quad) for
    all elements in mesh
    '''
        solution = withResults[0]
        result = withResults[1]
        subresult = withResults[2]

        newResult = 'None'
        for newResults in self.results:
            if solution in self.results[newResults].solutions:
                newResult = newResults

        nodes = mesh.nodes
        allexternal = set()
        if hasattr(mesh, 'external'):
            allexternal.update(set(mesh.external.keys()))
        # Model mesh display uses external nodes only; result paths choose for themselves
        if solution == None and hasattr(mesh, 'external'):
            nodes = mesh.external
        elements = mesh.elements
        part_colors = self.partElementColors(mesh) if solution is None else {}

        if solution == None:
            mesh.displayLists['nodes'] = glGenLists(1)
            mesh.displayLists['wireframe'] = glGenLists(1)
            mesh.displayLists['shaded'] = glGenLists(1)

            # nodes, original model
            glNewList(mesh.displayLists['nodes'], GL_COMPILE)

            glPointSize(5.0)
            glBegin(GL_POINTS)
            glColor3f(0.05, 0.1, 0.05)
            for i in nodes:
                glVertex3f(nodes[i].coord[0][0], 
                           nodes[i].coord[1][0],
                           nodes[i].coord[2][0])
            glEnd()
            glEndList()

            # wireframe mode, original model, lines only
            glNewList(mesh.displayLists['wireframe'], GL_COMPILE)

            glLineWidth(MESH_EDGE_LINE_WIDTH)
            for j in elements:
                nodelines = []
                if elements[j].type in ['MASS1N', 'MASS1N2D']:
                    glPointSize(20.0)
                    glBegin(GL_POINTS)
                    glColor3f(0.8, 0.6, 0.2)
                    glVertex3f(nodes[elements[j].nodes[0].number].coord[0][0], 
                                nodes[elements[j].nodes[0].number].coord[1][0],
                                nodes[elements[j].nodes[0].number].coord[2][0])
                    glEnd()
                if elements[j].type == 'ROD2N2D':
                    nodelines = [[0,1]]
                if elements[j].type == 'ROD2N':
                    nodelines = [[0,1]]
                if elements[j].type == 'BEAM2N2D':
                    nodelines = [[0,1]]
                if elements[j].type == 'BEAM2N':
                    nodelines = [[0,1]]
                if elements[j].type in ['TRI3N', 'SHELL3N']:
                    nodelines = [[0,1], [1,2], [2,0]]
                if elements[j].type in ['TRI6N', 'SHELL6N']:
                    nodelines = [[0,3], [3,1], [1,4], [4,2], [2,5], [5,0]]
                if elements[j].type in ['QUAD4N', 'SHELL4N']:
                    nodelines = [[0,1], [1,2], [2,3], [0,3]]
                if elements[j].type == 'QUAD8N':
                    nodelines = [[0,1], [1,2], [2,3], [3,4], [4,5], [5,6], [6,7], [7,0]]
                if elements[j].type == 'SHELL8N':
                    nodelines = [[0,4], [4,1], [1,5], [5,2], [2,6], [6,3], [3,7], [7,0]]
                if elements[j].type == 'TET4N':
                    nodelines = [[0,1], [1,2], [0,2], [0,3], [1,3], [2,3]]
                if elements[j].type == 'TET10N':
                    nodelines = [[0,4], [1,4], [1,5], [2,5], [0,6], [2,6], [0,7], [3,7], [1,8], [3,8], [2,9], [3,9]]
                if elements[j].type == 'HEX8N':
                    nodelines = [[0,1], [1,2], [2,3], [0,3], [0,4], [1,5], [2,6], [3,7], [4,5], [5,6], [6,7], [4,7]]
                if elements[j].type == 'HEX20N':
                    nodelines = [[ 0, 8], [ 8, 1], [ 1, 9], [ 9, 2], [ 2,10], [10, 3], [ 3,11], [11, 0], 
                                 [ 0,12], [12, 4], [ 1,13], [13, 5], [ 2,14], [14, 6], [ 3,15], [15, 7],
                                 [ 4,16], [16, 5], [ 5,17], [17, 6], [ 6,18], [18, 7], [ 7,19], [19, 4]]

                edge_rgb = part_colors.get(j, (0.05, 0.1, 0.05))
                if j in part_colors:
                    edge_rgb = (edge_rgb[0] * 0.35, edge_rgb[1] * 0.35, edge_rgb[2] * 0.35)
                for k in range(len(nodelines)):
                    if len(allexternal) != 0:
                        if set([elements[j].nodes[nodelines[k][0]].number,
                                elements[j].nodes[nodelines[k][1]].number]).issubset(allexternal):
                            glBegin(GL_LINES)
                            glColor4f(edge_rgb[0], edge_rgb[1], edge_rgb[2], MESH_EDGE_ALPHA)
                            glVertex3f(nodes[elements[j].nodes[nodelines[k][0]].number].coord[0][0],
                                       nodes[elements[j].nodes[nodelines[k][0]].number].coord[1][0],
                                       nodes[elements[j].nodes[nodelines[k][0]].number].coord[2][0])
                            glVertex3f(nodes[elements[j].nodes[nodelines[k][1]].number].coord[0][0],
                                       nodes[elements[j].nodes[nodelines[k][1]].number].coord[1][0],
                                       nodes[elements[j].nodes[nodelines[k][1]].number].coord[2][0])
                            glEnd()
                    else:
                        glBegin(GL_LINES)
                        glColor4f(edge_rgb[0], edge_rgb[1], edge_rgb[2], MESH_EDGE_ALPHA)
                        glVertex3f(nodes[elements[j].nodes[nodelines[k][0]].number].coord[0][0],
                                   nodes[elements[j].nodes[nodelines[k][0]].number].coord[1][0],
                                   nodes[elements[j].nodes[nodelines[k][0]].number].coord[2][0])
                        glVertex3f(nodes[elements[j].nodes[nodelines[k][1]].number].coord[0][0],
                                   nodes[elements[j].nodes[nodelines[k][1]].number].coord[1][0],
                                   nodes[elements[j].nodes[nodelines[k][1]].number].coord[2][0])
                        glEnd()
            self.drawSuperelementSurfaces(mesh, wireframe=True)
            glEndList()


            # shaded mode, original model, element faces
            glNewList(mesh.displayLists['shaded'], GL_COMPILE)

            for j in elements:
                facenodes = []
                if elements[j].type in ['TRI3N', 'SHELL3N']:
                    facenodes = [[0,1,2]]
                if elements[j].type in ['TRI6N', 'SHELL6N']:
                    facenodes = [[0,3,5], [3,1,4], [4,2,5], [5,3,4]]
                if elements[j].type in ['QUAD4N', 'SHELL4N']:
                    facenodes = [[0,1,3], [1,2,3]]
                if elements[j].type == 'QUAD8N':
                    facenodes = [[0,1,7], [1,2,3], [3,4,5], [5,6,7], [1,3,7], [5,7,3]]
                if elements[j].type == 'SHELL8N':
                    facenodes = [[0,4,7], [4,1,5], [4,5,7], [7,5,6], [5,2,6], [7,6,3]]
                if elements[j].type == 'TET4N':
                    facenodes = [[0,1,3], [1,2,3], [2,0,3], [0,2,1]]
                if elements[j].type == 'TET10N':
                    facenodes = [[0,4,7], [7,4,8], [8,4,1], [7,8,3], [1,5,8], [8,5,9], [9,3,8], [5,2,9],
                                 [2,6,9], [9,6,7], [6,0,7], [9,7,3], [5,6,2], [4,0,6], [6,5,4], [4,5,1]]
                if elements[j].type == 'HEX8N':
                    facenodes = [[2,1,0], [0,3,2], [3,7,2], [2,7,6], [7,3,0], [0,4,7], [5,6,7], [7,4,5],
                                 [1,2,6], [1,6,5], [1,4,0], [5,4,1]]
                if elements[j].type == 'HEX20N':
                    facenodes = [[ 0, 8,12], [ 8, 1,13], [13, 5,16], [16, 4,12], [ 8,13,12], [12,13,16],
                                 [ 2,10,14], [10, 3,15], [15, 7,18], [18, 6,14], [15,14,10], [18,14,15],
                                 [ 1, 9,13], [ 9, 2,14], [14, 6,17], [17, 5,13], [13, 9,14], [13,14,17],
                                 [ 3,11,15], [15,19, 7], [19,12, 4], [12,11, 0], [12,15,11], [12,19,15],
                                 [ 9, 1, 8], [ 2, 9,10], [ 3,10,11], [ 0,11, 8], [ 9, 8,10], [10, 8,11],
                                 [ 5,17,16], [17, 6,18], [18, 7,19], [19, 4,16], [16,17,18], [18,19,16]]

                face_rgb = part_colors.get(j, (0.2, 0.4, 0.2))
                for k in range(len(facenodes)):
                    if len(allexternal) != 0:
                        if set([elements[j].nodes[facenodes[k][0]].number,
                                elements[j].nodes[facenodes[k][1]].number,
                                elements[j].nodes[facenodes[k][2]].number]).issubset(allexternal):					
                            n0 = nodes[elements[j].nodes[facenodes[k][0]].number]
                            n1 = nodes[elements[j].nodes[facenodes[k][1]].number]
                            n2 = nodes[elements[j].nodes[facenodes[k][2]].number]
                            p0 = (n0.coord[0][0], n0.coord[1][0], n0.coord[2][0])
                            p1 = (n1.coord[0][0], n1.coord[1][0], n1.coord[2][0])
                            p2 = (n2.coord[0][0], n2.coord[1][0], n2.coord[2][0])
                            glBegin(GL_TRIANGLES)
                            glColor3f(face_rgb[0], face_rgb[1], face_rgb[2])
                            emitFlatNormal(p0, p1, p2)
                            glVertex3f(p0[0], p0[1], p0[2])
                            glVertex3f(p1[0], p1[1], p1[2])
                            glVertex3f(p2[0], p2[1], p2[2])
                            glEnd()
                    else:
                        n0 = nodes[elements[j].nodes[facenodes[k][0]].number]
                        n1 = nodes[elements[j].nodes[facenodes[k][1]].number]
                        n2 = nodes[elements[j].nodes[facenodes[k][2]].number]
                        p0 = (n0.coord[0][0], n0.coord[1][0], n0.coord[2][0])
                        p1 = (n1.coord[0][0], n1.coord[1][0], n1.coord[2][0])
                        p2 = (n2.coord[0][0], n2.coord[1][0], n2.coord[2][0])
                        glBegin(GL_TRIANGLES)
                        glColor3f(face_rgb[0], face_rgb[1], face_rgb[2])
                        emitFlatNormal(p0, p1, p2)
                        glVertex3f(p0[0], p0[1], p0[2])
                        glVertex3f(p1[0], p1[1], p1[2])
                        glVertex3f(p2[0], p2[1], p2[2])
                        glEnd()



            drawModelBeamCrossSections(elements, nodes, self.sections)
            self.drawSuperelementSurfaces(mesh, wireframe=False)

            glEndList()


        else:

            if self.results[newResult].solutions[solution].type == 'Static':

                # Recompute exterior for this mesh so Hide/Show (tmpmesh cuts)
                # exposes newly free faces instead of reusing a stale full-mesh skin.
                mesh.external = {}
                self.externalNodes(mesh)
                allexternal = set(mesh.external.keys())
                # Keep nodes = mesh.nodes for displacement / result lookup on all nodes

                self.displayLists[solution][result][subresult]['nodes'] = glGenLists(1)
                self.displayLists[solution][result][subresult]['wireframe'] = glGenLists(1)
                self.displayLists[solution][result][subresult]['shaded'] = glGenLists(1)
                
                # displacement, nodepoints only
                glNewList(self.displayLists[solution][result][subresult]['nodes'], GL_COMPILE)

                scale_factor = self.scale_factor
                displacements = mesh.nodes

                glPointSize(5.0)
                glBegin(GL_POINTS)
                glColor3f(0.0, 0.3, 0.0)
                for i in displacements:
                    glVertex3f(nodes[i].coord[0][0] + scale_factor*(displacements[i].solutions[solution]['displacement'][0]), 
                               nodes[i].coord[1][0] + scale_factor*(displacements[i].solutions[solution]['displacement'][1]),
                               nodes[i].coord[2][0] + scale_factor*(displacements[i].solutions[solution]['displacement'][2]))
                glEnd()
                glEndList()

                # wireframe mode, model with displacement, lines only
                glNewList(self.displayLists[solution][result][subresult]['wireframe'], GL_COMPILE)

                glLineWidth(MESH_EDGE_LINE_WIDTH)
                for j in elements:
                    glColor4f(0.0, 0.3, 0.0, MESH_EDGE_ALPHA)
                    nodelines = []
                    if elements[j].type == 'ROD2N2D':
                        nodelines = [[0,1]]
                        glColor4f(0.0, 0.0, 1.0, MESH_EDGE_ALPHA)
                    elif elements[j].type == 'ROD2N':
                        nodelines = [[0,1]]
                        glColor4f(0.0, 0.0, 1.0, MESH_EDGE_ALPHA)
                    elif elements[j].type == 'BEAM2N2D':
                        nodelines = [[0,1]]
                        glColor4f(0.0, 0.0, 1.0, MESH_EDGE_ALPHA)
                    elif elements[j].type == 'BEAM2N':
                        nodelines = [[0,1]]
                        glColor4f(0.0, 0.0, 1.0, MESH_EDGE_ALPHA)
                    elif elements[j].type in ['TRI3N', 'SHELL3N']:
                        nodelines = [[0,1], [1,2], [2,0]]
                    elif elements[j].type in ['TRI6N', 'SHELL6N']:
                        nodelines = [[0,3], [3,1], [1,4], [4,2], [2,5], [5,0]]
                    elif elements[j].type in ['QUAD4N', 'SHELL4N']:
                        nodelines = [[0,1], [1,2], [2,3], [0,3]]
                    elif elements[j].type == 'QUAD8N':
                        nodelines = [[0,1], [1,2], [2,3], [3,4], [4,5], [5,6], [6,7], [7,0]]
                    elif elements[j].type == 'SHELL8N':
                        nodelines = [[0,4], [4,1], [1,5], [5,2], [2,6], [6,3], [3,7], [7,0]]
                    elif elements[j].type == 'TET4N':
                        nodelines = [[0,1], [1,2], [0,2], [0,3], [1,3], [2,3]]
                    elif elements[j].type == 'TET10N':
                        nodelines = [[0,4], [1,4], [1,5], [2,5], [0,6], [2,6], [0,7], [3,7], [1,8], [3,8], [2,9], [3,9]]
                    elif elements[j].type == 'HEX8N':
                        nodelines = [[0,1], [1,2], [2,3], [0,3], [0,4], [1,5], [2,6], [3,7], [4,5], [5,6], [6,7], [4,7]]
                    elif elements[j].type == 'HEX20N':
                        nodelines = [[ 0, 8], [ 8, 1], [ 1, 9], [ 9, 2], [ 2,10], [10, 3], [ 3,11], [11, 0], 
                                     [ 0,12], [12, 4], [ 1,13], [13, 5], [ 2,14], [14, 6], [ 3,15], [15, 7],
                                     [ 4,16], [16, 5], [ 5,17], [17, 6], [ 6,18], [18, 7], [ 7,19], [19, 4]]
                    else:
                        pass

                    for k in range(len(nodelines)):
                        if not self.edgeIsExternal(elements[j], nodelines[k], allexternal):
                            continue
                        glBegin(GL_LINES)
                        glVertex3f(nodes[elements[j].nodes[nodelines[k][0]].number].coord[0][0] + 
                                    scale_factor*(displacements[elements[j].nodes[nodelines[k][0]].number].solutions[solution]['displacement'][0]),
                                   nodes[elements[j].nodes[nodelines[k][0]].number].coord[1][0] +
                                    scale_factor*(displacements[elements[j].nodes[nodelines[k][0]].number].solutions[solution]['displacement'][1]),
                                   nodes[elements[j].nodes[nodelines[k][0]].number].coord[2][0] +
                                    scale_factor*(displacements[elements[j].nodes[nodelines[k][0]].number].solutions[solution]['displacement'][2]))
                        glVertex3f(nodes[elements[j].nodes[nodelines[k][1]].number].coord[0][0] +
                                    scale_factor*(displacements[elements[j].nodes[nodelines[k][1]].number].solutions[solution]['displacement'][0]),
                                   nodes[elements[j].nodes[nodelines[k][1]].number].coord[1][0] +
                                    scale_factor*(displacements[elements[j].nodes[nodelines[k][1]].number].solutions[solution]['displacement'][1]),
                                   nodes[elements[j].nodes[nodelines[k][1]].number].coord[2][0] +
                                    scale_factor*(displacements[elements[j].nodes[nodelines[k][1]].number].solutions[solution]['displacement'][2]))
                        glEnd()
                        
                    if result == 'elementforce':
                        if elements[j].type in ['BEAM2N2D', 'BEAM2N']:
                            # Draw bending or shear diagram
                            disp_max = 0.
                            disp_min = 0.
                            for i in elements:
                                if 'elementforce' not in elements[i].solutions[solution]:
                                    pass
                                elif elements[i].type not in ['BEAM2N', 'BEAM2N2D']:
                                    pass
                                elif subresult == 'FY':
                                    if elements[i].solutions[solution]['elementforce'][1] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][1]
                                    if elements[i].solutions[solution]['elementforce'][6] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][6]
                                elif subresult == 'FZ':
                                    if elements[i].solutions[solution]['elementforce'][2] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][2]
                                    if elements[i].solutions[solution]['elementforce'][7] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][7]
                                elif subresult == 'MX':
                                    if elements[i].solutions[solution]['elementforce'][3] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][3]
                                    if elements[i].solutions[solution]['elementforce'][8] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][8]
                                elif subresult == 'MY':
                                    if elements[i].solutions[solution]['elementforce'][4] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][4]
                                    if elements[i].solutions[solution]['elementforce'][9] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][9]
                                elif subresult == 'MZ':
                                    if elements[i].solutions[solution]['elementforce'][5] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][5]
                                    if elements[i].solutions[solution]['elementforce'][10] >= disp_max:
                                        disp_max = elements[i].solutions[solution]['elementforce'][10]
                                else:
                                    pass

                            scale = max([abs(disp_min), abs(disp_max)])
                            if scale == 0.:
                                scale = 1.e-9
                            n1 = [nodes[elements[j].nodes[0].number].coord[0][0] +
                                    scale_factor*(displacements[elements[j].nodes[0].number].solutions[solution]['displacement'][0]),
                                  nodes[elements[j].nodes[0].number].coord[1][0] +
                                    scale_factor*(displacements[elements[j].nodes[0].number].solutions[solution]['displacement'][1]),
                                  nodes[elements[j].nodes[0].number].coord[2][0] +
                                    scale_factor*(displacements[elements[j].nodes[0].number].solutions[solution]['displacement'][2])]
                            n2 = [nodes[elements[j].nodes[1].number].coord[0][0] +
                                    scale_factor*(displacements[elements[j].nodes[0].number].solutions[solution]['displacement'][0]),
                                  nodes[elements[j].nodes[1].number].coord[1][0] +
                                    scale_factor*(displacements[elements[j].nodes[0].number].solutions[solution]['displacement'][1]),
                                  nodes[elements[j].nodes[1].number].coord[2][0] +
                                    scale_factor*(displacements[elements[j].nodes[0].number].solutions[solution]['displacement'][2])]
                            if subresult in ['FY', 'FZ']:
                                glColor4f(0.8, 0.4, 0.1, 0.7)
                                if subresult == 'FY':
                                    shear_n1 = elements[j].solutions[solution]['elementforce'][1]
                                    shear_n2 = elements[j].solutions[solution]['elementforce'][6]
                                    vector = 'y-vec'
                                else:
                                    shear_n1 = elements[j].solutions[solution]['elementforce'][2]
                                    shear_n2 = elements[j].solutions[solution]['elementforce'][7]
                                    vector = 'z-vec'
                                crossing_zero = False
                                ratio = 0.5
                                if(shear_n1<0 and shear_n2>0):
                                    shear_n1 = -abs(shear_n1)
                                    shear_n2 = -abs(shear_n2)
                                elif(shear_n1>0 and shear_n2<0):
                                    shear_n1 = abs(shear_n1)
                                    shear_n2 = abs(shear_n2)
                                elif(shear_n1<0 and shear_n2<0):
                                    shear_n1 = -abs(shear_n1)
                                    shear_n2 = abs(shear_n2)
                                    crossing_zero = True
                                    ratio = shear_n1/shear_n2
                                elif(shear_n1>0 and shear_n2>0):
                                    shear_n1 = abs(shear_n1)
                                    shear_n2 = -abs(shear_n2)
                                    crossing_zero = True
                                    ratio = shear_n1/shear_n2
                                elif(shear_n1>0 and shear_n2==0):
                                    shear_n1 = abs(shear_n1)
                                elif(shear_n1<0 and shear_n2==0):
                                    shear_n1 = -abs(shear_n1)
                                elif(shear_n1==0 and shear_n2>0):
                                    shear_n2 = -abs(shear_n2)
                                elif(shear_n1==0 and shear_n2<0):
                                    shear_n2 = abs(shear_n2)
                                else:
                                    pass
                                if crossing_zero:
                                    cross_at = [0.,0.,0.]
                                    cross_at[0] = n1[0] - (n2[0]-n1[0])*ratio/(1.-ratio)
                                    cross_at[1] = n1[1] - (n2[1]-n1[1])*ratio/(1.-ratio)
                                    cross_at[2] = n1[2] - (n2[2]-n1[2])*ratio/(1.-ratio)
                                    # triangle 1
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0], n1[1], n1[2] )
                                    glVertex3f( cross_at[0], cross_at[1], cross_at[2] )
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(shear_n1/scale)*self.scaleShearBendDiagram )
                                    glEnd()
                                    # triangle 2
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0], n1[1], n1[2] )
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(shear_n1/scale)*self.scaleShearBendDiagram )
                                    glVertex3f(cross_at[0], cross_at[1], cross_at[2])
                                    glEnd()
                                    # triangle 3
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f(cross_at[0], cross_at[1], cross_at[2])
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glVertex3f( n2[0] +	elements[j].orientation[vector][0]*(shear_n2/scale)*self.scaleShearBendDiagram,
                                                n2[1] + elements[j].orientation[vector][1]*(shear_n2/scale)*self.scaleShearBendDiagram,
                                                n2[2] + elements[j].orientation[vector][2]*(shear_n2/scale)*self.scaleShearBendDiagram )
                                    glEnd()
                                    # triangle 4
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f(cross_at[0], cross_at[1], cross_at[2])
                                    glVertex3f( n2[0] +	elements[j].orientation[vector][0]*(shear_n2/scale)*self.scaleShearBendDiagram,
                                                n2[1] + elements[j].orientation[vector][1]*(shear_n2/scale)*self.scaleShearBendDiagram,
                                                n2[2] + elements[j].orientation[vector][2]*(shear_n2/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glEnd()
                                else:
                                    # triangle 1
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0], n1[1], n1[2] )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(shear_n1/scale)*self.scaleShearBendDiagram )
                                    glEnd()
                                    # triangle 2
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0], n1[1], n1[2] )
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(shear_n1/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glEnd()
                                    # triangle 3
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(shear_n1/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glVertex3f( n2[0] +	elements[j].orientation[vector][0]*(shear_n2/scale)*self.scaleShearBendDiagram,
                                                n2[1] + elements[j].orientation[vector][1]*(shear_n2/scale)*self.scaleShearBendDiagram,
                                                n2[2] + elements[j].orientation[vector][2]*(shear_n2/scale)*self.scaleShearBendDiagram )
                                    glEnd()
                                    # triangle 4
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(shear_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(shear_n1/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0] +	elements[j].orientation[vector][0]*(shear_n2/scale)*self.scaleShearBendDiagram,
                                                n2[1] + elements[j].orientation[vector][1]*(shear_n2/scale)*self.scaleShearBendDiagram,
                                                n2[2] + elements[j].orientation[vector][2]*(shear_n2/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glEnd()
                            elif subresult in ['MX', 'MY', 'MZ']:
                                glColor4f(0.5, 0.1, 0.5, 0.7)
                                if subresult == 'MX':
                                    bend_n1 = elements[j].solutions[solution]['elementforce'][3]
                                    bend_n2 = elements[j].solutions[solution]['elementforce'][8]
                                    vector = 'y-vec'
                                elif subresult == 'MY':
                                    bend_n1 = elements[j].solutions[solution]['elementforce'][4]
                                    bend_n2 = elements[j].solutions[solution]['elementforce'][9]
                                    vector = 'z-vec'
                                else:
                                    bend_n1 = elements[j].solutions[solution]['elementforce'][5]
                                    bend_n2 = elements[j].solutions[solution]['elementforce'][10]
                                    vector = 'y-vec'
                                crossing_zero = False
                                ratio = 0.5
                                if(bend_n1<0 and bend_n2>0):
                                    bend_n1 = -abs(bend_n1)
                                    bend_n2 = -abs(bend_n2)
                                elif(bend_n1<0 and bend_n2<0):
                                    bend_n1 = -abs(bend_n1)
                                    bend_n2 = abs(bend_n2)
                                    crossing_zero = True
                                    ratio = bend_n1/bend_n2
                                elif(bend_n1>0 and bend_n2>0):
                                    bend_n1 = abs(bend_n1)
                                    bend_n2 = -abs(bend_n2)
                                    crossing_zero = True
                                    ratio = bend_n1/bend_n2
                                elif(bend_n1>0 and bend_n2<0):
                                    bend_n1 = abs(bend_n1)
                                    bend_n2 = abs(bend_n2)
                                elif(bend_n1>0 and bend_n2==0):
                                    bend_n1 = abs(bend_n1)
                                elif(bend_n1<0 and bend_n2==0):
                                    bend_n1 = -abs(bend_n1)
                                elif(bend_n1==0 and bend_n2>0):
                                    bend_n2 = -abs(bend_n2)
                                elif(bend_n1==0 and bend_n2<0):
                                    bend_n2 = abs(bend_n2)
                                else:
                                    pass
                                if crossing_zero:
                                    cross_at = [0.,0.,0.]
                                    cross_at[0] = n1[0] - (n2[0]-n1[0])*ratio/(1.-ratio)
                                    cross_at[1] = n1[1] - (n2[1]-n1[1])*ratio/(1.-ratio)
                                    cross_at[2] = n1[2] - (n2[2]-n1[2])*ratio/(1.-ratio)
                                    # triangle 1
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0], n1[1], n1[2] )
                                    glVertex3f( cross_at[0], cross_at[1], cross_at[2] )
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(bend_n1/scale)*self.scaleShearBendDiagram )
                                    glEnd()
                                    # triangle 2
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0], n1[1], n1[2] )
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(bend_n1/scale)*self.scaleShearBendDiagram )
                                    glVertex3f(cross_at[0], cross_at[1], cross_at[2])
                                    glEnd()
                                    # triangle 3
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f(cross_at[0], cross_at[1], cross_at[2])
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glVertex3f( n2[0] +	elements[j].orientation[vector][0]*(bend_n2/scale)*self.scaleShearBendDiagram,
                                                n2[1] + elements[j].orientation[vector][1]*(bend_n2/scale)*self.scaleShearBendDiagram,
                                                n2[2] + elements[j].orientation[vector][2]*(bend_n2/scale)*self.scaleShearBendDiagram )
                                    glEnd()
                                    # triangle 4
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f(cross_at[0], cross_at[1], cross_at[2])
                                    glVertex3f( n2[0] +	elements[j].orientation[vector][0]*(bend_n2/scale)*self.scaleShearBendDiagram,
                                                n2[1] + elements[j].orientation[vector][1]*(bend_n2/scale)*self.scaleShearBendDiagram,
                                                n2[2] + elements[j].orientation[vector][2]*(bend_n2/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glEnd()
                                else:
                                    # triangle 1
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0], n1[1], n1[2] )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(bend_n1/scale)*self.scaleShearBendDiagram )
                                    glEnd()
                                    # triangle 2
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0], n1[1], n1[2] )
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(bend_n1/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glEnd()
                                    # triangle 3
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(bend_n1/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glVertex3f( n2[0] +	elements[j].orientation[vector][0]*(bend_n2/scale)*self.scaleShearBendDiagram,
                                                n2[1] + elements[j].orientation[vector][1]*(bend_n2/scale)*self.scaleShearBendDiagram,
                                                n2[2] + elements[j].orientation[vector][2]*(bend_n2/scale)*self.scaleShearBendDiagram )
                                    glEnd()
                                    # triangle 4
                                    glBegin(GL_TRIANGLES)
                                    glVertex3f( n1[0] +	elements[j].orientation[vector][0]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[1] + elements[j].orientation[vector][1]*(bend_n1/scale)*self.scaleShearBendDiagram,
                                                n1[2] + elements[j].orientation[vector][2]*(bend_n1/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0] +	elements[j].orientation[vector][0]*(bend_n2/scale)*self.scaleShearBendDiagram,
                                                n2[1] + elements[j].orientation[vector][1]*(bend_n2/scale)*self.scaleShearBendDiagram,
                                                n2[2] + elements[j].orientation[vector][2]*(bend_n2/scale)*self.scaleShearBendDiagram )
                                    glVertex3f( n2[0], n2[1], n2[2] )
                                    glEnd()
                    
                glEndList()


                if result == 'displacement':

                    disp_max = 0.
                    disp_min = 0.
                    for i in nodes:
                        s = displacementScalar(nodes[i], solution, subresult)
                        if s >= disp_max:
                            disp_max = s
                        if s <= disp_min:
                            disp_min = s
                    if subresult == 'magnitude':
                        self.displayLists[solution][result][subresult]['info'] = 'Max %.4E' % (disp_max)
                    else:
                        self.displayLists[solution][result][subresult]['info'] = 'Max %.4E   Min %.4E' % (disp_max, disp_min)

                    self.displayLists[solution][result][subresult]['max_val'] = disp_max
                    self.displayLists[solution][result][subresult]['min_val'] = disp_min

                    glNewList(self.displayLists[solution][result][subresult]['shaded'], GL_COMPILE)
                    scale_factor = self.scale_factor
                    displacements = mesh.nodes
                    drawDisplacementContourFaces(elements, nodes, allexternal, solution, subresult,
                                                 scale_factor, disp_min, disp_max)
                    drawDisplacementContourEdges(elements, nodes, allexternal, solution, subresult,
                                                 scale_factor, disp_min, disp_max)
                    drawDisplacementBeamCrossSections(elements, nodes, solution, subresult,
                                                     scale_factor, disp_min, disp_max)

                    glEndList()

                elif result == 'nodeforce':

                    # shaded mode, model force vectors at nodes, contoured to show values
                    disp_max = 0.
                    disp_min = 0.
                    for i in nodes:
                        if subresult == 'Force':
                            if 'nodeforce' not in nodes[i].solutions[solution]:
                                pass
                            elif nodes[i].solutions[solution]['nodeforce'][6] >= disp_max:
                                disp_max = nodes[i].solutions[solution]['nodeforce'][6]
                            else:
                                pass
                        else:
                            if 'nodeforce' not in nodes[i].solutions[solution]:
                                pass
                            else:
                                moment_magn = np.sqrt((nodes[i].solutions[solution]['nodeforce'][3])**2 + \
                                                      (nodes[i].solutions[solution]['nodeforce'][4])**2 + \
                                                      (nodes[i].solutions[solution]['nodeforce'][5])**2)
                                if moment_magn >= disp_max:
                                    disp_max = moment_magn
                                else:
                                    pass
                    self.displayLists[solution][result][subresult]['info'] = 'Max %.4E' % (disp_max)

                    self.displayLists[solution][result][subresult]['max_val'] = disp_max
                    self.displayLists[solution][result][subresult]['min_val'] = disp_min

                    glNewList(self.displayLists[solution][result][subresult]['shaded'], GL_COMPILE)

                    disp_mag_values = [ disp_min,
                                        disp_min+(disp_max-disp_min)*1./12.,
                                        disp_min+(disp_max-disp_min)*2./12.,
                                        disp_min+(disp_max-disp_min)*3./12.,
                                        disp_min+(disp_max-disp_min)*4./12.,
                                        disp_min+(disp_max-disp_min)*5./12.,
                                        disp_min+(disp_max-disp_min)*6./12.,
                                        disp_min+(disp_max-disp_min)*7./12.,
                                        disp_min+(disp_max-disp_min)*8./12.,
                                        disp_min+(disp_max-disp_min)*9./12.,
                                        disp_min+(disp_max-disp_min)*10./12.,
                                        disp_min+(disp_max-disp_min)*11./12.,
                                        disp_max ]
                    disp_colors = [ (  0.0,   0.0,   1.0), # blue
                                    (  0.0, 0.333,   1.0),  
                                    (  0.0, 0.666,   1.0),  
                                    (  0.0,   1.0,   1.0),  
                                    (  0.0,   1.0, 0.666),  
                                    (  0.0,   1.0, 0.333),
                                    (  0.0,   1.0,   0.0), # green
                                    (0.333,   1.0,   0.0),  
                                    (0.666,   1.0,   0.0),  
                                    (  1.0,   1.0,   0.0),  
                                    (  1.0, 0.666,   0.0),  
                                    (  1.0, 0.333,   0.0),
                                    (  1.0,   0.0,   0.0) ] # red
                    disp_color = disp_colors[0]

                    glLineWidth(9.0)
                    for j in nodes:
                        if subresult == 'Force':
                            for k in range(len(disp_mag_values)):
                                if 'nodeforce' not in nodes[j].solutions[solution]:
                                    disp_color = (0.1, 0.1, 0.1)
                                elif nodes[j].solutions[solution]['nodeforce'][6] > disp_mag_values[k]:
                                    pass
                                else:
                                    disp_color = disp_colors[k]
                                    break
                            if 'nodeforce' not in nodes[j].solutions[solution]:
                                pass
                            else:
                                glColor3f(disp_color[0], disp_color[1], disp_color[2])

                                if nodes[j].solutions[solution]['nodeforce'][6] < 1.e-7:
                                    pass
                                else:
                                    glBegin(GL_LINES)
                                    glVertex3f(nodes[j].coord[0][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][0],
                                               nodes[j].coord[1][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][1], 
                                               nodes[j].coord[2][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][2])
                                    x = nodes[j].solutions[solution]['nodeforce'][0]/disp_max
                                    y = nodes[j].solutions[solution]['nodeforce'][1]/disp_max
                                    z = nodes[j].solutions[solution]['nodeforce'][2]/disp_max
                                    max_xyz = max(abs(x),abs(y),abs(z))
                                    if max_xyz == 0.:
                                        max_xyz = 0.1
                                    x = -x/max_xyz
                                    y = -y/max_xyz
                                    z = -z/max_xyz
                                    glVertex3f(nodes[j].coord[0][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][0] \
                                                -x*0.1*mesh.viewRadius, 
                                               nodes[j].coord[1][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][1] \
                                                -y*0.1*mesh.viewRadius, 
                                               nodes[j].coord[2][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][2] \
                                                -z*0.1*mesh.viewRadius)
                                    glEnd()
                                    angle = np.pi/4
                                    if (x == 0) and (y == 0):
                                        x_arrow = x*np.cos(angle) - z*np.sin(angle)
                                        y_arrow = y
                                        z_arrow = x*np.sin(angle) + z*np.cos(angle)
                                    else:
                                        x_arrow = x*np.cos(angle) - y*np.sin(angle)
                                        y_arrow = x*np.sin(angle) + y*np.cos(angle)
                                        z_arrow = z
                                    glBegin(GL_LINES)
                                    glVertex3f(nodes[j].coord[0][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][0] \
                                                -x*0.1*mesh.viewRadius, 
                                               nodes[j].coord[1][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][1] \
                                                -y*0.1*mesh.viewRadius, 
                                               nodes[j].coord[2][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][2] \
                                                -z*0.1*mesh.viewRadius)
                                    glVertex3f(nodes[j].coord[0][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][0] \
                                                -x*0.1*mesh.viewRadius + x_arrow*0.02*mesh.viewRadius, 
                                               nodes[j].coord[1][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][1] \
                                                -y*0.1*mesh.viewRadius + y_arrow*0.02*mesh.viewRadius, 
                                               nodes[j].coord[2][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][2] \
                                                -z*0.1*mesh.viewRadius + z_arrow*0.02*mesh.viewRadius)
                                    glEnd()
                                    angle = -np.pi/4
                                    if (x == 0) and (y == 0):
                                        x_arrow = x*np.cos(angle) - z*np.sin(angle)
                                        y_arrow = y
                                        z_arrow = x*np.sin(angle) + z*np.cos(angle)
                                    else:
                                        x_arrow = x*np.cos(angle) - y*np.sin(angle)
                                        y_arrow = x*np.sin(angle) + y*np.cos(angle)
                                        z_arrow = z
                                    glBegin(GL_LINES)
                                    glVertex3f(nodes[j].coord[0][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][0] \
                                                -x*0.1*mesh.viewRadius, 
                                               nodes[j].coord[1][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][1] \
                                                -y*0.1*mesh.viewRadius, 
                                               nodes[j].coord[2][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][2] \
                                                -z*0.1*mesh.viewRadius)
                                    glVertex3f(nodes[j].coord[0][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][0] \
                                                -x*0.1*mesh.viewRadius + x_arrow*0.02*mesh.viewRadius, 
                                               nodes[j].coord[1][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][1] \
                                                -y*0.1*mesh.viewRadius + y_arrow*0.02*mesh.viewRadius, 
                                               nodes[j].coord[2][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][2] \
                                                -z*0.1*mesh.viewRadius + z_arrow*0.02*mesh.viewRadius)
                                    glEnd()

                        else:
                            for k in range(len(disp_mag_values)):
                                if 'nodeforce' not in nodes[j].solutions[solution]:
                                    disp_color = (0.1, 0.1, 0.1)
                                else:
                                    moment_magn = np.sqrt((nodes[j].solutions[solution]['nodeforce'][3])**2 + \
                                                          (nodes[j].solutions[solution]['nodeforce'][4])**2 + \
                                                          (nodes[j].solutions[solution]['nodeforce'][5])**2)
                                    if moment_magn > disp_mag_values[k]:
                                        pass
                                    else:
                                        disp_color = disp_colors[k]
                                        break

                            if 'nodeforce' not in nodes[j].solutions[solution]:
                                pass
                            else:
                                origin = [ nodes[j].coord[0][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][0],
                                           nodes[j].coord[1][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][1], 
                                           nodes[j].coord[2][0] + scale_factor*displacements[nodes[j].number].solutions[solution]['displacement'][2] ]
                                moment_magn = np.sqrt((nodes[j].solutions[solution]['nodeforce'][3])**2 + \
                                                      (nodes[j].solutions[solution]['nodeforce'][4])**2 + \
                                                      (nodes[j].solutions[solution]['nodeforce'][5])**2)
                                if moment_magn < 1.e-7:
                                    pass
                                else:
                                    mx = nodes[j].solutions[solution]['nodeforce'][3]
                                    my = nodes[j].solutions[solution]['nodeforce'][4]
                                    mz = nodes[j].solutions[solution]['nodeforce'][5]

                                    if abs(mx) < 0.001 and abs(my) > 0.001:
                                        n1_offset = np.array([origin[0]-1, origin[1], origin[2]])
                                        n2_offset = np.array([origin[0]+mx-1, origin[1]+my, origin[2]+mz])
                                    else:
                                        n1_offset = np.array([origin[0], origin[1]+1, origin[2]])
                                        n2_offset = np.array([origin[0]+mx, origin[1]+my+1, origin[2]+mz])
                                    mv = np.array([mx, my, mz])
                                    xu = mv/moment_magn
                                    n_offset = n1_offset + 0.5*(n2_offset-n1_offset)
                                    ov = n_offset - np.array([origin[0],origin[1],origin[2]])
                                    yv = ov - np.dot(ov,xu)*xu
                                    mag = sqrt(yv[0]**2 + yv[1]**2 + yv[2]**2)
                                    if mag == 0.:
                                        yu = yv
                                    else:
                                        yu = yv/mag
                                    zu = np.cross(xu, yu)

                                    scale = 0.05*mesh.viewRadius
                                    vertices = []
                                    arrow = []
                                    for v in range(18):
                                        d = 24/(v+1)
                                        vc = np.cos(2*np.pi/d)
                                        vs = np.sin(2*np.pi/d)
                                        vertices.append([ origin[0]+vs*yu[0]*scale+vc*zu[0]*scale,
                                                          origin[1]+vs*yu[1]*scale+vc*zu[1]*scale,
                                                          origin[2]+vs*yu[2]*scale+vc*zu[2]*scale ])
                                        if v == 1:
                                            arrow.append([ origin[0]+vs*yu[0]*1.3*scale+vc*zu[0]*1.3*scale,
                                                           origin[1]+vs*yu[1]*1.3*scale+vc*zu[1]*1.3*scale,
                                                           origin[2]+vs*yu[2]*1.3*scale+vc*zu[2]*1.3*scale ])
                                            arrow.append([ origin[0]+vs*yu[0]*0.7*scale+vc*zu[0]*0.7*scale,
                                                           origin[1]+vs*yu[1]*0.7*scale+vc*zu[1]*0.7*scale,
                                                           origin[2]+vs*yu[2]*0.7*scale+vc*zu[2]*0.7*scale ])
                                    glColor3f(disp_color[0], disp_color[1], disp_color[2])
                                    for v in range(17):
                                        glBegin(GL_LINES)
                                        glVertex3f(vertices[v][0],vertices[v][1],vertices[v][2])
                                        glVertex3f(vertices[v+1][0],vertices[v+1][1],vertices[v+1][2])
                                        glEnd()
                                    glBegin(GL_LINES)
                                    glVertex3f(vertices[0][0],vertices[0][1],vertices[0][2])
                                    glVertex3f(arrow[0][0],arrow[0][1],arrow[0][2])
                                    glEnd()
                                    glBegin(GL_LINES)
                                    glVertex3f(vertices[0][0],vertices[0][1],vertices[0][2])
                                    glVertex3f(arrow[1][0],arrow[1][1],arrow[1][2])
                                    glEnd()
                    glEndList()

                elif result == 'elementforce':

                    disp_max = 0.
                    disp_min = 0.
                    for i in elements:
                        if 'elementforce' not in elements[i].solutions[solution]:
                            pass
                        elif elements[i].type not in ['ROD2N', 'ROD2N2D', 'BEAM2N', 'BEAM2N2D']:
                            pass
                        elif subresult == 'FX':
                            if elements[i].solutions[solution]['elementforce'][0] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][0]
                            if elements[i].solutions[solution]['elementforce'][0] <= disp_min:
                                disp_min = elements[i].solutions[solution]['elementforce'][0]
                        elif subresult == 'FY':
                            if elements[i].solutions[solution]['elementforce'][1] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][1]
                            if elements[i].solutions[solution]['elementforce'][6] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][6]
                        elif subresult == 'FZ':
                            if elements[i].solutions[solution]['elementforce'][2] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][2]
                            if elements[i].solutions[solution]['elementforce'][7] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][7]
                        elif subresult == 'MX':
                            if elements[i].solutions[solution]['elementforce'][3] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][3]
                            if elements[i].solutions[solution]['elementforce'][8] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][8]
                        elif subresult == 'MY':
                            if elements[i].solutions[solution]['elementforce'][4] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][4]
                            if elements[i].solutions[solution]['elementforce'][9] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][9]
                        elif subresult == 'MZ':
                            if elements[i].solutions[solution]['elementforce'][5] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][5]
                            if elements[i].solutions[solution]['elementforce'][10] >= disp_max:
                                disp_max = elements[i].solutions[solution]['elementforce'][10]
                        else:
                            pass
                    self.displayLists[solution][result][subresult]['info'] = 'Max %.4E' % (disp_max)

                    self.displayLists[solution][result][subresult]['max_val'] = disp_max
                    self.displayLists[solution][result][subresult]['min_val'] = disp_min

                    glNewList(self.displayLists[solution][result][subresult]['shaded'], GL_COMPILE)

                    disp_mag_values = [ disp_min,
                                        disp_min+(disp_max-disp_min)*1./12.,
                                        disp_min+(disp_max-disp_min)*2./12.,
                                        disp_min+(disp_max-disp_min)*3./12.,
                                        disp_min+(disp_max-disp_min)*4./12.,
                                        disp_min+(disp_max-disp_min)*5./12.,
                                        disp_min+(disp_max-disp_min)*6./12.,
                                        disp_min+(disp_max-disp_min)*7./12.,
                                        disp_min+(disp_max-disp_min)*8./12.,
                                        disp_min+(disp_max-disp_min)*9./12.,
                                        disp_min+(disp_max-disp_min)*10./12.,
                                        disp_min+(disp_max-disp_min)*11./12.,
                                        disp_max ]
                    disp_colors = [ (  0.0,   0.0,   1.0), # blue
                                    (  0.0, 0.333,   1.0),  
                                    (  0.0, 0.666,   1.0),  
                                    (  0.0,   1.0,   1.0),  
                                    (  0.0,   1.0, 0.666),  
                                    (  0.0,   1.0, 0.333),
                                    (  0.0,   1.0,   0.0), # green
                                    (0.333,   1.0,   0.0),  
                                    (0.666,   1.0,   0.0),  
                                    (  1.0,   1.0,   0.0),  
                                    (  1.0, 0.666,   0.0),  
                                    (  1.0, 0.333,   0.0),
                                    (  1.0,   0.0,   0.0) ] # red
                    disp_color = disp_colors[0]

                    glLineWidth(9.0)
                    for j in elements:
                        for k in range(len(disp_mag_values)):
                            if 'elementforce' not in elements[j].solutions[solution]:
                                disp_color = (0.1, 0.1, 0.1)
                            elif (subresult == 'FX') and \
                                    (elements[j].solutions[solution]['elementforce'][0] > disp_mag_values[k]):
                                pass
                            else:
                                disp_color = disp_colors[k]
                                break
                        node1_color = deepcopy(disp_color)
                        glBegin(GL_LINES)
                        glColor3f(disp_color[0], disp_color[1], disp_color[2])
                        glVertex3f(nodes[elements[j].nodes[0].number].coord[0][0] + 
                                    scale_factor*(displacements[elements[j].nodes[0].number].solutions[solution]['displacement'][0]),
                                   nodes[elements[j].nodes[0].number].coord[1][0] +
                                    scale_factor*(displacements[elements[j].nodes[0].number].solutions[solution]['displacement'][1]),
                                   nodes[elements[j].nodes[0].number].coord[2][0] +
                                    scale_factor*(displacements[elements[j].nodes[0].number].solutions[solution]['displacement'][2]))
                        for k in range(len(disp_mag_values)):
                            if 'elementforce' not in elements[j].solutions[solution]:
                                disp_color = (0.1, 0.1, 0.1)
                            elif (subresult == 'FX') and \
                                    (elements[j].solutions[solution]['elementforce'][0] > disp_mag_values[k]):
                                pass
                            else:
                                disp_color = disp_colors[k]
                                break
                        node2_color = deepcopy(disp_color)
                        glColor3f(disp_color[0], disp_color[1], disp_color[2])
                        glVertex3f(nodes[elements[j].nodes[1].number].coord[0][0] +
                                    scale_factor*(displacements[elements[j].nodes[1].number].solutions[solution]['displacement'][0]),
                                   nodes[elements[j].nodes[1].number].coord[1][0] +
                                    scale_factor*(displacements[elements[j].nodes[1].number].solutions[solution]['displacement'][1]),
                                   nodes[elements[j].nodes[1].number].coord[2][0] +
                                    scale_factor*(displacements[elements[j].nodes[1].number].solutions[solution]['displacement'][2]))
                        glEnd()

                        if elements[j].type in BEAM_ROD_TYPES:
                            drawElementForceBeamCrossSection(
                                elements[j], nodes, solution, scale_factor, node1_color, node2_color)

                    glEndList()

                elif result == 'stress':

                    disp_max = 0.
                    disp_min = 0.
                    for i in elements:
                        if solution not in elements[i].solutions or 'stress' not in elements[i].solutions[solution]:
                            continue
                        for j in range(len(elements[i].nodes)):
                            s = elementNodalFieldScalar(elements[i], solution, 'stress', subresult, j)
                            if s is None:
                                continue
                            if s >= disp_max:
                                disp_max = s
                            if s <= disp_min:
                                disp_min = s
                    self.displayLists[solution][result][subresult]['info'] = 'Max %.4E' % (disp_max)
                    self.displayLists[solution][result][subresult]['max_val'] = disp_max
                    self.displayLists[solution][result][subresult]['min_val'] = disp_min

                    glNewList(self.displayLists[solution][result][subresult]['shaded'], GL_COMPILE)
                    scale_factor = self.scale_factor
                    drawElementFieldContourFaces(elements, nodes, allexternal, solution, 'stress', subresult,
                                                 scale_factor, disp_min, disp_max, averaged=False)
                    drawFieldBeamCrossSections(elements, nodes, solution, 'stress', subresult,
                                               scale_factor, disp_min, disp_max, averaged=False)
                    glEndList()

                    self.displayLists[solution][result][subresult]['average'] = glGenLists(1)
                    avg_max = 0.
                    avg_min = 0.
                    for i in nodes:
                        s = averageFieldScalar(nodes[i], solution, 'avg_stress', subresult)
                        if s is None:
                            continue
                        if s >= avg_max:
                            avg_max = s
                        if s <= avg_min:
                            avg_min = s
                    self.displayLists[solution][result][subresult]['avg_info'] = 'Max %.4E' % (avg_max)
                    self.displayLists[solution][result][subresult]['avg_max_val'] = avg_max
                    self.displayLists[solution][result][subresult]['avg_min_val'] = avg_min

                    glNewList(self.displayLists[solution][result][subresult]['average'], GL_COMPILE)
                    drawElementFieldContourFaces(elements, nodes, allexternal, solution, 'stress', subresult,
                                                 scale_factor, avg_min, avg_max, averaged=True)
                    drawFieldBeamCrossSections(elements, nodes, solution, 'stress', subresult,
                                               scale_factor, avg_min, avg_max, averaged=True)
                    glEndList()

                elif result == 'strain':

                    disp_max = 0.
                    disp_min = 0.
                    for i in elements:
                        if solution not in elements[i].solutions or 'strain' not in elements[i].solutions[solution]:
                            continue
                        for j in range(len(elements[i].nodes)):
                            s = elementNodalFieldScalar(elements[i], solution, 'strain', subresult, j)
                            if s is None:
                                continue
                            if s >= disp_max:
                                disp_max = s
                            if s <= disp_min:
                                disp_min = s
                    self.displayLists[solution][result][subresult]['info'] = 'Max %.4E' % (disp_max)
                    self.displayLists[solution][result][subresult]['max_val'] = disp_max
                    self.displayLists[solution][result][subresult]['min_val'] = disp_min

                    glNewList(self.displayLists[solution][result][subresult]['shaded'], GL_COMPILE)
                    scale_factor = self.scale_factor
                    drawElementFieldContourFaces(elements, nodes, allexternal, solution, 'strain', subresult,
                                                 scale_factor, disp_min, disp_max, averaged=False)
                    drawFieldBeamCrossSections(elements, nodes, solution, 'strain', subresult,
                                               scale_factor, disp_min, disp_max, averaged=False)
                    glEndList()

                    self.displayLists[solution][result][subresult]['average'] = glGenLists(1)
                    avg_max = 0.
                    avg_min = 0.
                    for i in nodes:
                        s = averageFieldScalar(nodes[i], solution, 'avg_strain', subresult)
                        if s is None:
                            continue
                        if s >= avg_max:
                            avg_max = s
                        if s <= avg_min:
                            avg_min = s
                    self.displayLists[solution][result][subresult]['avg_info'] = 'Max %.4E' % (avg_max)
                    self.displayLists[solution][result][subresult]['avg_max_val'] = avg_max
                    self.displayLists[solution][result][subresult]['avg_min_val'] = avg_min

                    glNewList(self.displayLists[solution][result][subresult]['average'], GL_COMPILE)
                    drawElementFieldContourFaces(elements, nodes, allexternal, solution, 'strain', subresult,
                                                 scale_factor, avg_min, avg_max, averaged=True)
                    drawFieldBeamCrossSections(elements, nodes, solution, 'strain', subresult,
                                               scale_factor, avg_min, avg_max, averaged=True)
                    glEndList()

            elif self.results[newResult].solutions[solution].type == 'Eigenmodes':

                if result in ('modeshapes', 'energydensity'):
                        # Ensure external surface nodes exist (sol-file meshes often lack them)
                        if not hasattr(mesh, 'external'):
                            self.externalNodes(mesh)
                        nodes = mesh.nodes
                        allexternal = set(mesh.external.keys()) if hasattr(mesh, 'external') else set()

                        mode = int(subresult[4:]) - 1
                        solobj = self.results[newResult].solutions[solution]
                        is3D = solobj.mesh.is3D
                        eigenvector = self._peakNormalizedEigenvector(solobj, mesh, mode)

                        # Contour scalars for static (non-animated) view
                        if result == 'modeshapes':
                            eigenvector_mn = [solobj.eigenvectors[DOF, mode]
                                              for DOF in range(mesh.nDOFs)]
                            nodal_scalars = buildModeShapeNodalScalars(
                                nodes, mesh, eigenvector_mn, is3D)
                            for i in mesh.nodes:
                                if i not in nodal_scalars:
                                    nodal_scalars[i] = modeShapeMagnitude(
                                        mesh, i, eigenvector_mn, is3D)
                            info = '%.4E Hertz' % (solobj.eigenfrequencies[mode])
                        else:
                            if not hasattr(solobj, 'energydensity') or mode not in solobj.energydensity:
                                print('\n\tNo strain energy density for %s. Re-solve with ENERGYDENSITY.' % subresult)
                                nodal_scalars = {i: 0.0 for i in mesh.nodes}
                            else:
                                nodal_scalars = dict(solobj.energydensity[mode]['nodal'])
                                for i in mesh.nodes:
                                    if i not in nodal_scalars:
                                        nodal_scalars[i] = 0.0
                            info = '%.4E Hertz' % (solobj.eigenfrequencies[mode])

                        vals = list(nodal_scalars.values())
                        disp_max = max(vals) if vals else 0.0
                        disp_min = min(vals) if vals else 0.0

                        # Static peak-deformation contoured view only (fast mode switching).
                        # Animation frames are built lazily on Play.
                        move = 0.6 * self.scale_factor
                        self.displayLists[solution][result][subresult] = {
                            'info': info,
                            'max_val': disp_max,
                            'min_val': disp_min,
                            'animation_ready': False,
                            'nodes': glGenLists(1),
                            'wireframe': glGenLists(1),
                            'shaded': glGenLists(1),
                        }

                        glNewList(self.displayLists[solution][result][subresult]['nodes'], GL_COMPILE)
                        glPointSize(5.0)
                        glBegin(GL_POINTS)
                        glColor3f(0.0, 0.2, 0.0)
                        for i in nodes:
                            x, y, z = modeDeformedCoord(nodes, mesh, i, eigenvector, move, is3D)
                            glVertex3f(x, y, z)
                        glEnd()
                        glEndList()

                        glNewList(self.displayLists[solution][result][subresult]['wireframe'], GL_COMPILE)
                        drawModeWireframe(elements, nodes, allexternal, mesh, eigenvector, move, is3D)
                        glEndList()

                        glNewList(self.displayLists[solution][result][subresult]['shaded'], GL_COMPILE)
                        drawModeContourFaces(elements, nodes, allexternal, mesh, eigenvector, move, is3D,
                                             nodal_scalars, disp_min, disp_max)
                        drawModeContourEdges(elements, nodes, allexternal, mesh, eigenvector, move, is3D,
                                             nodal_scalars, disp_min, disp_max)
                        drawModeShapeBeamCrossSections(elements, nodes, mesh, eigenvector, move, is3D,
                                                       nodal_scalars, disp_min, disp_max)
                        glEndList()

            elif self.results[newResult].solutions[solution].type in ['ModalDynamic', 'SteadyState', 'JointHarmonic']:

                if result == 'animation':
                    return
                self.displayLists[solution][result][subresult]['nodes'] = mesh.displayLists['nodes']
                self.displayLists[solution][result][subresult]['wireframe'] = mesh.displayLists['wireframe']
                self.displayLists[solution][result][subresult]['shaded'] = mesh.displayLists['shaded']
                self.displayLists[solution][result][subresult]['info'] = subresult


            elif self.results[newResult].solutions[solution].type == 'StaticPlastic':
                pass

            else:
                pass