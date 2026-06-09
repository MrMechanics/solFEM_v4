#
#
#   parts.py
#  --------------
#   Part object, holding geometry and/-or mesh,
#   linking them together. Either from inported
#   step-file geometry, geometric shapes made 
#   from scratch with user input, imported mesh
#   from mesh files, or mesh built from scratch.
#

import os
import numpy as np

from geometries import *
from meshes import *
from reader import *
from step_occ import import_step_tessellated, import_step_tessellated_parts
from gmsh_mesher import boundary_triangles_from_mesh, boundary_edges_from_volume_mesh
from mesh_geometry import (
    assign_stable_geometry_ids,
    build_nodesets_from_geometry,
)
from OpenGL.GL import *
from OpenGL.GLU import *




class Part(object):
    '''
Part object. Holds geometry and/or mesh for the
user to interact with.

    variables:
    --------------
    part.name
    
    part.mesh
    part.nodesets
    part.elementsets
    part.face_conditions   # face_id -> [condition dict], geometry-based BCs
    part.edge_conditions
    part.mesh_wireframe_mode  # 'skin' | 'surface' | 'full'

    part.coordSys
    part.lines
    part.edges
    part.faces
    part.shell
    part.solid
    
    part.displayLists


'''
    def __init__(self, name, mesh=None):
        self.name = name

        self.mesh = mesh
        self.nodesets = {}
        self.elementsets = {}
        self.face_conditions = {}
        self.edge_conditions = {}
        self.mesh_wireframe_mode = 'skin'
        self.gmsh_face_map = {}

        self.coordSys = CoordSys3D(Point3D(0.,0.,0.),Vector3D(1.,0.,0.),Vector3D(0.,1.,0.))
        self.lines = {}
        self.edges = {}
        self.faces = {}
        self.shell = {}
        self.solid = {}

        self.view_scope = {'max': [ 1., 1., 1.],
                           'min': [-1.,-1.,-1.]}
        self.view_radius = 2.
        self.colors = {'part_lines':         (0.37109375, 0.43359375, 0.3671875,  1.0),
                       'part_faces':         (0.66796875, 0.6171875, 0.44921875,  1.0),
                       'part_faces_inside':  (0.62, 0.63, 0.19, 1.0),
                       'element_lines_pre':  (0.37109375, 0.43359375, 0.3671875,  1.0),
                       'element_lines_post': (0.328125,   0.3984375,  0.41796875, 1.0),
                       'element_faces_pre':  (0.4609375,  0.703125,   0.46484375, 1.0),
                       'element_faces_post': (0.46484375, 0.640625,   0.6875,     1.0),
                       'nodes_pre':          (0.37109375, 0.43359375, 0.3671875,  1.0),
                       'nodes_post':         (0.328125,   0.3984375,  0.41796875, 1.0),
                       'seeds':              (0.6484375,  0.8046875,  0.65234375, 1.0)}
        self.displayLists = {'nodes':       None,
                             'wireframe':   None,
                             'elements':    None,
                             'lines':       None,
                             'faces':       None,
                             'seeds':       None,
                             'boundaries':  None}
        self.step_source_path = None
        self.step_body_bbox = None
        
        

    def readStepFile(self, filename):
        '''
        Import part geometry from a STEP file into this Part (single-body path).
        For files with several bodies, use :func:`import_step_file_as_parts`.
        '''
        self.lines = {}
        self.edges = {}
        self.faces = {}

        self.step_source_path = os.path.abspath(filename)
        try:
            occ_data = import_step_tessellated(filename)
            self._populate_from_occ_import(occ_data)
            self.step_body_bbox = occ_data.get('bbox')
            print(f"\n\tSTEP import backend: {occ_data.get('backend', 'OpenCascade')}")
        except Exception as occ_error:
            print(f'\n\tOpenCascade import failed, using legacy parser. ({occ_error})')
            self._populate_from_legacy_step(filename)

        self._finalize_import_geometry()

    def _populate_from_occ_import(self, occ_data):
        line_id = 1
        edge_id = 1
        for face_data in occ_data['faces']:
            f_id = face_data['id']
            face = Face(f_id, face_data['type'])
            face.g_mesh['nodes'] = face_data['g_mesh']['nodes']
            face.g_mesh['elements'] = face_data['g_mesh']['elements']

            for polyline in face_data['edge_polylines']:
                if len(polyline) < 2:
                    continue
                line = Line(line_id)
                line.type = 'spline'
                line.points = [Point3D(p[0], p[1], p[2]) for p in polyline]
                line.length = 0.0
                for i in range(len(line.points) - 1):
                    line.length += np.sqrt((line.points[i+1].x()-line.points[i].x())**2 +
                                           (line.points[i+1].y()-line.points[i].y())**2 +
                                           (line.points[i+1].z()-line.points[i].z())**2)
                self.lines[line_id] = line

                edge = Edge(edge_id)
                edge.lines[line_id] = line
                edge.getEdgePoints()
                self.edges[edge_id] = edge
                face.edges[edge_id] = edge

                line_id += 1
                edge_id += 1

            if len(face.g_mesh.get('nodes', {})) > 0:
                pts = [np.array(v) for v in face.g_mesh['nodes'].values()]
                face.points = np.array(pts)
                face.centroid_np = np.mean(face.points, axis=0)
                face.centroid = Point3D(face.centroid_np[0], face.centroid_np[1], face.centroid_np[2])

            self.faces[f_id] = face


    def _populate_from_legacy_step(self, filename):
        self.step_geometry = StepFileData(filename)
        geom = self.step_geometry
        for f in geom.advanced_face:
            if geom.advanced_face[f][-2] in geom.plane:
                face_type = 'plane'
            elif geom.advanced_face[f][-2] in geom.cylindrical_surface:
                face_type = 'cylindrical'
            elif geom.advanced_face[f][-2] in geom.toroidal_surface:
                face_type = 'toroidal'
            elif geom.advanced_face[f][-2] in geom.conical_surface:
                face_type = 'conical'
            elif geom.advanced_face[f][-2] in geom.surface_of_revolution:
                face_type = 'revolution'
            elif geom.advanced_face[f][-2] in geom.surface_of_linear_extrusion:
                face_type = 'extrusion'
            elif geom.advanced_face[f][-2] in geom.b_spline_surface:
                face_type = 'b_spline'
            else:
                face_type = 'UNKNOWN'
                print('\n  UNKNOWN face type for face number:', f)
            self.faces[f] = Face(f, face_type)

            for e in geom.advanced_face[f][:-2]:
                if e in geom.face_outer_bound:
                    bound = geom.face_outer_bound
                else:
                    bound = geom.face_bound
                if e not in self.edges:
                    self.edges[e] = Edge(e)
                self.faces[f].edges[e] = self.edges[e]

                for edge_loop in geom.edge_loop[bound[e][0]]:
                    l = geom.oriented_edge[edge_loop][2]
                    if l not in self.lines:
                        if geom.edge_curve[l][2] in geom.line:
                            self.lines[l] = Line(l)
                            p1 = geom.cartesian_point[geom.vertex_point[geom.edge_curve[l][0]]]
                            p2 = geom.cartesian_point[geom.vertex_point[geom.edge_curve[l][1]]]
                            self.lines[l].newPoints([p1, p2])
                        elif geom.edge_curve[l][2] in geom.circle:
                            self.lines[l] = Arc(l)
                            p1 = geom.cartesian_point[geom.vertex_point[geom.edge_curve[l][0]]]
                            p2 = geom.cartesian_point[geom.vertex_point[geom.edge_curve[l][1]]]
                            r = geom.circle[geom.edge_curve[l][2]][1]
                            c = geom.cartesian_point[geom.axis2_placement_3D[geom.circle[geom.edge_curve[l][2]][0]][0]]
                            z_vec = geom.direction[geom.axis2_placement_3D[geom.circle[geom.edge_curve[l][2]][0]][1]]
                            x_vec = geom.direction[geom.axis2_placement_3D[geom.circle[geom.edge_curve[l][2]][0]][2]]
                            y_vec = np.cross(z_vec, x_vec)
                            self.lines[l].setRadius(r)
                            self.lines[l].setCenter(c)
                            self.lines[l].setAxis(x_vec, y_vec)
                            self.lines[l].newPoints([p1, p2])
                        elif geom.edge_curve[l][2] in geom.ellipse:
                            self.lines[l] = Ellipse(l)
                            p1 = geom.cartesian_point[geom.vertex_point[geom.edge_curve[l][0]]]
                            p2 = geom.cartesian_point[geom.vertex_point[geom.edge_curve[l][1]]]
                            r1 = geom.ellipse[geom.edge_curve[l][2]][1]
                            r2 = geom.ellipse[geom.edge_curve[l][2]][2]
                            c = geom.cartesian_point[geom.axis2_placement_3D[geom.ellipse[geom.edge_curve[l][2]][0]][0]]
                            z_vec = geom.direction[geom.axis2_placement_3D[geom.ellipse[geom.edge_curve[l][2]][0]][1]]
                            x_vec = geom.direction[geom.axis2_placement_3D[geom.ellipse[geom.edge_curve[l][2]][0]][2]]
                            y_vec = np.cross(z_vec, x_vec)
                            self.lines[l].setRadiuses(r2, r1)
                            self.lines[l].setCenter(c)
                            self.lines[l].setAxis(x_vec, y_vec)
                            self.lines[l].newPoints([p1, p2])
                        elif geom.edge_curve[l][2] in geom.b_spline_curve:
                            self.lines[l] = Spline(l)
                            self.lines[l].newPoints(geom, geom.edge_curve[l][2])
                        else:
                            print('\nUNKNOWN line type for line number:', l)

                    self.edges[e].lines[l] = self.lines[l]
                self.edges[e].getEdgePoints()

            self.faces[f].surfaceNormal(geom)
            self.faces[f].getFacePoints()
            self.mesher.meshFace(self.faces[f])


    def _finalize_import_geometry(self):
        print('\n\t New Part: ' + self.name)
        print('/----- ---------- ------  --------- ------\\')
        print('  Number of faces:    ', len(self.faces))
        print('  Number of edges:    ', len(self.edges))
        print('  Number of lines:    ', len(self.lines))

        if len(self.lines) == 0:
            print('\\----- ---------- ------  --------- ------/')
            self.generateDisplayLists('geometry')
            return

        self.x_max = max(self.lines[l].points[j].x() for l in self.lines for j in range(len(self.lines[l].points)))
        self.x_min = min(self.lines[l].points[j].x() for l in self.lines for j in range(len(self.lines[l].points)))
        self.y_max = max(self.lines[l].points[j].y() for l in self.lines for j in range(len(self.lines[l].points)))
        self.y_min = min(self.lines[l].points[j].y() for l in self.lines for j in range(len(self.lines[l].points)))
        self.z_max = max(self.lines[l].points[j].z() for l in self.lines for j in range(len(self.lines[l].points)))
        self.z_min = min(self.lines[l].points[j].z() for l in self.lines for j in range(len(self.lines[l].points)))

        print(f'\n  x-min: {self.x_min:.2f} \tx-max: {self.x_max:.2f}')
        print(f'  y-min: {self.y_min:.2f} \ty-max: {self.y_max:.2f}')
        print(f'  z-min: {self.z_min:.2f} \tz-max: {self.z_max:.2f}')
        print('\\----- ---------- ------  --------- ------/')

        self.view_radius = max((self.x_max - self.x_min, self.y_max - self.y_min, self.z_max - self.z_min)) * 0.5
        self.view_scope = {'max': [self.x_max, self.y_max, self.z_max],
                           'min': [self.x_min, self.y_min, self.z_min]}
        if hasattr(self, 'mesher'):
            for l in self.lines:
                self.mesher.seedLine(self.lines[l], 5.0)
            for e in self.edges:
                self.edges[e].updateSeeds()
        assign_stable_geometry_ids(self)
        self.generateDisplayLists('geometry')



    
    def importMesh(self,filename):
        '''
    Import mesh from *.sol file or from file
    generated in some other program. Supported
    file types are *.bdf (Nastran), 
    *.inp (ABAQUS) and *.dat (FreeCAD).
    '''
        pass
    
    
    
    
    def generateDisplayLists(self,displ_type='geometry',draw_lines=True,draw_faces=True,draw_seeds=True):
        '''
    Generates an updated displaylist for the part to
    be rendered in the viewer.
    '''
#        print(f'self.displayLists (before): {self.displayLists}')
        if displ_type == 'geometry':
#            print('INSIDE GEOMETRY PART OF generateDisplayLists()')
            # -----------
            # DRAW FACES
            # -------------------
            if draw_faces:
                self.displayLists['faces'] = glGenLists(1)
                glNewList(self.displayLists['faces'], GL_COMPILE)
                for f in self.faces:
                    if len(self.faces[f].g_mesh.get('elements', {})) > 0:
                        glColor3f(self.colors['part_faces'][0], 
                                  self.colors['part_faces'][1],
                                  self.colors['part_faces'][2])
                        for e in self.faces[f].g_mesh['elements']:
                            glBegin(GL_TRIANGLES)
                            elm = self.faces[f].g_mesh['elements'][e]
                            n = self._triangle_normal(self.faces[f].g_mesh['nodes'][elm[0]],
                                                      self.faces[f].g_mesh['nodes'][elm[1]],
                                                      self.faces[f].g_mesh['nodes'][elm[2]])
                            glNormal3f(n[0], n[1], n[2])
                            glVertex3f(self.faces[f].g_mesh['nodes'][elm[0]][0],
                                       self.faces[f].g_mesh['nodes'][elm[0]][1],
                                       self.faces[f].g_mesh['nodes'][elm[0]][2])
                            glVertex3f(self.faces[f].g_mesh['nodes'][elm[1]][0],
                                       self.faces[f].g_mesh['nodes'][elm[1]][1],
                                       self.faces[f].g_mesh['nodes'][elm[1]][2])
                            glVertex3f(self.faces[f].g_mesh['nodes'][elm[2]][0],
                                       self.faces[f].g_mesh['nodes'][elm[2]][1],
                                       self.faces[f].g_mesh['nodes'][elm[2]][2])
                            glEnd()
                            glBegin(GL_TRIANGLES)
                            glNormal3f(-n[0], -n[1], -n[2])
                            glVertex3f(self.faces[f].g_mesh['nodes'][elm[2]][0],
                                       self.faces[f].g_mesh['nodes'][elm[2]][1],
                                       self.faces[f].g_mesh['nodes'][elm[2]][2])
                            glVertex3f(self.faces[f].g_mesh['nodes'][elm[1]][0],
                                       self.faces[f].g_mesh['nodes'][elm[1]][1],
                                       self.faces[f].g_mesh['nodes'][elm[1]][2])
                            glVertex3f(self.faces[f].g_mesh['nodes'][elm[0]][0],
                                       self.faces[f].g_mesh['nodes'][elm[0]][1],
                                       self.faces[f].g_mesh['nodes'][elm[0]][2])
                            glEnd()
                    else:
                        pass
                glEndList()



            # -----------
            # DRAW LINES
            # -------------------
            if draw_lines:
                self.displayLists['lines'] = glGenLists(1)
                glNewList(self.displayLists['lines'], GL_COMPILE)
                glLineWidth(3.0)
                glColor3f(self.colors['part_lines'][0], 
                          self.colors['part_lines'][1],
                          self.colors['part_lines'][2])
                glBegin(GL_LINES)
                for l in self.lines:
                    if self.lines[l].type == 'line':
                        glVertex3f(self.lines[l].points[0].x(),self.lines[l].points[0].y(),self.lines[l].points[0].z())
                        glVertex3f(self.lines[l].points[1].x(),self.lines[l].points[1].y(),self.lines[l].points[1].z())
                    elif self.lines[l].type == 'arc':
                        for p in range(len(self.lines[l].points)-1):
                            glVertex3f(self.lines[l].points[p].x(),self.lines[l].points[p].y(),self.lines[l].points[p].z())
                            glVertex3f(self.lines[l].points[p+1].x(),self.lines[l].points[p+1].y(),self.lines[l].points[p+1].z())
                    elif self.lines[l].type == 'ellipse':
                        for p in range(len(self.lines[l].points)-1):
                            glVertex3f(self.lines[l].points[p].x(),self.lines[l].points[p].y(),self.lines[l].points[p].z())
                            glVertex3f(self.lines[l].points[p+1].x(),self.lines[l].points[p+1].y(),self.lines[l].points[p+1].z())
                    elif self.lines[l].type == 'spline':
                        for p in range(len(self.lines[l].points)-1):
                            glVertex3f(self.lines[l].points[p].x(),self.lines[l].points[p].y(),self.lines[l].points[p].z())
                            glVertex3f(self.lines[l].points[p+1].x(),self.lines[l].points[p+1].y(),self.lines[l].points[p+1].z())
                    else:
                        pass
                glEnd()
    
                # draw surface normals for debugging
                for f in self.faces:
                    if self.faces[f].type == 'planeiii':
                        glColor3f(0.9,0,0)
                        glBegin(GL_LINES)
                        glVertex3f(self.faces[f].normal[0].x(),self.faces[f].normal[0].y(),self.faces[f].normal[0].z())
                        glVertex3f(self.faces[f].normal[1].x(),self.faces[f].normal[1].y(),self.faces[f].normal[1].z())
                        glEnd()
                    if self.faces[f].type == 'cylindricaliii':
                        glColor3f(0.9,0,0)
                        if self.faces[f].inwards == True:
                            glColor3f(0,0.9,0)
                        glBegin(GL_LINES)
                        glVertex3f(self.faces[f].normal[0].x(),self.faces[f].normal[0].y(),self.faces[f].normal[0].z())
                        glVertex3f(self.faces[f].normal[1].x(),self.faces[f].normal[1].y(),self.faces[f].normal[1].z())
                        glEnd()
                    if self.faces[f].type == 'toroidaliii':
                        glColor3f(0.9,0,0)
                        if self.faces[f].inwards == True:
                            glColor3f(0,0.9,0)
                        glBegin(GL_LINES)
                        glVertex3f(self.faces[f].normal[0].x(),self.faces[f].normal[0].y(),self.faces[f].normal[0].z())
                        glVertex3f(self.faces[f].normal[1].x(),self.faces[f].normal[1].y(),self.faces[f].normal[1].z())
                        glEnd()
                    if self.faces[f].type == 'conicaliii':
                        glColor3f(0.9,0,0)
                        if self.faces[f].inwards == True:
                            glColor3f(0,0.9,0)
                        glBegin(GL_LINES)
                        glVertex3f(self.faces[f].normal[0].x(),self.faces[f].normal[0].y(),self.faces[f].normal[0].z())
                        glVertex3f(self.faces[f].normal[1].x(),self.faces[f].normal[1].y(),self.faces[f].normal[1].z())
                        glEnd()
                        
                glEndList()


            
            # -----------
            # DRAW SEEDS
            # -------------------
            if draw_seeds:
                self.displayLists['seeds'] = glGenLists(1)
                glNewList(self.displayLists['seeds'], GL_COMPILE)
    
                glPointSize(8.0)
                glColor3f(self.colors['seeds'][0], 
                          self.colors['seeds'][1],
                          self.colors['seeds'][2])
                glBegin(GL_POINTS)
                for e in self.edges:
                    for s in self.edges[e].seeds:
                        glVertex3f(s[0],s[1],s[2])
                glEnd()
    
                glEndList()


        elif displ_type == 'mesh':
            if self.mesh and getattr(self.mesh, 'elements', None) and len(self.mesh.elements) > 0:
                self._generate_volume_mesh_display_lists()
                return

#            print('INSIDE MESH PART OF generateDisplayLists()')
            # -----------
            # DRAW ELEMENT FACES (legacy surface mesh per face)
            # -------------------
            self.displayLists['elements'] = glGenLists(1)
            glNewList(self.displayLists['elements'], GL_COMPILE)
            for f in self.faces:
                glColor3f(self.colors['element_faces_pre'][0], 
                          self.colors['element_faces_pre'][1],
                          self.colors['element_faces_pre'][2])
                if len(self.faces[f].mesh['elements']) != 0:
                    for e in self.faces[f].mesh['elements']:
                        elm = self.faces[f].mesh['elements'][e]
                        glBegin(GL_TRIANGLES)
                        n = self._triangle_normal(self.faces[f].mesh['nodes'][elm[0]],
                                                  self.faces[f].mesh['nodes'][elm[1]],
                                                  self.faces[f].mesh['nodes'][elm[2]])
                        glNormal3f(n[0], n[1], n[2])
                        glVertex3f(self.faces[f].mesh['nodes'][elm[0]][0],
                                   self.faces[f].mesh['nodes'][elm[0]][1],
                                   self.faces[f].mesh['nodes'][elm[0]][2])
                        glVertex3f(self.faces[f].mesh['nodes'][elm[1]][0],
                                   self.faces[f].mesh['nodes'][elm[1]][1],
                                   self.faces[f].mesh['nodes'][elm[1]][2])
                        glVertex3f(self.faces[f].mesh['nodes'][elm[2]][0],
                                   self.faces[f].mesh['nodes'][elm[2]][1],
                                   self.faces[f].mesh['nodes'][elm[2]][2])
                        glEnd()
                        glBegin(GL_TRIANGLES)
                        glNormal3f(-n[0], -n[1], -n[2])
                        glVertex3f(self.faces[f].mesh['nodes'][elm[2]][0],
                                   self.faces[f].mesh['nodes'][elm[2]][1],
                                   self.faces[f].mesh['nodes'][elm[2]][2])
                        glVertex3f(self.faces[f].mesh['nodes'][elm[1]][0],
                                   self.faces[f].mesh['nodes'][elm[1]][1],
                                   self.faces[f].mesh['nodes'][elm[1]][2])
                        glVertex3f(self.faces[f].mesh['nodes'][elm[0]][0],
                                   self.faces[f].mesh['nodes'][elm[0]][1],
                                   self.faces[f].mesh['nodes'][elm[0]][2])
                        glEnd()
            glEndList()

            # -----------
            # DRAW ELEMENT LINES
            # -------------------
            self.displayLists['wireframe'] = glGenLists(1)
            glNewList(self.displayLists['wireframe'], GL_COMPILE)
            glLineWidth(3.0)
            glColor3f(self.colors['element_lines_pre'][0], 
                      self.colors['element_lines_pre'][1],
                      self.colors['element_lines_pre'][2])
            for f in self.faces:
                if len(self.faces[f].mesh['elements']) != 0:
                    glBegin(GL_LINES)
                    for e in self.faces[f].mesh['elements']:
                        elm = self.faces[f].mesh['elements'][e]
                        glVertex3f(self.faces[f].mesh['nodes'][elm[0]][0],
                                   self.faces[f].mesh['nodes'][elm[0]][1],
                                   self.faces[f].mesh['nodes'][elm[0]][2])
                        glVertex3f(self.faces[f].mesh['nodes'][elm[1]][0],
                                   self.faces[f].mesh['nodes'][elm[1]][1],
                                   self.faces[f].mesh['nodes'][elm[1]][2])
            
                        glVertex3f(self.faces[f].mesh['nodes'][elm[1]][0],
                                   self.faces[f].mesh['nodes'][elm[1]][1],
                                   self.faces[f].mesh['nodes'][elm[1]][2])
                        glVertex3f(self.faces[f].mesh['nodes'][elm[2]][0],
                                   self.faces[f].mesh['nodes'][elm[2]][1],
                                   self.faces[f].mesh['nodes'][elm[2]][2])
            
                        glVertex3f(self.faces[f].mesh['nodes'][elm[2]][0],
                                   self.faces[f].mesh['nodes'][elm[2]][1],
                                   self.faces[f].mesh['nodes'][elm[2]][2])
                        glVertex3f(self.faces[f].mesh['nodes'][elm[0]][0],
                                   self.faces[f].mesh['nodes'][elm[0]][1],
                                   self.faces[f].mesh['nodes'][elm[0]][2])
                    glEnd()
            glEndList()
        else:
            pass
#        print(f'self.displayLists (after): {self.displayLists}')


    def add_face_condition(self, face_id, ctype, data=None, cond_id=None):
        '''
    Store a geometry-based condition on a face (survives remeshing).

    After meshing, :meth:`build_nodesets_from_geometry` creates ``part.nodesets``.
    '''
        face_id = int(face_id)
        if face_id not in self.faces:
            raise KeyError('Unknown face id %s' % face_id)
        if cond_id is None:
            cond_id = '%s_%d' % (ctype, len(self.face_conditions.get(face_id, [])) + 1)
        entry = {'id': str(cond_id), 'type': str(ctype), 'data': data or {}}
        self.face_conditions.setdefault(face_id, []).append(entry)
        return entry

    def add_edge_condition(self, edge_id, ctype, data=None, cond_id=None):
        edge_id = int(edge_id)
        if edge_id not in self.edges:
            raise KeyError('Unknown edge id %s' % edge_id)
        if cond_id is None:
            cond_id = '%s_%d' % (ctype, len(self.edge_conditions.get(edge_id, [])) + 1)
        entry = {'id': str(cond_id), 'type': str(ctype), 'data': data or {}}
        self.edge_conditions.setdefault(edge_id, []).append(entry)
        return entry

    def remove_face_condition(self, face_id, cond_id):
        '''Remove a single geometry condition entry by its ``id`` on a face.'''
        face_id = int(face_id)
        entries = self.face_conditions.get(face_id)
        if not entries:
            return
        kept = [e for e in entries if e.get('id') != str(cond_id)]
        if kept:
            self.face_conditions[face_id] = kept
        else:
            del self.face_conditions[face_id]

    def remove_geometry_conditions(self, face_id=None, edge_id=None):
        if face_id is not None:
            self.face_conditions.pop(int(face_id), None)
        if edge_id is not None:
            self.edge_conditions.pop(int(edge_id), None)

    def build_nodesets_from_geometry(self):
        '''Refresh ``nodesets`` entries for geometry-based face/edge conditions.'''
        build_nodesets_from_geometry(self)

    def _triangle_normal(self, p1, p2, p3):
        v1 = np.array(p2) - np.array(p1)
        v2 = np.array(p3) - np.array(p1)
        n = np.cross(v1, v2)
        norm = np.linalg.norm(n)
        if norm <= 1e-16:
            return (0.0, 0.0, 1.0)
        n = n / norm
        return (float(n[0]), float(n[1]), float(n[2]))


    def _coord_for_node_number(self, nnum):
        node = self.mesh.nodes.get(nnum)
        if node is None:
            return None
        return node.coord[0], node.coord[1], node.coord[2]


    def _generate_volume_mesh_display_lists(self):
        '''OpenGL display lists for a Gmsh volume mesh (TET4 / TET10) on part.mesh.'''
        tris = boundary_triangles_from_mesh(self.mesh)
        wf_mode = getattr(self, 'mesh_wireframe_mode', 'skin') or 'skin'

        self.displayLists['elements'] = glGenLists(1)
        glNewList(self.displayLists['elements'], GL_COMPILE)
        glColor3f(
            self.colors['element_faces_pre'][0],
            self.colors['element_faces_pre'][1],
            self.colors['element_faces_pre'][2],
        )
        for a, b, c in tris:
            p1 = self._coord_for_node_number(a)
            p2 = self._coord_for_node_number(b)
            p3 = self._coord_for_node_number(c)
            if p1 is None or p2 is None or p3 is None:
                continue
            n = self._triangle_normal(p1, p2, p3)
            glBegin(GL_TRIANGLES)
            glNormal3f(n[0], n[1], n[2])
            glVertex3f(p1[0], p1[1], p1[2])
            glVertex3f(p2[0], p2[1], p2[2])
            glVertex3f(p3[0], p3[1], p3[2])
            glEnd()
            glBegin(GL_TRIANGLES)
            glNormal3f(-n[0], -n[1], -n[2])
            glVertex3f(p3[0], p3[1], p3[2])
            glVertex3f(p2[0], p2[1], p2[2])
            glVertex3f(p1[0], p1[1], p1[2])
            glEnd()
        glEndList()

        self.displayLists['wireframe'] = glGenLists(1)
        glNewList(self.displayLists['wireframe'], GL_COMPILE)
        glLineWidth(1.5)
        glColor3f(
            self.colors['element_lines_pre'][0],
            self.colors['element_lines_pre'][1],
            self.colors['element_lines_pre'][2],
        )
        if wf_mode == 'surface':
            self._gl_draw_face_mesh_wireframe()
        else:
            if wf_mode == 'skin':
                edge_set = boundary_edges_from_volume_mesh(self.mesh)
            else:
                edge_set = set()
                for el in self.mesh.elements.values():
                    if el.type not in ('TET4N', 'TET10N'):
                        continue
                    corners = [nd.number for nd in el.nodes[:4]]
                    for i, j in (
                        (corners[0], corners[1]),
                        (corners[1], corners[2]),
                        (corners[2], corners[0]),
                        (corners[0], corners[3]),
                        (corners[1], corners[3]),
                        (corners[2], corners[3]),
                    ):
                        edge_set.add((min(i, j), max(i, j)))
            glBegin(GL_LINES)
            for i, j in edge_set:
                p1 = self._coord_for_node_number(i)
                p2 = self._coord_for_node_number(j)
                if p1 is None or p2 is None:
                    continue
                glVertex3f(p1[0], p1[1], p1[2])
                glVertex3f(p2[0], p2[1], p2[2])
            glEnd()
        glEndList()

        self.displayLists['nodes'] = glGenLists(1)
        glNewList(self.displayLists['nodes'], GL_COMPILE)
        glPointSize(4.0)
        glColor3f(
            self.colors['nodes_pre'][0],
            self.colors['nodes_pre'][1],
            self.colors['nodes_pre'][2],
        )
        glBegin(GL_POINTS)
        for node in self.mesh.nodes.values():
            glVertex3f(node.coord[0], node.coord[1], node.coord[2])
        glEnd()
        glEndList()

    def _gl_draw_face_mesh_wireframe(self):
        '''Wireframe from per-face Gmsh surface meshes (``face.mesh``).'''
        has_any = False
        glBegin(GL_LINES)
        for face in self.faces.values():
            fm = face.mesh
            if not fm.get('elements'):
                continue
            has_any = True
            for a, b, c in fm['elements'].values():
                for i, j in ((a, b), (b, c), (c, a)):
                    n1 = fm['nodes'].get(i)
                    n2 = fm['nodes'].get(j)
                    if n1 is None or n2 is None:
                        p1 = self._coord_for_node_number(i)
                        p2 = self._coord_for_node_number(j)
                    else:
                        p1, p2 = n1, n2
                    if p1 is None or p2 is None:
                        continue
                    glVertex3f(p1[0], p1[1], p1[2])
                    glVertex3f(p2[0], p2[1], p2[2])
        if not has_any:
            edge_set = boundary_edges_from_volume_mesh(self.mesh)
            for i, j in edge_set:
                p1 = self._coord_for_node_number(i)
                p2 = self._coord_for_node_number(j)
                if p1 is None or p2 is None:
                    continue
                glVertex3f(p1[0], p1[1], p1[2])
                glVertex3f(p2[0], p2[1], p2[2])
        glEnd()


def _step_file_stem(filename):
    import os
    base = os.path.basename(filename)
    for ext in ('.step', '.STEP', '.stp', '.STP'):
        if base.endswith(ext):
            return base[:-len(ext)]
    return os.path.splitext(base)[0]


def import_step_file_as_parts(filename, mesher=None):
    '''
    Import a STEP file and return one :class:`Part` per body (root or solid).

    Uses OpenCascade when available; falls back to the legacy text parser as a
    single combined part.
    '''
    parts_out = []
    try:
        specs = import_step_tessellated_parts(filename)
        backend = specs[0].get('backend', 'OpenCascade') if specs else ''
        for spec in specs:
            pname = (spec.get('name') or '').strip() or 'part'
            part = Part(pname)
            if mesher is not None:
                part.mesher = mesher
            part.lines = {}
            part.edges = {}
            part.faces = {}
            part.step_source_path = os.path.abspath(filename)
            part.step_body_bbox = spec.get('bbox')
            part._populate_from_occ_import(spec)
            part._finalize_import_geometry()
            parts_out.append(part)
        if parts_out:
            n = len(parts_out)
            print(f"\n\tSTEP import backend: {backend} ({n} part{'s' if n != 1 else ''})")
            return parts_out
    except Exception as occ_error:
        print(f'\n\tOpenCascade import failed, using legacy parser. ({occ_error})')

    stem = _step_file_stem(filename) or 'part'
    part = Part(stem)
    if mesher is not None:
        part.mesher = mesher
    part.step_source_path = os.path.abspath(filename)
    part.readStepFile(filename)
    return [part]
