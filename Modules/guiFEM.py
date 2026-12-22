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






import sys
import re
import pickle
from math import floor, ceil
from copy import deepcopy
from scipy.spatial import Delaunay

sys.path.insert(1, '../Objects')
sys.path.insert(1, '../Modules')

from geometry import *
from quaternion import *
from solFEM import FEModel
from viewFEM import Viewer
from resultfields import (
    stressSubresultsForElements, strainSubresultsForElements,
    resolveSubresult, scalarKeys, BEAM_TYPES, CONTINUUM_TYPES,
    HISTORY_NODE_RESULTS, HISTORY_ELEMENT_RESULTS,
    HISTORY_RESULT_TREE_LABELS, NODE_DOF_NAMES, NODE_DOF_TREE_LABELS,
    FRF_PART_TREE, animationGroups, levelLabel,
)
from modelFEM import Model
from meshFEM import *
from helper import *
from selector import *
from converter import *
from meshes import *
from reader import *
from parts import cssColorNames, cssColorRGB, closestCssColor, ensurePartColor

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



class UserInterface(QtWidgets.QMainWindow):
    '''
The main user interface (GUI). This holds all
toolbars and menus. The FE-viewer (Viewer object)
is an OpenGL widget running inside this framework.
'''
    def __init__(self):
        QtWidgets.QMainWindow.__init__(self)

        self.setWindowIcon(QtGui.QIcon('../Icons/icon_view_result.png'))
        self.setWindowTitle('viewFEM - Finite Element Viewer')
        self.statusBar().showMessage('  ready  ')

        self.model = Model(self)
        self.viewer = Viewer(self)

        self.current_savefile = 'None'

        self.new_deletion = {}
        self.edit_context = {}
        self.new_edit_element = {}
        self.new_edit_set = {}
        self.new_mesh = {}
        self.new_node = {}
        self.new_node_movement = {}
        self.new_elements = {}
        self.new_point_mass = {}
        self.new_superelement = {}
        self.new_extrusion = {}
        self.new_conversion = {}
        self.new_orientation = {}
        self.new_position = {}
        self.new_rotation = {}
        self.new_mesh_view = {}
        self.new_geometry_view = {}
        self.new_material = {}
        self.new_section = {}
        self.new_section_assignment = {}
        self.pending_mesh_display_rebuild = False
        self.new_boundary = {}
        self.new_load = {}
        self.new_constraint = {}
        self.new_solution = {}
        self.new_solution_view = {}
        self.new_solfile = {}
        self.current_results = {'Solution': 'None', 'Result': 'None', 'Subresult': 'None'}

        self.new_file_import = {}
        self.new_results_open = {}
        self.new_model_open = {}
        
        exit = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_exit.png'),'Exit', self)
        exit.setShortcut('Ctrl+Q')
        exit.setStatusTip('Exit application')
        exit.triggered.connect(self.close)
        
        newsession = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_file.png'),'New', self)
        newsession.setStatusTip('Clear out current session')
        newsession.triggered.connect(self.clearModel)

        openfile = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_open.png'),'Open', self)
        openfile.setStatusTip('Open *.out file')
        openfile.triggered.connect(self.openFile)

        importfrom = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_import.png'),'Import', self)
        importfrom.setStatusTip('Import mesh from *.sol file')
        importfrom.triggered.connect(self.importFrom)

        export = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_export.png'),'Export', self)
        export.setStatusTip('Export mesh to *.sol file')
        export.triggered.connect(self.exportMesh)

        savefile = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_save.png'),'Save', self)
        savefile.setStatusTip('Save current session to *.mdl file')
        savefile.triggered.connect(self.saveFile)

        quicksave = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_quick_save.png'),'Quick Save', self)
        quicksave.setShortcut('Ctrl+S')
        quicksave.setStatusTip('Save current session to *.mdl file')
        quicksave.triggered.connect(self.quickSaveFile)

        camerahelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_origin_triad.png'),'Camera', self)
        camerahelp.setStatusTip('Help screen for instructions on how to move the camera')
        camerahelp.triggered.connect(self.cameraHelpScreen)

        selecthelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_nodes.png'),'Selecting', self)
        selecthelp.setStatusTip('Help screen for instructions on how to select nodes and elements')
        selecthelp.triggered.connect(self.selectHelpScreen)

        meshhelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_create_mesh.png'),'Meshes', self)
        meshhelp.setStatusTip('Help screen for creating, importing and manipulating mesh')
        meshhelp.triggered.connect(self.meshHelpScreen)

        materialhelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_material.png'),'Materials', self)
        materialhelp.setStatusTip('Help screen for creating and using materials')
        materialhelp.triggered.connect(self.materialHelpScreen)

        sectionhelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_beam_section.png'),'Sections', self)
        sectionhelp.setStatusTip('Help screen for creating and applying sections')
        sectionhelp.triggered.connect(self.sectionHelpScreen)

        solutionhelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_solution.png'),'Solutions', self)
        solutionhelp.setStatusTip('Help screen for creating and setting up solutions')
        solutionhelp.triggered.connect(self.solutionHelpScreen)

        boundaryhelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_boundary.png'),'Boundary Conditions', self)
        boundaryhelp.setStatusTip('Help screen for creating and applying boundary conditions')
        boundaryhelp.triggered.connect(self.boundaryHelpScreen)

        constrainthelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_touch_lock.png'),'Multipoint Constraints', self)
        constrainthelp.setStatusTip('Help screen for creating and applying multipoint constraints')
        constrainthelp.triggered.connect(self.constraintHelpScreen)

        loadhelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_uniform_load.png'),'Loads', self)
        loadhelp.setStatusTip('Help screen for creating and applying loads')
        loadhelp.triggered.connect(self.loadHelpScreen)

        solverhelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_file.png'),'Solver Files', self)
        solverhelp.setStatusTip('Help screen for creating and running solver files')
        solverhelp.triggered.connect(self.solverHelpScreen)

        resulthelp = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_results.png'),'Results', self)
        resulthelp.setStatusTip('Help screen for loading and displaying results')
        resulthelp.triggered.connect(self.resultHelpScreen)

        tutorialROD2N2D = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_rod2_beam2.png'),'Tutorial 1', self)
        tutorialROD2N2D.setStatusTip('Launch tutorial 1 in new window')
        tutorialROD2N2D.triggered.connect(self.tutorialROD2N2DHelpScreen)

        tutorialROD2N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_rod2_beam2.png'),'Tutorial 2', self)
        tutorialROD2N.setStatusTip('Launch tutorial 2 in new window')
        tutorialROD2N.triggered.connect(self.tutorialROD2NHelpScreen)

        tutorialBEAM2N2D = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_rod2_beam2.png'),'Tutorial 3', self)
        tutorialBEAM2N2D.setStatusTip('Launch tutorial 3 in new window')
        tutorialBEAM2N2D.triggered.connect(self.tutorialBEAM2N2DHelpScreen)

        tutorialBEAM2N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_rod2_beam2.png'),'Tutorial 4', self)
        tutorialBEAM2N.setStatusTip('Launch tutorial 4 in new window')
        tutorialBEAM2N.triggered.connect(self.tutorialBEAM2NHelpScreen)

        tutorialTRI3N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_tri3.png'),'Tutorial 5', self)
        tutorialTRI3N.setStatusTip('Launch tutorial 5 in new window')
        tutorialTRI3N.triggered.connect(self.tutorialTRI3NHelpScreen)

        tutorialTRI6N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_tri6.png'),'Tutorial 6', self)
        tutorialTRI6N.setStatusTip('Launch tutorial 6 in new window')
        tutorialTRI6N.triggered.connect(self.tutorialTRI6NHelpScreen)

        tutorialQUAD4N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_quad4.png'),'Tutorial 7', self)
        tutorialQUAD4N.setStatusTip('Launch tutorial 7 in new window')
        tutorialQUAD4N.triggered.connect(self.tutorialQUAD4NHelpScreen)

        tutorialQUAD8N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_quad8.png'),'Tutorial 8', self)
        tutorialQUAD8N.setStatusTip('Launch tutorial 8 in new window')
        tutorialQUAD8N.triggered.connect(self.tutorialQUAD8NHelpScreen)

        tutorialTET4N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_tet4.png'),'Tutorial 9', self)
        tutorialTET4N.setStatusTip('Launch tutorial 9 in new window')
        tutorialTET4N.triggered.connect(self.tutorialTET4NHelpScreen)

        tutorialTET10N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_tet10.png'),'Tutorial 10', self)
        tutorialTET10N.setStatusTip('Launch tutorial 10 in new window')
        tutorialTET10N.triggered.connect(self.tutorialTET10NHelpScreen)

        tutorialHEX8N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_hex8.png'),'Tutorial 11', self)
        tutorialHEX8N.setStatusTip('Launch tutorial 11 in new window')
        tutorialHEX8N.triggered.connect(self.tutorialHEX8NHelpScreen)

        tutorialHEX20N = QtWidgets.QAction(QtGui.QIcon('../Icons/pix_hex20.png'),'Tutorial 12', self)
        tutorialHEX20N.setStatusTip('Launch tutorial 12 in new window')
        tutorialHEX20N.triggered.connect(self.tutorialHEX20NHelpScreen)

        selectnodes = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_nodes.png'),'Select Nodes', self)
        selectnodes.setStatusTip('Select nodes')
        selectnodes.triggered.connect(self.selectNodes)

        selectelements = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_elements.png'),'Select Elements', self)
        selectelements.setStatusTip('Select elements')
        selectelements.triggered.connect(self.selectElements)

        selectlines = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_lines.png'),'Select Lines', self)
        selectlines.setStatusTip('Select lines')
        selectlines.triggered.connect(self.selectLines)

        selectfaces = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_faces.png'),'Select Faces', self)
        selectfaces.setStatusTip('Select faces')
        selectfaces.triggered.connect(self.selectFaces)

        selectvertices = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_nodes.png'),'Select Vertices', self)
        selectvertices.setStatusTip('Select vertices on STEP geometry')
        selectvertices.triggered.connect(self.selectVertices)

        selectvolumes = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_elements.png'),'Select Volumes', self)
        selectvolumes.setStatusTip('Select STEP parts (volumes)')
        selectvolumes.triggered.connect(self.selectVolumes)

        seedlines = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_seed_lines.png'),'Seed Lines', self)
        seedlines.setStatusTip('Seed selected lines, vertices or faces with an element size')
        seedlines.triggered.connect(self.seedLines)

        seedgeometry = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_seed_geometry.png'),'Seed Geometry', self)
        seedgeometry.setStatusTip('Seed geometry')
        seedgeometry.triggered.connect(self.seedGeometry)

        meshfaces = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_mesh_face.png'),'Mesh Faces', self)
        meshfaces.setStatusTip('Seed selected STEP faces with an element size')
        meshfaces.triggered.connect(self.meshFaces)

        meshgeometry = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_mesh_geometry.png'),'Mesh Geometry', self)
        meshgeometry.setStatusTip('Mesh selected STEP parts with Gmsh')
        meshgeometry.triggered.connect(self.meshGeometry)

        makeVertexNodeset = QtWidgets.QAction('Make Nodeset', self)
        makeVertexNodeset.setStatusTip('Create a nodeset from the mesh nodes on the selected vertices')
        makeVertexNodeset.triggered.connect(self.makeVertexNodeset)

        makeLineNodeset = QtWidgets.QAction('Make Nodeset', self)
        makeLineNodeset.setStatusTip('Create a nodeset from the mesh nodes on the selected lines')
        makeLineNodeset.triggered.connect(self.makeLineNodeset)

        makeFaceNodeset = QtWidgets.QAction('Make Nodeset', self)
        makeFaceNodeset.setStatusTip('Create a nodeset from the mesh nodes on the selected faces')
        makeFaceNodeset.triggered.connect(self.makeFaceNodeset)

        delete = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_delete.png'),'Delete', self)
        delete.setStatusTip('Delete sets, mesh, material, solutions, boundaries, loads...')
        delete.triggered.connect(self.deleteItem)

        edit = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_edit.png'),'Edit', self)
        edit.setStatusTip('Edit selected node/element, sets, material, section, mesh, boundary, constraint, load...')
        edit.triggered.connect(self.editItem)

        resetview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_reset_view.png'),'Reset view', self)
        resetview.setShortcut('R')
        resetview.setStatusTip('Reset view to origin')
        resetview.triggered.connect(self.viewer.camera.reset)
        resetview.triggered.connect(self.viewer.update)

        centerview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_center_view.png'),'Center view', self)
        centerview.setShortcut('C')
        centerview.setStatusTip('Center/uncenter view on model')
        centerview.triggered.connect(self.centerModel)
        centerview.triggered.connect(self.viewer.camera.reset)
        centerview.triggered.connect(self.viewer.update)

        viewleft = QtWidgets.QAction(QtGui.QIcon(''), 'View Left', self)
        viewleft.setShortcut('1')
        viewleft.setStatusTip('View Left')
        viewleft.triggered.connect(self.viewLeft)
        viewleft.triggered.connect(self.viewer.update)

        viewfront = QtWidgets.QAction(QtGui.QIcon(''), 'View Front', self)
        viewfront.setShortcut('2')
        viewfront.setStatusTip('View Front')
        viewfront.triggered.connect(self.viewFront)
        viewfront.triggered.connect(self.viewer.update)

        viewright = QtWidgets.QAction(QtGui.QIcon(''), 'View Right', self)
        viewright.setShortcut('3')
        viewright.setStatusTip('View Right')
        viewright.triggered.connect(self.viewRight)
        viewright.triggered.connect(self.viewer.update)

        viewback = QtWidgets.QAction(QtGui.QIcon(''), 'View Back', self)
        viewback.setShortcut('4')
        viewback.setStatusTip('View Back')
        viewback.triggered.connect(self.viewBack)
        viewback.triggered.connect(self.viewer.update)

        viewover = QtWidgets.QAction(QtGui.QIcon(''), 'View Over', self)
        viewover.setShortcut('5')
        viewover.setStatusTip('View Over')
        viewover.triggered.connect(self.viewOver)
        viewover.triggered.connect(self.viewer.update)

        viewunder = QtWidgets.QAction(QtGui.QIcon(''), 'View Under', self)
        viewunder.setShortcut('6')
        viewunder.setStatusTip('View Under')
        viewunder.triggered.connect(self.viewUnder)
        viewunder.triggered.connect(self.viewer.update)

        viewangled = QtWidgets.QAction(QtGui.QIcon(''), 'View XYZ', self)
        viewangled.setShortcut('7')
        viewangled.setStatusTip('View XYZ')
        viewangled.triggered.connect(self.viewAngled)
        viewangled.triggered.connect(self.viewer.update)

        nodesview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_nodes.png'),'Nodes', self)
        nodesview.setShortcut('N')
        nodesview.setStatusTip('Toggle view of nodes on/off')
        nodesview.triggered.connect(self.nodesView)

        hide = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_hide_elements.png'),'Hide Elements', self)
        hide.setStatusTip('Hide selected elements')
        hide.triggered.connect(self.hideElements)

        show = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_show_elements.png'),'Show Elements', self)
        show.setStatusTip('Show all elements in mesh')
        show.triggered.connect(self.showElements)

        wireframe = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_wireframe.png'),'Wireframe', self)
        wireframe.setShortcut('W')
        wireframe.setStatusTip('Change view to wireframe mode')
        wireframe.triggered.connect(self.wireframeView)

        meshlines = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_no_mesh_lines.png'),'Mesh Lines', self)
        meshlines.setShortcut('E')
        meshlines.setCheckable(True)
        meshlines.setChecked(True)
        meshlines.setStatusTip('Toggle mesh lines on/off')
        meshlines.triggered.connect(self.meshLinesView)
        self.meshLinesAction = meshlines

        superelementsview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_shaded.png'), 'Superelements', self)
        superelementsview.setCheckable(True)
        superelementsview.setChecked(False)
        superelementsview.setStatusTip('Show only superelements. Play animates one cycle at the strongest response.')
        superelementsview.triggered.connect(self.superelementsView)
        self.superelementsAction = superelementsview

        shaded = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_shaded.png'),'Shaded', self)
        shaded.setShortcut('S')
        shaded.setStatusTip('Change view to shaded mode')
        shaded.triggered.connect(self.shadedView)

        lighting = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_lighting.png'),'Lighting', self)
        lighting.setShortcut('L')
        lighting.setCheckable(True)
        lighting.setChecked(False)
        lighting.setStatusTip('Toggle OpenGL lighting on filled faces')
        lighting.triggered.connect(self.lightingView)
        self.lightingAction = lighting

        origin = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_origin_triad.png'),'Origin', self)
        origin.setShortcut('O')
        origin.setStatusTip('Show origin coordinate system')
        origin.triggered.connect(self.showOrigin)
        
        meshtree = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),'Mesh Tree', self)
        meshtree.setShortcut('H')
        meshtree.setStatusTip('Toggle Mesh Tree On/Off')
        meshtree.triggered.connect(self.showMeshTree)

        geometryview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_geometry.png'),'Current Geometry...', self)
        geometryview.setStatusTip('Select what geometry to view')
        geometryview.triggered.connect(self.selectGeometry)

        meshview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_mesh.png'),'Current Mesh...', self)
        meshview.setStatusTip('Select what mesh to view')
        meshview.triggered.connect(self.selectMesh)

        solutionview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_solution.png'),'Current Solution...', self)
        solutionview.setStatusTip('Select what solution to view')
        solutionview.triggered.connect(self.selectSolution)

        resultview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_results.png'),'Current Result...', self)
        resultview.setStatusTip('Select what result to view')
        resultview.triggered.connect(self.selectResult)

        highlightnode = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_highlight_node.png'),'Node', self)
        highlightnode.setStatusTip('Highlight node')
        highlightnode.triggered.connect(self.highlightNode)

        highlightelement = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_highlight_element.png'),'Element', self)
        highlightelement.setStatusTip('Highlight element')
        highlightelement.triggered.connect(self.highlightElement)

        highlightnodeset = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_highlight_nodeset.png'),'Highlight Nodeset', self)
        highlightnodeset.setStatusTip('Highlight nodeset')
        highlightnodeset.triggered.connect(self.highlightNodeSet)

        highlightelementset = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_highlight_elementset.png'),'Highlight Elementset', self)
        highlightelementset.setStatusTip('Highlight elementset')
        highlightelementset.triggered.connect(self.highlightElementSet)

        node = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_node.png'),'Create Node', self)
        node.setStatusTip('Create a new node')
        node.triggered.connect(self.createNode)

        movenodes = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_move_nodes.png'),'Move Nodes', self)
        movenodes.setStatusTip('Move the selected nodes')
        movenodes.triggered.connect(self.moveNodes)

        fusenodes = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_fuse_nodes.png'),'Fuse Nodes', self)
        fusenodes.setStatusTip('Fuse selected nodes within specified tolerance')
        fusenodes.triggered.connect(self.fuseNodes)

        pointmass = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_point_mass.png'),'Create Point Mass', self)
        pointmass.setStatusTip('Create a new point mass element')
        pointmass.triggered.connect(self.createPointMass)

        superelement = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_create_elementset.png'),'Create Superelement', self)
        superelement.setStatusTip('Define a Craig-Bampton superelement from an elementset and its external nodesets')
        superelement.triggered.connect(self.createSuperelement)

        element = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_elements.png'),'Create Elements', self)
        element.setStatusTip('Create new elements')
        element.triggered.connect(self.createElements)

        extrude = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_extrude_elements.png'),'Extrude Elements', self)
        extrude.setStatusTip('Create new elements by extruding from selected elements')
        extrude.triggered.connect(self.extrudeElements)

        convert = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_convert_elements.png'),'Convert Elements', self)
        convert.setStatusTip('Convert elements from one type to another')
        convert.triggered.connect(self.convertElements)

        insert = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_insert_elements.png'),'Insert Elements', self)
        insert.setShortcut('I')
        insert.setStatusTip('Insert elements between selected nodes')
        insert.triggered.connect(self.insertElements)

        splitbeams = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_split_beam.png'),'Split Beams', self)
        splitbeams.setStatusTip('Split beam elements into smaller elements')
        splitbeams.triggered.connect(self.splitBeams)

        beamorient = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_beam_orient.png'),'Beam Orientation', self)
        beamorient.setStatusTip('Set orientation on beam elements')
        beamorient.triggered.connect(self.beamOrientation)

        mesh = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_create_mesh.png'),'Create Mesh', self)
        mesh.setStatusTip('Create a mesh of several elementsets')
        mesh.triggered.connect(self.createMesh)

        resizeelements = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_resize_elements.png'),'Resize Elements', self)
        resizeelements.setStatusTip('Resize selected elements')
        resizeelements.triggered.connect(self.resizeElements)

        getinfo = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_get_info.png'),'Node/Element Info', self)
        getinfo.setStatusTip('Print out info about selected node/element')
        getinfo.triggered.connect(self.getNodeElementInfo)

        copynodes = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_copy_nodes.png'),'Copy Nodes', self)
        copynodes.setStatusTip('Copy nodes and offset')
        copynodes.triggered.connect(self.copyNodes)

        copy = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_copy.png'),'Copy Elements', self)
        copy.setStatusTip('Copy elements and offset')
        copy.triggered.connect(self.copyElements)

        mirrorcopy = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_mirror_copy.png'),'Mirror Elements', self)
        mirrorcopy.setStatusTip('Mirror copy selected elements about x-, y- or z-plane')
        mirrorcopy.triggered.connect(self.mirrorCopyElements)

        move = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_move_elements.png'),'Move Elements', self)
        move.setStatusTip('Move all elements in elementset by specified coordinates')
        move.triggered.connect(self.moveElements)

        rotate = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_rotate_elements.png'),'Rotate Elements', self)
        rotate.setStatusTip('Rotate all elements in elementset around specified axis')
        rotate.triggered.connect(self.rotateElements)

        distance = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_distance.png'),'Measure Distance', self)
        distance.setStatusTip('Measure distance between two selected nodes')
        distance.triggered.connect(self.measureDistance)

        renumberNodes = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_link.png'),'Renumber Nodes', self)
        renumberNodes.setStatusTip('Renumber nodes from input')
        renumberNodes.triggered.connect(self.renumberNodes)

        renumberElements = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_link.png'),'Renumber Elements', self)
        renumberElements.setStatusTip('Renumber elements from input')
        renumberElements.triggered.connect(self.renumberElements)

        nodeset = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_create_nodeset.png'),'Create Nodeset', self)
        nodeset.setStatusTip('Create a nodeset')
        nodeset.triggered.connect(self.createNodeset)

        pairnodesets = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_create_nodeset.png'), 'Pair Nodesets', self)
        pairnodesets.setStatusTip('Create nodesets of nodes that lie within a tolerance of another nodeset')
        pairnodesets.triggered.connect(self.pairNodesets)

        elementset = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_create_elementset.png'),'Create Elementset', self)
        elementset.setStatusTip('Create an elementset')
        elementset.triggered.connect(self.createElementset)

        checkquality = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_get_info.png'), 'Check Element Quality', self)
        checkquality.setStatusTip('Check quality of the selected elements')
        checkquality.triggered.connect(self.checkElementQuality)

        material = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_material.png'),'Create Material', self)
        material.setStatusTip('Create a material')
        material.triggered.connect(self.newMaterial)

        section = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_create_section.png'),'Create Section', self)
        section.setStatusTip('Create a Section')
        section.triggered.connect(self.newSection)

        beamsection = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_beam_section.png'),'Modify Beam Section', self)
        beamsection.setStatusTip('Modify Beam Section')
        beamsection.triggered.connect(self.newBeamSection)

        applySection = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_apply_section.png'),'Apply Section', self)
        applySection.setStatusTip('Apply section to elementset')
        applySection.triggered.connect(self.applySection)

        static = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_static.png'),'Static', self)
        static.setStatusTip('Static solver')
        static.triggered.connect(self.solveStatic)

        eigenmodes = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_eigenmodes.png'),'Eigenmodes', self)
        eigenmodes.setStatusTip('Eigenmodes solver')
        eigenmodes.triggered.connect(self.solveEigenmodes)

        modal = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_modal_dynamic.png'),'Modal Dynamic', self)
        modal.setStatusTip('Modal Dynamic solver')
        modal.triggered.connect(self.solveModalDynamic)

        steadystate = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_modal_dynamic.png'),'Steady State FRF', self)
        steadystate.setStatusTip('Steady-state modal FRF solver')
        steadystate.triggered.connect(self.solveSteadyState)

        jointharmonic = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_modal_dynamic.png'),'Joint Harmonic', self)
        jointharmonic.setStatusTip('Bolted-joint harmonic balance with unilateral contact')
        jointharmonic.triggered.connect(self.solveJointHarmonic)

        plastic = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_static_plastic.png'),'Static Plastic', self)
        plastic.setStatusTip('Static Plastic solver')
        plastic.triggered.connect(self.solveStaticPlastic)

        heattransfer = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_heat_transfer.png'),'Heat Transfer', self)
        heattransfer.setStatusTip('Heat Transfer solver')
        heattransfer.triggered.connect(self.solveHeatTransfer)

        touchlock = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_touch_lock.png'),'Touch Lock', self)
        touchlock.setStatusTip('Apply touchlock constraints between two nodesets')
        touchlock.triggered.connect(self.applyTouchLockConstraint)

        nodelock = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_point_lock.png'),'Node Lock', self)
        nodelock.setStatusTip('Apply nodelock constraint between one node and a set of nodes')
        nodelock.triggered.connect(self.applyNodeLockConstraint)
        
        spiderlock = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_spider.png'),'Spider', self)
        spiderlock.setStatusTip('Create a spider between one node and a set of nodes')
        spiderlock.triggered.connect(self.createSpider)
        
        uniformload = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_uniform_load.png'),'Uniform Load', self)
        uniformload.setStatusTip('Apply uniform load to nodeset')
        uniformload.triggered.connect(self.applyUniformLoad)

        concentratedload = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_concentrated_load.png'),'Concentrated Load', self)
        concentratedload.setStatusTip('Apply concentrated load to nodeset')
        concentratedload.triggered.connect(self.applyConcentratedLoad)
        
        distributedload = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_distributed_load.png'),'Distributed Load', self)
        distributedload.setStatusTip('Apply distributed load to elementset (beam elements only)')
        distributedload.triggered.connect(self.applyDistributedLoad)

        torqueload = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_torque_load.png'),'Torque Load', self)
        torqueload.setStatusTip('Apply torque load to node (beam elements only)')
        torqueload.triggered.connect(self.applyTorqueLoad)

        gravityload = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_gravity_load.png'),'Gravity Load', self)
        gravityload.setStatusTip('Apply gravity load to elementset')
        gravityload.triggered.connect(self.applyGravityLoad)

        dynamicload = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_dynamic_load.png'),'Dynamic Load', self)
        dynamicload.setStatusTip('Apply dynamic load to nodeset')
        dynamicload.triggered.connect(self.applyDynamicLoad)

        displacement = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_boundary.png'),'Displacement', self)
        displacement.setStatusTip('Apply displacement boundary to nodeset')
        displacement.triggered.connect(self.applyDisplacement)

        newsolfile = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_file.png'),'Write sol-file...', self)
        newsolfile.setStatusTip('Write a sol-file that can be run directly in solver')
        newsolfile.triggered.connect(self.newSolFile)

        runsolver = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_settings.png'),'Run sol-file in solver...', self)
        runsolver.setStatusTip('Run sol-file in the solver to generate results')
        runsolver.triggered.connect(self.runSolver)

        scalefactor = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_scale_factor.png'),'Scale Factor', self)
        scalefactor.setStatusTip('Set the scale factor for view of displacements')
        scalefactor.triggered.connect(self.setScaleFactor)

        scalediagram = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_scale_diagram.png'),'Scale Diagram', self)
        scalediagram.setStatusTip('Adjust the scale for shear and bending moment diagrams')
        scalediagram.triggered.connect(self.setShearBendingDiagram)

        average = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_average.png'),'Average Stress/Strain', self)
        average.setStatusTip('View average stresses and strains')
        average.triggered.connect(self.viewAverage)

        discrete = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_discrete.png'),'Discrete / Continuous Colormap', self)
        discrete.setStatusTip('Toggle discrete banded vs continuous rainbow colormap for displacement/stress/strain')
        discrete.triggered.connect(self.viewDiscreteColormap)

        animationspeed = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_animation_speed.png'),'Speed', self)
        animationspeed.setStatusTip('Set the frame to frame speed for animations')
        animationspeed.triggered.connect(self.setAnimationSpeed)

        animationonoff = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_start_pause.png'),'Play/Pause', self)
        animationonoff.setShortcut('P')
        animationonoff.setStatusTip('Turn animation on or off')
        animationonoff.triggered.connect(self.setAnimationOnOff)

        previousmode = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_previous.png'),'Previous Mode', self)
        previousmode.setStatusTip('Change to previous eigenmode')
        previousmode.triggered.connect(self.previousEigenmode)

        nextmode = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_next.png'),'Next Mode', self)
        nextmode.setStatusTip('Change to next eigenmode')
        nextmode.triggered.connect(self.nextEigenmode)

        empty1 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty1.setEnabled(False)
        empty2 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty2.setEnabled(False)
        empty3 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty3.setEnabled(False)
        empty4 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty4.setEnabled(False)
        empty5 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty5.setEnabled(False)
        empty6 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty6.setEnabled(False)
        empty7 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty7.setEnabled(False)
        empty8 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty8.setEnabled(False)
        empty9 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty9.setEnabled(False)
        empty10 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty10.setEnabled(False)
        empty11 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty11.setEnabled(False)
        empty12 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty12.setEnabled(False)
        empty13 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty13.setEnabled(False)
        empty14 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty14.setEnabled(False)
        empty15 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty15.setEnabled(False)
        empty16 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty16.setEnabled(False)
        empty17 = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),' ', self)
        empty17.setEnabled(False)

        menubar = self.menuBar()
        fileMenu = menubar.addMenu('&File')
        fileMenu.addAction(newsession)
        fileMenu.addAction(importfrom)
        fileMenu.addAction(export)
        fileMenu.addAction(openfile)
        fileMenu.addAction(savefile)
        fileMenu.addAction(quicksave)
        fileMenu.addAction(exit)
        editMenu = menubar.addMenu('&Edit')
        editMenu.addAction(selectnodes)
        editMenu.addAction(selectelements)
        editMenu.addAction(selectlines)
        editMenu.addAction(selectfaces)
        editMenu.addAction(selectvertices)
        editMenu.addAction(selectvolumes)
        editMenu.addAction(edit)
        editMenu.addAction(delete)
        viewMenu = menubar.addMenu('&View')
        viewMenu.addAction(resetview)
        viewMenu.addAction(centerview)
        anglesMenu = viewMenu.addMenu('&Highlight')
        anglesMenu.addAction(viewleft)
        anglesMenu.addAction(viewfront)
        anglesMenu.addAction(viewright)
        anglesMenu.addAction(viewback)
        anglesMenu.addAction(viewover)
        anglesMenu.addAction(viewunder)
        anglesMenu.addAction(viewangled)
        viewMenu.addAction(wireframe)
        viewMenu.addAction(meshlines)
        viewMenu.addAction(superelementsview)
        viewMenu.addAction(shaded)
        viewMenu.addAction(lighting)
        viewMenu.addAction(nodesview)
        viewMenu.addAction(origin)
        viewMenu.addAction(meshtree)
        highlightMenu = viewMenu.addMenu('&Highlight')
        highlightMenu.addAction(highlightnode)
        highlightMenu.addAction(highlightelement)
        highlightMenu.addAction(highlightnodeset)
        highlightMenu.addAction(highlightelementset)
        geometryMenu = menubar.addMenu('&Geometry')
        geometryMenu.addAction(geometryview)
        geometryMenu.addAction(selectvertices)
        geometryMenu.addAction(selectvolumes)
        geometryMenu.addAction(seedlines)
        geometryMenu.addAction(seedgeometry)
        geometryMenu.addAction(meshfaces)
        geometryMenu.addAction(meshgeometry)
        verticesMenu = geometryMenu.addMenu('&Vertices')
        verticesMenu.addAction(makeVertexNodeset)
        linesMenu = geometryMenu.addMenu('&Lines')
        linesMenu.addAction(makeLineNodeset)
        facesMenu = geometryMenu.addMenu('&Faces')
        facesMenu.addAction(makeFaceNodeset)
        meshMenu = menubar.addMenu('&Mesh')
        meshMenu.addAction(meshview)
        meshMenu.addAction(mesh)
        meshMenu.addAction(getinfo)
        nodeMenu = meshMenu.addMenu('&Nodes')
        nodeMenu.addAction(node)
        nodeMenu.addAction(copynodes)
        nodeMenu.addAction(movenodes)
        nodeMenu.addAction(fusenodes)
        nodeMenu.addAction(distance)
        nodeMenu.addAction(nodeset)
        nodeMenu.addAction(pairnodesets)
        nodeMenu.addAction(renumberNodes)
        elementMenu = meshMenu.addMenu('&Elements')
        elementMenu.addAction(element)
        elementMenu.addAction(superelement)
        elementMenu.addAction(extrude)
        elementMenu.addAction(pointmass)
        elementMenu.addAction(insert)
        elementMenu.addAction(convert)
        elementMenu.addAction(copy)
        elementMenu.addAction(mirrorcopy)
        elementMenu.addAction(move)
        elementMenu.addAction(rotate)
        elementMenu.addAction(resizeelements)
        elementMenu.addAction(splitbeams)
        elementMenu.addAction(beamorient)
        elementMenu.addAction(elementset)
        elementMenu.addAction(checkquality)
        elementMenu.addAction(renumberElements)
        materialMenu = meshMenu.addMenu('&Materials')
        materialMenu.addAction(material)
        sectionMenu = meshMenu.addMenu('&Sections')
        sectionMenu.addAction(section)
        sectionMenu.addAction(applySection)
        sectionMenu.addAction(beamsection)
        solverMenu = menubar.addMenu('&Solution')
        solverMenu.addAction(solutionview)
        solutionMenu = solverMenu.addMenu('&Solutions')
        solutionMenu.addAction(static)
        solutionMenu.addAction(eigenmodes)
        solutionMenu.addAction(modal)
        solutionMenu.addAction(steadystate)
        solutionMenu.addAction(jointharmonic)
        solutionMenu.addAction(plastic)
        solutionMenu.addAction(heattransfer)
        constraintsMenu = solverMenu.addMenu('&Constraints')
        constraintsMenu.addAction(touchlock)
        constraintsMenu.addAction(nodelock)
        constraintsMenu.addAction(spiderlock)
        boundMenu = solverMenu.addMenu('&Boundaries')
        boundMenu.addAction(displacement)
        loadsMenu = solverMenu.addMenu('&Loads')
        loadsMenu.addAction(uniformload)
        loadsMenu.addAction(concentratedload)
        loadsMenu.addAction(distributedload)
        loadsMenu.addAction(torqueload)
        loadsMenu.addAction(gravityload)
        loadsMenu.addAction(dynamicload)
        solverMenu.addAction(newsolfile)
        solverMenu.addAction(runsolver)
        resultMenu = menubar.addMenu('&Result')
        resultMenu.addAction(resultview)
        resultMenu.addAction(scalefactor)
        resultMenu.addAction(scalediagram)
        resultMenu.addAction(average)
        resultMenu.addAction(discrete)
        aniMenu = resultMenu.addMenu('&Animation')
        aniMenu.addAction(animationonoff)
        aniMenu.addAction(previousmode)
        aniMenu.addAction(nextmode)
        aniMenu.addAction(animationspeed)
        helpMenu = menubar.addMenu('&Help')
        helpMenu.addAction(camerahelp)
        helpMenu.addAction(selecthelp)
        helpMenu.addAction(meshhelp)
        helpMenu.addAction(materialhelp)
        helpMenu.addAction(sectionhelp)
        helpMenu.addAction(solutionhelp)
        helpMenu.addAction(boundaryhelp)
        helpMenu.addAction(constrainthelp)
        helpMenu.addAction(loadhelp)
        helpMenu.addAction(solverhelp)
        helpMenu.addAction(resulthelp)
        tutorialMenu = menubar.addMenu('&Tutorials')
        tutorialMenu.addAction(tutorialROD2N2D)
        tutorialMenu.addAction(tutorialROD2N)
        tutorialMenu.addAction(tutorialBEAM2N2D)
        tutorialMenu.addAction(tutorialBEAM2N)
        tutorialMenu.addAction(tutorialTRI3N)
        tutorialMenu.addAction(tutorialTRI6N)
        tutorialMenu.addAction(tutorialQUAD4N)
        tutorialMenu.addAction(tutorialQUAD8N)
        tutorialMenu.addAction(tutorialTET4N)
        tutorialMenu.addAction(tutorialTET10N)
        tutorialMenu.addAction(tutorialHEX8N)
        tutorialMenu.addAction(tutorialHEX20N)

        main_toolbar1 = QtWidgets.QToolBar('Main Toolbar Upper')
        main_toolbar1.setIconSize(QtCore.QSize(24,24))
        main_toolbar1.setMovable(False)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(geometryview)
        main_toolbar1.addAction(meshview)
        main_toolbar1.addAction(solutionview)
        main_toolbar1.addAction(resultview)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
#        main_toolbar1.addAction(resetview)
        main_toolbar1.addAction(lighting)
        main_toolbar1.addAction(shaded)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(highlightnode)
        main_toolbar1.addAction(highlightelement)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(mesh)
        main_toolbar1.addAction(element)
        main_toolbar1.addAction(extrude)
        main_toolbar1.addAction(insert)
        main_toolbar1.addAction(convert)
        main_toolbar1.addAction(resizeelements)
        main_toolbar1.addAction(rotate)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(nodeset)
        main_toolbar1.addAction(elementset)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(material)
        main_toolbar1.addAction(beamsection)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(static)
        main_toolbar1.addAction(plastic)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(touchlock)
        main_toolbar1.addAction(nodelock)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(uniformload)
        main_toolbar1.addAction(concentratedload)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(average)
        main_toolbar1.addAction(discrete)
        main_toolbar1.addAction(animationonoff)
        main_toolbar1.addAction(animationspeed)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()
        main_toolbar1.addAction(newsolfile)
        main_toolbar1.addSeparator()
        main_toolbar1.addSeparator()

        main_toolbar2 = QtWidgets.QToolBar('Main Toolbar Middle')
        main_toolbar2.setIconSize(QtCore.QSize(24,24))
        main_toolbar2.setMovable(False)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(selectlines)
        main_toolbar2.addAction(selectfaces)
        main_toolbar2.addAction(selectvertices)
        main_toolbar2.addAction(selectvolumes)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(centerview)
        main_toolbar2.addAction(wireframe)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(highlightnodeset)
        main_toolbar2.addAction(highlightelementset)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(node)
        main_toolbar2.addAction(fusenodes)
        main_toolbar2.addAction(copynodes)
        main_toolbar2.addAction(movenodes)
        main_toolbar2.addAction(copy)
        main_toolbar2.addAction(mirrorcopy)
        main_toolbar2.addAction(move)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(hide)
        main_toolbar2.addAction(show)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(section)
        main_toolbar2.addAction(applySection)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(eigenmodes)
        main_toolbar2.addAction(modal)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(displacement)
        main_toolbar2.addAction(spiderlock)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(distributedload)
        main_toolbar2.addAction(torqueload)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(scalefactor)
        main_toolbar2.addAction(scalediagram)
        main_toolbar2.addAction(previousmode)
        main_toolbar2.addAction(nextmode)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()
        main_toolbar2.addAction(runsolver)
        main_toolbar2.addSeparator()
        main_toolbar2.addSeparator()

        main_toolbar3 = QtWidgets.QToolBar('Main Toolbar Lower')
        main_toolbar3.setIconSize(QtCore.QSize(24,24))
        main_toolbar3.setMovable(False)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(delete)
        main_toolbar3.addAction(edit)
        main_toolbar3.addAction(selectnodes)
        main_toolbar3.addAction(selectelements)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(origin)
        main_toolbar3.addAction(nodesview)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(getinfo)
        main_toolbar3.addAction(distance)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(seedlines)
        main_toolbar3.addAction(seedgeometry)
        main_toolbar3.addAction(meshfaces)
        main_toolbar3.addAction(meshgeometry)
        main_toolbar3.addAction(superelement)
        main_toolbar3.addAction(pointmass)
        main_toolbar3.addAction(beamorient)
        main_toolbar3.addAction(splitbeams)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(empty6)
        main_toolbar3.addAction(empty7)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(empty8)
        main_toolbar3.addAction(empty9)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(heattransfer)
        main_toolbar3.addAction(steadystate)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(empty11)
        main_toolbar3.addAction(empty12)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(gravityload)
        main_toolbar3.addAction(dynamicload)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(meshlines)
        main_toolbar3.addAction(superelementsview)
        main_toolbar3.addAction(empty14)
        main_toolbar3.addAction(empty15)
        main_toolbar3.addAction(empty16)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()
        main_toolbar3.addAction(empty17)
        main_toolbar3.addSeparator()
        main_toolbar3.addSeparator()


        btnViewGeometry = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_geometry.png'),'Change view to Geometry', self)
        btnViewGeometry.triggered.connect(self.btnViewGeometryAction)
        btnViewGeometry.setStatusTip('Change view to Geometry')
        btnViewMesh = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_mesh.png'),'Change view to Mesh', self)
        btnViewMesh.triggered.connect(self.btnViewMeshAction)
        btnViewMesh.setStatusTip('Change view to Mesh')
        btnViewConstraint = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_constraint.png'),'Change view to Constraints', self)
        btnViewConstraint.triggered.connect(self.btnViewConstraintAction)
        btnViewConstraint.setStatusTip('Change view to Constraints')
        btnViewBoundary = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_boundary.png'),'Change view to Boundaries', self)
        btnViewBoundary.triggered.connect(self.btnViewBoundaryAction)
        btnViewBoundary.setStatusTip('Change view to Boundaries')
        btnViewLoad = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_load.png'),'Change view to Loads', self)
        btnViewLoad.triggered.connect(self.btnViewLoadAction)
        btnViewLoad.setStatusTip('Change view to Loads')
        btnViewSolution = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_solution.png'),'Change view to Solutions', self)
        btnViewSolution.triggered.connect(self.btnViewSolutionAction)
        btnViewSolution.setStatusTip('Change view to Solution')
        btnViewResult = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_result.png'),'Change view to Results', self)
        btnViewResult.triggered.connect(self.btnViewResultAction)
        btnViewResult.setStatusTip('Change view to Result')

        view_toolbar = QtWidgets.QToolBar('View Toolbar')
        view_toolbar.setIconSize(QtCore.QSize(48,48))
        view_toolbar.setMovable(False)
        view_toolbar.addAction(empty1)
        view_toolbar.addAction(empty2)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewGeometry)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewMesh)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewConstraint)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewBoundary)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewLoad)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewSolution)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewResult)
        view_toolbar.addSeparator()

        self.addToolBar(QtCore.Qt.LeftToolBarArea, view_toolbar)

        parentWidget = QtWidgets.QWidget()
        tool1 = QtWidgets.QToolBar()
        tool1.addWidget(main_toolbar1)
        tool2 = QtWidgets.QToolBar()
        tool2.addWidget(main_toolbar2)
        tool3 = QtWidgets.QToolBar()
        tool3.addWidget(main_toolbar3)

        vbox = QtWidgets.QVBoxLayout()
        vbox.setContentsMargins(0,5,5,5)
        vbox.setSpacing(0)

        vbox.addWidget(tool1)
        vbox.addWidget(tool2)
        vbox.addWidget(tool3)

        self.meshTree = QtWidgets.QTreeWidget()
        self.meshTree.setHeaderHidden(True)
        self.meshTree.setUniformRowHeights(True)
        self.meshTree.setAnimated(True)
        self.meshTree.setIndentation(16)
        self.meshTree.setMinimumWidth(180)
        self.meshTree.setMaximumWidth(420)
        self.meshTree.setSizePolicy(QtWidgets.QSizePolicy.Preferred,
                                   QtWidgets.QSizePolicy.Expanding)
        self.meshTree.setStyleSheet(
            'QTreeWidget { background-color: #f0f0f0; border: 1px solid #b0b0b0; '
            'font-family: Consolas, monospace; font-size: 11px; }'
        )
        self.meshTree.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
        self.meshTree.customContextMenuRequested.connect(self.meshTreeContextMenu)
        self.meshTree.itemClicked.connect(self.meshTreeItemClicked)

        self.viewer.setSizePolicy(QtWidgets.QSizePolicy.Expanding,
                                  QtWidgets.QSizePolicy.Expanding)

        self.viewSplitter = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.viewSplitter.setChildrenCollapsible(False)
        self.viewSplitter.addWidget(self.meshTree)
        self.viewSplitter.addWidget(self.viewer)
        self.viewSplitter.setStretchFactor(0, 0)
        self.viewSplitter.setStretchFactor(1, 1)
        self.viewSplitter.setSizes([240, 960])
        vbox.addWidget(self.viewSplitter)

        self.terminalLog = QtWidgets.QPlainTextEdit()
        self.terminalLog.setReadOnly(True)
        self.terminalLog.setLineWrapMode(QtWidgets.QPlainTextEdit.NoWrap)
        self.terminalLog.setMaximumBlockCount(24)
        self.terminalLog.setFont(QtGui.QFont('Consolas', 9))
        fm = self.terminalLog.fontMetrics()
        self.terminalLog.setFixedHeight(fm.lineSpacing() * 8 + 12)
        self.terminalLog.setStyleSheet('QPlainTextEdit { background-color: #d4d4d4; color: #1e1e1e; }')
        self.terminalLog.setPlaceholderText('Terminal output (last 8 lines)...')
        vbox.addWidget(self.terminalLog)

        self.log_pending = ''
        self.stdout_bridge = StdoutBridge(self)
        self.stdout_bridge.textWritten.connect(self.appendTerminalText)
        self.stdout_original = sys.stdout
        self.stdout_tee = StdoutTee(self.stdout_original, self.stdout_bridge)
        sys.stdout = self.stdout_tee

        parentWidget.setLayout(vbox)
        self.setCentralWidget(parentWidget)

        self.centerWindow()
        self.resize(1200,800)
        self.refreshMeshTree()


    def appendTerminalText(self, text):
        '''
    Append stdout text to the on-screen log, keeping the last 8 lines.
    '''
        self.log_pending += text
        while '\n' in self.log_pending:
            line, self.log_pending = self.log_pending.split('\n', 1)
            self.terminalLog.appendPlainText(line)


    def closeEvent(self, event):
        if hasattr(self, 'stdout_original'):
            sys.stdout = self.stdout_original
        QtWidgets.QMainWindow.closeEvent(self, event)


    def centerWindow(self):
        '''
    Center Window on the Current Screen,
    with Multi-Monitor support
    '''
        self.showNormal()
        window_geometry = self.frameGeometry()
        self.resize(int(QtWidgets.QDesktopWidget().screenGeometry().width() // 1.3),
                    int(QtWidgets.QDesktopWidget().screenGeometry().height() // 1.5))
        mousepointer_position = QtWidgets.QApplication.desktop().cursor().pos()
        screen = QtWidgets.QApplication.desktop().screenNumber(mousepointer_position)
        centerPoint = QtWidgets.QApplication.desktop().screenGeometry(screen).center()
        window_geometry.moveCenter(centerPoint)
        return bool(not self.move(window_geometry.topLeft()))


    def keyPressEvent(self, e):
        '''
    Capture the user holding down CTRL, SHIFT
    or ALT, to be used while clicking the mouse
    for manipulation of the camera.
    '''
        if e.key() == QtCore.Qt.Key_Control:
            self.viewer.activeCTRL = True
        if e.key() == QtCore.Qt.Key_Shift:
            self.viewer.activeSHIFT = True
        if e.key() == QtCore.Qt.Key_Alt:
            self.viewer.activeALT = True


    def keyReleaseEvent(self, e):
        '''
    Capture the user releasing CTRL, SHIFT
    or ALT, to be used while clicking the mouse
    for manipulation of the camera.
    '''
        if e.key() == QtCore.Qt.Key_Control:
            self.viewer.activeCTRL = False
        if e.key() == QtCore.Qt.Key_Shift:
            self.viewer.activeSHIFT = False
        if e.key() == QtCore.Qt.Key_Alt:
            self.viewer.activeALT = False


    def cameraHelpScreen(self):
        self.help = HelpScreen('camera')
    def selectHelpScreen(self):
        self.help = HelpScreen('selection')
    def meshHelpScreen(self):
        self.help = HelpScreen('meshes')
    def materialHelpScreen(self):
        self.help = HelpScreen('materials')
    def sectionHelpScreen(self):
        self.help = HelpScreen('sections')
    def solutionHelpScreen(self):
        self.help = HelpScreen('solutions')
    def boundaryHelpScreen(self):
        self.help = HelpScreen('boundaries')
    def constraintHelpScreen(self):
        self.help = HelpScreen('constraints')
    def loadHelpScreen(self):
        self.help = HelpScreen('loads')
    def solverHelpScreen(self):
        self.help = HelpScreen('solver')
    def resultHelpScreen(self):
        self.help = HelpScreen('results')
    def tutorialROD2N2DHelpScreen(self):
        self.help = HelpScreen('tutorial_ROD2N2D')
    def tutorialROD2NHelpScreen(self):
        self.help = HelpScreen('tutorial_ROD2N')
    def tutorialBEAM2N2DHelpScreen(self):
        self.help = HelpScreen('tutorial_BEAM2N2D')
    def tutorialBEAM2NHelpScreen(self):
        self.help = HelpScreen('tutorial_BEAM2N')
    def tutorialTRI3NHelpScreen(self):
        self.help = HelpScreen('tutorial_TRI3N')
    def tutorialTRI6NHelpScreen(self):
        self.help = HelpScreen('tutorial_TRI6N')
    def tutorialQUAD4NHelpScreen(self):
        self.help = HelpScreen('tutorial_QUAD4N')
    def tutorialQUAD8NHelpScreen(self):
        self.help = HelpScreen('tutorial_QUAD8N')
    def tutorialTET4NHelpScreen(self):
        self.help = HelpScreen('tutorial_TET4N')
    def tutorialTET10NHelpScreen(self):
        self.help = HelpScreen('tutorial_TET10N')
    def tutorialHEX8NHelpScreen(self):
        self.help = HelpScreen('tutorial_HEX8N')
    def tutorialHEX20NHelpScreen(self):
        self.help = HelpScreen('tutorial_HEX20N')


    def clearModel(self):
        '''
    Asks if user is certain they want to clear
    away current session and start a new one.
    If so, clear out all data in self.model.
    '''
        is_certain = QtWidgets.QMessageBox.question(self, 'New Session',
                    'Are you sure you want to start a new session?\nAll unsaved data will be lost', \
                        QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No, QtWidgets.QMessageBox.No)
        if is_certain == QtWidgets.QMessageBox.Yes:
            self.model.clearModel()
            self.current_savefile = 'None'
            self.refreshMeshTree()
            print('\n\tAll data now cleared from current session.\n')
        else:
            pass


    def openFile(self):
        '''
    Open an existing *.out file or *.mdl file
    with the help of PyQt's built-in 
    QFileDialog class. 
    '''
        filename = QtWidgets.QFileDialog.getOpenFileName(self, 'Open file', './')[0]
        if filename[-4:] == '.out':
            self.new_results_open['file'] = filename
            self.viewer.update()
        elif filename[-4:] == '.mdl':
            self.current_savefile = filename
            self.new_model_open['file'] = filename
            self.viewer.update()
        else:
            print('\n\tUnknown file type. Accepted input is:')
            print('\t*.out, *.mdl')


    def importFrom(self):
        '''
    Import meshes, solutions, boundaries, loads, 
    elementsets and nodesets from a *.sol file,
    *.out file or *.mesh file with the help of PyQt's
    built-in QFileDialog class. 
    '''
        filename = QtWidgets.QFileDialog.getOpenFileName(self, 'Open file', './')[0]
        if not filename:
            return
        low = filename.lower()
        if filename[-4:] == '.out':
            print('\n\tImport mesh from *.out file not supported.')
            print('\tUse Open instead, and create an elementset')
            print('\tof that mesh to use in a new mesh.')
        elif filename[-4:] == '.sol':
            self.new_file_import['file'] = filename
            self.viewer.update()
        elif filename[-4:] == '.bdf':
            self.new_file_import['file'] = filename
            self.viewer.update()
        elif filename[-4:] == '.inp':
            self.new_file_import['file'] = filename
            self.viewer.update()
        elif filename[-4:] == '.dat':
            self.new_file_import['file'] = filename
            self.viewer.update()
        elif low.endswith('.stp') or low.endswith('.step'):
            self.new_file_import['file'] = filename
            self.viewer.update()
        elif filename[-4:] == '.mdl':
            print('\n\tImport mesh from *.mdl file not supported. Use Open.')
        else:
            print('\n\tUnknown file type. Accepted input is:')
            print('\t*.sol, *.bdf')
            

    def _writeModelFile(self, filename):
        '''Write the current session to an .mdl file.'''
        tmpmodel = Model(self)
        del tmpmodel.gui
        tmpmodel.nodesets = self.model.nodesets
        tmpmodel.elementsets = self.model.elementsets
        tmpmodel.nodeset_names = dict(getattr(self.model, 'nodeset_names', {}) or {})
        tmpmodel.elementset_names = dict(getattr(self.model, 'elementset_names', {}) or {})
        tmpmodel.materials = self.model.materials
        tmpmodel.sections = self.model.sections
        tmpmodel.meshes = self.model.meshes
        tmpmodel.displayLists = self.model.displayLists
        pickle.dump((tmpmodel,), open(filename, 'wb'))


    def saveFile(self):
        '''
    Save specified meshes, solutions, boundaries,
    loads, elementsets and nodesets in a *.mdl
    file with the help of PyQt's built-in
    QFileDialog class.
    '''
        chosen = QtWidgets.QFileDialog.getSaveFileName(
            self, 'Save file', './', 'Model (*.mdl)')[0]
        if not chosen:
            return
        filename = str(chosen)
        if not filename.lower().endswith('.mdl'):
            filename += '.mdl'
        if os.path.exists(filename):
            print('\n\tOverwriting model file '+filename+'\n')
        self.current_savefile = filename
        self._writeModelFile(filename)


    def quickSaveFile(self):
        '''
    Quick saves current session in *.mdl-file,
    or if model is not previously saved to *.mdl-file
    call function: saveFile()
    '''
        filename = self.current_savefile
        if filename and filename != 'None' and os.path.isfile(filename):
            print('\n\tOverwriting model file '+filename+'\n')
            self._writeModelFile(filename)
        else:
            self.saveFile()


    def exportMesh(self):
        '''
    Export current mesh to a *.sol file with
    the same name as the mesh.
    '''
        filename = str(QtWidgets.QFileDialog.getSaveFileName(self, 'Save file', './')[0])
        solfile = ''
        if filename[-4:] == '.sol':
            self.current_savefile = filename
            filename = filename[:-4]
        for i in range(len(filename)):
            if filename[-i-1] == '/' or filename[-i-1] == '\\':
                solfile = str(filename[-i:])
                break
        if os.path.exists(filename+'.sol'):
            print('\n\tOverwriting *.sol file '+solfile+'.sol\n')
        fobj = open(filename+'.sol','w')
        fobj.write('#\n#\n#\n')
        nodes = self.model.meshes[self.viewer.currentMesh].nodes
        for node in nodes:
            fobj.write('NODE, '+str(nodes[node].number)+', '+ \
                                str(nodes[node].coord[0][0])+', '+ \
                                str(nodes[node].coord[1][0])+', '+ \
                                str(nodes[node].coord[2][0])+'\n')
        fobj.write('#\n#\n#\n')
        elements = self.model.meshes[self.viewer.currentMesh].elements
        for element in elements:
            fobj.write('ELEMENT, '+str(elements[element].type)+', '+ \
                                   str(elements[element].number)+', 0')
            for node in elements[element].nodes:
                fobj.write(', '+str(node.number))
            fobj.write('\n')
        fobj.write('#\n#\n#\n')
        fobj.close()


    def newSolFile(self):
        '''
    Call up a dialog box to generate a *.sol file 
    with specific solutions chosen by the user.
    '''
        writeSolFile = {}
        used_sol_file_number = True
        filenum = 1
        while used_sol_file_number:
            if os.path.exists('sol_file-'+str(filenum)+'.sol'):
                filenum += 1
            else:
                used_sol_file_number = False
        writeSolFile['inputs'] = {'Name': 'sol_file-'+str(filenum)}
        writeSolFile['current'] = {'Solution': 'None'}
        if self.viewer.currentSolution != 'None':
            writeSolFile['current']['Solution'] = self.viewer.currentSolution
        writeSolFile['choices'] = [ ['Solution'], {} ]
        if len(self.model.meshes) != 0:
            sols = self.model.meshes[self.viewer.currentMesh].solutionDefinitions()
            if len(sols) != 0:
                writeSolFile['types'] = {}
                writeSolFile['frequency'] = {}
                for solution, sol in sols.items():
                    writeSolFile['choices'][1][solution] = []
                    writeSolFile['types'][solution] = sol.get('Type', '')
                    if sol.get('Type') == 'SteadyState':
                        writeSolFile['frequency'][solution] = sol.get(
                            'Frequency', '0.0, 100.0, 20, 3')
                    for result in sol['Results']:
                        writeSolFile['choices'][1][solution].append(result)
            else:
                print('\tNo solutions for current mesh to write to file.')
        else:
            print('\tNo meshes or solutions to write to file.')

        self.new_solfile = {}
        self.selectionWidget = InputSolFile(writeSolFile, self.new_solfile)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def runSolver(self):
        '''
    Select *.sol-file and run it in a separate OS process so the
    GUI stays responsive (no shared Python GIL). Live log is shown
    in an independent SolverProgressDialog window.
    '''
        import os

        if getattr(self, '_solver_dialog', None) is not None:
            dlg = self._solver_dialog
            if dlg.isVisible() and dlg.isRunning():
                print('\n\tA solver job is already running.')
                dlg.raise_()
                dlg.activateWindow()
                return

        filename = QtWidgets.QFileDialog.getOpenFileName(self, 'Open file', './')[0]
        if not filename:
            return
        if filename[-4:] != '.sol':
            print('\n\tUnknown file type. Accepted input is:')
            print('\t*.sol')
            return

        objects_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'Objects'))
        modules_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'Modules'))

        # Independent window (not parented to the main GUI → not always-on-top)
        self._solver_dialog = SolverProgressDialog()
        self._solver_dialog.show()
        self._solver_dialog.startSolver(
            filename,
            objects_dir=objects_dir,
            modules_dir=modules_dir,
            work_dir=os.getcwd(),
        )


    def deleteItem(self):
        '''
    Deletes selected item from model.
    '''
        if len(self.model.meshes) != 0:
            deleteItem = {}
            deleteItem['inputs'] = {}
            deleteItem['choices'] = [ ['Delete...', '---'],
                                     { 'Node(s)':	 ['Selected'],
                                       'Element(s)': ['Selected'],
                                       'Nodeset':	 [],
                                       'Elementset': [],
                                       'Superelement': [],
                                       'Material':   [],
                                       'Section':    [],
                                       'Mesh':   	 [],
                                       'Solution':   [],
                                       'Boundary':   [],
                                       'Constraint': [],
                                       'Load':   	 [] } ]
            for nodeset in self.model.nodesets.keys():
                deleteItem['choices'][1]['Nodeset'].append(str(nodeset))
            for elementset in self.model.elementsets.keys():
                deleteItem['choices'][1]['Elementset'].append(str(elementset))
            for mesh_obj in self.model.meshes.values():
                for sid in sorted(getattr(mesh_obj, 'superelements', {}) or {}):
                    deleteItem['choices'][1]['Superelement'].append(str(sid))
            for material in self.model.materials.keys():
                deleteItem['choices'][1]['Material'].append(material)
            for section in self.model.sections.keys():
                deleteItem['choices'][1]['Section'].append(section)
            for mesh in	self.model.meshes:
                deleteItem['choices'][1]['Mesh'].append(mesh)
                # Result meshes keep solutions as a list of names; only model
                # meshes have definition dicts with Boundaries/Loads/etc.
                for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                    deleteItem['choices'][1]['Solution'].append(solution)
                    for boundary in sol['Boundaries']:
                        deleteItem['choices'][1]['Boundary'].append(boundary)
                    for constraint in sol['Constraints']:
                        deleteItem['choices'][1]['Constraint'].append(constraint)
                    for load in sol['Loads']:
                        deleteItem['choices'][1]['Load'].append(load)
            for item in deleteItem['choices'][1]:
                if len(deleteItem['choices'][1][item]) == 0:
                    deleteItem['choices'][1][item].append('none')
            if self.viewer.currentMesh == 'None':
                self.viewer.currentMesh = deleteItem['choices'][1][0]
            deleteItem['current'] = {'Delete...': 'Mesh', '---': self.viewer.currentMesh}
            deleteItem['inOrder'] = ['Delete...', '---']
            self.new_deletion = {}
            self.selectionWidget = InputDialog(deleteItem, 'Delete', self.new_deletion)
            if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                self.viewer.update()
        else:
            print('\tThere are no meshes. Nothing to delete.')


    def formatDofs(self, dofs):
        if isinstance(dofs, (list, tuple)):
            return ', '.join(str(d) for d in dofs)
        return str(dofs).replace('[', '').replace(']', '')


    def findSolutionItem(self, category, name):
        '''Locate Boundary / Constraint / Load by name. Returns (mesh, solution, data) or None.'''
        key = {'Boundary': 'Boundaries', 'Constraint': 'Constraints', 'Load': 'Loads'}[category]
        for mesh_name, mesh in self.model.meshes.items():
            for sol_name, sol in mesh.solutionDefinitions().items():
                if name in sol.get(key, {}):
                    return mesh_name, sol_name, sol[key][name]
        return None


    def meshSolutionChoices(self, prefer_mesh=None, prefer_sol=None):
        choices = {}
        current = {'Mesh': None, 'Solution': None}
        for mesh in self.model.meshes:
            sols = self.model.meshes[mesh].solutionDefinitions()
            if not sols:
                continue
            choices[mesh] = list(sols.keys())
            if current['Mesh'] is None:
                current['Mesh'] = mesh
                current['Solution'] = choices[mesh][0]
        if prefer_mesh in choices:
            current['Mesh'] = prefer_mesh
            if prefer_sol in choices[prefer_mesh]:
                current['Solution'] = prefer_sol
            else:
                current['Solution'] = choices[prefer_mesh][0]
        return choices, current


    def editItem(self):
        '''
    Pick an item to edit (same categories as Delete), then open
    the matching create/edit dialog prefilled with current values.
        '''
        if len(self.model.meshes) == 0:
            print('\tThere are no meshes. Nothing to edit.')
            return
        editItem = {}
        editItem['inputs'] = {}
        editItem['choices'] = [ ['Edit...', '---'],
                                 { 'Node(s)':	 ['Selected'],
                                   'Element(s)': ['Selected'],
                                   'Nodeset':	 [],
                                   'Elementset': [],
                                   'Superelement': [],
                                   'Material':   [],
                                   'Section':    [],
                                   'Mesh':   	 [],
                                   'Boundary':   [],
                                   'Constraint': [],
                                   'Load':   	 [] } ]
        for nodeset in self.model.nodesets.keys():
            editItem['choices'][1]['Nodeset'].append(str(nodeset))
        for elementset in self.model.elementsets.keys():
            editItem['choices'][1]['Elementset'].append(str(elementset))
        for mesh_obj in self.model.meshes.values():
            for sid in sorted(getattr(mesh_obj, 'superelements', {}) or {}):
                editItem['choices'][1]['Superelement'].append(str(sid))
        for material in self.model.materials.keys():
            editItem['choices'][1]['Material'].append(material)
        for section in self.model.sections.keys():
            editItem['choices'][1]['Section'].append(section)
        for mesh in self.model.meshes:
            editItem['choices'][1]['Mesh'].append(mesh)
            for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                for boundary in sol['Boundaries']:
                    editItem['choices'][1]['Boundary'].append(boundary)
                for constraint in sol['Constraints']:
                    editItem['choices'][1]['Constraint'].append(constraint)
                for load in sol['Loads']:
                    editItem['choices'][1]['Load'].append(load)
        for item in editItem['choices'][1]:
            if len(editItem['choices'][1][item]) == 0:
                editItem['choices'][1][item].append('none')
        cur_mesh = self.viewer.currentMesh if self.viewer.currentMesh != 'None' else editItem['choices'][1]['Mesh'][0]
        editItem['current'] = {'Edit...': 'Mesh', '---': cur_mesh}
        editItem['inOrder'] = ['Edit...', '---']
        pick = {}
        self.selectionWidget = InputDialog(editItem, 'Edit', pick)
        if self.selectionWidget.exec_() != QtWidgets.QDialog.Accepted:
            return
        category = pick.get('Edit...')
        name = pick.get('---')
        if name == 'none' or category is None:
            print('\n\tNothing selected to edit.')
            return
        self.openEditDetail(category, name)


    def openEditDetail(self, category, name):
        '''Open the type-specific edit dialog and stage data for the model.'''
        self.edit_context = {}
        if category == 'Node(s)':
            self.editSelectedNode()
        elif category == 'Element(s)':
            self.editSelectedElement()
        elif category == 'Nodeset':
            self.editNodeset(int(name))
        elif category == 'Elementset':
            self.editElementset(int(name))
        elif category == 'Superelement':
            self.editSuperelement(int(name))
        elif category == 'Material':
            self.editMaterial(name)
        elif category == 'Section':
            self.editSection(name)
        elif category == 'Mesh':
            self.editMesh(name)
        elif category == 'Boundary':
            self.editBoundary(name)
        elif category == 'Constraint':
            self.editConstraint(name)
        elif category == 'Load':
            self.editLoad(name)
        elif category == 'Solution':
            self.editSolution(name)
        else:
            print('\n\tUnknown edit category:', category)


    def editSelectedNode(self):
        if self.viewer.currentMesh == 'None':
            print('\n\tNo mesh currently selected.')
            return
        if len(self.model.selected_nodes) != 1:
            print('\n\tSelect exactly one node to edit.')
            return
        n = next(iter(self.model.selected_nodes))
        node = self.model.selected_nodes[n]
        dlg = {}
        dlg['inputs'] = {
            'Number': str(node.number),
            'x-coordinate': str(node.coord[0][0]),
            'y-coordinate': str(node.coord[1][0]),
            'z-coordinate': str(node.coord[2][0]),
        }
        dlg['choices'] = [[], []]
        dlg['current'] = {}
        dlg['inOrder'] = ['Number', 'x-coordinate', 'y-coordinate', 'z-coordinate']
        self.edit_context = {'kind': 'Node', 'old_number': node.number}
        self.new_node = {}
        self.selectionWidget = InputDialog(dlg, 'Edit Node', self.new_node)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def editSelectedElement(self):
        if self.viewer.currentMesh == 'None':
            print('\n\tNo mesh currently selected.')
            return
        if len(self.model.selected_elements) != 1:
            print('\n\tSelect exactly one element to edit.')
            return
        e = next(iter(self.model.selected_elements))
        elm = self.model.selected_elements[e]
        dlg = {}
        dlg['inputs'] = {'Number': str(elm.number)}
        dlg['choices'] = [[], []]
        dlg['current'] = {}
        dlg['inOrder'] = ['Number']
        self.edit_context = {'kind': 'Element', 'old_number': elm.number}
        self.new_edit_element = {}
        self.selectionWidget = InputDialog(dlg, 'Edit Element', self.new_edit_element)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def editNodeset(self, set_id):
        if set_id not in self.model.nodesets:
            print('\n\tNodeset', set_id, 'not found.')
            return
        n_sel = len(self.model.selected_nodes)
        hint = ('Membership will be replaced by the %d currently selected node(s).'
                % n_sel if n_sel else 'No nodes selected — membership will be kept.')
        print('\n\tEdit nodeset', set_id, '-', hint)
        dlg = {}
        dlg['inputs'] = {'Number': str(set_id)}
        dlg['choices'] = [[], []]
        dlg['current'] = {}
        dlg['inOrder'] = ['Number']
        self.edit_context = {'kind': 'Nodeset', 'old_id': set_id}
        self.new_edit_set = {}
        self.selectionWidget = InputDialog(dlg, 'Edit Nodeset', self.new_edit_set)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def editElementset(self, set_id):
        if set_id not in self.model.elementsets:
            print('\n\tElementset', set_id, 'not found.')
            return
        n_sel = len(self.model.selected_elements)
        hint = ('Membership will be replaced by the %d currently selected element(s).'
                % n_sel if n_sel else 'No elements selected — membership will be kept.')
        print('\n\tEdit elementset', set_id, '-', hint)
        dlg = {}
        dlg['inputs'] = {'Number': str(set_id)}
        dlg['choices'] = [[], []]
        dlg['current'] = {}
        dlg['inOrder'] = ['Number']
        self.edit_context = {'kind': 'Elementset', 'old_id': set_id}
        self.new_edit_set = {}
        self.selectionWidget = InputDialog(dlg, 'Edit Elementset', self.new_edit_set)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def editMaterial(self, name):
        if name not in self.model.materials:
            print('\n\tMaterial', name, 'not found.')
            return
        mat = self.model.materials[name]
        dlg = {}
        dlg['inputs'] = {
            'Name': name,
            'Elasticity': str(mat.get('Elasticity', 0.)),
            'Poisson ratio': str(mat.get('Poisson ratio', 0.)),
            'Density': str(mat.get('Density', 0.)),
        }
        dlg['choices'] = [[], []]
        dlg['current'] = {}
        dlg['inOrder'] = ['Name', 'Elasticity', 'Poisson ratio', 'Density']
        self.edit_context = {'kind': 'Material', 'old_name': name}
        self.new_material = {}
        self.selectionWidget = InputDialog(dlg, 'Edit Material', self.new_material)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def editSection(self, name):
        if name not in self.model.sections:
            print('\n\tSection', name, 'not found.')
            return
        if len(self.model.materials) == 0:
            print('\n\tNo materials available.')
            return
        sec = self.model.sections[name]
        dlg = {}
        dlg['inputs'] = {
            'Name': name,
            'Thickness': str(sec.get('Thickness', sec.get('Thickness (2D)', 0.))),
            'Area (Rod or Beam)': str(sec.get('Area (Rod or Beam)', 0.)),
            'Izz (Beam)': str(sec.get('Izz (Beam)', 0.)),
            'Iyy (Beam 3D)': str(sec.get('Iyy (Beam 3D)', 0.)),
        }
        dlg['choices'] = [['Material'], list(self.model.materials.keys())]
        mat = sec.get('Material', dlg['choices'][1][0])
        if mat not in dlg['choices'][1]:
            mat = dlg['choices'][1][0]
        dlg['current'] = {'Material': mat}
        dlg['inOrder'] = ['Name', 'Material', 'Thickness',
                          'Area (Rod or Beam)', 'Izz (Beam)', 'Iyy (Beam 3D)']
        self.edit_context = {'kind': 'Section', 'old_name': name}
        self.new_section = {}
        self.selectionWidget = InputDialog(dlg, 'Edit Section', self.new_section)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def editMesh(self, name):
        if name not in self.model.meshes:
            print('\n\tMesh', name, 'not found.')
            return
        dlg = {}
        dlg['inputs'] = {'Name': name}
        dlg['choices'] = [[], []]
        dlg['current'] = {}
        dlg['inOrder'] = ['Name']
        self.edit_context = {'kind': 'Mesh', 'old_name': name}
        self.new_mesh = {}
        self.selectionWidget = InputDialog(dlg, 'Edit Mesh', self.new_mesh)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def editBoundary(self, name):
        found = self.findSolutionItem('Boundary', name)
        if found is None:
            print('\n\tBoundary', name, 'not found.')
            return
        if len(self.model.nodesets) == 0:
            print('\n\tNo nodesets available.')
            return
        mesh_name, sol_name, data = found
        choices, current = self.meshSolutionChoices(mesh_name, sol_name)
        if not choices:
            print('\n\tNo solutions to select from.')
            return
        dlg = {}
        dlg['inputs'] = {
            'Name': name,
            'Nodeset': str(data.get('Nodeset', max(self.model.nodesets.keys()))),
            'Displacement': str(data.get('Displacement', '0.')),
            'DOFs': self.formatDofs(data.get('DOFs', [1, 2, 3, 4, 5, 6])),
        }
        dlg['choices'] = [['Mesh', 'Solution'], choices]
        dlg['current'] = current
        dlg['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset', 'Displacement', 'DOFs']
        self.edit_context = {
            'kind': 'Boundary',
            'old_name': name,
            'old_mesh': mesh_name,
            'old_solution': sol_name,
        }
        self.new_boundary = {'Type': data.get('Type', 'Displacement')}
        self.selectionWidget = InputDialog(dlg, 'Edit Boundary', self.new_boundary)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def editConstraint(self, name):
        found = self.findSolutionItem('Constraint', name)
        if found is None:
            print('\n\tConstraint', name, 'not found.')
            return
        mesh_name, sol_name, data = found
        choices, current = self.meshSolutionChoices(mesh_name, sol_name)
        if not choices:
            print('\n\tNo solutions to select from.')
            return
        ctype = data.get('Type', 'NodeLock')
        dlg = {}
        dlg['inputs'] = {
            'Name': name,
            'Nodeset1': str(data.get('Nodeset1', '')),
            'Nodeset2': str(data.get('Nodeset2', '')),
            'DOFs': self.formatDofs(data.get('DOFs', [1, 2, 3, 4, 5, 6])),
        }
        dlg['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset1', 'Nodeset2', 'DOFs']
        if ctype == 'TouchLock':
            dlg['inputs']['Tolerance'] = str(data.get('Tolerance', '0.1'))
            dlg['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset1', 'Nodeset2', 'Tolerance', 'DOFs']
        dlg['choices'] = [['Mesh', 'Solution'], choices]
        dlg['current'] = current
        self.edit_context = {
            'kind': 'Constraint',
            'old_name': name,
            'old_mesh': mesh_name,
            'old_solution': sol_name,
        }
        self.new_constraint = {'Type': ctype}
        title = 'Edit TouchLock Constraint' if ctype == 'TouchLock' else 'Edit NodeLock Constraint'
        self.selectionWidget = InputDialog(dlg, title, self.new_constraint)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def editLoad(self, name):
        found = self.findSolutionItem('Load', name)
        if found is None:
            print('\n\tLoad', name, 'not found.')
            return
        mesh_name, sol_name, data = found
        choices, current = self.meshSolutionChoices(mesh_name, sol_name)
        if not choices:
            print('\n\tNo solutions to select from.')
            return
        ltype = data.get('Type', 'Force')
        dlg = {}
        dlg['choices'] = [['Mesh', 'Solution'], choices]
        dlg['current'] = current
        if ltype == 'ForceDistributed':
            dlg['inputs'] = {
                'Name': name,
                'Elementset': str(data.get('Elementset', '')),
                'Force': str(data.get('Force', '0.')),
                'x-vector': str(data.get('x-vector', '0.')),
                'y-vector': str(data.get('y-vector', '1.')),
                'z-vector': str(data.get('z-vector', '0.')),
            }
            dlg['inOrder'] = ['Name', 'Mesh', 'Solution', 'Elementset',
                              'Force', 'x-vector', 'y-vector', 'z-vector']
            apply_type = 'ForceDistributed'
        elif ltype == 'Torque':
            dlg['inputs'] = {
                'Name': name,
                'Nodeset': str(data.get('Nodeset', '')),
                'Torque': str(data.get('Torque', '0.')),
                'mx-vector': str(data.get('mx-vector', '0.')),
                'my-vector': str(data.get('my-vector', '0.')),
                'mz-vector': str(data.get('mz-vector', '1.')),
            }
            dlg['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset',
                              'Torque', 'mx-vector', 'my-vector', 'mz-vector']
            apply_type = 'Torque'
        elif ltype == 'Gravity':
            dlg['inputs'] = {
                'Name': name,
                'Elementset': str(data.get('Elementset', '')),
                'Acceleration': str(data.get('Acceleration', '9810')),
                'x-vector': str(data.get('x-vector', '0.')),
                'y-vector': str(data.get('y-vector', '-1.')),
                'z-vector': str(data.get('z-vector', '0.')),
            }
            dlg['inOrder'] = ['Name', 'Mesh', 'Solution', 'Elementset',
                              'Acceleration', 'x-vector', 'y-vector', 'z-vector']
            apply_type = 'Gravity'
        else:
            dlg['inputs'] = {
                'Name': name,
                'Nodeset': str(data.get('Nodeset', '')),
                'Force': str(data.get('Force', '0.')),
                'x-vector': str(data.get('x-vector', '0.')),
                'y-vector': str(data.get('y-vector', '1.')),
                'z-vector': str(data.get('z-vector', '0.')),
            }
            dlg['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset',
                              'Force', 'x-vector', 'y-vector', 'z-vector']
            if ltype in ('Force', 'ForceConcentrated', 'Dynamic'):
                apply_type = ltype
            else:
                # e.g. Acceleration from Dynamic — re-apply as Force then restore Type
                apply_type = 'Force'
        self.edit_context = {
            'kind': 'Load',
            'old_name': name,
            'old_mesh': mesh_name,
            'old_solution': sol_name,
            'preserve_type': ltype,
        }
        self.new_load = {'Type': apply_type}
        self.selectionWidget = InputDialog(dlg, 'Edit Load (' + str(ltype) + ')', self.new_load)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def _stepGeometry(self):
        '''The STEP part geometry currently on screen, if any.'''
        for name in (self.viewer.currentGeometry, self.viewer.currentMesh):
            geom = self.model.geometry.get(name)
            if geom and geom.get('is_parts'):
                return geom
        return None


    def selectVertices(self):
        '''
    Set the pointer to select vertices on STEP geometry.
        '''
        self.model.selected_vertices.clear()
        self.model.verticesSelected = False
        self.model.geoSelectOption = 'Vertices'
        self.statusBar().showMessage('  Selecting... vertices')
        self.viewer.update()


    def selectVolumes(self):
        '''
    Set the pointer to select whole STEP parts.
        '''
        self.model.selected_volumes.clear()
        self.model.volumesSelected = False
        self.model.geoSelectOption = 'Volumes'
        self.statusBar().showMessage('  Selecting... volumes')
        self.viewer.update()


    def selectLines(self):
        '''
    Set mouse pointer to select lines.
    '''
        if len(self.model.selected_lines) != 0:
            self.model.selected_lines.clear()
            self.viewer.update()
        self.model.geoSelectOption = 'Lines'
        self.statusBar().showMessage('  Selecting... lines' )


    def selectFaces(self):
        '''
    Set mouse pointer to select faces.
    '''
        if len(self.model.selected_faces) != 0:
            self.model.selected_faces.clear()
            self.viewer.update()
        self.model.geoSelectOption = 'Faces'
        self.statusBar().showMessage('  Selecting... faces' )


    def selectNodes(self):
        '''
    Set mouse pointer to select nodes.
    '''
        if len(self.model.selected_elements) != 0:
            self.model.selected_elements.clear()
            self.viewer.update()
        self.model.selectOption = 'Nodes'
        self.statusBar().showMessage('  Selecting... nodes' )


    def selectElements(self):
        '''
    Set mouse pointer to select elements.
    '''
        if len(self.model.selected_nodes) != 0:
            self.model.selected_nodes.clear()
            self.viewer.update()
        self.model.selectOption = 'Elements'
        self.statusBar().showMessage('  Selecting... elements' )


    def getNodeElementInfo(self):
        '''
    Prints out the available info on the
    currently selected node/element.
    '''
        result = self.viewer.currentDisplayList['result']
        solution = self.viewer.currentDisplayList['solution']
        if len(self.model.selected_nodes) == 1:
            for node in self.model.selected_nodes:
                print('\n\tNode number:', self.model.selected_nodes[node].number)
                print('\tCoord: '+str(self.model.selected_nodes[node].coord[0][0])+',',
                                  str(self.model.selected_nodes[node].coord[1][0])+',',
                                  str(self.model.selected_nodes[node].coord[2][0]))
                if result != 'None':
                    if solution in self.model.selected_nodes[node].solutions:
                        if result == 'displacement':
                            print('\tDisplacement [X, Y, Z, RX, RY, RZ, MAGN]')
                            print('\t', self.model.selected_nodes[node].solutions[solution][result])
                        elif result == 'nodeforce':
                            if result in self.model.selected_nodes[node].solutions[solution]:
                                print('\tNodeforce [FX, FY, FZ, MX, MY, MZ, MAGN]')
                                print('\t', self.model.selected_nodes[node].solutions[solution][result])
                        elif result == 'stress':
                            if 'avg_stress' in self.model.selected_nodes[node].solutions[solution]:
                                avg = self.model.selected_nodes[node].solutions[solution]['avg_stress']
                                keys = scalarKeys(avg)
                                print('\tAverage stress', keys)
                                print('\t', [avg.get(k) for k in keys])
                        elif result == 'strain':
                            if 'avg_strain' in self.model.selected_nodes[node].solutions[solution]:
                                avg = self.model.selected_nodes[node].solutions[solution]['avg_strain']
                                keys = scalarKeys(avg)
                                print('\tAverage strain', keys)
                                print('\t', [avg.get(k) for k in keys])
                        else:
                            pass
        elif len(self.model.selected_elements) == 1:
            for element in self.model.selected_elements:
                print('\n\tElement number:', self.model.selected_elements[element].number)
                print('\tElement type:', self.model.selected_elements[element].type)
                elm_nodes = []
                for node in range(len(self.model.selected_elements[element].nodes)):
                    elm_nodes.append(self.model.selected_elements[element].nodes[node].number)
                print('\tElement nodes:', elm_nodes)
                if result != 'None':
                    if solution in self.model.selected_elements[element].solutions:
                        if result == 'elementforce':
                            print('\tElementforce [FX, FY1, FZ1, MX1, MY1, MZ1, FY2, FZ2, MX2, MY2, MZ2]')
                            print('\t', self.model.selected_elements[element].solutions[solution][result])
                        elif result in ['stress', 'strain']:
                            nodal = self.model.selected_elements[element].solutions[solution][result]['nodal']
                            # Collect keys from first nodal entry
                            sample = nodal[next(iter(nodal))]
                            keys = scalarKeys(sample)
                            print('\t'+result.capitalize(), keys)
                            extremes = {}
                            for k in keys:
                                extremes[k] = resolveSubresult(sample, k)
                            for node in nodal:
                                entry = nodal[node]
                                for k in keys:
                                    v = resolveSubresult(entry, k)
                                    if v is None:
                                        continue
                                    if k in ('MinPrincipal', 'MinPrinc'):
                                        if v < extremes[k]:
                                            extremes[k] = v
                                    elif k == 'VonMises' or (isinstance(v, float) and v >= 0 and k in (
                                            'Tresca', 'Torsion-Mx')):
                                        if v > extremes[k]:
                                            extremes[k] = v
                                    else:
                                        if abs(v) > abs(extremes[k]):
                                            extremes[k] = v
                            print('\t', [extremes[k] for k in keys])
                        else:
                            pass
                print('\tElement section:', self.model.selected_elements[element].section)
#				if hasattr(self.model.selected_elements[element], 'crossSection'):
#					print('\tElement cross section:', self.model.selected_elements[element].crossSection)
#				if hasattr(self.model.selected_elements[element], 'orientation'):
#					print('\tElement orientation:', self.model.selected_elements[element].orientation['x-vec'],
#													self.model.selected_elements[element].orientation['y-vec'],
#													self.model.selected_elements[element].orientation['z-vec'])
        elif len(self.model.selected_vertices) == 1:
            vert = next(iter(self.model.selected_vertices.values()))
            print('\n\tVertex:', next(iter(self.model.selected_vertices)))
            print('\tCoord:', vert.point.x(), vert.point.y(), vert.point.z())
            print('\tElement size:', vert.element_size)
        elif len(self.model.selected_lines) == 1:
            line = next(iter(self.model.selected_lines.values()))
            key = next(iter(self.model.selected_lines))
            if not isinstance(line, dict):
                print('\n\tLine:', key)
                print('\tLength:', line.length)
                print('\tElement size:', line.element_size)
                print('\tSeeds:', len(line.seeds))
            else:
                print('\n\tLine number:', key)
                print('\tLine length:', line['length'])
                print('\tLine number of seeds:', line['n_seed'])

        elif len(self.model.selected_volumes) != 0:
            for name, part in self.model.selected_volumes.items():
                if isinstance(part, dict):
                    continue
                print('\n\tPart:', name)
                print('\tFaces:', len(part.faces), ' Lines:', len(part.lines), ' Vertices:', len(part.vertices))
                print('\tElements:', len(part.element_ids), ' Elementset:', part.elementset_id)
        elif len(self.model.selected_faces) != 0:
            face0 = next(iter(self.model.selected_faces.values()))
            if not isinstance(face0, dict):
                for key, face in self.model.selected_faces.items():
                    print('\n\tFace:', key)
                    print('\tLines:', len(face.lines))
                    print('\tElement size:', face.element_size)
                return
            for face in self.model.selected_faces:
                print('\n\tFace number:', face)
                print('\tFace area: ...?')
                print('\tFace lines: ...?')
                for edge in self.model.selected_faces[face]['edges']:
#					print('edge:', edge)
                    print('all_seeds = [', end='')
                    for line in self.model.selected_faces[face]['edges'][edge]['lines']:
#						print(self.viewer.currentGeometry+'_edge'+str(edge)+'_line'+str(line)+' = [', end='')
#						for point in self.model.selected_lines[line]['points']:
#							print('(', point[0], ',', point[1], '),')
#						print('\b\b]')
#						print(self.viewer.currentGeometry+'_edge'+str(edge)+'_line'+str(line)+'_seeds = [', end='')
                        for seed in self.model.selected_lines[line]['seeds']:
                            print('(', seed[0], ',', seed[1], ',', seed[2], '),')
                    print(']')

        else:
            print('\n\tPlease select the node or element you wish')
            print('\tto print out the information about.')


    def seedLines(self):
        '''
    Seed selected lines with input from
    the user using a dialog box.
    On STEP geometry the value is an element size, and it
    follows the current pick mode (lines, vertices, faces, volumes).
    '''
        geom = self._stepGeometry()
        if geom is not None:
            kind = {
                'Lines': 'lines',
                'Vertices': 'vertices',
                'Faces': 'faces',
                'Volumes': 'volumes',
            }.get(self.model.geoSelectOption, 'lines')
            selected = {
                'lines': self.model.selected_lines,
                'vertices': self.model.selected_vertices,
                'faces': self.model.selected_faces,
                'volumes': self.model.selected_volumes,
            }[kind]
            if len(selected) == 0:
                print('\n\tNothing selected to seed. Pick %s first.' % kind)
                return
            text, ok = QtWidgets.QInputDialog.getText(
                self, 'Seed ' + kind, 'Element size:', text='5.')
            if not ok:
                return
            try:
                size = float(str(text))
            except ValueError:
                print('\n\tElement size must be a number.')
                return
            try:
                self.model.seedPartEntities(size, kind)
            except ValueError as exc:
                print('\n\t%s' % exc)
                return
            self.viewer.update()
            return
        if self.model.linesSelected:
            n_seeds = 3
            text, ok = QtWidgets.QInputDialog.getText(self, 'Seed Lines', 'Number of seeds:', text=str(n_seeds))
            if ok and (len(self.model.selected_lines) != 0):
                print(str(text).split(','))
                print(len(str(text).split(',')))
                if str(text).isdigit():
                    for line in self.model.selected_lines:
                        self.model.selected_lines[line]['n_seed'] = int(text)
                        self.model.seedLine(line)
                        print('\n\tLine length:', self.model.selected_lines[line]['length'])
                        print('\tLine number of seeds:', self.model.selected_lines[line]['n_seed'])
                elif len(str(text).split(',')) == 2:
                    user_input = str(text).split(',')
                    for line in self.model.selected_lines:
                        self.model.selected_lines[line]['n_seed'] = int(user_input[0])
                        self.model.seedLine(line,float(user_input[1]))
                        print('\n\tLine length:', self.model.selected_lines[line]['length'])
                        print('\tLine number of seeds:', self.model.selected_lines[line]['n_seed'])
                else:
                    print('\n\t'+text+' is not a valid number of seeds.')
        else:
            print('\n\tNo lines selected.')


    def seedGeometry(self):
        '''
    Seed selected geometry with input from
    the user using a dialog box.
    '''
        geom = self._stepGeometry()
        if geom is not None:
            text, ok = QtWidgets.QInputDialog.getText(
                self, 'Seed Geometry', 'Element size for every line:', text='5.')
            if not ok:
                return
            try:
                size = float(str(text))
            except ValueError:
                print('\n\tElement size must be a number.')
                return
            self.model.seedPartEntities(size, 'all')
            self.viewer.update()
            return
        if len(self.model.geometry) != 0:
            element_size = 5
            text, ok = QtWidgets.QInputDialog.getText(self, 'Seed Geometry', 'Element size:', text=str(element_size))
            if ok:
                try:
                    element_size = float(str(text))
                except ValueError:
                    print('\n\tElement size must be a number. Try again.')
                else:
                    geom = self.model.geometry[self.viewer.currentGeometry]
                    geom['mesh_size'] = element_size
                    for line in geom['lines']:
                        length = geom['lines'][line]['length']
                        if length < element_size:
                            n_seed = 2
                        else:
                            n_seed = round((length+0.1)/element_size)
                        geom['lines'][line]['n_seed'] = n_seed
                        geom['lines'][line]['seeds'].clear()
                        print()
                        print('length:', geom['lines'][line]['length'])
                        print('n_seed:', geom['lines'][line]['n_seed'])
                        self.model.seedLine(line)					
        else:
            print('\n\tNo geometry currently selected.')


    def meshFaces(self):
        '''
    Mesh selected faces assuming it has been
    assigned a mesh element size.
    On STEP geometry this seeds the selected faces instead.
    The volume mesh is made with Mesh Geometry.
    '''
        geom = self._stepGeometry()
        if geom is not None:
            if len(self.model.selected_faces) == 0:
                print('\n\tSelect the faces you want to seed, then try again.')
                return
            text, ok = QtWidgets.QInputDialog.getText(
                self, 'Seed Faces', 'Element size:', text='5.')
            if not ok:
                return
            try:
                size = float(str(text))
            except ValueError:
                print('\n\tElement size must be a number.')
                return
            self.model.seedPartEntities(size, 'faces')
            self.viewer.update()
            return
        if len(self.model.geometry) == 0:
            print('\n\tNo geometry currently selected.')
        else:
            geom = self.model.geometry[self.viewer.currentGeometry]
            if geom['mesh_size'] == None:
                print('\n\tYou must assign a mesh size to the selected geometry')
                printn('\tbefore you can mesh it.')
            else:
                self.model.meshFaces()


    def meshGeometry(self):
        '''
    Mesh one or more STEP parts with Gmsh and merge
    the elements into the mesh those parts belong to.
    '''
        mesh_name, names = self.model.partsToMesh()
        if not names:
            print('\n\tNo STEP parts to mesh. Import a STEP file first.')
            return
        meshParts = {}
        meshParts['inputs'] = {'Parts': ', '.join(names), 'Global size': '5.'}
        meshParts['choices'] = [['Element'], ['TET4N', 'TET10N']]
        meshParts['current'] = {'Element': 'TET4N'}
        meshParts['inOrder'] = ['Parts', 'Element', 'Global size']
        self.new_part_mesh = {}
        self.selectionWidget = InputDialog(meshParts, 'Mesh Parts', self.new_part_mesh)
        accepted = self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted
        # Closing the parentless mesh dialog returns activation to this window.
        self.selectionWidget.close()
        self.raise_()
        self.activateWindow()
        if not accepted:
            return
        part_names = [n.strip() for n in self.new_part_mesh.get('Parts', '').split(',') if n.strip()]
        if not part_names:
            print('\n\tNo part names given.')
            return
        try:
            global_size = float(self.new_part_mesh.get('Global size', '5'))
        except ValueError:
            print('\n\tGlobal element size must be a number.')
            return
        element_type = self.new_part_mesh.get('Element', 'TET4N')
        progress = QtWidgets.QProgressDialog('Meshing...', None, 0, 100, self)
        progress.setWindowTitle('Mesh Parts')
        progress.setWindowModality(QtCore.Qt.WindowModal)
        progress.setMinimumDuration(0)
        progress.setValue(0)

        def progress_cb(message, percent):
            if message:
                progress.setLabelText(message)
            if percent is not None:
                progress.setValue(max(0, min(100, int(percent))))
            QtWidgets.QApplication.processEvents()

        self.suspend_viewer = True
        try:
            self.viewer.makeCurrent()
            self.model.meshStepParts(
                mesh_name, part_names, element_type, global_size, progress_cb=progress_cb)
        except Exception as exc:
            print('\n\tMeshing failed: %s' % exc)
            QtWidgets.QMessageBox.warning(self, 'Mesh Parts', str(exc))
        finally:
            self.suspend_viewer = False
            progress.setValue(100)
            # A hidden progress dialog can stay the active window and block
            # shortcuts. Destroy it, then give activation back to this window.
            progress.reset()
            progress.hide()
            progress.close()
            progress.deleteLater()
            QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.raise_()
        self.activateWindow()
        QtWidgets.QApplication.processEvents()
        self.viewer.update()


    def selectGeometry(self):
        '''
    Select the current geometry to be seen in 
    the viewer from a dialog box.
    '''
        if len(self.model.geometry) != 0:
            self.model.nodesSelected = False
            self.model.elementsSelected = False
            self.model.selected_nodes.clear()
            self.model.selected_elements.clear()
            self.model.linesSelected = False
            self.model.facesSelected = False
            self.model.volumesSelected = False
            self.model.selected_lines.clear()
            self.model.selected_faces.clear()
            self.model.selected_volumes.clear()
            selectGeometry = {}
            selectGeometry['inputs'] = {}
            selectGeometry['choices'] = [ ['Geometry'], [] ]
            for geom in	self.model.geometry:
                selectGeometry['choices'][1].append(geom)
            if self.viewer.currentGeometry == 'None':
                self.viewer.currentGeometry = selectGeometry['choices'][1][0]
            selectGeometry['current'] = {'Geometry': self.viewer.currentGeometry}
            selectGeometry['inOrder'] = ['Geometry']
            self.new_geometry_view = {}
            self.selectionWidget = InputDialog(selectGeometry, 'Current Geometry', self.new_geometry_view)
            if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                self.viewer.update()
        else:
            print('\tNo geometries to select.')


    def selectMesh(self):
        '''
    Select the current mesh to be seen in the
    viewer from a dialog box.
    '''
        if len(self.model.meshes) != 0:
            self.model.nodesSelected = False
            self.model.elementsSelected = False
            self.model.selected_nodes.clear()
            self.model.selected_elements.clear()
            self.model.linesSelected = False
            self.model.facesSelected = False
            self.model.volumesSelected = False
            self.model.selected_lines.clear()
            self.model.selected_faces.clear()
            self.model.selected_volumes.clear()
            selectMesh = {}
            selectMesh['inputs'] = {}
            selectMesh['choices'] = [ ['Mesh'], [] ]
            for mesh in	self.model.meshes:
                selectMesh['choices'][1].append(mesh)
            if self.viewer.currentMesh == 'None':
                self.viewer.currentMesh = selectMesh['choices'][1][0]
            selectMesh['current'] = {'Mesh': self.viewer.currentMesh}
            selectMesh['inOrder'] = ['Mesh']
            self.new_mesh_view = {}
            self.selectionWidget = InputDialog(selectMesh, 'Current Mesh', self.new_mesh_view)
            if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                self.viewer.update()
        else:
            print('\tNo meshes to select.')


    def selectSolution(self):
        '''
    Select the current solution to be seen in the
    viewer from a dialog box.
    '''
        if len(self.model.meshes) != 0:
            self.model.nodesSelected = False
            self.model.elementsSelected = False
            self.model.selected_nodes.clear()
            self.model.selected_elements.clear()
            self.model.linesSelected = False
            self.model.facesSelected = False
            self.model.volumesSelected = False
            self.model.selected_lines.clear()
            self.model.selected_faces.clear()
            self.model.selected_volumes.clear()
            selectSolution = {}
            selectSolution['inputs'] = {}
            selectSolution['choices'] = [ ['Mesh', 'Solution'], {} ]
            noSolutions = True
            for mesh in	self.model.meshes:
                if self.viewer.currentMesh == 'None':
                    self.viewer.currentMesh = mesh
                sols = self.model.meshes[mesh].solutionDefinitions()
                if not sols:
                    pass
                else:
                    noSolutions = False
                    selectSolution['choices'][1][mesh] = []
                    for solution in sols:
                        selectSolution['choices'][1][mesh].append(solution)
            if noSolutions:
                print('\tNo solutions to select from')
            else:
                if self.viewer.currentSolution == 'None':
                    cur_sols = self.model.meshes[self.viewer.currentMesh].solutionDefinitions()
                    if cur_sols:
                        self.viewer.currentSolution = selectSolution['choices'][1][self.viewer.currentMesh][0]
                    else:
                        for mesh in self.model.meshes:
                            if self.model.meshes[mesh].solutionDefinitions():
                                self.viewer.currentMesh = mesh
                                break
                        self.viewer.currentSolution = selectSolution['choices'][1][self.viewer.currentMesh][0]
                selectSolution['current'] = {'Mesh': self.viewer.currentMesh,
                                             'Solution': self.viewer.currentSolution}
                selectSolution['inOrder'] = ['Mesh', 'Solution']
                self.new_solution_view = {}
                self.selectionWidget = InputDialog(selectSolution, 'Current Solution', self.new_solution_view)
                if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                    self.viewer.update()
        else:
            print('\tNo meshes to select solutions from.')


    def selectResult(self):
        '''
    Select the current result to be seen in the
    viewer from a dialog box.
    '''
        if len(self.model.results) != 0:
            self.model.nodesSelected = False
            self.model.elementsSelected = False
            self.model.selected_nodes.clear()
            self.model.selected_elements.clear()
            self.model.linesSelected = False
            self.model.facesSelected = False
            self.model.volumesSelected = False
            self.model.selected_lines.clear()
            self.model.selected_faces.clear()
            self.model.selected_volumes.clear()
            selectResult = {}
            selectResult['inputs'] = {}
            selectResult['choices'] = [ ['Solution', 'Result', 'Subresult'], {} ]
            selectResult['current'] = {'Solution': 'None', 'Result': 'None', 'Subresult': 'None'}
            for newResults in self.model.results:
                for solution in self.model.results[newResults].solutions:
                    selectResult['current']['Solution'] = solution
                    selectResult['choices'][1][solution] = {}
                    if self.model.results[newResults].solutions[solution].type not in ['ModalDynamic', 'SteadyState', 'JointHarmonic']:
                        for result in self.model.results[newResults].solutions[solution].results:
                            if result == 'displacement':
                                selectResult['choices'][1][solution]['displacement'] = ['x-dir', 'y-dir', 'z-dir', 'magnitude']
                                selectResult['current']['Result'] = result
                                selectResult['current']['Subresult'] = 'magnitude'
                            elif (result == 'nodeforce') and ('plot' in self.model.results[newResults].solutions[solution].results[result]):
                                selectResult['choices'][1][solution]['nodeforce'] = ['Force', 'Moment']
                                selectResult['current']['Result'] = result
                                selectResult['current']['Subresult'] = 'Force'
                            elif (result == 'elementforce') and ('plot' in self.model.results[newResults].solutions[solution].results[result]):
                                selectResult['choices'][1][solution]['elementforce'] = ['FX', 'FY', 'FZ', 'MX', 'MY', 'MZ']
                                selectResult['current']['Result'] = result
                                selectResult['current']['Subresult'] = 'FX'
                            elif (result == 'stress') and ('plot' in self.model.results[newResults].solutions[solution].results[result]):
                                mesh = self.model.results[newResults].solutions[solution].mesh
                                selectResult['choices'][1][solution]['stress'] = stressSubresultsForElements(mesh.elements)
                                selectResult['current']['Result'] = result
                                selectResult['current']['Subresult'] = 'VonMises'
                            elif (result == 'strain') and ('plot' in self.model.results[newResults].solutions[solution].results[result]):
                                mesh = self.model.results[newResults].solutions[solution].mesh
                                selectResult['choices'][1][solution]['strain'] = strainSubresultsForElements(mesh.elements)
                                selectResult['current']['Result'] = result
                                selectResult['current']['Subresult'] = 'VonMises'
                            elif result == 'modeshapes':
                                selectResult['choices'][1][solution]['modeshapes'] = []
                                selectResult['current']['Result'] = result
                                selectResult['current']['Subresult'] = 'mode1'
                                for mode in range(len(self.model.results[newResults].solutions[solution].eigenfrequencies)):
                                    selectResult['choices'][1][solution]['modeshapes'].append('mode'+str(mode+1))
                            elif result == 'energydensity':
                                selectResult['choices'][1][solution]['energydensity'] = []
                                selectResult['current']['Result'] = result
                                selectResult['current']['Subresult'] = 'mode1'
                                for mode in range(len(self.model.results[newResults].solutions[solution].eigenfrequencies)):
                                    selectResult['choices'][1][solution]['energydensity'].append('mode'+str(mode+1))
                            else:
                                pass
                    else:
                        if len(self.model.results[newResults].solutions[solution].displacement) > 0:
                            selectResult['choices'][1][solution]['displacement'] = \
                                            ['Node '+str(node) for node in self.model.results[newResults].solutions[solution].displacement]
                            selectResult['current']['Result'] = 'displacement'
                            selectResult['current']['Subresult'] = selectResult['choices'][1][solution]['displacement'][0]
                        if len(self.model.results[newResults].solutions[solution].velocity) > 0:
                            selectResult['choices'][1][solution]['velocity'] = \
                                            ['Node '+str(node) for node in self.model.results[newResults].solutions[solution].velocity]
                            selectResult['current']['Result'] = 'velocity'
                            selectResult['current']['Subresult'] = selectResult['choices'][1][solution]['velocity'][0]
                        if len(self.model.results[newResults].solutions[solution].acceleration) > 0:
                            selectResult['choices'][1][solution]['acceleration'] = \
                                            ['Node '+str(node) for node in self.model.results[newResults].solutions[solution].acceleration]
                            selectResult['current']['Result'] = 'acceleration'
                            selectResult['current']['Subresult'] = selectResult['choices'][1][solution]['acceleration'][0]
                        stress = getattr(self.model.results[newResults].solutions[solution], 'stress', {})
                        if len(stress) > 0:
                            selectResult['choices'][1][solution]['stress'] = \
                                            ['Element '+str(eid) for eid in stress]
                            selectResult['current']['Result'] = 'stress'
                            selectResult['current']['Subresult'] = selectResult['choices'][1][solution]['stress'][0]
                        strain = getattr(self.model.results[newResults].solutions[solution], 'strain', {})
                        if len(strain) > 0:
                            selectResult['choices'][1][solution]['strain'] = \
                                            ['Element '+str(eid) for eid in strain]
                            selectResult['current']['Result'] = 'strain'
                            selectResult['current']['Subresult'] = selectResult['choices'][1][solution]['strain'][0]

                        
            selectResult['inOrder'] = ['Solution', 'Result', 'Subresult']
            if isinstance(self.current_results, dict):
                if self.current_results.get('Solution', 'None') not in (None, 'None'):
                    selectResult['current']['Solution'] = self.current_results['Solution']
                    selectResult['current']['Result'] = self.current_results.get('Result', 'None')
                    selectResult['current']['Subresult'] = self.current_results.get('Subresult', 'None')
            pending = {}
            self.selectionWidget = InputDialog(selectResult, 'Current Result', pending)
            if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                self.current_results = pending
                self.viewer.viewNewResults = True
                self.viewer.viewLoadingMessage = True
                self.viewer.update()
        else:
            print('\tNo meshes to select solutions from.')


    def createMesh(self):
        '''
    Create a new mesh from elements in specific
    elementsets. User writes in name of mesh and
    the elementsets wanted in dialog box.
    '''
        createMesh = {}
        meshnum = 1
        for mesh in sorted(self.model.meshes):
            if mesh[:5] == 'mesh-':
                if mesh[5:].isdigit():
                    meshnum = int(mesh[5:])+1
        createMesh['inputs'] = {'Name': 'mesh-'+str(meshnum), 'Elementsets': '1, 2, 4, 7'}
        createMesh['choices'] = [ [], [] ]
        createMesh['current'] = {}
        createMesh['inOrder'] = ['Name', 'Elementsets']
        self.new_mesh = {}
        self.selectionWidget = InputDialog(createMesh, 'Create Mesh', self.new_mesh)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def resizeElements(self):
        '''
    Scales up or down the size of the selected 
    elements based on a scalar provided by the 
    user using dialog box.
    '''
        if self.viewer.currentMesh != 'None':
            text, ok = QtWidgets.QInputDialog.getText(self, 'Resize Elements', 'Resize the selected\nelements by a factor of:')
            if ok:
                try:
                    factor = float(str(text))
                except ValueError:
                    print('\n\tThe factor must be a number. Elements were not resized.')
                else:
                    mesh = self.model.meshes[self.viewer.currentMesh]
                    print('\n\tResizing mesh...', end=' ')
                    nodes = []
                    for element in self.model.selected_elements:
                        for node in mesh.elements[element].nodes:
                            if node.number not in nodes:
                                nodes.append(node.number)
                    coord_min = [mesh.nodes[nodes[ 0]].coord[0][0],
                                 mesh.nodes[nodes[ 0]].coord[1][0],
                                 mesh.nodes[nodes[ 0]].coord[2][0]]
                    coord_max = [mesh.nodes[nodes[-1]].coord[0][0],
                                 mesh.nodes[nodes[-1]].coord[1][0],
                                 mesh.nodes[nodes[-1]].coord[2][0]]
                    for node in nodes:
                        if mesh.nodes[node].coord[0][0] < coord_min[0]:
                            coord_min[0] = mesh.nodes[node].coord[0][0]
                        if mesh.nodes[node].coord[1][0] < coord_min[1]:
                            coord_min[1] = mesh.nodes[node].coord[1][0]
                        if mesh.nodes[node].coord[2][0] < coord_min[2]:
                            coord_min[2] = mesh.nodes[node].coord[2][0]
                        if mesh.nodes[node].coord[0][0] > coord_max[0]:
                            coord_max[0] = mesh.nodes[node].coord[0][0]
                        if mesh.nodes[node].coord[1][0] > coord_max[1]:
                            coord_max[1] = mesh.nodes[node].coord[1][0]
                        if mesh.nodes[node].coord[2][0] > coord_max[2]:
                            coord_max[2] = mesh.nodes[node].coord[2][0]
                    center = [(coord_max[0]+coord_min[0])/2.,(coord_max[1]+coord_min[1])/2.,(coord_max[2]+coord_min[2])/2.]
                    for node in nodes:
                        mesh.nodes[node].coord[0][0] -= center[0]
                        mesh.nodes[node].coord[0][0] *= factor
                        mesh.nodes[node].coord[0][0] += center[0]
                        mesh.nodes[node].coord[1][0] -= center[1]
                        mesh.nodes[node].coord[1][0] *= factor
                        mesh.nodes[node].coord[1][0] += center[1]
                        mesh.nodes[node].coord[2][0] -= center[2]
                        mesh.nodes[node].coord[2][0] *= factor
                        mesh.nodes[node].coord[2][0] += center[2]
                    self.model.selected_nodes.clear()
                    self.model.nodesSelected = False
                    print('finished.')
                    x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                    x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                    y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                    y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                    z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                    z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                    mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
                    mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )
                    self.model.buildDisplayList(mesh)
                    self.new_mesh_view = {'Mesh': self.viewer.currentMesh}
                    self.viewer.update()
        else:
            print('\n\tNo mesh currently selected.')


    def createNode(self):
        '''
    Creates a new node with coordinates and
    node number specified by user.
    '''
        if self.viewer.currentMesh != 'None':
            createNode = {}
            nodenum = 1
            if len(self.model.meshes[self.viewer.currentMesh].nodes) != 0:
                nodenum = max(self.model.meshes[self.viewer.currentMesh].nodes.keys())+1
            createNode['inputs'] = {'Number': str(nodenum), 'x-coordinate': '0.', 'y-coordinate': '0.', 'z-coordinate': '0.'}
            createNode['choices'] = [ [], [] ]
            createNode['current'] = {}
            createNode['inOrder'] = ['Number', 'x-coordinate', 'y-coordinate', 'z-coordinate']
            self.new_node = {}
            self.selectionWidget = InputDialog(createNode, 'Create Node', self.new_node)
            if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                self.viewer.update()
        else:
            print('\n\tNo mesh currently selected.')


    def moveNodes(self):
        '''
    Moves the selected nodes in x-, y- and
    z-direction as specified by user.
    '''
        if self.viewer.currentMesh != 'None':
            if len(self.model.selected_nodes) != 0:
                moveNodes = {}
                moveNodes['inputs'] = {'x-direction': '0.', 'y-direction': '0.', 'z-direction': '0.'}
                moveNodes['choices'] = [ [], [] ]
                moveNodes['current'] = {}
                moveNodes['inOrder'] = ['x-direction', 'y-direction', 'z-direction']
                self.new_node_movement = {}
                self.selectionWidget = InputDialog(moveNodes, 'Move Nodes', self.new_node_movement)
                if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                    self.viewer.update()
            else:
                print('\n\tNo nodes selected.')
        else:
            print('\n\tNo mesh currently selected.')


    def fuseNodes(self):
        '''
    Fuses together nodes from different elements within
    tolerance set by user using dialog box. Nodes that are
    both inside the same element cannot be fused.
    '''
        if self.viewer.currentMesh != 'None':
            if len(self.model.selected_nodes) > 1:
                text, ok = QtWidgets.QInputDialog.getText(self, 'Fuse Nodes', 'Set tolerance of max distance\nbetween nodes you wish to fuse:')
                if ok:
                    try:
                        float(str(text))
                    except ValueError:
                        print('\n\tThe tolerance must be a number. No nodes were fused.')
                    else:
                        tolerance = float(str(text))
                        mesh = self.model.meshes[self.viewer.currentMesh]
                        deleted = self.model.fuseMeshNodes(
                            mesh, tolerance=tolerance,
                            node_subset=list(self.model.selected_nodes.keys()))
                        if deleted:
                            print('\n\tFused nodes — deleted %d coincident node(s).' % (deleted))
                            self.model.selected_nodes.clear()
                            self.model.nodesSelected = False
                            self.model.buildDisplayList(mesh)
                            self.new_mesh_view = {'Mesh': self.viewer.currentMesh}
                            self.viewer.update()
                        else:
                            print('\n\tNo nodes within tolerance could be fused.')
            else:
                print('\n\tPlease select the nodes you wish to fuse.')
        else:
            print('\n\tNo mesh currently selected.')


    def createElements(self):
        '''
    Create new element as specified by user input.
    '''
        if self.viewer.currentMesh != 'None':
            self.new_elements = {}
            self.elementsWidget = MakeElements(self.new_elements)
            if self.elementsWidget.exec_() == QtWidgets.QDialog.Accepted:
                self.viewer.update()
        else:
            print('\n\tNo mesh currently selected.')


    def _currentModelMesh(self):
        name = self.model.realMeshName()
        if name not in (None, 'None') and name in self.model.meshes:
            return name, self.model.meshes[name]
        geom = self._stepGeometry()
        if geom is not None:
            name = geom.get('mesh_name')
            if name in self.model.meshes:
                return name, self.model.meshes[name]
        return None, None


    def _findSuperelement(self, sid):
        '''Return (mesh name, mesh, record) for a superelement id.'''
        real = self.model.realMeshName()
        if real in self.model.meshes:
            ses = getattr(self.model.meshes[real], 'superelements', None) or {}
            if sid in ses:
                return real, self.model.meshes[real], ses[sid]
        for mesh_name, mesh in self.model.meshes.items():
            if mesh_name == 'tmpmesh':
                continue
            ses = getattr(mesh, 'superelements', None) or {}
            if sid in ses:
                return mesh_name, mesh, ses[sid]
        return None, None, None


    def createSuperelement(self):
        '''Dialog for a Craig-Bampton part: elementset plus external nodesets.'''
        self.edit_context = {}
        self._superelementDialog(None)


    def editSuperelement(self, sid):
        mesh_name, mesh, data = self._findSuperelement(int(sid))
        if data is None:
            print('\n\tSuperelement', sid, 'was not found.')
            return
        self.viewer.currentMesh = mesh_name
        self.edit_context = {'kind': 'Superelement', 'old_id': int(sid)}
        self._superelementDialog(data)


    def _superelementDialog(self, existing):
        mesh_name, mesh = self._currentModelMesh()
        if mesh is None:
            print('\n\tNo mesh currently selected.')
            return
        if len(self.model.elementsets) == 0:
            print('\n\tCreate an elementset before defining a superelement.')
            return
        ses = getattr(mesh, 'superelements', None) or {}
        next_id = (max(ses) + 1) if ses else 1
        if existing:
            bounds = ', '.join(str(n) for n in existing.get('boundaries') or [])
            sid = str(existing.get('id', self.edit_context.get('old_id', next_id)))
            eset = str(existing.get('elementset', ''))
            title = 'Edit Superelement'
        else:
            bounds = ''
            sid = str(next_id)
            eset = str(sorted(self.model.elementsets.keys())[0])
            title = 'Create Superelement'
        eset_choices = [str(i) for i in sorted(self.model.elementsets.keys())]
        if eset not in eset_choices:
            eset = eset_choices[0]
        dlg = {}
        if existing:
            try:
                damp = '%g' % float(existing.get('damping', 0.02))
            except (TypeError, ValueError):
                damp = '0.02'
        else:
            damp = '0.02'
        dlg['inputs'] = {
            'Id': sid,
            'Boundary nodesets': bounds if bounds else '1, 2',
            'Damping ratio': damp,
        }
        dlg['choices'] = [['Elementset'], eset_choices]
        dlg['current'] = {'Elementset': eset}
        dlg['inOrder'] = ['Id', 'Elementset', 'Boundary nodesets', 'Damping ratio']
        self.new_superelement = {}
        self.selectionWidget = InputDialog(dlg, title, self.new_superelement)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()
        else:
            self.edit_context = {}


    def highlightSuperelement(self, name):
        '''Show one superelement in light green on a wireframe mesh.'''
        try:
            sid = int(name)
        except (TypeError, ValueError):
            print('\n\tSuperelement', name, 'was not found.')
            return
        mesh_name, mesh, data = self._findSuperelement(sid)
        if data is None:
            print('\n\tSuperelement', sid, 'was not found.')
            return
        members = self.model.elementsets.get(data.get('elementset'))
        if isinstance(members, dict):
            element_ids = list(members.keys())
        else:
            element_ids = list(members or [])
        node_ids = []
        seen = set()
        for ns in data.get('boundaries') or []:
            for nid in self.model._nodesetIds(ns):
                if nid not in seen:
                    seen.add(nid)
                    node_ids.append(nid)
        self.viewer.highlighted_superelement = {
            'id': sid,
            'mesh': mesh_name,
            'elements': element_ids,
            'nodes': node_ids,
        }
        self.viewer.viewSuperelementsOnly = False
        if hasattr(self, 'superelementsAction'):
            self.superelementsAction.setChecked(False)
        self.wireframeView()
        print('\n\tSuperelement %d: elementset %s, %d external nodes.' % (
            sid, data.get('elementset'), len(node_ids)))


    def _superelementClickMenu(self, name):
        menu = QtWidgets.QMenu(self)
        edit_act = menu.addAction('Edit...')
        delete_act = menu.addAction('Delete...')
        chosen = menu.exec_(QtGui.QCursor.pos())
        if chosen is None:
            return
        if chosen is edit_act:
            self.openEditDetail('Superelement', name)
        elif chosen is delete_act:
            confirm = QtWidgets.QMessageBox.question(
                self, 'Delete',
                'Delete superelement "%s"?' % name,
                QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
                QtWidgets.QMessageBox.No)
            if confirm == QtWidgets.QMessageBox.Yes:
                self.new_deletion = {'Delete...': 'Superelement', '---': name}
                self.viewer.update()


    def createPointMass(self):
        '''
    Creates a new point mass at selected node and
    assigns mass given by user input.
    '''
        if self.viewer.currentMesh != 'None':
            if len(self.model.selected_nodes) == 1:
                createPointMass = {}
                createPointMass['inputs'] = {'mx': '0.', 'my': '0.', 'mz': '0.', 'mrx': '0.', 'mry': '0.', 'mrz': '0.'}
                createPointMass['choices'] = [ [], [] ]
                createPointMass['current'] = {}
                createPointMass['inOrder'] = ['mx', 'my', 'mz', 'mrx', 'mry', 'mrz']
                self.new_point_mass = {}
                self.selectionWidget = InputDialog(createPointMass, 'Create Point Mass', self.new_point_mass)
                if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                    self.viewer.update()
            else:
                print('\n\tSelect one node to apply the point mass to.')
        else:
            print('\n\tNo mesh currently selected.')


    def extrudeElements(self):
        '''
    Extrudes new elements from selected element(s)
    by specific instructions from user.
    '''
        if self.viewer.currentMesh != 'None':
            elm_type = []
            for element in self.model.selected_elements:
                if self.model.selected_elements[element].type not in elm_type:
                    elm_type.append(self.model.selected_elements[element].type)
            if len(elm_type) != 1:
                print('\n\tCan only extrude elements of the same type at once.')
            else:
                self.new_extrusion = {}
                self.elementsWidget = ExtrudeElements(self.model.selected_elements,elm_type[0],self.new_extrusion)
                if self.elementsWidget.exec_() == QtWidgets.QDialog.Accepted:
                    self.viewer.update()
        else:
            print('\n\tNo mesh currently selected.')


    def insertElements(self):
        '''
    Inserts new elements between the nodes
    selected by user.
    '''
        if self.viewer.currentMesh != 'None':
            mesh = self.model.meshes[self.viewer.currentMesh]
            if len(self.model.selected_nodes) == 2:
                nodes = [0,0]
                for i, node in enumerate(self.model.selected_nodes):
                    nodes[i] = node
                if len(mesh.elements) == 0:
                    num = 1
                else:
                    num = max(mesh.elements)+1
                mesh.elements[num] = Element(num,None,[mesh.nodes[nodes[0]],mesh.nodes[nodes[1]]])
                mesh.elements[num].type = 'BEAM2N'
                print('\n\tNew element number:', num)
                print('\tNodes:', nodes)
            elif len(self.model.selected_nodes) == 3:
                nodes = [0,0,0]
                for i, node in enumerate(self.model.selected_nodes):
                    nodes[i] = node
                if mesh.nodes[nodes[1]].coord[0][0] < mesh.nodes[nodes[0]].coord[0][0]:
                    nodes[0], nodes[1] = nodes[1], nodes[0]
                if mesh.nodes[nodes[2]].coord[0][0] < mesh.nodes[nodes[0]].coord[0][0]:
                    nodes[0], nodes[2] = nodes[2], nodes[0]
                c0 = np.array([mesh.nodes[nodes[0]].coord[0][0],mesh.nodes[nodes[0]].coord[1][0],mesh.nodes[nodes[0]].coord[2][0]])
                c1 = np.array([mesh.nodes[nodes[1]].coord[0][0],mesh.nodes[nodes[1]].coord[1][0],mesh.nodes[nodes[1]].coord[2][0]])
                c2 = np.array([mesh.nodes[nodes[2]].coord[0][0],mesh.nodes[nodes[2]].coord[1][0],mesh.nodes[nodes[2]].coord[2][0]])
                if np.cross((c1-c0),(c2-c0))[2] <= 0.:
                    nodes[2], nodes[1] = nodes[1], nodes[2]
                if len(mesh.elements) == 0:
                    num = 1
                else:
                    num = max(mesh.elements)+1
                mesh.elements[num] = Element(num,None,[mesh.nodes[nodes[0]],mesh.nodes[nodes[1]],mesh.nodes[nodes[2]]])
                mesh.elements[num].type = 'SHELL3N'
                print('\n\tNew element number:', num)
                print('\tNodes:', nodes)
            elif len(self.model.selected_nodes) == 4:
                nodes = list(self.model.selected_nodes.keys())
                coords = []
                for n in nodes:
                    coords.append(np.array([mesh.nodes[n].coord[0][0],
                                            mesh.nodes[n].coord[1][0],
                                            mesh.nodes[n].coord[2][0]], dtype=float))
                centroid = sum(coords) / 4.0
                e1 = coords[1] - coords[0]
                nrm = np.linalg.norm(e1)
                if nrm < 1.0e-30:
                    e1 = coords[2] - coords[0]
                    nrm = np.linalg.norm(e1)
                e1 = e1 / nrm
                normal = np.cross(coords[1] - coords[0], coords[2] - coords[0])
                nrm = np.linalg.norm(normal)
                if nrm < 1.0e-30:
                    normal = np.cross(coords[1] - coords[0], coords[3] - coords[0])
                    nrm = np.linalg.norm(normal)
                if nrm > 1.0e-30:
                    normal = normal / nrm
                    e2 = np.cross(normal, e1)
                    e2 = e2 / np.linalg.norm(e2)
                    angled = []
                    for i, p in enumerate(coords):
                        d = p - centroid
                        angled.append((np.arctan2(np.dot(d, e2), np.dot(d, e1)), nodes[i]))
                    angled.sort()
                    nodes = [n for _, n in angled]
                if len(mesh.elements) == 0:
                    num = 1
                else:
                    num = max(mesh.elements)+1
                mesh.elements[num] = Element(num,None,[mesh.nodes[nodes[0]],mesh.nodes[nodes[1]],
                                                       mesh.nodes[nodes[2]],mesh.nodes[nodes[3]]])
                mesh.elements[num].type = 'SHELL4N'
                print('\n\tNew element number:', num)
                print('\tNodes:', nodes)
            else:
                print('\n\tNeed to write functionality for inserting')
                print('\tmultiple elements at once.')

            self.model.selected_nodes.clear()
            self.model.nodesSelected = False
            self.model.buildDisplayList(mesh)
            self.new_mesh_view = {'Mesh': self.viewer.currentMesh}
            self.viewer.update()

    def convertElements(self):
        '''
    Converts one type of elements into another
    type of elements as selected by user.
    '''
        if self.viewer.currentMesh != 'None':
            elm_type = []
            for element in self.model.selected_elements:
                if self.model.selected_elements[element].type not in elm_type:
                    elm_type.append(self.model.selected_elements[element].type)
            if len(elm_type) != 1:
                print('\n\tCan only convert elements of the same type at once.')
            else:
                if elm_type[0] in ['TET10N', 'TRI6N', 'SHELL6N', 'SHELL8N']:
                    print('\n\tCannot convert elements of type '+elm_type[0]+' to any other type.')
                else:
                    newConversion = {}
                    newConversion['inputs'] = {}
                    newConversion['choices'] = [ ['Element type'], [] ]
                    if elm_type[0] == 'HEX8N':
                        newConversion['choices'][1] = ['HEX20N','TET4N','TET10N']
                    elif elm_type[0] == 'HEX20N':
                        newConversion['choices'][1] = ['TET10N']
                    elif elm_type[0] == 'TET4N':
                        newConversion['choices'][1] = ['TET10N']
                    elif elm_type[0] == 'QUAD4N':
                        newConversion['choices'][1] = ['QUAD8N', 'TRI3N', 'TRI6N']
                    elif elm_type[0] == 'QUAD8N':
                        newConversion['choices'][1] = ['TRI6N']
                    elif elm_type[0] == 'TRI3N':
                        newConversion['choices'][1] = ['TRI6N']
                    elif elm_type[0] == 'SHELL3N':
                        newConversion['choices'][1] = ['SHELL6N']
                    elif elm_type[0] == 'SHELL4N':
                        newConversion['choices'][1] = ['SHELL3N', 'SHELL8N']
                    elif elm_type[0] == 'ROD2N':
                        newConversion['choices'][1] = ['BEAM2N', 'BEAM2N2D', 'ROD2N2D']
                    elif elm_type[0] == 'BEAM2N':
                        newConversion['choices'][1] = ['BEAM2N2D', 'ROD2N', 'ROD2N2D']
                    elif elm_type[0] == 'ROD2N2D':
                        newConversion['choices'][1] = ['BEAM2N', 'BEAM2N2D', 'ROD2N']
                    elif elm_type[0] == 'BEAM2N2D':
                        newConversion['choices'][1] = ['BEAM2N', 'ROD2N', 'ROD2N2D']
                    else:
                        print('Unknown element type: '+elm_type[0])
                    if newConversion['choices'][1]:
                        newConversion['current'] = {'Element type': newConversion['choices'][1][0]}
                        newConversion['inOrder'] = ['Element type']
                        self.new_conversion = {}
                        self.selectionWidget = InputDialog(newConversion, 'Convert Elements', self.new_conversion)
                        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                            self.viewer.update()
        else:
            print('\n\tNo mesh currently selected.')


    def splitBeams(self):
        '''
    Split beam elements into smaller
    beam elements.
    '''
        if self.viewer.currentMesh == None:
            print('\n\tNo mesh currently selected.')
        else:
            text, ok = QtWidgets.QInputDialog.getText(self, 'Split beam(s)', 'Number of elements:')
            if ok:
                if str(text).isdigit():
                    n_split = int(text)
                    mesh = self.model.meshes[self.viewer.currentMesh]
                    for element in self.model.selected_elements:
                        # first create the new nodes
                        new_nodes = [mesh.elements[element].nodes[0]]
                        # move original nodes so that node 1 is at origin
                        move = (mesh.elements[element].nodes[0].coord[0][0],
                                mesh.elements[element].nodes[0].coord[1][0],
                                mesh.elements[element].nodes[0].coord[2][0])
                        mesh.elements[element].nodes[0].coord[0][0] = 0.
                        mesh.elements[element].nodes[0].coord[1][0] = 0.
                        mesh.elements[element].nodes[0].coord[2][0] = 0.
                        mesh.elements[element].nodes[1].coord[0][0] -= move[0]
                        mesh.elements[element].nodes[1].coord[1][0] -= move[1]
                        mesh.elements[element].nodes[1].coord[2][0] -= move[2]
                        for node in range(n_split-1):
                            num = max(mesh.nodes)+1
                            mesh.nodes[num] = Node(num,(mesh.elements[element].nodes[1].coord[0][0]+ \
                                                        mesh.elements[element].nodes[0].coord[0][0])*((node+1)/n_split),
                                                       (mesh.elements[element].nodes[1].coord[1][0]+ \
                                                        mesh.elements[element].nodes[0].coord[1][0])*((node+1)/n_split),
                                                       (mesh.elements[element].nodes[1].coord[2][0]+ \
                                                        mesh.elements[element].nodes[0].coord[2][0])*((node+1)/n_split))	
                            new_nodes.append(mesh.nodes[num])
                        new_nodes.append(mesh.elements[element].nodes[1])
                        # move all nodes back to where the original nodes where
                        for node in new_nodes:
                            node.coord[0][0] += move[0]
                            node.coord[1][0] += move[1]
                            node.coord[2][0] += move[2]
                        # then create smaller duplicates of original element
                        for elm in range(n_split):
                            num = max(mesh.elements)+1
                            mesh.elements[num] = Element(num,None,[new_nodes[elm],new_nodes[elm+1]])
                            mesh.elements[num].type = mesh.elements[element].type
                    # then delete original elements
                    for element in self.model.selected_elements:
                        del mesh.elements[element]

                    self.model.selected_elements.clear()
                    self.model.elementsSelected = False
                    self.model.buildDisplayList(mesh)
                    self.new_mesh_view = {'Mesh': self.viewer.currentMesh}
                    self.viewer.update()
                else:
                    print('\n\tCan only split beam into a whole number of smaller elements, not '+str(text)+' elements.')


    def beamOrientation(self):
        '''
    Set beam orientation on beam elements.
    '''
        if self.viewer.currentMesh != 'None':
            elements = []
            for element in self.model.selected_elements:
                if self.model.selected_elements[element].type not in ['BEAM2N', 'BEAM2N2D']:
                    print('\n\tCan only apply beam orientation on BEAM2N or BEAM2N2D.')
                    print('\tElement', self.model.selected_elements[element].number, 'is a', self.model.selected_elements[element].type, 'element.')
                else:
                    elements.append(element)
            if len(elements) > 0:
                orientBeam = {}
                orientBeam['inputs'] = {'x-vector': '1., 0., 0.',
                                        'y-vector': '0., 1., 0.'}
                orientBeam['choices'] = [ [], [] ]
                orientBeam['current'] = {}
                orientBeam['inOrder'] = ['x-vector', 'y-vector']
                self.new_node = {}
                self.selectionWidget = InputDialog(orientBeam, 'Beam orientation', self.new_orientation)
                if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                    self.viewer.update()
            else:
                print('\n\tNo beam elements selected to apply orientation.')
        else:
            print('\n\tNo mesh currently selected.')


    def hideElements(self):
        '''
    Hides selected elements from viewer.
    '''
        if self.viewer.viewResults:
            solution  = self.viewer.currentDisplayList['solution']
            result    = self.viewer.currentDisplayList['result']
            subresult = self.viewer.currentDisplayList['subresult']
            currentMesh = self.viewer.currentDisplayList['mesh']
            if result in ('modeshapes', 'energydensity'):
                print('\n\tNo hiding elements when result is modeshapes.')
            else:
                hide = self.model.selected_elements.keys()
                nodes = {}
                elements = {}
                for element in currentMesh.elements:
                    if element not in hide:
                        elements[element] = currentMesh.elements[element]
                        for node in elements[element].nodes:
                            if node.number not in nodes:
                                nodes[node.number] = node
                self.model.meshes['tmpmesh'] = Mesh(nodes,elements)
                self.model.meshes['tmpmesh'].is3D = True
                self.model.meshes['tmpmesh'].superelements = dict(
                    getattr(currentMesh, 'superelements', {}) or {})

                self.model.meshes['tmpmesh'].solutions = currentMesh.solutions
                self.model.meshes['tmpmesh'].viewScope = currentMesh.viewScope
                self.model.meshes['tmpmesh'].viewRadius = currentMesh.viewRadius
                self.model.meshes['tmpmesh'].displayLists = {'solutions': {}}

                self.model.buildDisplayList(self.model.meshes['tmpmesh'],[solution,result,subresult])
                self._attachPartsToTempMesh(currentMesh)
                self.model.selected_elements.clear()
                self.model.selected_nodes.clear()
                self.viewer.viewNewResults = True
                self.current_results = {'Solution': solution, 'Result': result, 'Subresult': subresult}
                self.viewer.update()
        elif len(self.model.selected_elements) != 0:
            hide = self.model.selected_elements.keys()
            if self.viewer.currentMesh == 'None':
                currentMesh = self.viewer.currentDisplayList['mesh']
            else:
                currentMesh = self.model.meshes[self.viewer.currentMesh]
            nodes = {}
            elements = {}
            for element in currentMesh.elements:
                if element not in hide:
                    elements[element] = currentMesh.elements[element]
                    for node in elements[element].nodes:
                        if node.number not in nodes:
                            nodes[node.number] = node
            if self.viewer.currentMesh == 'tmpmesh':
                is3D = False
                if hasattr(self.model.meshes['tmpmesh'],'is3D'):
                    is3D = True
                solutions  = self.model.meshes['tmpmesh'].solutions
                viewScope  = self.model.meshes['tmpmesh'].viewScope
                viewRadius = self.model.meshes['tmpmesh'].viewRadius
                superelements = dict(getattr(self.model.meshes['tmpmesh'], 'superelements', {}) or {})
                real_name = getattr(self.viewer, 'currentMesh_reset', None)
                if real_name in self.model.meshes:
                    superelements = dict(getattr(self.model.meshes[real_name], 'superelements', {}) or {})
                self.model.meshes['tmpmesh'] = Mesh(nodes,elements)
                self.model.checkForSection(self.model.meshes['tmpmesh'])
                self.model.meshes['tmpmesh'].solutions  = solutions
                self.model.meshes['tmpmesh'].viewScope  = viewScope
                self.model.meshes['tmpmesh'].viewRadius = viewRadius
                self.model.meshes['tmpmesh'].superelements = superelements
                self.model.meshes['tmpmesh'].displayLists = {'solutions': {}}
                if is3D:
                    self.model.meshes['tmpmesh'].is3D = True
            else:
                self.viewer.currentMesh_reset = self.viewer.currentMesh
                self.model.meshes['tmpmesh'] = Mesh(nodes,elements)
                self.model.checkForSection(self.model.meshes['tmpmesh'])
                if hasattr(currentMesh,'is3D'):
                    self.model.meshes['tmpmesh'].is3D = True
                self.model.meshes['tmpmesh'].superelements = dict(
                    getattr(currentMesh, 'superelements', {}) or {})
                self.model.meshes['tmpmesh'].solutions = currentMesh.solutions
                self.model.meshes['tmpmesh'].viewScope = currentMesh.viewScope
                self.model.meshes['tmpmesh'].viewRadius = currentMesh.viewRadius
                self.model.meshes['tmpmesh'].displayLists = {'solutions': {}}
            self.model.buildDisplayList(self.model.meshes['tmpmesh'])
            self._attachPartsToTempMesh(currentMesh)
            self.model.selected_elements.clear()
            self.model.selected_nodes.clear()
            self.new_mesh_view = {'Mesh': 'tmpmesh'}
            self.viewer.update()
        else:
            print('\n\tNo elements selected.')


    def showElements(self):
        '''
    Restores any hidden elements back into viewer.
    '''
        if hasattr(self.viewer,'currentMesh_reset'):
            real = self.viewer.currentMesh_reset
            mesh = self.model.meshes.get(real)
            if mesh is not None:
                hidden = getattr(mesh, 'hidden_parts', None)
                if hidden:
                    hidden.clear()
                mesh.part_hide_active = False
            self.pending_geometry_rebuild = real
            self.viewer.currentMesh = real
            self.model.buildDisplayList(self.model.meshes[self.viewer.currentMesh])
            self.new_mesh_view = {'Mesh': self.viewer.currentMesh}
            del self.model.meshes['tmpmesh']
            del self.viewer.currentMesh_reset
            self.viewer.update()
        elif self.viewer.currentDisplayList['solution'] == 'None':
            pass
        else:
            solution  = self.viewer.currentDisplayList['solution']
            result    = self.viewer.currentDisplayList['result']
            subresult = self.viewer.currentDisplayList['subresult']
            currentMesh = self.viewer.currentDisplayList['mesh']
            if result in ('modeshapes', 'energydensity'):
                print('\n\tNo hiding elements when result is modeshapes')
            else:
                self.model.buildDisplayList(currentMesh,[solution,result,subresult])
                self.model.selected_elements.clear()
                self.model.selected_nodes.clear()
                self.viewer.viewNewResults = True
                self.current_results = {'Solution': solution, 'Result': result, 'Subresult': subresult}
                self.viewer.update()


    def renumberNodes(self,first_number=False):
        '''
    Renumbers the selected nodes.
    '''
        if self.viewer.currentMesh == None:
            print('\n\tNo mesh currently selected.')
        else:
            if first_number == False:
                text, ok = QtWidgets.QInputDialog.getText(self, 'Renumber Nodes', 'First node number:')
            else:
                text = first_number
                ok = True
            if ok:
                if str(text).isdigit():
                    firstNumber = int(text)
                    newNumbers_in_range = False
                    node_range = len(self.model.selected_nodes)
                    for node in sorted(self.model.selected_nodes):
                        if node in range(firstNumber,firstNumber+node_range):
                            newNumbers_in_range = True
                    if newNumbers_in_range:
                        print('\n\tCannot change node numbers if any of the current node numbers')
                        print('\tare inside the range of the new node numbers.')
                    else:
                        old_selected = sorted(self.model.selected_nodes.keys())
                        new_selected = {}
                        elements = self.model.meshes[self.viewer.currentMesh].elements
                        nodes = self.model.meshes[self.viewer.currentMesh].nodes

                        all_nodes = sorted(nodes.keys())
                        for node in all_nodes:
                            if node in old_selected:
                                newNumber = firstNumber+old_selected.index(node)
                                nodes[newNumber] = nodes[node]
                                del nodes[node]
                                nodes[newNumber].number = newNumber
                                new_selected[newNumber] = nodes[newNumber]

                        self.model.selected_nodes = new_selected
                        print('\n\tRenumbering selected nodes in', self.viewer.currentMesh)
                else:
                    print('\n\tThat is not an acceptable node number.')


    def renumberElements(self,first_number=False):
        '''
    Renumbers the selected elements.
    '''
        if self.viewer.currentMesh == None:
            print('\n\tNo mesh currently selected.')
        else:
            if first_number == False:
                text, ok = QtWidgets.QInputDialog.getText(self, 'Renumber Elements', 'First element number:')
            else:
                text = first_number
                ok = True
            if ok:
                if str(text).isdigit():
                    newNumber = int(text)
                    newNumbers_in_range = False
                    element_range = len(self.model.selected_elements)
                    for element in sorted(self.model.selected_elements):
                        if element in range(newNumber,newNumber+element_range):
                            newNumbers_in_range = True
                    if newNumbers_in_range:
                        print('\n\tCannot change element numbers if any of the current element numbers')
                        print('\tare inside the range of the new element numbers.')
                    else:
                        new_selected = {}
                        for element in sorted(self.model.selected_elements):
                            self.model.meshes[self.viewer.currentMesh].elements[newNumber] = \
                                self.model.meshes[self.viewer.currentMesh].elements.pop(element)
                            new_selected[newNumber] = self.model.meshes[self.viewer.currentMesh].elements[newNumber]
                            self.model.meshes[self.viewer.currentMesh].elements[newNumber].number = newNumber
                            newNumber += 1
                        self.model.selected_elements = new_selected
                        print('\n\tRenumbering selected elements in', self.viewer.currentMesh)
                else:
                    print('\n\tThat is not an acceptable element number.')


    def copyNodes(self):
        '''
    Copies the selected nodes and offsets
    their location by a vector specified by user.
    '''
        if self.model.nodesSelected == False:
            print('\n\tNo nodes selected.')
        else:
            text, ok = QtWidgets.QInputDialog.getText(self, 'Copy node(s)', 'Offset by vector:', \
                                                        text=str(2*self.model.meshes[self.viewer.currentMesh].viewRadius)+', 0., 0.')
            if ok:
                try:
                    vector = [float(x.strip()) for x in text.split(',')]
                except ValueError:
                    print('\n\tWrong input given for offset vector. Must be specified')
                    print('\twith three numbers separated by comma, example: 1., 0., 0.')
                else:
                    if len(vector) != 3:
                        print('\n\tWrong input given for offset vector. Must be specified')
                        print('\twith three numbers separated by comma, example: 1., 0., 0.')
                    else:
                        mesh = self.model.meshes[self.viewer.currentMesh]
                        # copy nodes and move with offset vector
                        new_nodes = {}
                        copied_nodes = []
                        for node in self.model.selected_nodes:
                            if mesh.nodes[node].number not in copied_nodes:
                                copied_nodes.append(mesh.nodes[node].number)
                                node_num = max(mesh.nodes)+1
                                mesh.nodes[node_num] = Node(node_num,deepcopy(mesh.nodes[node].coord[0][0])+vector[0],
                                                                     deepcopy(mesh.nodes[node].coord[1][0])+vector[1],
                                                                     deepcopy(mesh.nodes[node].coord[2][0])+vector[2])
                                new_nodes[mesh.nodes[node].number] = node_num
                            
                        print('\n\tCopying nodes:', end=' ')
                        if len(self.model.selected_nodes) > 8:
                            for node in sorted(self.model.selected_nodes)[:8]:
                                print(str(node)+', ', end='')
                            print('...')
                        else:
                            print(str(sorted(self.model.selected_nodes)[0]), end='')
                            for node in sorted(self.model.selected_nodes)[1:]:
                                print(', '+str(node), end='')
                            print('\n')
                        self.model.selected_nodes.clear()
                        self.model.nodesSelected = False
                        
                        x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                        x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                        y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                        y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                        z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                        z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                        mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
                        mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )					
                        self.model.buildDisplayList(mesh)
                        self.new_mesh_view = {'Mesh': self.viewer.currentMesh}
                        self.viewer.update()


    def copyElements(self):
        '''
    Copies the selected elements and offsets
    their location by a vector specified by user.
    '''
        if self.model.elementsSelected == False:
            print('\n\tNo elements selected.')
        else:
            text, ok = QtWidgets.QInputDialog.getText(self, 'Copy element(s)', 'Offset by vector:', \
                                                        text=str(2*self.model.meshes[self.viewer.currentMesh].viewRadius)+', 0., 0.')
            if ok:
                try:
                    vector = [float(x.strip()) for x in text.split(',')]
                except ValueError:
                    print('\n\tWrong input given for offset vector. Must be specified')
                    print('\twith three numbers separated by comma, example: 1., 0., 0.')
                else:
                    if len(vector) != 3:
                        print('\n\tWrong input given for offset vector. Must be specified')
                        print('\twith three numbers separated by comma, example: 1., 0., 0.')
                    else:
                        mesh = self.model.meshes[self.viewer.currentMesh]
                        # first copy nodes and move with offset vector
                        new_nodes = {}
                        copied_nodes = []
                        element_nodes = {}
                        for element in self.model.selected_elements:
                            
                            element_nodes[mesh.elements[element].number] = []
                            for node in mesh.elements[element].nodes:
                                if node.number not in copied_nodes:
                                    copied_nodes.append(node.number)
                                    node_num = max(mesh.nodes)+1
                                    mesh.nodes[node_num] = Node(node_num,deepcopy(node.coord[0][0])+vector[0],
                                                                         deepcopy(node.coord[1][0])+vector[1],
                                                                         deepcopy(node.coord[2][0])+vector[2])
                                    new_nodes[node.number] = node_num
                                    element_nodes[mesh.elements[element].number].append(mesh.nodes[node_num])
                                else:
                                    element_nodes[mesh.elements[element].number].append(mesh.nodes[new_nodes[node.number]])
                            
                        # then copy the elements and map them to the
                        # already copied nodes
                        for element in self.model.selected_elements:
                            elm_num = max(mesh.elements)+1
                            mesh.elements[elm_num] = Element(elm_num,None,element_nodes[mesh.elements[element].number])
                            mesh.elements[elm_num].type = mesh.elements[element].type

                        print('\n\tCopying elements:', end=' ')
                        if len(self.model.selected_elements) > 8:
                            for element in sorted(self.model.selected_elements)[:8]:
                                print(str(element)+', ', end='')
                            print('...')
                        else:
                            print(str(sorted(self.model.selected_elements)[0]), end='')
                            for element in sorted(self.model.selected_elements)[1:]:
                                print(', '+str(element), end='')
                            print('\n')
                        self.model.selected_elements.clear()
                        self.model.elementsSelected = False
                        
                        x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                        x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                        y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                        y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                        z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                        z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                        mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
                        mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )					
                        self.model.buildDisplayList(mesh)
                        self.new_mesh_view = {'Mesh': self.viewer.currentMesh}
                        self.viewer.update()


    def mirrorCopyElements(self):
        '''
    Copies the selected elements and offsets
    their location by a vector specified by user.
    '''
        if self.model.elementsSelected == False:
            print('\n\tNo elements selected.')
        else:
            text, ok = QtWidgets.QInputDialog.getText(self, 'Mirror element(s)', 'About plane (ex. x-y):', text='x-y')
            if ok:
                plane = str(text)
                if plane not in ['x-y', 'X-Y', 'y-x', 'Y-X',
                                 'x-z', 'X-Z', 'z-x', 'Z-X',
                                 'y-z', 'Y-Z', 'z-y', 'Z-Y']:
                    print('\n\tWrong input for plane to mirror elements about.')
                    print('\tMust be either x-y, x-z or y-z.')
                else:
                    x = y = z = 1
                    if plane in ['x-y', 'X-Y', 'y-x', 'Y-X']:
                        z = -1
                        tet4_reshuffle = [1,0,2,3] # OK
                        tet10_reshuffle = [1,0,2,3,4,6,5,8,7,9] # OK
                        hex8_reshuffle = [3,2,1,0,7,6,5,4] # OK
                        hex20_reshuffle = [3,2,1,0,7,6,5,4,10,9,8,11,15,14,13,12,18,17,16,19] # OK
                    elif plane in ['x-z', 'X-Z', 'z-x', 'Z-X']:
                        y = -1
                        tet4_reshuffle = [1,0,2,3] # OK
                        tet10_reshuffle = [1,0,2,3,4,6,5,8,7,9] # OK
                        hex8_reshuffle = [4,5,6,7,0,1,2,3] # OK
                        hex20_reshuffle = [4,5,6,7,0,1,2,3,16,17,18,19,12,13,14,15,8,9,10,11] # OK
                        tri3_reshuffle = [1,0,2] # OK
                        tri6_reshuffle = [1,0,2,3,5,4] # OK
                        quad4_reshuffle = [3,2,1,0] # OK
                        quad8_reshuffle = [6,5,4,3,2,1,0,7] # OK
                    else:
                        x = -1
                        tet4_reshuffle = [1,0,2,3] # OK
                        tet10_reshuffle = [1,0,2,3,4,6,5,8,7,9] # OK
                        hex8_reshuffle = [1,0,3,2,5,4,7,6] # OK
                        hex20_reshuffle = [1,0,3,2,5,4,7,6,8,11,10,9,13,12,15,14,16,19,18,17] # OK
                        tri3_reshuffle = [1,0,2] # OK
                        tri6_reshuffle = [1,0,2,3,5,4] # OK
                        quad4_reshuffle = [1,0,3,2] # OK
                        quad8_reshuffle = [2,1,0,7,6,5,4,3] # OK
                    mesh = self.model.meshes[self.viewer.currentMesh]
                    # first copy nodes and mirror with plane specified
                    new_nodes = {}
                    copied_nodes = []
                    element_nodes = {}
                    for element in self.model.selected_elements:
                        if mesh.elements[element].type in ['BEAM2N2D', 'ROD2N2D', 'QUAD4N', 'SHELL4N', 'QUAD8N', 'SHELL8N', 'TRI3N', 'SHELL3N', 'TRI6N', 'SHELL6N'] and plane in ['x-y', 'X-Y']:
                            print('\n\tCannot mirror copy 2D elements about x-y plane.')
                            break
                        element_nodes[mesh.elements[element].number] = []
                        for node in mesh.elements[element].nodes:
                            if node.number not in copied_nodes:
                                copied_nodes.append(node.number)
                                node_num = max(mesh.nodes)+1
                                mesh.nodes[node_num] = Node(node_num,deepcopy(node.coord[0][0])*x,
                                                                     deepcopy(node.coord[1][0])*y,
                                                                     deepcopy(node.coord[2][0])*z)
                                new_nodes[node.number] = node_num
                                element_nodes[mesh.elements[element].number].append(mesh.nodes[node_num])
                            else:
                                element_nodes[mesh.elements[element].number].append(mesh.nodes[new_nodes[node.number]])
                            
                    # then copy the elements and map them to the
                    # already copied nodes
                    for element in self.model.selected_elements:
                        if mesh.elements[element].type in ['BEAM2N2D', 'ROD2N2D', 'QUAD4N', 'SHELL4N', 'QUAD8N', 'SHELL8N', 'TRI3N', 'SHELL3N', 'TRI6N', 'SHELL6N'] and plane in ['x-y', 'X-Y']:
                            break
                        elm_num = max(mesh.elements)+1
                        mesh.elements[elm_num] = Element(elm_num,None,element_nodes[mesh.elements[element].number])
                        mesh.elements[elm_num].type = mesh.elements[element].type
                        # reshuffle nodes because they were mirrored
                        if mesh.elements[elm_num].type == 'TET4N':
                            mesh.elements[elm_num].nodes = [mesh.elements[elm_num].nodes[x] for x in tet4_reshuffle]
                        elif mesh.elements[elm_num].type == 'TET10N':
                            mesh.elements[elm_num].nodes = [mesh.elements[elm_num].nodes[x] for x in tet10_reshuffle]
                        elif mesh.elements[elm_num].type == 'HEX8N':
                            mesh.elements[elm_num].nodes = [mesh.elements[elm_num].nodes[x] for x in hex8_reshuffle]
                        elif mesh.elements[elm_num].type == 'HEX20N':
                            mesh.elements[elm_num].nodes = [mesh.elements[elm_num].nodes[x] for x in hex20_reshuffle]
                        elif mesh.elements[elm_num].type in ['TRI3N', 'SHELL3N']:
                            mesh.elements[elm_num].nodes = [mesh.elements[elm_num].nodes[x] for x in tri3_reshuffle]
                        elif mesh.elements[elm_num].type in ['TRI6N', 'SHELL6N']:
                            mesh.elements[elm_num].nodes = [mesh.elements[elm_num].nodes[x] for x in tri6_reshuffle]
                        elif mesh.elements[elm_num].type in ['QUAD4N', 'SHELL4N']:
                            mesh.elements[elm_num].nodes = [mesh.elements[elm_num].nodes[x] for x in quad4_reshuffle]
                        elif mesh.elements[elm_num].type == 'QUAD8N':
                            mesh.elements[elm_num].nodes = [mesh.elements[elm_num].nodes[x] for x in quad8_reshuffle]
                        elif mesh.elements[elm_num].type == 'SHELL8N':
                            # corners 0-3 then mids 4-7 on edges 01,12,23,30
                            shell8_reshuffle = [1, 0, 3, 2, 4, 7, 6, 5]
                            mesh.elements[elm_num].nodes = [mesh.elements[elm_num].nodes[x] for x in shell8_reshuffle]
                        else:
                            pass

                    print('\n\tCopying elements:', end=' ')
                    if len(self.model.selected_elements) > 8:
                        for element in sorted(self.model.selected_elements)[:8]:
                            print(str(element)+', ', end='')
                        print('...')
                    else:
                        print(str(sorted(self.model.selected_elements)[0]), end='')
                        for element in sorted(self.model.selected_elements)[1:]:
                            print(', '+str(element), end='')
                        print('\n')
                    self.model.selected_elements.clear()
                    self.model.elementsSelected = False
                        
                    x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                    x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                    y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                    y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                    z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                    z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                    mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
                    mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )					
                    self.model.buildDisplayList(mesh)
                    self.new_mesh_view = {'Mesh': self.viewer.currentMesh}
                    self.viewer.update()


    def moveElements(self):
        '''
    Moves the elements of a specified
    elementset in direction set by user.
    '''
        moveElm = {}
        moveElm['inputs'] = {'x-direction': '0.', 'y-direction': '0.', 'z-direction': '0.'}
        moveElm['choices'] = [ [], [] ]
        moveElm['current'] = {}
        moveElm['inOrder'] = ['x-direction', 'y-direction', 'z-direction']
        self.new_position = {}
        self.selectionWidget = InputDialog(moveElm, 'Move Elements', self.new_position)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def rotateElements(self):
        '''
    Rotates the elements of a specified
    elementset as directed by user.
    '''
        rotateElm = {}
        rotateElm['inputs'] = {'Rotation axis node 1\n(uses only this if 2D elements)': '1', 'Rotation axis node 2': '2', 'Angle': '90'}
        rotateElm['choices'] = [ [], [] ]
        rotateElm['current'] = {}
        rotateElm['inOrder'] = ['Rotation axis node 1\n(uses only this if 2D elements)', 'Rotation axis node 2', 'Angle']
        self.new_rotation = {}
        self.selectionWidget = InputDialog(rotateElm, 'Rotate Elements', self.new_rotation)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def measureDistance(self):
        '''
    Measure the distance between two selected nodes.
    '''
        if self.viewer.currentMesh != 'None':
            if len(self.model.selected_nodes.keys()) == 2:
                [node1, node2] = self.model.selected_nodes.keys()
                distance = np.sqrt((self.model.meshes[self.viewer.currentMesh].nodes[node1].coord[0][0] - \
                                    self.model.meshes[self.viewer.currentMesh].nodes[node2].coord[0][0])**2 + \
                                   (self.model.meshes[self.viewer.currentMesh].nodes[node1].coord[1][0] - \
                                    self.model.meshes[self.viewer.currentMesh].nodes[node2].coord[1][0])**2 + \
                                   (self.model.meshes[self.viewer.currentMesh].nodes[node1].coord[2][0] - \
                                    self.model.meshes[self.viewer.currentMesh].nodes[node2].coord[2][0])**2)
                print('\n\tNode number:', node1)
                print('\tCoord:', str(self.model.meshes[self.viewer.currentMesh].nodes[node1].coord[0][0]) \
                                    +', '+str(self.model.meshes[self.viewer.currentMesh].nodes[node1].coord[1][0]) \
                                    +', '+str(self.model.meshes[self.viewer.currentMesh].nodes[node1].coord[2][0]))
                print('\n\tNode number:', node2)
                print('\tCoord:', str(self.model.meshes[self.viewer.currentMesh].nodes[node2].coord[0][0]) \
                                    +', '+str(self.model.meshes[self.viewer.currentMesh].nodes[node2].coord[1][0]) \
                                    +', '+str(self.model.meshes[self.viewer.currentMesh].nodes[node2].coord[2][0]))
                print('\n\tDistance between nodes '+str(node2)+' and '+str(node1)+': '+str(distance))
            else:
                print('\n\tTo measure distance, select two nodes.')


    def makeVertexNodeset(self):
        self._makeGeometryNodeset('vertices')


    def makeLineNodeset(self):
        self._makeGeometryNodeset('lines')


    def makeFaceNodeset(self):
        self._makeGeometryNodeset('faces')


    def _makeGeometryNodeset(self, kind):
        '''
        Create one nodeset from the mesh nodes on the selected
        vertices, lines or faces.
        '''
        labels = {
            'vertices': ('vertex', 'vertices'),
            'lines': ('line', 'lines'),
            'faces': ('face', 'faces'),
        }
        one, many = labels[kind]
        mesh_name, mesh = self._currentModelMesh()
        if mesh is None or not getattr(mesh, 'elements', None):
            QtWidgets.QMessageBox.warning(
                self, 'Make Nodeset',
                'There is no mesh to create a nodeset from. Mesh the part first.')
            print('\n\tThere is no mesh to create a nodeset from. Mesh the part first.')
            return
        selected = {
            'vertices': self.model.selected_vertices,
            'lines': self.model.selected_lines,
            'faces': self.model.selected_faces,
        }[kind]
        entities = [obj for obj in selected.values() if not isinstance(obj, dict)]
        if not entities:
            QtWidgets.QMessageBox.warning(
                self, 'Make Nodeset',
                'Select a %s first.' % one)
            print('\n\tSelect a %s first.' % one)
            return
        members = self.model.geometryNodesetMembers(mesh, entities)
        if not members:
            QtWidgets.QMessageBox.warning(
                self, 'Make Nodeset',
                'No mesh nodes were found on the selected %s.' % many)
            print('\n\tNo mesh nodes were found on the selected %s.' % many)
            return
        next_nodeset = max(self.model.nodesets) + 1 if self.model.nodesets else 1
        text, ok = QtWidgets.QInputDialog.getText(
            self, 'Make Nodeset', 'Nodeset number:', text=str(next_nodeset))
        if not ok:
            return
        if not str(text).isdigit():
            print('\n\t%s is not a valid nodeset number.' % text)
            return
        self.model.nodesets[int(text)] = dict(members)
        noun = one if len(entities) == 1 else many
        print('\n\tNodeset %d created from %d %s, %d nodes.' % (
            int(text), len(entities), noun, len(members)))
        self.refreshMeshTree()


    def pairNodesets(self):
        '''
        Ask for two nodesets and a tolerance, then create two new
        nodesets that keep only nodes close to the other set.
        '''
        if len(self.model.nodesets) < 2:
            QtWidgets.QMessageBox.warning(
                self, 'Pair Nodesets',
                'Create at least two nodesets before pairing them.')
            print('\n\tCreate at least two nodesets before pairing them.')
            return
        ids = [str(i) for i in sorted(self.model.nodesets)]
        dlg = {}
        dlg['inputs'] = {'Tolerance': '0.1'}
        dlg['choices'] = [['Nodeset 1', 'Nodeset 2'], ids]
        dlg['current'] = {
            'Nodeset 1': ids[0],
            'Nodeset 2': ids[1] if len(ids) > 1 else ids[0],
        }
        dlg['checks'] = {'adjust mesh to align nodes': False}
        dlg['inOrder'] = ['Nodeset 1', 'Nodeset 2', 'Tolerance', 'adjust mesh to align nodes']
        self.new_pair_nodesets = {}
        self.selectionWidget = InputDialog(dlg, 'Pair Nodesets', self.new_pair_nodesets)
        if self.selectionWidget.exec_() != QtWidgets.QDialog.Accepted:
            return
        try:
            nodeset1 = int(self.new_pair_nodesets.get('Nodeset 1', ''))
            nodeset2 = int(self.new_pair_nodesets.get('Nodeset 2', ''))
            tolerance = float(self.new_pair_nodesets.get('Tolerance', ''))
        except (TypeError, ValueError):
            print('\n\tNodeset numbers must be integers and the tolerance must be a number.')
            return
        if nodeset1 not in self.model.nodesets or nodeset2 not in self.model.nodesets:
            print('\n\tNodeset', nodeset1, 'and/or', nodeset2, 'does not exist.')
            return
        if tolerance <= 0.0:
            print('\n\tThe tolerance must be greater than zero.')
            return
        align = bool(self.new_pair_nodesets.get('adjust mesh to align nodes', False))
        n1 = len(self.model.nodesets[nodeset1])
        n2 = len(self.model.nodesets[nodeset2])
        result = self.model.pairNodesets(nodeset1, nodeset2, tolerance, align=align)
        new_id1 = result['new_id1']
        new_id2 = result['new_id2']
        print('\n\tPaired nodesets %d and %d with tolerance %g.' % (nodeset1, nodeset2, tolerance))
        print('\tNodeset %d: %d of %d nodes from nodeset %d.' % (
            new_id1, len(self.model.nodesets[new_id1]), n1, nodeset1))
        print('\tNodeset %d: %d of %d nodes from nodeset %d.' % (
            new_id2, len(self.model.nodesets[new_id2]), n2, nodeset2))
        for warning in result.get('warnings') or []:
            print('\tWarning: %s' % warning)
        if result.get('warnings'):
            QtWidgets.QMessageBox.warning(
                self, 'Pair Nodesets',
                '\n'.join(result['warnings']))
        if result.get('quality_failed'):
            failed = result.get('failed_elements') or []
            message = 'Pairing of Nodesets failed because elements (%s) failed quality check' % (
                ', '.join(str(n) for n in failed))
            print('\t%s' % message)
            QtWidgets.QMessageBox.warning(self, 'Pair Nodesets', message)
        elif align and result.get('aligned'):
            print('\tMoved %d node pairs to their midpoints.' % result.get('moved_pairs', 0))
        self.refreshMeshTree()
        self.viewer.update()


    def checkElementQuality(self):
        '''
        Check typical quality measures of the selected elements
        and report the result. Failed elements are stored as an
        elementset, and their nodes as a nodeset.
        '''
        mesh_name, mesh = self._currentModelMesh()
        if mesh is None or not getattr(mesh, 'elements', None):
            QtWidgets.QMessageBox.warning(
                self, 'Check Element Quality',
                'There is no mesh to check.')
            print('\n\tThere is no mesh to check.')
            return
        self.model.checkElementQuality(verbose=True, make_sets=True)
        self.refreshMeshTree()


    def createNodeset(self):
        '''
    Create a nodeset from selected nodes in viewer
    and nodeset number as specified by user in
    dialog box.
    '''
        next_nodeset = 1
        if len(self.model.nodesets) > 0:
            next_nodeset = max(self.model.nodesets)+1
        text, ok = QtWidgets.QInputDialog.getText(self, 'Create Nodeset', 'Nodeset number:', text=str(next_nodeset))
        if ok and (len(self.model.selected_nodes) != 0):
            if str(text).isdigit():
                self.model.nodesets[int(text)] = {}
                for node in self.model.selected_nodes:
                    self.model.nodesets[int(text)][node] = self.model.selected_nodes[node]
                print('\n\tNodeset number', int(text), 'created')
                toprint = self.model.selected_nodes.keys()
                toprint = sorted(toprint)
                if len(toprint) > 8:
                    print('\t[', end=' ') 
                    for i in range(4):
                        print(str(toprint[i])+',',end=' ')
                    print('...',end=' ')
                    print(str(toprint[-3])+',',end=' ')
                    print(str(toprint[-2])+',',end=' ')
                    print(str(toprint[-1])+' ]')
                else:
                    print('\t'+str(toprint))
                self.refreshMeshTree()
            else:
                print('\n\t'+text+' is not a valid nodeset number')


    def createElementset(self):
        '''
    Create an elementset from selected elements in
    viewer and elementset number as specified by user
    in dialog box.
    '''
        next_elementset = 1
        if len(self.model.elementsets) > 0:
            next_elementset = max(self.model.elementsets)+1
        text, ok = QtWidgets.QInputDialog.getText(self, 'Create Elementset', 'Elementset number:', text=str(next_elementset))
        if ok and (len(self.model.selected_elements) != 0):
            if str(text).isdigit():
                self.model.elementsets[int(text)] = {}
                for elm in self.model.selected_elements:
                    self.model.elementsets[int(text)][elm] = self.model.selected_elements[elm]
                print('\n\tElementset number', int(text), 'created')
                toprint = self.model.selected_elements.keys()
                toprint = sorted(toprint)
                if len(toprint) > 8:
                    print('\t[',end=' ')
                    for i in range(4):
                        print(str(toprint[i])+',',end=' ')
                    print('...',end=' ')
                    print(str(toprint[-3])+',',end=' ')
                    print(str(toprint[-2])+',',end=' ')
                    print(str(toprint[-1])+' ]')
                else:
                    print('\t'+str(toprint))
                self.refreshMeshTree()
            else:
                print('\n\t'+text+' is not a valid elementset number')


    def newMaterial(self):
        '''
    Create a new material by writing in name, elasticity
    modulus, poisson ratio and density into a dialog box.
    '''
        newMaterial = {}
        matnum = 1
        for material in sorted(self.model.materials):
            if material[:9] == 'material-':
                if material[9:].isdigit():
                    matnum = int(material[9:])+1
        newMaterial['inputs'] = {'Name': 'material-'+str(matnum), 'Elasticity': '0.', 'Poisson ratio': '0.', 'Density': '0.' }
        newMaterial['choices'] = [ [], [] ]
        newMaterial['current'] = {}
        newMaterial['inOrder'] = ['Name', 'Elasticity', 'Poisson ratio', 'Density']
        self.new_material = {}
        self.selectionWidget = InputDialog(newMaterial, 'Create Material', self.new_material)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()


    def newSection(self):
        '''
    Create a new section by writing in name and section
    properties, and selecting a material in dialog box.
    '''
        if len(self.model.materials) != 0:
            newSection = {}
            sectnum = 1
            for section in sorted(self.model.sections):
                if section[:8] == 'section-':
                    if section[8:].isdigit():
                        sectnum = int(section[8:])+1
            newSection['inputs'] = {'Name': 'section-'+str(sectnum), 'Thickness': '0.',
                                    'Area (Rod or Beam)': '0.', 'Izz (Beam)': '0.', 'Iyy (Beam 3D)': '0.'}
            newSection['choices'] = [ ['Material'], [ ] ]
            for material in self.model.materials:
                newSection['choices'][1].append(material)
            newSection['current'] = {'Material': newSection['choices'][1][0]}
            newSection['inOrder'] = ['Name', 'Material', 'Thickness', 
                                     'Area (Rod or Beam)', 'Izz (Beam)', 'Iyy (Beam 3D)']
            self.new_section = {}
            self.selectionWidget = InputDialog(newSection, 'Create Section', self.new_section)
            if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                self.viewer.update()
        else:
            print('\n\tNo materials available. Section cannot be created.')


    def newBeamSection(self):
        '''
    Modify an existing section by selecting it and the
    desired type of beam cross-section with meassurements,
    to generate the properties (Area, Izz, Iyy) which define
    the cross-section.
    '''
        if len(self.model.sections) != 0:
            self.modified_section = {}
            for section in self.model.sections:
                self.modified_section[section] = self.model.sections[section] 
            self.elementsWidget = ModifyBeamSection(self.modified_section)
            if self.elementsWidget.exec_() == QtWidgets.QDialog.Accepted:
                # Cross-section data was updated in place; rebuild mesh lists in paintGL
                self.pending_mesh_display_rebuild = True
                self.viewer.update()
        else:
            print('\n\tNo sections available to be modified.')


    def applySection(self):
        '''
    Apply a selected section to specified
    elementsets in a dialog box.
    '''
        if len(self.model.sections) != 0:
            if len(self.model.elementsets) != 0:
                sectionAssignment = {}
                sectionAssignment['inputs'] = {'Elementsets': str(max(self.model.elementsets.keys()))}
                sectionAssignment['choices'] = [ ['Section'], [] ]
                for section in self.model.sections:
                    sectionAssignment['choices'][1].append(section) 
                sectionAssignment['current'] = {'Section': sectionAssignment['choices'][1][0]}
                sectionAssignment['inOrder'] = ['Section', 'Elementsets']
                self.new_section_assignment = {}
                self.selectionWidget = InputDialog(sectionAssignment, 'Apply Section', self.new_section_assignment)
                if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                    self.viewer.update()
            else:
                print('\n\tNo elementsets to choose from.')
        else:
            print('\n\tNo sections available to apply.')


    def _findSolutionDef(self, name):
        '''Return (mesh name, solution dict) for a model solution.'''
        current = self.viewer.currentMesh
        if current in self.model.meshes:
            sols = self.model.meshes[current].solutionDefinitions()
            if name in sols:
                return current, sols[name]
        for mesh_name, mesh in self.model.meshes.items():
            sols = mesh.solutionDefinitions()
            if name in sols:
                return mesh_name, sols[name]
        return None, None


    def _solutionResultText(self, stored):
        skip = ('modes', 'dampratio', 'forcetable', 'sed')
        kept = [item for item in stored.get('Results', []) if item not in skip]
        return ', '.join(kept) if kept else 'disp, strs'


    def _solutionFrequencyParts(self, stored, defaults):
        parts = [piece.strip() for piece in str(stored.get('Frequency', '')).split(',') if piece.strip()]
        while len(parts) < 4:
            parts.append(defaults[len(parts)])
        return parts[:4]


    def editSolution(self, name):
        '''Open the create dialog for this solution, filled with its current values.'''
        mesh_name, stored = self._findSolutionDef(name)
        if stored is None:
            print('\n\tSolution', name, 'was not found.')
            return
        self.viewer.currentMesh = mesh_name
        self.edit_context = {'kind': 'Solution', 'old_name': name, 'old_mesh': mesh_name}
        self._openSolutionDialog(stored.get('Type', 'Static'), stored, mesh_name, name)


    def _openSolutionDialog(self, sol_type, stored=None, mesh_name=None, sol_name=None):
        if len(self.model.meshes) == 0:
            print('\n\tNo meshes to select. Cannot create solution without mesh.')
            return
        stored = stored or {}
        meshes = list(self.model.meshes.keys())
        if mesh_name not in meshes:
            mesh_name = meshes[0]
        if sol_name is None:
            solnum = 1
            for mesh in self.model.meshes:
                for solution in self.model.meshes[mesh].solutionDefinitions():
                    if solution[:9] == 'solution-' and solution[9:].isdigit():
                        solnum = max(solnum, int(solution[9:]) + 1)
            sol_name = 'solution-' + str(solnum)
        title = 'Edit Solution' if stored else {
            'Static': 'Static Solution',
            'Eigenmodes': 'Eigenmodes Solution',
            'ModalDynamic': 'ModalDynamic Solution',
            'SteadyState': 'SteadyState FRF Solution',
            'JointHarmonic': 'Joint Harmonic Solution',
        }.get(sol_type, sol_type + ' Solution')
        dlg = {'choices': [['Mesh'], meshes], 'current': {'Mesh': mesh_name}}
        if sol_type == 'Eigenmodes':
            dlg['inputs'] = {'Name': sol_name}
            dlg['inOrder'] = ['Name', 'Mesh']
            self.new_solution = {'Type': 'Eigenmodes', 'Results': 'modes, sed'}
        elif sol_type == 'SteadyState':
            fmin, fmax, npts, bias = self._solutionFrequencyParts(stored, ['0.0', '100.0', '20', '3'])
            dlg['inputs'] = {
                'Name': sol_name,
                'Results': self._solutionResultText(stored) if stored else 'disp, velc, accl, strs',
                'Fmin': fmin, 'Fmax': fmax, 'N points': npts, 'Bias': bias,
            }
            dlg['inOrder'] = ['Name', 'Mesh', 'Results', 'Fmin', 'Fmax', 'N points', 'Bias']
            self.new_solution = {'Type': 'SteadyState'}
        elif sol_type == 'JointHarmonic':
            ready = self._jointReadyMesh(mesh_name, editing=bool(stored))
            if ready is None:
                self._warnJointSuperelements(mesh_name)
                self.edit_context = {}
                return
            self.new_solution = {}
            dialog = JointHarmonicDialog(
                self, title, self.new_solution, ready, sol_name, stored)
            if dialog.exec_() == QtWidgets.QDialog.Accepted:
                self.viewer.update()
            else:
                self.edit_context = {}
            return
        elif sol_type == 'ModalDynamic':
            dlg['inputs'] = {
                'Name': sol_name,
                'Results': self._solutionResultText(stored) if stored else 'disp, velc, accl, strs',
            }
            dlg['inOrder'] = ['Name', 'Mesh', 'Results']
            self.new_solution = {'Type': 'ModalDynamic'}
        else:
            dlg['inputs'] = {
                'Name': sol_name,
                'Results': self._solutionResultText(stored) if stored else 'disp, strs, strn, nodf, elmf',
            }
            dlg['inOrder'] = ['Name', 'Mesh', 'Results']
            self.new_solution = {'Type': sol_type or 'Static'}
        self.selectionWidget = InputDialog(dlg, title, self.new_solution)
        if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
            self.viewer.update()
        else:
            self.edit_context = {}


    def solveStatic(self):
        '''Create a new static solution.'''
        self.edit_context = {}
        self._openSolutionDialog('Static')


    def solveEigenmodes(self):
        '''Create a new eigenmodes solution.'''
        self.edit_context = {}
        self._openSolutionDialog('Eigenmodes')


    def solveStaticPlastic(self):
        print('\n\tFunctionality for static nonlinear analysis not written yet')


    def solveHeatTransfer(self):
        print('\n\tFunctionality for heat transfer analysis not written yet')


    def solveModalDynamic(self):
        '''Create a new modal dynamic solution.'''
        self.edit_context = {}
        self._openSolutionDialog('ModalDynamic')


    def solveSteadyState(self):
        '''Create a new SteadyState (modal FRF) solution.'''
        self.edit_context = {}
        self._openSolutionDialog('SteadyState')


    def _jointReadyMesh(self, mesh_name, editing=False):
        '''Mesh that has at least two superelements, or None.'''
        names = [name for name in self.model.meshes if name != 'tmpmesh']

        def count(name):
            mesh = self.model.meshes.get(name)
            return len(getattr(mesh, 'superelements', None) or {})

        if mesh_name in names and count(mesh_name) >= 2:
            return mesh_name
        if editing:
            return None
        for name in names:
            if count(name) >= 2:
                return name
        return None


    def _warnJointSuperelements(self, mesh_name):
        mesh = self.model.meshes.get(mesh_name)
        if mesh is None:
            n = 0
            for name, item in self.model.meshes.items():
                if name == 'tmpmesh':
                    continue
                n += len(getattr(item, 'superelements', None) or {})
        else:
            n = len(getattr(mesh, 'superelements', None) or {})
        if n <= 0:
            detail = 'None are defined.'
        elif n == 1:
            detail = 'Only one is defined, so there is no second part to connect.'
        else:
            detail = 'The selected mesh does not have two superelements.'
        QtWidgets.QMessageBox.warning(
            self, 'Joint Harmonic Solution',
            'A Joint Harmonic solution must have superelements.\n' + detail)


    def solveJointHarmonic(self):
        '''
        Bolted assembly: Craig-Bampton superelements, bolt ties, unilateral
        contact, harmonic balance under base acceleration.
        '''
        self.edit_context = {}
        mesh_name = self.model.realMeshName()
        if mesh_name not in self.model.meshes:
            mesh_name = None
        self._openSolutionDialog('JointHarmonic', mesh_name=mesh_name)


    def createSpider(self):
        '''
    Creates a rigid spider of beam elements
    between one node and a set of nodes.
    '''
        if len(self.model.selected_nodes) != 1:
            print('\n\tOne specific node must be selected.')
        else:
            if self.model.nodesets == 0:
                print('\n\tNo nodesets to create spider with.')
            else:
                spider_nodeset = 1
                if len(self.model.nodesets) > 0:
                    spider_nodeset = max(self.model.nodesets)
                text, ok = QtWidgets.QInputDialog.getText(self, 'Create Spider from Nodeset', 'Nodeset number:', text=str(spider_nodeset))
                if ok and str(text).isdigit():
                    nodeset = int(text)
                    if nodeset not in self.model.nodesets:
                        print('\n\tNodeset', nodeset, 'does not exist.')
                    else:
                        if self.viewer.currentMesh == 'None':
                            print('\n\tNo mesh currently selected.')
                        else:
                            mesh = self.model.meshes[self.viewer.currentMesh]
                            node1 = list(self.model.selected_nodes.keys())[0]
                            print('\n\tCreating spider from nodeset', nodeset, 'and node', node1)
                            if 'unobtanium' not in self.model.materials:
                                self.model.materials['unobtanium'] = {'Elasticity': 42e12,
                                                                      'Poisson ratio': 0.35,
                                                                      'Density': 69e-15}
                            if 'unobtanium' not in self.model.sections:
                                self.model.sections['unobtanium'] = {'Number': len(self.model.sections),
                                                                     'Area (Rod or Beam)': 1.,
                                                                     'Izz (Beam)': 0.08333333333333333,
                                                                     'Iyy (Beam 3D)': 0.08333333333333333,
                                                                     'Material': 'unobtanium'}
                            for node in self.model.nodesets[int(text)]:
                                elm_num = 1
                                if len(mesh.elements) != 0:
                                    elm_num = max(mesh.elements)+1
                                mesh.elements[elm_num] = Element(elm_num,'unobtanium',[mesh.nodes[node1],mesh.nodes[node]])
                                mesh.elements[elm_num].type = 'BEAM2N'

                            self.model.selected_nodes.clear()
                            self.model.nodesSelected = False

                            x_max = max(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                            x_min = min(mesh.nodes[i].coord[0][0] for i in mesh.nodes )
                            y_max = max(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                            y_min = min(mesh.nodes[i].coord[1][0] for i in mesh.nodes )
                            z_max = max(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                            z_min = min(mesh.nodes[i].coord[2][0] for i in mesh.nodes )
                            mesh.viewScope = {'max': [x_max, y_max, z_max], 'min': [x_min, y_min, z_min]}
                            mesh.viewRadius = 1.25*max( (x_max-x_min)/2., (y_max-y_min)/2., (z_max-z_min)/2. )					
                            self.model.buildDisplayList(mesh)
                            self.new_mesh_view = {'Mesh': self.viewer.currentMesh}
                            self.viewer.update()


    def applyTouchLockConstraint(self):
        '''
    Apply nodelock constraints between two different
    nodesets, locking nodes that are within a specified
    perimiter from each other.
    '''
        if len(self.model.meshes) != 0:
            if len(self.model.nodesets) > 1:
                newConstraint = {}
                constnum = 1
                for mesh in self.model.meshes:
                    for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                        for constraint in sol['Constraints']:
                            if constraint[:10] == 'touchlock-':
                                if constraint[10:].isdigit():
                                    if int(constraint[10:])+1 > constnum:
                                        constnum = int(constraint[10:])+1
                newConstraint['inputs'] = {'Name': 'touchlock-'+str(constnum),
                                           'Nodeset1': str(sorted(self.model.nodesets.keys())[-2]),
                                           'Nodeset2': str(sorted(self.model.nodesets.keys())[-1]),
                                           'Tolerance': '0.1',
                                           'DOFs': '1, 2, 3, 4, 5, 6'}
                newConstraint['choices'] = [ ['Mesh', 'Solution'], {} ]
                newConstraint['current'] = {'Mesh': None, 'Solution': None}
                noSolutions = True
                for mesh in	self.model.meshes:
                    sols = self.model.meshes[mesh].solutionDefinitions()
                    if len(sols) != 0:
                        noSolutions = False
                        newConstraint['choices'][1][mesh] = []
                        newConstraint['current']['Mesh'] = mesh
                        for solution in sols:
                            newConstraint['choices'][1][mesh].append(solution)
                            newConstraint['current']['Solution'] = solution
                if noSolutions:
                    print('\n\tNo solutions to select from.')
                else:
                    newConstraint['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset1', 'Nodeset2', 'Tolerance', 'DOFs']
                    self.new_constraint = {'Type': 'TouchLock'}
                    self.selectionWidget = InputDialog(newConstraint, 'New TouchLock Constraint', self.new_constraint)
                    if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                        self.viewer.update()
            else:
                print('\n\tNot enough nodesets to apply constraints to.')
        else:
            print('\n\tNo meshes to select.')


    def applyNodeLockConstraint(self):
        '''
    Apply nodelock constraints between one node and
    all the nodes in a specified nodeset.
    '''
        if len(self.model.meshes) != 0:
            if len(self.model.nodesets) > 1:
                newConstraint = {}
                constnum = 1
                for mesh in self.model.meshes:
                    for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                        for constraint in sol['Constraints']:
                            if constraint[:9] == 'nodelock-':
                                if constraint[9:].isdigit():
                                    if int(constraint[9:])+1 > constnum:
                                        constnum = int(constraint[9:])+1
                newConstraint['inputs'] = {'Name': 'nodelock-'+str(constnum),
                                           'Nodeset1': str(sorted(self.model.nodesets.keys())[-2]),
                                           'Nodeset2': str(sorted(self.model.nodesets.keys())[-1]),
                                           'DOFs': '1, 2, 3, 4, 5, 6'}
                newConstraint['choices'] = [ ['Mesh', 'Solution'], {} ]
                newConstraint['current'] = {'Mesh': None, 'Solution': None}
                noSolutions = True
                for mesh in	self.model.meshes:
                    sols = self.model.meshes[mesh].solutionDefinitions()
                    if len(sols) != 0:
                        noSolutions = False
                        newConstraint['choices'][1][mesh] = []
                        newConstraint['current']['Mesh'] = mesh
                        for solution in sols:
                            newConstraint['choices'][1][mesh].append(solution)
                            newConstraint['current']['Solution'] = solution
                if noSolutions:
                    print('\n\tNo solutions to select from.')
                else:
                    newConstraint['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset1', 'Nodeset2', 'DOFs']
                    self.new_constraint = {'Type': 'NodeLock'}
                    self.selectionWidget = InputDialog(newConstraint, 'New NodeLock Constraint', self.new_constraint)
                    if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                        self.viewer.update()
            else:
                print('\n\tNot enough nodesets to apply constraints to.')
        else:
            print('\n\tNo meshes to select.')


    def applyDisplacement(self):
        '''
    Apply displacement boundary condition to solution
    by selecting mesh and solution, and writing in
    boundary condition properties in dialog box.
    '''
        if len(self.model.meshes) != 0:
            if len(self.model.nodesets) != 0:
                newDisplacement = {}
                boundnum = 1
                for mesh in self.model.meshes:
                    for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                        for boundary in sol['Boundaries']:
                            if boundary[:9] == 'boundary-':
                                if boundary[9:].isdigit():
                                    if int(boundary[9:])+1 > boundnum:
                                        boundnum = int(boundary[9:])+1
                newDisplacement['inputs'] = {'Name': 'boundary-'+str(boundnum),
                                             'Nodeset': str(max(self.model.nodesets.keys())),
                                             'Displacement': '0.',
                                             'DOFs': '1, 2, 3, 4, 5, 6'}
                newDisplacement['choices'] = [ ['Mesh', 'Solution'], {} ]
                newDisplacement['current'] = {'Mesh': None, 'Solution': None}
                noSolutions = True
                for mesh in	self.model.meshes:
                    sols = self.model.meshes[mesh].solutionDefinitions()
                    if len(sols) != 0:
                        noSolutions = False
                        newDisplacement['choices'][1][mesh] = []
                        newDisplacement['current']['Mesh'] = mesh
                        for solution in sols:
                            newDisplacement['choices'][1][mesh].append(solution)
                            newDisplacement['current']['Solution'] = solution
                if noSolutions:
                    print('\n\tNo solutions to select from.')
                else:
                    newDisplacement['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset', 'Displacement', 'DOFs']
                    self.new_boundary = {'Type': 'Displacement'}
                    self.selectionWidget = InputDialog(newDisplacement, 'New Boundary Displacement', self.new_boundary)
                    if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                        self.viewer.update()
            else:
                print('\n\tNo nodesets to apply displacement to.')
        else:
            print('\n\tNo meshes to select.')
        

    def applyUniformLoad(self):
        '''
    Apply uniform load to solution by selecting mesh 
    and solution, and writing in load properties in 
    dialog box.
    '''
        if len(self.model.meshes) != 0:
            if len(self.model.nodesets) != 0:
                newLoad = {}
                loadnum = 1
                for mesh in self.model.meshes:
                    for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                        for load in sol['Loads']:
                            if load[:11] == 'force_load-':
                                if load[11:].isdigit():
                                    if int(load[11:])+1 > loadnum:
                                        loadnum = int(load[11:])+1
                newLoad['inputs'] = {'Name': 'force_load-'+str(loadnum),
                                     'Nodeset': str(max(self.model.nodesets.keys())),
                                     'Force': '0.',
                                     'x-vector': '0.',
                                     'y-vector': '1.',
                                     'z-vector': '0.'}
                newLoad['choices'] = [ ['Mesh', 'Solution'], {} ]
                newLoad['current'] = {'Mesh': None, 'Solution': None}
                noSolutions = True
                for mesh in	self.model.meshes:
                    sols = self.model.meshes[mesh].solutionDefinitions()
                    if len(sols) != 0:
                        noSolutions = False
                        newLoad['choices'][1][mesh] = []
                        newLoad['current']['Mesh'] = mesh
                        for solution in sols:
                            newLoad['choices'][1][mesh].append(solution)
                            newLoad['current']['Solution'] = solution
                if noSolutions:
                    print('\n\tNo solutions to select from.')
                else:
                    newLoad['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset',
                                          'Force', 'x-vector', 'y-vector', 'z-vector']
                    self.new_load = {'Type': 'Force'}
                    self.selectionWidget = InputDialog(newLoad, 'New Uniform Load', self.new_load)
                    if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                        self.viewer.update()
            else:
                print('\n\tNo nodesets to apply load to.')
        else:
            print('\n\tNo meshes to select.')


    def applyConcentratedLoad(self):
        '''
    Apply concentrated load to solution by selecting
    mesh and solution, and writing in load properties
    in dialog box.
    '''
        if len(self.model.meshes) != 0:
            if len(self.model.nodesets) != 0:
                newLoad = {}
                loadnum = 1
                for mesh in self.model.meshes:
                    for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                        for load in sol['Loads']:
                            if load[:11] == 'force_load-':
                                if load[11:].isdigit():
                                    if int(load[11:])+1 > loadnum:
                                        loadnum = int(load[11:])+1
                newLoad['inputs'] = {'Name': 'force_load-'+str(loadnum),
                                     'Nodeset': str(max(self.model.nodesets.keys())),
                                     'Force': '0.',
                                     'x-vector': '0.',
                                     'y-vector': '1.',
                                     'z-vector': '0.'}
                newLoad['choices'] = [ ['Mesh', 'Solution'], {} ]
                newLoad['current'] = {'Mesh': None, 'Solution': None}
                noSolutions = True
                for mesh in	self.model.meshes:
                    sols = self.model.meshes[mesh].solutionDefinitions()
                    if len(sols) != 0:
                        noSolutions = False
                        newLoad['choices'][1][mesh] = []
                        newLoad['current']['Mesh'] = mesh
                        for solution in sols:
                            newLoad['choices'][1][mesh].append(solution)
                            newLoad['current']['Solution'] = solution
                if noSolutions:
                    print('\n\tNo solutions to select from.')
                else:
                    newLoad['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset',
                                          'Force', 'x-vector', 'y-vector', 'z-vector']
                    self.new_load = {'Type': 'ForceConcentrated'}
                    self.selectionWidget = InputDialog(newLoad, 'New Concentrated Load', self.new_load)
                    if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                        self.viewer.update()
            else:
                print('\n\tNo nodesets to apply load to.')
        else:
            print('\n\tNo meshes to select.')


    def applyDistributedLoad(self):
        '''
    Apply distributed load to solution by selecting
    mesh and solution, and writing in load properties
    in dialog box.
    '''
        if len(self.model.meshes) != 0:
            if len(self.model.elementsets) != 0:
                newLoad = {}
                loadnum = 1
                for mesh in self.model.meshes:
                    for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                        for load in sol['Loads']:
                            if load[:11] == 'distr_load-':
                                if load[11:].isdigit():
                                    if int(load[11:])+1 > loadnum:
                                        loadnum = int(load[10:])+1
                newLoad['inputs'] = {'Name': 'distr_load-'+str(loadnum),
                                     'Elementset': str(max(self.model.elementsets.keys())),
                                     'Force/Length': '0.',
                                     'x-vector': '0.',
                                     'y-vector': '-1.',
                                     'z-vector': '0.'}
                newLoad['choices'] = [ ['Mesh', 'Solution'], {} ]
                newLoad['current'] = {'Mesh': None, 'Solution': None}
                noSolutions = True
                for mesh in	self.model.meshes:
                    sols = self.model.meshes[mesh].solutionDefinitions()
                    if len(sols) != 0:
                        noSolutions = False
                        newLoad['choices'][1][mesh] = []
                        newLoad['current']['Mesh'] = mesh
                        for solution in sols:
                            newLoad['choices'][1][mesh].append(solution)
                            newLoad['current']['Solution'] = solution
                if noSolutions:
                    print('\n\tNo solutions to select from.')
                else:
                    newLoad['inOrder'] = ['Name', 'Mesh', 'Solution', 'Elementset',
                                          'Force/Length', 'x-vector', 'y-vector', 'z-vector']
                    self.new_load = {'Type': 'ForceDistributed'}
                    self.selectionWidget = InputDialog(newLoad, 'New Distributed Load', self.new_load)
                    if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                        self.viewer.update()
            else:
                print('\n\tNo elementsets to apply loads to.')
        else:
            print('\n\tNo meshes to select.')


    def applyTorqueLoad(self):
        '''
    Apply torqe load to specified nodeset.
    '''
        if len(self.model.meshes) != 0:
            if len(self.model.nodesets) != 0:
                newLoad = {}
                loadnum = 1
                for mesh in self.model.meshes:
                    for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                        for load in sol['Loads']:
                            if load[:12] == 'torque_load-':
                                if load[12:].isdigit():
                                    if int(load[12:])+1 > loadnum:
                                        loadnum = int(load[12:])+1
                newLoad['inputs'] = {'Name': 'torque_load-'+str(loadnum),
                                     'Nodeset': str(max(self.model.nodesets.keys())),
                                     'Torque': '0.',
                                     'mx-vector': '0.',
                                     'my-vector': '0.',
                                     'mz-vector': '1.'}
                newLoad['choices'] = [ ['Mesh', 'Solution'], {} ]
                newLoad['current'] = {'Mesh': None, 'Solution': None}
                noSolutions = True
                for mesh in	self.model.meshes:
                    sols = self.model.meshes[mesh].solutionDefinitions()
                    if len(sols) != 0:
                        noSolutions = False
                        newLoad['choices'][1][mesh] = []
                        newLoad['current']['Mesh'] = mesh
                        for solution in sols:
                            newLoad['choices'][1][mesh].append(solution)
                            newLoad['current']['Solution'] = solution
                if noSolutions:
                    print('\n\tNo solutions to select from.')
                else:
                    newLoad['inOrder'] = ['Name', 'Mesh', 'Solution', 'Nodeset',
                                          'Torque', 'mx-vector', 'my-vector', 'mz-vector']
                    self.new_load = {'Type': 'Torque'}
                    self.selectionWidget = InputDialog(newLoad, 'New Torque Load', self.new_load)
                    if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                        self.viewer.update()
            else:
                print('\n\tNo nodesets to apply load to.')
        else:
            print('\n\tNo meshes to select.')


    def applyGravityLoad(self):
        '''
    Apply gravity load to all elements in
    specified elementset.
    '''
        if len(self.model.meshes) != 0:
            if len(self.model.elementsets) != 0:
                newLoad = {}
                loadnum = 1
                for mesh in self.model.meshes:
                    for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                        for load in sol['Loads']:
                            if load[:10] == 'grav_load-':
                                if load[10:].isdigit():
                                    if int(load[10:])+1 > loadnum:
                                        loadnum = int(load[10:])+1
                newLoad['inputs'] = {'Name': 'grav_load-'+str(loadnum),
                                     'Elementset': str(max(self.model.elementsets.keys())),
                                     'Acceleration': '9810',
                                     'x-vector': '0.',
                                     'y-vector': '-1.',
                                     'z-vector': '0.'}
                newLoad['choices'] = [ ['Mesh', 'Solution'], {} ]
                newLoad['current'] = {'Mesh': None, 'Solution': None}
                noSolutions = True
                for mesh in	self.model.meshes:
                    sols = self.model.meshes[mesh].solutionDefinitions()
                    if len(sols) != 0:
                        noSolutions = False
                        newLoad['choices'][1][mesh] = []
                        newLoad['current']['Mesh'] = mesh
                        for solution in sols:
                            newLoad['choices'][1][mesh].append(solution)
                            newLoad['current']['Solution'] = solution
                if noSolutions:
                    print('\n\tNo solutions to select from.')
                else:
                    newLoad['inOrder'] = ['Name', 'Mesh', 'Solution', 'Elementset',
                                          'Acceleration', 'x-vector', 'y-vector', 'z-vector']
                    self.new_load = {'Type': 'Gravity'}
                    self.selectionWidget = InputDialog(newLoad, 'New Gravity Load', self.new_load)
                    if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                        self.viewer.update()
            else:
                print('\n\tNo elementsets to apply loads to.')
        else:
            print('\n\tNo meshes to select.')


    def applyDynamicLoad(self):
        '''
    Apply dynamic load to specified
    nodeset with force or acceleration
    scale factor.
    '''
        if len(self.model.meshes) != 0:
            if len(self.model.nodesets) != 0:
                newLoad = {}
                loadnum = 1
                for mesh in self.model.meshes:
                    for solution, sol in self.model.meshes[mesh].solutionDefinitions().items():
                        for load in sol['Loads']:
                            if load[:13] == 'dynamic_load-':
                                if load[13:].isdigit():
                                    if int(load[13:])+1 > loadnum:
                                        loadnum = int(load[13:])+1
                newLoad['inputs'] = {'Name': 'dynamic_load-'+str(loadnum),
                                     'Nodeset': str(max(self.model.nodesets.keys())),
                                     'Force/Acceleration': '9.81',
                                     'x-vector': '0.',
                                     'y-vector': '1.',
                                     'z-vector': '0.'}
                newLoad['choices'] = [ ['Mesh', 'Solution', 'Load Type'], {} ]
                newLoad['current'] = {'Mesh': None, 'Solution': None, 'Load Type': None}
                noSolutions = True
                for mesh in	self.model.meshes:
                    sols = self.model.meshes[mesh].solutionDefinitions()
                    if len(sols) != 0:
                        noSolutions = False
                        newLoad['choices'][1][mesh] = {}
                        newLoad['current']['Mesh'] = mesh
                        for solution in sols:
                            newLoad['choices'][1][mesh][solution] = []
                            newLoad['current']['Solution'] = solution
                            newLoad['choices'][1][mesh][solution].append('Acceleration')
                            newLoad['choices'][1][mesh][solution].append('ForceDynamic')
                            newLoad['current']['Load Type'] = 'Base Acceleration'
                            
                if noSolutions:
                    print('\n\tNo solutions to select from.')
                else:
                    newLoad['inOrder'] = ['Name', 'Mesh', 'Solution', 'Load Type', 'Nodeset',
                                          'Force/Acceleration', 'x-vector', 'y-vector', 'z-vector']
                    self.new_load = {'Type': 'Dynamic'}
                    self.selectionWidget = InputDialog(newLoad, 'New Dynamic Load', self.new_load)
                    if self.selectionWidget.exec_() == QtWidgets.QDialog.Accepted:
                        self.viewer.update()
            else:
                print('\n\tNo nodesets to apply loads to.')
        else:
            print('\n\tNo meshes to select.')


    def highlightNode(self):
        '''
    Take node number from user in dialog box
    and highlight that node in viewer.
    '''
        text, ok = QtWidgets.QInputDialog.getText(self, 'Highlight Node(s)', 'Node number:')
        if ok:
            if str(text).isdigit():
                if int(text) in self.viewer.currentDisplayList['mesh'].nodes:
                    self.model.nodesSelected = True
                    self.model.elementsSelected = False
                    if len(self.model.selected_nodes) != 0:
                        self.model.selected_nodes.clear()
                    self.model.selected_nodes[int(text)] = self.viewer.currentDisplayList['mesh'].nodes[int(text)]
                    print('\n\tNode number:', int(text))
                    print('\tCoord:', str(self.model.meshes[self.viewer.currentMesh].nodes[int(text)].coord[0][0]) \
                                        +', '+str(self.model.meshes[self.viewer.currentMesh].nodes[int(text)].coord[1][0]) \
                                        +', '+str(self.model.meshes[self.viewer.currentMesh].nodes[int(text)].coord[2][0]))
                else:
                    print('\n\tNo node with that number ('+str(text)+') in current mesh.')
            else:
                print('\n\tThat is not an acceptable node number.')


    def highlightElement(self):
        '''
    Take element number from user in dialog box
    and highlight that element in viewer.
    '''
        text, ok = QtWidgets.QInputDialog.getText(self, 'Highlight Element(s)', 'Element number:')
        if ok:
            if str(text).isdigit():
                if int(text) in self.viewer.currentDisplayList['mesh'].elements:
                    self.model.nodesSelected = False
                    self.model.elementsSelected = True
                    if len(self.model.selected_nodes) != 0:
                        self.model.selected_nodes.clear()
                    if len(self.model.selected_elements) != 0:
                        self.model.selected_elements.clear()
                    self.model.selected_elements[int(text)] = self.viewer.currentDisplayList['mesh'].elements[int(text)]
                    for node in self.model.selected_elements[int(text)].nodes:
                        self.model.selected_nodes[node.number] = self.viewer.currentDisplayList['mesh'].nodes[node.number]
                    self.model.selectedElementsDisplay(self.viewer.currentDisplayList['mesh'])
                    print('\n\tElement number:', int(text), '\n\tNodes:', end=' ')
                    for node in self.model.selected_elements[int(text)].nodes:
                        print(node.number,end=' ')
                    print()
                else:
                    print('\n\tNo element with that number ('+str(text)+') in current mesh.')
            else:
                print('\n\tThat is not an acceptable element number.')


    def highlightNodeSet(self):
        '''
    Take nodeset number from user in dialog box
    and highlight that nodeset in viewer.
    '''
        text, ok = QtWidgets.QInputDialog.getText(self, 'Highlight Nodeset', 'Nodeset number:')
        if ok:
            self.highlightNodeSetById(text)


    def highlightNodeSetById(self, text):
        '''Highlight a nodeset. Same result as the Highlight Nodeset button.'''
        if not str(text).isdigit():
            print('\n\t', text, 'is not an acceptable nodeset number.')
            return
        if int(text) not in self.model.nodesets:
            print('\n\tNodeset', int(text), 'does not exist')
            return
        mesh = self.viewer.currentDisplayList.get('mesh')
        if mesh in (None, 'None'):
            print('\n\tNo mesh currently selected.')
            return
        nodesInCurrentMesh = True
        for node in self.model.nodesets[int(text)]:
            if node not in mesh.nodes:
                nodesInCurrentMesh = False
        if not nodesInCurrentMesh:
            print('\n\tThere are nodes in the selected nodeset ('+str(text)+') that are not in the current mesh')
            return
        self.viewer.highlighted_superelement = None
        self.model.nodesSelected = True
        self.model.elementsSelected = False
        if len(self.model.selected_nodes) != 0:
            self.model.selected_nodes.clear()
        if len(self.model.selected_elements) != 0:
            self.model.selected_elements.clear()
        for node in self.model.nodesets[int(text)]:
            self.model.selected_nodes[node] = self.model.nodesets[int(text)][node]
        print('\n\tNodeset '+str(text)+':')
        toprint = sorted(self.model.selected_nodes.keys())
        if len(toprint) > 8:
            print('\t[',end=' ')
            for i in range(4):
                print(str(toprint[i])+',',end=' ')
            print('...',end=' ')
            print(str(toprint[-3])+',',end=' ')
            print(str(toprint[-2])+',',end=' ')
            print(str(toprint[-1])+' ]')
        else:
            print('\t'+str(toprint))
        self.viewer.update()


    def highlightElementSet(self):
        '''
    Take elementset number from user in dialog box
    and highlight that elementset in viewer.
    '''
        text, ok = QtWidgets.QInputDialog.getText(self, 'Highlight Elementset', 'Elementset number:')
        if ok:
            self.highlightElementSetById(text)


    def highlightElementSetById(self, text):
        '''Highlight an elementset. Same result as the Highlight Elementset button.'''
        if not str(text).isdigit():
            print('\n\t', text, 'is not an acceptable elementset number.')
            return
        if int(text) not in self.model.elementsets:
            print('\n\tElementset', int(text), 'does not exist')
            return
        mesh = self.viewer.currentDisplayList.get('mesh')
        if mesh in (None, 'None'):
            print('\n\tNo mesh currently selected.')
            return
        elementsInCurrentMesh = True
        for element in self.model.elementsets[int(text)]:
            if element not in mesh.elements:
                elementsInCurrentMesh = False
        if not elementsInCurrentMesh:
            print('\n\tThere are elements in the selected elementset ('+str(text)+') that are not in the current mesh')
            return
        self.viewer.highlighted_superelement = None
        self.model.nodesSelected = False
        self.model.elementsSelected = True
        if len(self.model.selected_nodes) != 0:
            self.model.selected_nodes.clear()
        if len(self.model.selected_elements) != 0:
            self.model.selected_elements.clear()
        for elm in self.model.elementsets[int(text)]:
            self.model.selected_elements[elm] = self.model.elementsets[int(text)][elm]
            for node in self.model.selected_elements[elm].nodes:
                if node.number in mesh.nodes:
                    self.model.selected_nodes[node.number] = mesh.nodes[node.number]
        self.model.selectedElementsDisplay(mesh)
        print('\n\tElementset '+str(text)+':')
        toprint = sorted(self.model.selected_elements.keys())
        if len(toprint) > 8:
            print('\t[',end=' ')
            for i in range(4):
                print(str(toprint[i])+',',end=' ')
            print('...',end=' ')
            print(str(toprint[-3])+',',end=' ')
            print(str(toprint[-2])+',',end=' ')
            print(str(toprint[-1])+' ]')
        else:
            print('\t'+str(toprint))
        self.viewer.update()
                

    def updateDisplayList(self,view_geometry,view_mesh,view_results):
        if view_geometry:
            self.viewer.currentDisplayList['max_val'] = None
            self.viewer.currentDisplayList['min_val'] = None
            self.viewer.currentDisplayList['avg_max_val'] = None
            self.viewer.currentDisplayList['avg_min_val'] = None
            self.viewer.viewAverage = False
            if self.viewer.currentDisplayList['geometry'] != None:
                self.viewer.currentDisplayList['view radius'] = self.viewer.currentDisplayList['geometry']['viewRadius']
                self.viewer.currentDisplayList['view scope'] = self.viewer.currentDisplayList['geometry']['viewScope']
                self.viewer.currentDisplayList['displaylist'] = { 'nodes':		 self.viewer.currentDisplayList['geometry']['displayLists']['nodes'],
                                                                  'wireframe':	 self.viewer.currentDisplayList['geometry']['displayLists']['wireframe'],
                                                                  'shaded':		 self.viewer.currentDisplayList['geometry']['displayLists']['shaded'],
                                                                  'average':	 None,
                                                                  'orientation': self.viewer.currentDisplayList['displaylist']['orientation']}

        elif view_results:
            cur = self.current_results if isinstance(self.current_results, dict) else {}
            solution = cur.get('Solution', 'None')
            result = cur.get('Result', 'None')
            subresult = cur.get('Subresult', 'None')
            result_dl = (self.model.displayLists.get(solution, {}).get(result, {})
                         .get(subresult) if solution not in (None, 'None') else None)
            if solution in (None, 'None') or not result_dl:
                pass
            else:
                self.viewer.currentDisplayList['solution'] = solution
                self.viewer.currentDisplayList['result'] = result
                self.viewer.currentDisplayList['subresult'] = subresult
                newResult = 'None'
                for newResults in self.model.results:
                    for mesh in self.model.results[newResults].meshes:
                        if self.viewer.currentDisplayList['solution'] in self.model.results[newResults].meshes[mesh].solutions:
                            self.viewer.currentDisplayList['mesh'] = self.model.results[newResults].meshes[mesh]
                            newResult = newResults
                            # Keep currentMesh in sync so the mesh tree follows the plotted mesh
                            for mesh_name, m in self.model.meshes.items():
                                if m is self.viewer.currentDisplayList['mesh']:
                                    self.viewer.currentMesh = mesh_name
                                    break
                            break
                    if newResult != 'None':
                        break
                if 'info' in self.model.displayLists[solution][result][subresult]:
                    self.viewer.currentDisplayList['info'] = self.model.displayLists[solution][result][subresult]['info']
                else:
                    self.viewer.currentDisplayList['info'] = 'None'
                if 'avg_info' in self.model.displayLists[solution][result][subresult]:
                    self.viewer.currentDisplayList['avg_info'] = self.model.displayLists[solution][result][subresult]['avg_info']
                else:
                    self.viewer.currentDisplayList['avg_info'] = 'None'
                self.viewer.currentDisplayList['view radius'] = self.viewer.currentDisplayList['mesh'].viewRadius
                self.viewer.currentDisplayList['view scope'] = self.viewer.currentDisplayList['mesh'].viewScope
                if self.model.results[newResult].solutions[solution].type in ['ModalDynamic', 'SteadyState', 'JointHarmonic']:
                    pass
                elif self.model.results[newResult].solutions[solution].type == 'Eigenmodes':
                    self.viewer.currentDisplayList['max_val'] = self.model.displayLists[solution][result][subresult].get('max_val')
                    self.viewer.currentDisplayList['min_val'] = self.model.displayLists[solution][result][subresult].get('min_val')
                    self.viewer.currentDisplayList['avg_max_val'] = None
                    self.viewer.currentDisplayList['avg_min_val'] = None
                    self.viewer.currentDisplayList['displaylist'] = {
                        'nodes': self.model.displayLists[solution][result][subresult].get('nodes'),
                        'wireframe': self.model.displayLists[solution][result][subresult].get('wireframe'),
                        'shaded': self.model.displayLists[solution][result][subresult].get('shaded'),
                        'average': None,
                        'orientation': self.viewer.currentDisplayList['displaylist']['orientation'],
                    }
                else:
                    self.viewer.currentDisplayList['max_val'] = self.model.displayLists[solution][result][subresult]['max_val']
                    self.viewer.currentDisplayList['min_val'] = self.model.displayLists[solution][result][subresult]['min_val']
                    if 'avg_max_val' in self.model.displayLists[solution][result][subresult]:
                        self.viewer.currentDisplayList['avg_max_val'] = self.model.displayLists[solution][result][subresult]['avg_max_val']
                        self.viewer.currentDisplayList['avg_min_val'] = self.model.displayLists[solution][result][subresult]['avg_min_val']
                    else:
                        self.viewer.currentDisplayList['avg_max_val'] = None
                        self.viewer.currentDisplayList['avg_min_val'] = None
                    self.viewer.currentDisplayList['displaylist'] = { 'nodes':		 self.model.displayLists[solution][result][subresult]['nodes'],
                                                                      'wireframe':	 self.model.displayLists[solution][result][subresult]['wireframe'],
                                                                      'shaded':		 self.model.displayLists[solution][result][subresult]['shaded'],
                                                                      'orientation': self.viewer.currentDisplayList['displaylist']['orientation']}
                    if 'average' in self.model.displayLists[solution][result][subresult]:
                        self.viewer.currentDisplayList['displaylist']['average'] = self.model.displayLists[solution][result][subresult]['average']
                    else:
                        self.viewer.currentDisplayList['displaylist']['average'] = None
                
        elif view_mesh:
            if self.viewer.currentDisplayList['mesh'] != None:
                self.viewer.currentDisplayList['max_val'] = None
                self.viewer.currentDisplayList['min_val'] = None
                self.viewer.currentDisplayList['avg_max_val'] = None
                self.viewer.currentDisplayList['avg_min_val'] = None
                self.viewer.viewAverage = False
                self.viewer.currentDisplayList['view radius'] = self.viewer.currentDisplayList['mesh'].viewRadius
                self.viewer.currentDisplayList['view scope'] = self.viewer.currentDisplayList['mesh'].viewScope
                self.viewer.currentDisplayList['displaylist'] = {'nodes': 	    self.viewer.currentDisplayList['mesh'].displayLists['nodes'],
                                                                 'wireframe':   self.viewer.currentDisplayList['mesh'].displayLists['wireframe'],
                                                                 'shaded':	    self.viewer.currentDisplayList['mesh'].displayLists['shaded'],
                                                                 'average':	    None,
                                                                 'orientation': self.viewer.currentDisplayList['displaylist']['orientation']}

        else:
            pass
        self.viewer.camera.setSceneRadius( self.viewer.currentDisplayList['view radius'] )


    def nodesView(self):
        if self.viewer.viewNodes == True:
            self.viewer.viewNodes = False
        else:
            self.viewer.viewNodes = True
        self.viewer.update()

    def wireframeView(self):
        self.viewer.viewShaded = False
        self.viewer.viewWireframe = True
        self.viewer.viewMeshLines = True
        if hasattr(self, 'meshLinesAction'):
            self.meshLinesAction.setChecked(True)
        self.viewer.update()

    def meshLinesView(self):
        self.viewer.viewMeshLines = self.meshLinesAction.isChecked()
        # Wireframe-only with lines off is empty — switch to shaded faces
        if not self.viewer.viewMeshLines and not self.viewer.viewShaded and not self.viewer.viewSuperelementsOnly:
            self.shadedView()
        self.viewer.update()

    def superelementsView(self):
        mesh = self.viewer.currentDisplayList.get('mesh')
        has = mesh not in (None, 'None') and bool(getattr(mesh, 'superelement_surfaces', None))
        if not has:
            print('\n\tThis view has no superelements.')
            self.superelementsAction.setChecked(False)
            self.viewer.viewSuperelementsOnly = False
            self.viewer.update()
            return
        self.viewer.viewSuperelementsOnly = self.superelementsAction.isChecked()
        self.viewer.viewAnimate = False
        if self.viewer.viewSuperelementsOnly:
            cycle = getattr(mesh, 'resonance_cycle', None)
            if cycle:
                print('\n\tSuperelements only. %s, cycle at %.4g Hz, %d frames. Press Play.' % (
                    levelLabel(cycle.get('level')), cycle['frequency'], cycle['n_samples']))
            else:
                print('\n\tSuperelements only. No resonance cycle is stored for this mesh.')
        self.viewer.update()

    def shadedView(self):
        self.viewer.viewShaded = True
        self.viewer.viewWireframe = False
        self.viewer.update()

    def lightingView(self):
        self.viewer.viewLighting = self.lightingAction.isChecked()
        # Lighting only affects filled faces — switch to shaded if turning on
        if self.viewer.viewLighting and not self.viewer.viewShaded:
            self.shadedView()
        self.viewer.update()

    def centerModel(self):
        if self.viewer.modelCentered == True:
            self.viewer.modelCentered = False
            self.viewer.coordSys0_centered = self.viewer.coordSys0
        else:
            self.viewer.modelCentered = True
            self.viewer.coordSys0_centered = CoordSys3D( \
                    Point3D(-(self.viewer.currentDisplayList['view scope']['max'][0]+self.viewer.currentDisplayList['view scope']['min'][0])/2.,
                            -(self.viewer.currentDisplayList['view scope']['max'][1]+self.viewer.currentDisplayList['view scope']['min'][1])/2.,
                            -(self.viewer.currentDisplayList['view scope']['max'][2]+self.viewer.currentDisplayList['view scope']['min'][2])/2.),
                    Vector3D(1.,0.,0.),Vector3D(0.,1.,0.))
    def viewLeft(self):
        '''
    View model from the left.
    '''
#        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Left')
        self.viewer.camera.position = Point3D(-distanceFromTarget,0,0)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()
    def viewFront(self):
        '''
    View model from the front.
    '''
#        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Front')
        self.viewer.camera.position = Point3D(0,0,distanceFromTarget)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()
    def viewRight(self):
        '''
    View model from the right.
    '''
#        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Right')
        self.viewer.camera.position = Point3D(distanceFromTarget,0,0)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()
    def viewBack(self):
        '''
    View model from the back.
    '''
#        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Back')
        self.viewer.camera.position = Point3D(0,0,-distanceFromTarget)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()
    def viewOver(self):
        '''
    View model from above.
    '''
#        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Over')
        self.viewer.camera.position = Point3D(0,distanceFromTarget,0)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = Vector3D(0,0,-1)
    def viewUnder(self):
        '''
    View model from under.
    '''
#        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Under')
        self.viewer.camera.position = Point3D(0,-distanceFromTarget,0)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = Vector3D(0,0,1)
    def viewAngled(self):
        '''
    View model at an angle.
    '''
#        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Angled')
        self.viewer.camera.position = Point3D(0.505*distanceFromTarget,0.505*distanceFromTarget,0.505*distanceFromTarget)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()

    def showOrigin(self):
        '''
    Wether or not to show an RGB triad at the 
    origin (coordinates 0., 0., 0.).
    '''
        if self.viewer.viewOrigin == False:
            self.viewer.viewOrigin = True
        else:
            self.viewer.viewOrigin = False
        self.viewer.update()

    def showMeshTree(self):
        '''
    Hides or shows the Mesh Tree panel.
        '''
        if self.viewer.viewMeshTree == False:
            self.viewer.viewMeshTree = True
        else:
            self.viewer.viewMeshTree = False
        self.meshTree.setVisible(self.viewer.viewMeshTree)
        if self.viewer.viewMeshTree:
            self.refreshMeshTree()


    def meshTreeItem(self, parent, text, kind=None, name=None, editable=False, deletable=False,
                     solution=None, result=None, subresult=None, component=None, part=None):
        '''Create a tree row; optional metadata enables Edit/Delete/result selection.'''
        item = QtWidgets.QTreeWidgetItem(parent, [text])
        if kind is not None:
            item.setData(0, QtCore.Qt.UserRole, {
                'kind': kind,
                'name': name,
                'editable': bool(editable),
                'deletable': bool(deletable),
                'solution': solution,
                'result': result,
                'subresult': subresult,
                'component': component,
                'part': part,
            })
        return item


    def meshTreeItemMeta(self, item):
        data = item.data(0, QtCore.Qt.UserRole) if item is not None else None
        return data if isinstance(data, dict) else None


    def _attachPartsToTempMesh(self, source):
        '''Keep STEP parts on the temporary mesh so the tree can still reach them.'''
        tmp = self.model.meshes.get('tmpmesh')
        if tmp is None:
            return
        real_name = getattr(self.viewer, 'currentMesh_reset', None)
        real = self.model.meshes.get(real_name)
        if real is None:
            real = source
        parts = getattr(real, 'parts', None)
        if parts:
            tmp.parts = parts


    def _partMesh(self):
        '''The model mesh that owns the STEP parts, not the temporary hide mesh.'''
        name = self.model.realMeshName()
        mesh = self.model.meshes.get(name) if name not in (None, 'None') else None
        if mesh is None or not getattr(mesh, 'parts', None):
            geom = self._stepGeometry()
            if geom is not None:
                name = geom.get('mesh_name')
                mesh = self.model.meshes.get(name)
        return name, mesh


    def _rebuildPartGeometry(self, mesh_name):
        '''Redraw STEP geometry, leaving hidden parts out of the main display.'''
        mesh = self.model.meshes.get(mesh_name)
        if mesh is None or not getattr(mesh, 'parts', None):
            return
        self.viewer.makeCurrent()
        self.model.rebuildPartGeometryDisplay(mesh_name)
        geom = self.model.geometry.get(mesh_name)
        if geom is None:
            return
        if (self.viewer.currentGeometry == mesh_name
                or self.viewer.currentDisplayList.get('geometry') is geom
                or self.viewer.viewGeometry):
            self.viewer.currentDisplayList['geometry'] = geom
            if self.viewer.viewGeometry:
                self.updateDisplayList(True, False, False)


    def _applyPartVisibility(self, mesh_name):
        '''
        Show the real mesh with hidden parts' elements left out.
        Geometry view keeps the current camera and drops those parts
        from the shaded model. Their outline still draws when selected.
        '''
        mesh = self.model.meshes.get(mesh_name)
        if mesh is None:
            return
        hidden = getattr(mesh, 'hidden_parts', None) or set()
        if hidden:
            mesh.hidden_parts = {n for n in hidden if n in (mesh.parts or {})}
        viewing_tmp = (
            self.viewer.currentMesh == 'tmpmesh'
            and getattr(self.viewer, 'currentMesh_reset', None) == mesh_name
        )
        tmp = self.model.visiblePartMesh(mesh)
        if tmp is not None:
            self.viewer.makeCurrent()
            self.model.buildDisplayList(tmp)
            self.model.meshes['tmpmesh'] = tmp
            self.viewer.currentMesh_reset = mesh_name
            mesh.part_hide_active = True
            self.viewer.currentMesh = 'tmpmesh'
            self.viewer.currentDisplayList['mesh'] = tmp
            if not self.viewer.viewGeometry:
                self.updateDisplayList(False, True, False)
        elif viewing_tmp and getattr(mesh, 'part_hide_active', False):
            mesh.part_hide_active = False
            self.model.meshes.pop('tmpmesh', None)
            if hasattr(self.viewer, 'currentMesh_reset'):
                del self.viewer.currentMesh_reset
            self.viewer.makeCurrent()
            if not hasattr(mesh, 'displayLists') or mesh.displayLists is None:
                mesh.displayLists = {'solutions': {}}
            mesh.external = {}
            if mesh.elements:
                self.model.externalNodes(mesh)
            self.model.buildDisplayList(mesh)
            self.viewer.currentMesh = mesh_name
            self.viewer.currentDisplayList['mesh'] = mesh
            if not self.viewer.viewGeometry:
                self.updateDisplayList(False, True, False)
        self._rebuildPartGeometry(mesh_name)


    def highlightPart(self, name):
        '''Draw the part outline in red over the current 3D view.'''
        mesh_name, mesh = self._partMesh()
        if mesh is None:
            print('\n\tNo mesh currently selected.')
            return
        part = (getattr(mesh, 'parts', None) or {}).get(name)
        if part is None:
            print('\n\tPart %s was not found.' % name)
            return
        self.viewer.highlighted_superelement = None
        self.model.nodesSelected = False
        self.model.elementsSelected = False
        self.model.linesSelected = False
        self.model.facesSelected = False
        self.model.verticesSelected = False
        self.model.selected_nodes.clear()
        self.model.selected_elements.clear()
        self.model.selected_lines.clear()
        self.model.selected_faces.clear()
        self.model.selected_vertices.clear()
        self.model.selected_volumes.clear()
        self.model.selected_volumes[name] = part
        self.model.volumesSelected = True
        self.viewer.makeCurrent()
        geom = self.model.geometry.get(mesh_name)
        if geom is None or not geom.get('is_parts'):
            self.model.rebuildPartGeometryDisplay(mesh_name)
            geom = self.model.geometry.get(mesh_name)
        if geom is None:
            print('\n\tPart %s has no geometry to highlight.' % name)
            return
        self.viewer.currentDisplayList['geometry'] = geom
        self.model.selectedGeometryDisplay(geom)
        self.viewer.update()
        print('\n\tPart %s highlighted.' % name)


    def hidePart(self, name):
        '''Hide one part's elements and its shaded geometry.'''
        mesh_name, mesh = self._partMesh()
        if mesh is None or name not in (getattr(mesh, 'parts', None) or {}):
            print('\n\tPart %s was not found.' % name)
            return
        if not getattr(mesh, 'hidden_parts', None):
            mesh.hidden_parts = set()
        mesh.hidden_parts.add(name)
        if name in self.model.selected_volumes:
            self.model.selected_volumes.pop(name, None)
            if not self.model.selected_volumes:
                self.model.volumesSelected = False
        self._applyPartVisibility(mesh_name)
        self.refreshMeshTree()
        self.viewer.update()
        print('\n\tPart %s hidden.' % name)


    def showPart(self, name):
        '''Show one part again. Other hidden parts stay hidden.'''
        mesh_name, mesh = self._partMesh()
        if mesh is None or name not in (getattr(mesh, 'parts', None) or {}):
            print('\n\tPart %s was not found.' % name)
            return
        hidden = getattr(mesh, 'hidden_parts', None)
        if hidden:
            hidden.discard(name)
        self._applyPartVisibility(mesh_name)
        self.highlightPart(name)
        self.refreshMeshTree()
        print('\n\tPart %s shown.' % name)


    def renameNodeset(self, name):
        '''Give a nodeset an optional name. The default name is empty.'''
        try:
            ns_id = int(name)
        except (TypeError, ValueError):
            print('\n\tNodeset', name, 'was not found.')
            return
        if ns_id not in self.model.nodesets:
            print('\n\tNodeset', ns_id, 'was not found.')
            return
        current = self.model.nodesetName(ns_id)
        text, ok = QtWidgets.QInputDialog.getText(
            self, 'Rename Nodeset', 'Nodeset name:', QtWidgets.QLineEdit.Normal, current)
        if not ok:
            return
        new_name = str(text).strip()
        self.model.renameNodeset(ns_id, new_name)
        self.refreshMeshTree()
        if new_name:
            print('\n\tNodeset %d named "%s".' % (ns_id, new_name))
        else:
            print('\n\tNodeset %d name cleared.' % ns_id)


    def renameElementset(self, name):
        '''Give an elementset an optional name. The default name is empty.'''
        try:
            es_id = int(name)
        except (TypeError, ValueError):
            print('\n\tElementset', name, 'was not found.')
            return
        if es_id not in self.model.elementsets:
            print('\n\tElementset', es_id, 'was not found.')
            return
        current = self.model.elementsetName(es_id)
        text, ok = QtWidgets.QInputDialog.getText(
            self, 'Rename Elementset', 'Elementset name:', QtWidgets.QLineEdit.Normal, current)
        if not ok:
            return
        new_name = str(text).strip()
        self.model.renameElementset(es_id, new_name)
        self.refreshMeshTree()
        if new_name:
            print('\n\tElementset %d named "%s".' % (es_id, new_name))
        else:
            print('\n\tElementset %d name cleared.' % es_id)


    def _partColorIcon(self, color_name):
        '''Small colour rectangle for the part Edit colour list.'''
        rgb = cssColorRGB(color_name) or (0.5, 0.5, 0.5)
        pix = QtGui.QPixmap(28, 14)
        pix.fill(QtGui.QColor.fromRgbF(rgb[0], rgb[1], rgb[2]))
        return QtGui.QIcon(pix)

    def editPart(self, name):
        '''Edit a part name and colour. Mesh view uses the same colour.'''
        mesh_name, mesh = self._partMesh()
        if mesh is None or name not in (getattr(mesh, 'parts', None) or {}):
            print('\n\tPart %s was not found.' % name)
            return
        part = mesh.parts[name]
        index = list(mesh.parts).index(name)
        ensurePartColor(part, index)

        dialog = QtWidgets.QDialog(self)
        dialog.setWindowTitle('Edit Part')
        layout = QtWidgets.QVBoxLayout(dialog)
        form = QtWidgets.QFormLayout()
        name_edit = QtWidgets.QLineEdit(name)
        color_box = QtWidgets.QComboBox()
        color_box.setIconSize(QtCore.QSize(28, 14))
        color_box.setMaxVisibleItems(24)
        current_color = getattr(part, 'color_name', '') or ''
        names = cssColorNames()
        for color_name in names:
            color_box.addItem(self._partColorIcon(color_name), color_name, color_name)
        if current_color not in names and getattr(part, 'color', None):
            current_color = closestCssColor(part.color)
        if current_color in names:
            color_box.setCurrentIndex(names.index(current_color))
        form.addRow('Name', name_edit)
        form.addRow('Color', color_box)
        layout.addLayout(form)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        layout.addWidget(buttons)
        if dialog.exec_() != QtWidgets.QDialog.Accepted:
            return

        new_name = str(name_edit.text()).strip()
        new_color = str(color_box.currentData() or color_box.currentText())
        if not new_name:
            QtWidgets.QMessageBox.warning(self, 'Edit Part', 'The part name cannot be empty.')
            return
        if new_name != name and new_name in mesh.parts:
            QtWidgets.QMessageBox.warning(
                self, 'Edit Part',
                'A part named "%s" already exists.' % new_name)
            return
        if new_name != name:
            if not self.model.renamePart(mesh_name, name, new_name):
                print('\n\tCould not rename part %s.' % name)
                return
            name = new_name
        if not self.model.setPartColor(mesh_name, name, new_color):
            print('\n\tCould not set the colour of part %s.' % name)
            return

        self.viewer.makeCurrent()
        mesh = self.model.meshes[mesh_name]
        if mesh.elements:
            mesh.external = {}
            self.model.externalNodes(mesh)
            self.model.buildDisplayList(mesh)
            if self.viewer.currentMesh == mesh_name:
                self.viewer.currentDisplayList['mesh'] = mesh
            elif (self.viewer.currentMesh == 'tmpmesh'
                  and getattr(self.viewer, 'currentMesh_reset', None) == mesh_name):
                self._applyPartVisibility(mesh_name)
        self._rebuildPartGeometry(mesh_name)
        self.highlightPart(name)
        self.refreshMeshTree()
        if not self.viewer.viewGeometry:
            self.updateDisplayList(False, True, False)
        self.viewer.update()
        print('\n\tPart %s updated. Color %s.' % (name, new_color))

    def renamePart(self, name):
        '''Ask for a new part name and keep geometry, mesh and tree in step.'''
        self.editPart(name)


    def meshPartFromTree(self, name):
        '''Mesh this part with the Mesh Geometry dialog.'''
        mesh_name, mesh = self._partMesh()
        if mesh is None or name not in (getattr(mesh, 'parts', None) or {}):
            print('\n\tPart %s was not found.' % name)
            return
        part = mesh.parts[name]
        self.model.selected_lines.clear()
        self.model.selected_faces.clear()
        self.model.selected_vertices.clear()
        self.model.linesSelected = False
        self.model.facesSelected = False
        self.model.verticesSelected = False
        self.model.selected_volumes.clear()
        self.model.selected_volumes[name] = part
        self.model.volumesSelected = True
        self.meshGeometry()
        self._applyPartVisibility(mesh_name)
        self.highlightPart(name)
        self.refreshMeshTree()


    def deletePart(self, name):
        '''Delete a part, its elements, and nodes that no other part uses.'''
        mesh_name, mesh = self._partMesh()
        if mesh is None or name not in (getattr(mesh, 'parts', None) or {}):
            print('\n\tPart %s was not found.' % name)
            return
        confirm = QtWidgets.QMessageBox.question(
            self, 'Delete',
            'Delete part "%s"?' % name,
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.No)
        if confirm != QtWidgets.QMessageBox.Yes:
            return
        self.viewer.makeCurrent()
        removed = self.model.deletePart(mesh_name, name)
        if removed is None:
            print('\n\tPart %s was not found.' % name)
            return
        mesh = self.model.meshes[mesh_name]
        if not hasattr(mesh, 'displayLists') or mesh.displayLists is None:
            mesh.displayLists = {'solutions': {}}
        mesh.external = {}
        if mesh.elements:
            self.model.externalNodes(mesh)
        if mesh.nodes:
            self.model.updateMeshViewBounds(mesh)
        self.model.buildDisplayList(mesh)
        if not mesh.parts:
            self.model.geometry.pop(mesh_name, None)
            if self.viewer.currentGeometry == mesh_name:
                self.viewer.currentDisplayList['geometry'] = None
        self._applyPartVisibility(mesh_name)
        if self.viewer.currentMesh == mesh_name:
            self.viewer.currentDisplayList['mesh'] = mesh
            if not self.viewer.viewGeometry:
                self.updateDisplayList(False, True, False)
        self.model.elementsSelected = False
        self.model.selected_elements.clear()
        self.refreshMeshTree()
        self.viewer.update()
        print('\n\tDeleted part %s.' % name)


    def _partContextMenu(self, pos, name):
        menu = QtWidgets.QMenu(self)
        hide_act = menu.addAction('Hide')
        show_act = menu.addAction('Show')
        edit_act = menu.addAction('Edit')
        mesh_act = menu.addAction('Mesh')
        delete_act = menu.addAction('Delete')
        chosen = menu.exec_(self.meshTree.viewport().mapToGlobal(pos))
        if chosen is hide_act:
            self.hidePart(name)
        elif chosen is show_act:
            self.showPart(name)
        elif chosen is edit_act:
            self.editPart(name)
        elif chosen is mesh_act:
            self.meshPartFromTree(name)
        elif chosen is delete_act:
            self.deletePart(name)


    def meshTreeContextMenu(self, pos):
        '''Right-click Edit / Delete using the same paths as the toolbar buttons.'''
        item = self.meshTree.itemAt(pos)
        meta = self.meshTreeItemMeta(item)
        if meta is None:
            return
        kind = meta.get('kind')
        name = meta.get('name')
        editable = meta.get('editable')
        deletable = meta.get('deletable')
        if kind == 'Part':
            self._partContextMenu(pos, name)
            return
        if not kind or (not editable and not deletable):
            return

        menu = QtWidgets.QMenu(self)
        edit_act = None
        rename_act = None
        delete_act = None
        if editable:
            edit_act = menu.addAction('Edit...')
        if kind in ('Nodeset', 'Elementset'):
            rename_act = menu.addAction('Rename')
        if deletable:
            delete_act = menu.addAction('Delete...')
        chosen = menu.exec_(self.meshTree.viewport().mapToGlobal(pos))
        if chosen is None:
            return
        if chosen is edit_act:
            self.openEditDetail(kind, name)
        elif chosen is rename_act:
            if kind == 'Nodeset':
                self.renameNodeset(name)
            else:
                self.renameElementset(name)
        elif chosen is delete_act:
            confirm = QtWidgets.QMessageBox.question(
                self, 'Delete',
                'Delete %s "%s"?' % (kind.lower(), name),
                QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
                QtWidgets.QMessageBox.No)
            if confirm == QtWidgets.QMessageBox.Yes:
                self.new_deletion = {'Delete...': kind, '---': name}
                self.viewer.update()


    def meshTreeItemClicked(self, item, column):
        '''Click a results subresult leaf to plot it (same as Current Result...).'''
        meta = self.meshTreeItemMeta(item)
        if meta is not None and meta.get('kind') == 'Part':
            self.highlightPart(meta.get('name'))
            return
        if meta is not None and meta.get('kind') == 'Superelement':
            self.highlightSuperelement(meta.get('name'))
            return
        if meta is not None and meta.get('kind') == 'Nodeset':
            self.highlightNodeSetById(meta.get('name'))
            return
        if meta is not None and meta.get('kind') == 'Elementset':
            self.highlightElementSetById(meta.get('name'))
            return
        if meta is None or meta.get('kind') != 'ResultSubresult':
            return
        sol = meta.get('solution')
        res = meta.get('result')
        sub = meta.get('subresult')
        if not sol or not res or not sub:
            return
        self.current_results = {
            'Solution': sol,
            'Result': res,
            'Subresult': sub,
            'Component': meta.get('component'),
            'Part': meta.get('part'),
        }
        self.viewer.viewNewResults = True
        self.viewer.viewLoadingMessage = True
        self.viewer.update()


    def ensureCurrentResultsSelection(self):
        '''
    Make sure current_results names a real loaded result.
    If the user has not picked one yet (typical after Open *.out),
    select the first available field so Results view can plot it.
        '''
        if not isinstance(self.current_results, dict):
            self.current_results = {'Solution': 'None', 'Result': 'None', 'Subresult': 'None'}
        sol = self.current_results.get('Solution', 'None')
        res = self.current_results.get('Result', 'None')
        sub = self.current_results.get('Subresult', 'None')
        if sol not in (None, 'None', '') and res not in (None, 'None', '') and sub not in (None, 'None', ''):
            return True
        picked = self.firstAvailableResult()
        if picked is None:
            return False
        self.current_results = picked
        self.viewer.viewNewResults = True
        self.viewer.viewLoadingMessage = True
        return True


    def firstAvailableResult(self):
        '''Return {Solution, Result, Subresult} for the first plottable result, or None.'''
        for _key, fem in self.model.results.items():
            for sol_name in fem.solutions:
                choices = self.resultChoicesForSolution(fem, sol_name)
                if not choices:
                    continue
                result_type = 'displacement' if 'displacement' in choices else next(iter(choices))
                subs = choices[result_type]
                if not subs:
                    continue
                sub = 'magnitude' if 'magnitude' in subs else subs[0]
                return {'Solution': sol_name, 'Result': result_type, 'Subresult': sub}
        return None


    def resultChoicesForSolution(self, femodel, solution_name):
        '''
    Build {result_type: [subresults...]} for one solution — same rules as selectResult.
        '''
        sol = femodel.solutions[solution_name]
        choices = {}
        if sol.type not in ['ModalDynamic', 'SteadyState', 'JointHarmonic']:
            for result in sol.results:
                if result == 'displacement':
                    choices['displacement'] = ['x-dir', 'y-dir', 'z-dir', 'magnitude']
                elif (result == 'nodeforce') and ('plot' in sol.results[result]):
                    choices['nodeforce'] = ['Force', 'Moment']
                elif (result == 'elementforce') and ('plot' in sol.results[result]):
                    choices['elementforce'] = ['FX', 'FY', 'FZ', 'MX', 'MY', 'MZ']
                elif (result == 'stress') and ('plot' in sol.results[result]):
                    choices['stress'] = stressSubresultsForElements(sol.mesh.elements)
                elif (result == 'strain') and ('plot' in sol.results[result]):
                    choices['strain'] = strainSubresultsForElements(sol.mesh.elements)
                elif result == 'modeshapes':
                    choices['modeshapes'] = [
                        'mode' + str(mode + 1)
                        for mode in range(len(sol.eigenfrequencies))
                    ]
                elif result == 'energydensity':
                    choices['energydensity'] = [
                        'mode' + str(mode + 1)
                        for mode in range(len(sol.eigenfrequencies))
                    ]
        else:
            if len(getattr(sol, 'displacement', {})) > 0:
                choices['displacement'] = ['Node ' + str(node) for node in sol.displacement if node != 0]
            if len(getattr(sol, 'velocity', {})) > 0:
                choices['velocity'] = ['Node ' + str(node) for node in sol.velocity if node != 0]
            if len(getattr(sol, 'acceleration', {})) > 0:
                choices['acceleration'] = ['Node ' + str(node) for node in sol.acceleration]
            if len(getattr(sol, 'stress', {})) > 0:
                choices['stress'] = ['Element ' + str(eid) for eid in sol.stress]
            if len(getattr(sol, 'strain', {})) > 0:
                choices['strain'] = ['Element ' + str(eid) for eid in sol.strain]
        return choices


    def meshNameForObject(self, mesh):
        '''Return the session mesh name for a Mesh object, or None.'''
        if mesh is None:
            return None
        for name, m in self.model.meshes.items():
            if m is mesh:
                return name
        return None


    def findResultsBundleForMesh(self, mesh, mesh_name):
        '''Return (results_key, FEModel) owning this mesh, or (None, None).'''
        for key, fem in self.model.results.items():
            meshes = getattr(fem, 'meshes', None)
            if isinstance(meshes, dict):
                if any(m is mesh for m in meshes.values()):
                    return key, fem
            elif meshes is not None and mesh in meshes:
                return key, fem
            # Name pattern from readResults: basename_mesh-N
            if mesh_name not in (None, 'None') and str(mesh_name).startswith(key + '_mesh-'):
                return key, fem
        return None, None


    def resolveResultsTreeTarget(self):
        '''
    Prefer the mesh currently plotted for results; fall back to the first
    mesh belonging to any loaded FEModel results bundle.
    Returns (mesh, name, results_key, femodel) or (None, None, None, None).
        '''
        # 1) Mesh already in the display list
        display_mesh = self.viewer.currentDisplayList.get('mesh')
        if display_mesh is not None:
            name = self.meshNameForObject(display_mesh)
            key, fem = self.findResultsBundleForMesh(display_mesh, name)
            if fem is not None:
                return display_mesh, name or '(results)', key, fem

        # 2) Solution from Current Result / tree click
        sol_name = self.current_results.get('Solution') if isinstance(self.current_results, dict) else None
        if sol_name not in (None, 'None'):
            for key, fem in self.model.results.items():
                if sol_name in fem.solutions:
                    mesh = fem.solutions[sol_name].mesh
                    name = self.meshNameForObject(mesh)
                    return mesh, name or (key + '_mesh'), key, fem

        # 3) First available results mesh in the session
        for key, fem in self.model.results.items():
            meshes = getattr(fem, 'meshes', None) or {}
            if isinstance(meshes, dict) and meshes:
                mesh_idx = next(iter(meshes))
                mesh = meshes[mesh_idx]
                name = self.meshNameForObject(mesh)
                if name is None:
                    name = '%s_mesh-%s' % (key, mesh_idx + 1 if isinstance(mesh_idx, int) else mesh_idx)
                return mesh, name, key, fem
        return None, None, None, None


    def refreshMeshTree(self):
        '''
    Rebuild the Qt mesh tree for model mode or results mode.
        '''
        if not hasattr(self, 'meshTree'):
            return
        self.meshTree.clear()
        name = getattr(self.viewer, 'currentMesh', 'None')
        mesh = None
        if name not in (None, 'None') and name in self.model.meshes:
            mesh = self.model.meshes[name]
        elif self.viewer.currentDisplayList.get('mesh') is not None:
            mesh = self.viewer.currentDisplayList['mesh']
            name = self.meshNameForObject(mesh) or (name if name not in (None, 'None') else '(display)')

        if mesh is None and not self.viewer.viewResults:
            self.meshTreeItem(self.meshTree, 'No mesh selected')
            return

        results_key, femodel = (None, None)
        if mesh is not None:
            results_key, femodel = self.findResultsBundleForMesh(mesh, name)

        # Results view (or a results-only mesh): show the results tree
        use_results_tree = bool(self.viewer.viewResults) or (
            femodel is not None and mesh is not None and not mesh.solutionDefinitions()
        )
        if use_results_tree:
            if femodel is None:
                mesh, name, results_key, femodel = self.resolveResultsTreeTarget()
            if femodel is not None and mesh is not None:
                self.refreshResultsMeshTree(mesh, name, results_key, femodel)
                return
            if mesh is None:
                self.meshTreeItem(self.meshTree, 'No results selected')
                return

        self.refreshModelMeshTree(mesh, name)


    def refreshModelMeshTree(self, mesh, name):
        '''Model/build tree: Nodes(+sets), Elements(+sets), Sections, Solutions(+BC/loads).'''
        root = self.meshTreeItem(self.meshTree, 'Mesh [%s]' % name,
                                 kind='Mesh', name=name, editable=True, deletable=True)
        root.setExpanded(True)

        parts = getattr(mesh, 'parts', None) or {}
        if parts:
            parts_item = self.meshTreeItem(root, 'Parts [%d]' % len(parts))
            parts_item.setExpanded(True)
            for pname, part in parts.items():
                n_el = len(getattr(part, 'element_ids', None) or [])
                label = '%s  [%d faces, %d lines' % (pname, len(part.faces), len(part.lines))
                if n_el:
                    label += ', %d elements' % n_el
                label += ']'
                real_mesh = self.model.meshes.get(self.model.realMeshName(), mesh)
                if pname in (getattr(real_mesh, 'hidden_parts', None) or ()):
                    label += '  [hidden]'
                self.meshTreeItem(parts_item, label, kind='Part', name=pname, part=pname)

        if len(mesh.nodes) != 0:
            nodes_item = self.meshTreeItem(root, 'Nodes [%d ... %d]' % (
                min(mesh.nodes.keys()), max(mesh.nodes.keys())))
        else:
            nodes_item = self.meshTreeItem(root, 'Nodes [none]')
        nodes_item.setExpanded(True)
        sets_item = self.meshTreeItem(nodes_item, 'Nodesets')
        sets_item.setExpanded(True)
        if len(self.model.nodesets) == 0:
            self.meshTreeItem(sets_item, '(none)')
        else:
            for ns_id in sorted(self.model.nodesets.keys()):
                n_count = len(self.model.nodesets[ns_id])
                ns_name = self.model.nodesetName(ns_id)
                label = 'Nodeset %d  [%d nodes]' % (ns_id, n_count)
                if ns_name:
                    label = 'Nodeset %d  %s  [%d nodes]' % (ns_id, ns_name, n_count)
                self.meshTreeItem(
                    sets_item, label,
                    kind='Nodeset', name=str(ns_id), editable=True, deletable=True)

        if len(mesh.elements) != 0:
            elms_item = self.meshTreeItem(root, 'Elements [%d ... %d]' % (
                min(mesh.elements.keys()), max(mesh.elements.keys())))
        else:
            elms_item = self.meshTreeItem(root, 'Elements [none]')
        elms_item.setExpanded(True)
        esets_item = self.meshTreeItem(elms_item, 'Elementsets')
        esets_item.setExpanded(True)
        if len(self.model.elementsets) == 0:
            self.meshTreeItem(esets_item, '(none)')
        else:
            for es_id in sorted(self.model.elementsets.keys()):
                e_count = len(self.model.elementsets[es_id])
                es_name = self.model.elementsetName(es_id)
                label = 'Elementset %d  [%d elements]' % (es_id, e_count)
                if es_name:
                    label = 'Elementset %d  %s  [%d elements]' % (es_id, es_name, e_count)
                self.meshTreeItem(
                    esets_item, label,
                    kind='Elementset', name=str(es_id), editable=True, deletable=True)

        se_item = self.meshTreeItem(elms_item, 'Superelements')
        se_item.setExpanded(True)
        superelements = getattr(mesh, 'superelements', None) or {}
        if len(superelements) == 0:
            self.meshTreeItem(se_item, '(none)')
        else:
            for sid in sorted(superelements):
                se = superelements[sid]
                bounds = ', '.join(str(n) for n in se.get('boundaries') or [])
                try:
                    damp = '%g' % float(se.get('damping', 0.02))
                except (TypeError, ValueError):
                    damp = '0.02'
                label = '%s   elementset %s   nodesets %s   damping %s' % (
                    sid, se.get('elementset'), bounds, damp)
                self.meshTreeItem(
                    se_item, label,
                    kind='Superelement', name=str(sid), editable=True, deletable=True)

        if getattr(mesh, 'sections_applied', False):
            sect_item = self.meshTreeItem(root, 'Sections (Applied)')
        else:
            sect_item = self.meshTreeItem(root, 'Sections (Not Applied)')
        sect_item.setExpanded(True)
        for section in getattr(mesh, 'sections', []) or []:
            self.meshTreeItem(sect_item, section,
                              kind='Section', name=section, editable=True, deletable=True)

        sols_item = self.meshTreeItem(root, 'Solutions')
        sols_item.setExpanded(True)
        sols = mesh.solutionDefinitions()
        for sol_name, sol in sols.items():
            sol_type = sol.get('Type', '?') if isinstance(sol, dict) else '?'
            sol_item = self.meshTreeItem(
                sols_item, '%s (%s)' % (sol_name, sol_type),
                kind='Solution', name=sol_name, editable=True, deletable=True)
            sol_item.setExpanded(True)
            if not isinstance(sol, dict):
                continue

            b_item = self.meshTreeItem(sol_item, 'Boundaries')
            b_item.setExpanded(True)
            for bname, bdata in sol.get('Boundaries', {}).items():
                btype = bdata.get('Type', '') if isinstance(bdata, dict) else ''
                label = '%s (%s)' % (bname, btype) if btype else bname
                self.meshTreeItem(b_item, label,
                                  kind='Boundary', name=bname, editable=True, deletable=True)

            c_item = self.meshTreeItem(sol_item, 'Constraints')
            c_item.setExpanded(True)
            for cname, cdata in sol.get('Constraints', {}).items():
                ctype = cdata.get('Type', '') if isinstance(cdata, dict) else ''
                label = '%s (%s)' % (cname, ctype) if ctype else cname
                self.meshTreeItem(c_item, label,
                                  kind='Constraint', name=cname, editable=True, deletable=True)

            l_item = self.meshTreeItem(sol_item, 'Loads')
            l_item.setExpanded(True)
            for lname, ldata in sol.get('Loads', {}).items():
                ltype = ldata.get('Type', '') if isinstance(ldata, dict) else ''
                label = '%s (%s)' % (lname, ltype) if ltype else lname
                self.meshTreeItem(l_item, label,
                                  kind='Load', name=lname, editable=True, deletable=True)


    def refreshResultsMeshTree(self, mesh, name, results_key, femodel):
        '''Results tree: Mesh → Nodes → Elements → sets → Solutions → results → subresults.'''
        root = self.meshTreeItem(self.meshTree, 'Mesh [%s]' % name)
        root.setExpanded(True)

        if len(mesh.nodes) != 0:
            self.meshTreeItem(root, 'Nodes [%d ... %d]' % (
                min(mesh.nodes.keys()), max(mesh.nodes.keys())))
        else:
            self.meshTreeItem(root, 'Nodes [none]')

        if len(mesh.elements) != 0:
            self.meshTreeItem(root, 'Elements [%d ... %d]' % (
                min(mesh.elements.keys()), max(mesh.elements.keys())))
        else:
            self.meshTreeItem(root, 'Elements [none]')

        # FEModel-level sets from .out (lists of ids), if present
        ns_src = getattr(femodel, 'nodesets', None) or {}
        if ns_src:
            ns_item = self.meshTreeItem(root, 'Nodesets')
            ns_item.setExpanded(True)
            for ns_id in sorted(ns_src.keys()):
                members = ns_src[ns_id]
                n_count = len(members) if hasattr(members, '__len__') else 0
                self.meshTreeItem(ns_item, 'Nodeset %s  [%d nodes]' % (ns_id, n_count))

        es_src = getattr(femodel, 'elementsets', None) or {}
        if es_src:
            es_item = self.meshTreeItem(root, 'Elementsets')
            es_item.setExpanded(True)
            for es_id in sorted(es_src.keys()):
                members = es_src[es_id]
                e_count = len(members) if hasattr(members, '__len__') else 0
                self.meshTreeItem(es_item, 'Elementset %s  [%d elements]' % (es_id, e_count))

        sols_item = self.meshTreeItem(root, 'Solutions')
        sols_item.setExpanded(True)
        for sol_name in femodel.solutions:
            sol_obj = femodel.solutions[sol_name]
            sol_type = getattr(sol_obj, 'type', '?')
            sol_item = self.meshTreeItem(sols_item, '%s (%s)' % (sol_name, sol_type))
            # Expand the currently plotted solution
            cur_sol = self.viewer.currentDisplayList.get('solution')
            sol_item.setExpanded(sol_name == cur_sol or cur_sol in (None, 'None'))
            if getattr(sol_obj, 'type', '') in ('ModalDynamic', 'SteadyState', 'JointHarmonic'):
                self.addHistoryResultsTree(sol_item, sol_obj, sol_name)
                continue
            choices = self.resultChoicesForSolution(femodel, sol_name)
            for result_type, subs in choices.items():
                res_item = self.meshTreeItem(sol_item, result_type)
                cur_res = self.viewer.currentDisplayList.get('result')
                res_item.setExpanded(result_type == cur_res)
                for sub in subs:
                    leaf = self.meshTreeItem(
                        res_item, sub,
                        kind='ResultSubresult', name=sub,
                        solution=sol_name, result=result_type, subresult=sub)
                    # Highlight current subresult
                    if (sol_name == cur_sol and result_type == cur_res and
                            sub == self.viewer.currentDisplayList.get('subresult')):
                        leaf.setSelected(True)
                        self.meshTree.scrollToItem(leaf)

    def _historyPlotIds(self, sol_obj, result, is_element=False):
        '''IDs shown in the results tree (plot sets). Fall back to stored keys.'''
        if is_element:
            recorded = getattr(sol_obj, 'plot_elements', None) or {}
            stored = getattr(sol_obj, result, {}) or {}
            ids = list(recorded.get(result, []))
            if not ids:
                ids = list(stored.keys())
            return sorted(i for i in ids if i in stored)
        recorded = getattr(sol_obj, 'plot_nodes', None) or {}
        stored = getattr(sol_obj, result, {}) or {}
        ids = list(recorded.get(result, []))
        if not ids:
            ids = [n for n in stored.keys()]
        return [n for n in ids if n in stored]

    def addHistoryResultsTree(self, sol_item, sol_obj, sol_name):
        '''
        ModalDynamic: Solution → Displacement → Node # → x
        SteadyState:  Solution → Displacement → Node # → z → Magn
        '''
        cur_sol = self.viewer.currentDisplayList.get('solution')
        cur_res = self.viewer.currentDisplayList.get('result')
        cur_sub = self.viewer.currentDisplayList.get('subresult')
        cur_comp = None
        cur_part = None
        if isinstance(self.current_results, dict):
            cur_comp = self.current_results.get('Component')
            cur_part = self.current_results.get('Part')
        is_ss = getattr(sol_obj, 'type', '') == 'SteadyState'

        for result in HISTORY_NODE_RESULTS:
            store = getattr(sol_obj, result, {}) or {}
            node_ids = self._historyPlotIds(sol_obj, result, is_element=False)
            if not node_ids:
                continue
            res_item = self.meshTreeItem(sol_item, HISTORY_RESULT_TREE_LABELS[result])
            res_item.setExpanded(result == cur_res)
            for node in node_ids:
                node_item = self.meshTreeItem(res_item, 'Node %s' % node)
                node_item.setExpanded(result == cur_res and cur_sub == ('Node %s' % node))
                for dof in NODE_DOF_NAMES:
                    if dof not in store.get(node, {}):
                        continue
                    tree_dof = NODE_DOF_TREE_LABELS[dof]
                    sub = 'Node %s' % node
                    if is_ss:
                        dof_item = self.meshTreeItem(node_item, tree_dof)
                        dof_item.setExpanded(result == cur_res and cur_sub == sub and cur_comp == dof)
                        for part_label, part_key in FRF_PART_TREE:
                            leaf = self.meshTreeItem(
                                dof_item, part_label,
                                kind='ResultSubresult', name=part_label,
                                solution=sol_name, result=result, subresult=sub,
                                component=dof, part=part_key)
                            if (sol_name == cur_sol and result == cur_res and
                                    cur_sub == sub and cur_comp == dof and cur_part == part_key):
                                leaf.setSelected(True)
                                self.meshTree.scrollToItem(leaf)
                    else:
                        leaf = self.meshTreeItem(
                            node_item, tree_dof,
                            kind='ResultSubresult', name=tree_dof,
                            solution=sol_name, result=result, subresult=sub,
                            component=dof)
                        if (sol_name == cur_sol and result == cur_res and
                                cur_sub == sub and cur_comp == dof):
                            leaf.setSelected(True)
                            self.meshTree.scrollToItem(leaf)

        for result in HISTORY_ELEMENT_RESULTS:
            store = getattr(sol_obj, result, {}) or {}
            elm_ids = self._historyPlotIds(sol_obj, result, is_element=True)
            if not elm_ids:
                continue
            res_item = self.meshTreeItem(sol_item, HISTORY_RESULT_TREE_LABELS[result])
            res_item.setExpanded(result == cur_res)
            for eid in elm_ids:
                elm_item = self.meshTreeItem(res_item, 'Element %s' % eid)
                elm_item.setExpanded(result == cur_res and cur_sub == ('Element %s' % eid))
                for key in store.get(eid, {}):
                    sub = 'Element %s' % eid
                    if is_ss:
                        key_item = self.meshTreeItem(elm_item, key)
                        key_item.setExpanded(result == cur_res and cur_sub == sub and cur_comp == key)
                        for part_label, part_key in FRF_PART_TREE:
                            leaf = self.meshTreeItem(
                                key_item, part_label,
                                kind='ResultSubresult', name=part_label,
                                solution=sol_name, result=result, subresult=sub,
                                component=key, part=part_key)
                            if (sol_name == cur_sol and result == cur_res and
                                    cur_sub == sub and cur_comp == key and cur_part == part_key):
                                leaf.setSelected(True)
                                self.meshTree.scrollToItem(leaf)
                    else:
                        leaf = self.meshTreeItem(
                            elm_item, key,
                            kind='ResultSubresult', name=key,
                            solution=sol_name, result=result, subresult=sub,
                            component=key)
                        if (sol_name == cur_sol and result == cur_res and
                                cur_sub == sub and cur_comp == key):
                            leaf.setSelected(True)
                            self.meshTree.scrollToItem(leaf)

        groups = animationGroups(sol_obj)
        if groups:
            anim_item = self.meshTreeItem(sol_item, 'Animations')
            anim_item.setExpanded(True)
            cur_level = cur_part if cur_res == 'animation' else None
            for level_label, cycles in groups:
                level_item = self.meshTreeItem(anim_item, level_label)
                level_item.setExpanded(True)
                if not cycles:
                    self.meshTreeItem(level_item, '(none)')
                    continue
                for cyc in cycles:
                    label = '%.6g Hz' % float(cyc['frequency'])
                    leaf = self.meshTreeItem(
                        level_item, label,
                        kind='ResultSubresult', name=label,
                        solution=sol_name, result='animation', subresult=label,
                        component='%.6g' % float(cyc['frequency']),
                        part=level_label)
                    if (sol_name == cur_sol and cur_res == 'animation'
                            and cur_sub == label and cur_level == level_label):
                        leaf.setSelected(True)
                        self.meshTree.scrollToItem(leaf)

    def setScaleFactor(self):
        text, ok = QtWidgets.QInputDialog.getText(self, 'New scale factor', 'Scale factor:')
        if ok:
            try:
                print('\n\tCurrent scale factor:', self.model.scale_factor)
                self.model.scale_factor = float(text)
            except ValueError:
                print('\n\tScale factor must be a float.')
            else:
                print('\tNew scale factor', self.model.scale_factor)
                result = ''
                if isinstance(self.current_results, dict):
                    result = self.current_results.get('Result') or ''
                # Resonance cycles are drawn from the stored samples. The
                # scale is applied at draw time, so there is no display list
                # named "animation" to rebuild.
                if result == 'animation':
                    self.viewer.update()
                    return
                if self.viewer.currentDisplayList['mesh'] != None:
                    if self.viewer.currentDisplayList['solution'] != 'None':
                        solution = self.current_results['Solution']
                        subresult = self.current_results['Subresult']
                        for newResults in self.model.results:
                            if solution in self.model.results[newResults].solutions:
                                self.model.buildDisplayList(self.viewer.currentDisplayList['mesh'],[solution, result, subresult])
                                break
        self.viewer.viewNewResults = True
        self.viewer.update()

    def setShearBendingDiagram(self):
        text, ok = QtWidgets.QInputDialog.getText(self, 'New shear or bending diagram scale', 'Shear/Bending diagram scale:')
        if ok:
            try:
                self.model.scaleShearBendDiagram = float(text)
            except ValueError:
                print('\n\tScale factor must be a float.')
            else:
                result = ''
                if isinstance(self.current_results, dict):
                    result = self.current_results.get('Result') or ''
                if result == 'animation':
                    self.viewer.update()
                    return
                if self.viewer.currentDisplayList['mesh'] != None:
                    if self.viewer.currentDisplayList['solution'] != 'None':
                        solution = self.current_results['Solution']
                        subresult = self.current_results['Subresult']
                        for newResults in self.model.results:
                            if solution in self.model.results[newResults].solutions:
                                print('\n\tShear/Bending diagrams now scaled by:', self.model.scaleShearBendDiagram)
                                self.model.buildDisplayList(self.viewer.currentDisplayList['mesh'],[solution, result, subresult])
                                break
        self.viewer.viewNewResults = True
        self.viewer.update()

    def viewAverage(self):
        if self.viewer.viewAverage == True:
            self.viewer.viewAverage = False
        else:
            self.viewer.viewAverage = True
        self.viewer.update()

    def viewDiscreteColormap(self):
        self.viewer.viewDiscreteColormap = not self.viewer.viewDiscreteColormap
        mode = 'discrete' if self.viewer.viewDiscreteColormap else 'continuous'
        print('\n\tColormap mode:', mode)
        self.viewer.update()

    def previousEigenmode(self):
        if self.viewer.currentDisplayList['result'] in ('modeshapes', 'energydensity'):
            modelresults = ''
            for res in self.model.results:
                if self.viewer.currentDisplayList['solution'] in self.model.results[res].solutions:
                    modelresults = res
                    break
            if modelresults != '':
                n = len(self.model.results[modelresults].solutions[self.viewer.currentDisplayList['solution']].eigenfrequencies)
                m = int(self.viewer.currentDisplayList['subresult'][4:])
                if m > 1:
                    self.current_results = {}
                    self.current_results['Solution'] = self.viewer.currentDisplayList['solution']
                    self.current_results['Result'] = self.viewer.currentDisplayList['result']
                    self.current_results['Subresult'] = 'mode'+str(m-1)
                    self.viewer.viewNewResults = True
                    self.viewer.viewLoadingMessage = True
                    self.viewer.update()
                else:
                    print('\n\tMode 1 is the first eigenmode.')

    def nextEigenmode(self):
        if self.viewer.currentDisplayList['result'] in ('modeshapes', 'energydensity'):
            modelresults = ''
            for res in self.model.results:
                if self.viewer.currentDisplayList['solution'] in self.model.results[res].solutions:
                    modelresults = res
                    break
            if modelresults != '':
                n = len(self.model.results[modelresults].solutions[self.viewer.currentDisplayList['solution']].eigenfrequencies)
                m = int(self.viewer.currentDisplayList['subresult'][4:])
                if m < n:
                    self.current_results = {}
                    self.current_results['Solution'] = self.viewer.currentDisplayList['solution']
                    self.current_results['Result'] = self.viewer.currentDisplayList['result']
                    self.current_results['Subresult'] = 'mode'+str(m+1)
                    self.viewer.viewNewResults = True
                    self.viewer.viewLoadingMessage = True
                    self.viewer.update()
                else:
                    print('\n\tMode', n, 'is the last eigenmode available.')

    def setAnimationOnOff(self):
        if self.viewer.viewSuperelementsOnly:
            mesh = self.viewer.currentDisplayList.get('mesh')
            cycle = getattr(mesh, 'resonance_cycle', None) if mesh not in (None, 'None') else None
            samples = None if not cycle else cycle.get('samples')
            if samples is None or len(samples) == 0:
                print('\n\tNo resonance cycle is stored for these superelements.')
                self.viewer.viewAnimate = False
                self.viewer.update()
                return
            self.viewer.viewAnimate = not self.viewer.viewAnimate
            if self.viewer.viewAnimate:
                self.viewer.viewFrame = 0
            self.viewer.update()
            return

        result = self.viewer.currentDisplayList['result']
        if result in ('modeshapes', 'energydensity'):
            if self.viewer.viewAnimate:
                # Stop animation → back to static contoured peak view
                self.viewer.viewAnimate = False
                self.viewer.viewFrame = 12
                self.viewer.update()
                return
            solution = self.viewer.currentDisplayList['solution']
            subresult = self.viewer.currentDisplayList['subresult']
            try:
                entry = self.model.displayLists[solution][result][subresult]
            except KeyError:
                print('\n\tNo eigenmode display list to animate.')
                return
            if not entry.get('animation_ready'):
                self.viewer.viewLoadingMessage = True
                self.viewer.makeCurrent()
                self.viewer.update()
                ok = self.model.buildEigenmodeAnimation(solution, result, subresult)
                self.viewer.viewLoadingMessage = False
                if not ok:
                    print('\n\tCould not build eigenmode animation.')
                    self.viewer.update()
                    return
            self.viewer.viewAnimate = True
            self.viewer.viewFrame = 12
            self.viewer.veiwFrameRising = False
            self.viewer.update()
            return

        if self.viewer.viewAnimate == True:
            self.viewer.viewAnimate = False
        else:
            self.viewer.viewAnimate = True
        self.viewer.update()

    def setAnimationSpeed(self):
        text, ok = QtWidgets.QInputDialog.getText(self, 'New animation speed', 'Time between frames (s):')
        if ok:
#			self.viewer.viewAnimationSpeed = float(text)
            self.viewer.viewAnimationSpeed = [float(text)+(float(text)*0.5**2)*math.sin((pi*i)/12) for i in range(7)]
            self.viewer.viewAnimationSpeed = self.viewer.viewAnimationSpeed[::-1]
            self.viewer.viewAnimationSpeed += self.viewer.viewAnimationSpeed[:0:-1]
            print('\n\tNew frame to frame time for animation:', text)

    def btnViewGeometryAction(self):
        self.updateDisplayList(True,False,False)
        self.statusBar().showMessage('  GEOMETRY  ')
        self.viewer.viewGeometry = True
        self.viewer.viewMesh = self.viewer.viewBoundaries = self.viewer.viewConstraints = \
            self.viewer.viewLoads = self.viewer.viewSolutions = self.viewer.viewResults = False
#		glClearColor(0.33, 0.43, 0.33, 1.0)
#		glClearDepth(1.0)
        self.viewer.update()
        
    def btnViewMeshAction(self):
        self.updateDisplayList(False,True,False)
        self.statusBar().showMessage('  MESH  ')
        self.viewer.viewMesh = True
        self.viewer.viewGeometry = self.viewer.viewBoundaries = self.viewer.viewConstraints = \
            self.viewer.viewLoads = self.viewer.viewSolutions = self.viewer.viewResults = False
        self.refreshMeshTree()
        self.viewer.update()
        
    def ensureModelMeshForSolutionView(self):
        '''
    Solution / BC / load overlays need a model mesh with solution
    definitions (dict). Result meshes only store a list of names —
    switch to the first usable model mesh when necessary.
        '''
        if self.viewer.ensureSolutionSelected():
            return True
        for name, mesh in self.model.meshes.items():
            if mesh.solutionDefinitions():
                self.viewer.currentMesh = name
                self.viewer.currentDisplayList['mesh'] = mesh
                self.viewer.currentDisplayList['solution'] = 'None'
                self.viewer.currentDisplayList['result'] = 'None'
                self.viewer.currentDisplayList['subresult'] = 'None'
                self.updateDisplayList(False, True, False)
                return self.viewer.ensureSolutionSelected()
        return False


    def btnViewConstraintAction(self):
        self.updateDisplayList(False,True,False)
        self.ensureModelMeshForSolutionView()
        self.viewer.makeCurrent()
        self.viewer.rebuildSolutionOverlaysIfNeeded()
        self.statusBar().showMessage('  CONSTRAINTS  ')
        self.viewer.viewConstraints = True
        self.viewer.viewGeometry = self.viewer.viewMesh = self.viewer.viewBoundaries = \
            self.viewer.viewLoads = self.viewer.viewSolutions = self.viewer.viewResults = False
        self.refreshMeshTree()
        self.viewer.update()
        
    def btnViewBoundaryAction(self):
        self.updateDisplayList(False,True,False)
        self.ensureModelMeshForSolutionView()
        self.viewer.makeCurrent()
        self.viewer.rebuildSolutionOverlaysIfNeeded()
        self.statusBar().showMessage('  BOUNDARIES  ')
        self.viewer.viewBoundaries = True
        self.viewer.viewGeometry = self.viewer.viewMesh = self.viewer.viewConstraints = \
            self.viewer.viewLoads = self.viewer.viewSolutions = self.viewer.viewResults = False
        self.refreshMeshTree()
        self.viewer.update()
        
    def btnViewLoadAction(self):
        self.updateDisplayList(False,True,False)
        self.ensureModelMeshForSolutionView()
        self.viewer.makeCurrent()
        self.viewer.rebuildSolutionOverlaysIfNeeded()
        self.statusBar().showMessage('  LOADS  ')
        self.viewer.viewLoads = True
        self.viewer.viewGeometry = self.viewer.viewMesh = self.viewer.viewBoundaries = \
            self.viewer.viewConstraints = self.viewer.viewSolutions = self.viewer.viewResults = False
        self.refreshMeshTree()
        self.viewer.update()
        
    def btnViewSolutionAction(self):
        self.updateDisplayList(False,True,False)
        self.ensureModelMeshForSolutionView()
        self.viewer.makeCurrent()
        self.viewer.rebuildSolutionOverlaysIfNeeded()
        self.statusBar().showMessage('  SOLUTIONS  ')
        self.viewer.viewSolutions = True
        self.viewer.viewGeometry = self.viewer.viewMesh = self.viewer.viewBoundaries = \
            self.viewer.viewConstraints = self.viewer.viewLoads = self.viewer.viewResults = False
        self.refreshMeshTree()
        self.viewer.update()
        
    def btnViewResultAction(self):
        if not self.ensureCurrentResultsSelection():
            print('\n\tNo results loaded. Open a *.out file first, or pick Current Result...')
            return
        self.updateDisplayList(False,False,True)
        self.statusBar().showMessage('  RESULTS  ')
        self.viewer.viewResults = True
        self.viewer.viewGeometry = self.viewer.viewMesh = self.viewer.viewBoundaries = \
            self.viewer.viewConstraints = self.viewer.viewLoads = self.viewer.viewSolutions = False
        self.refreshMeshTree()
        self.viewer.update()
        








# classes for terminal widget

class StdoutBridge(QtCore.QObject):
    '''
Qt signal bridge so stdout text can update the GUI safely.
'''
    textWritten = QtCore.pyqtSignal(str)


class StdoutTee(object):
    '''
Forward writes to the real terminal and emit them for a GUI log panel.
'''
    def __init__(self, original, bridge):
        self.original = original
        self.bridge = bridge

    def write(self, text):
        try:
            self.original.write(text)
            self.original.flush()
        except Exception:
            pass
        try:
            self.bridge.textWritten.emit(str(text))
        except Exception:
            pass

    def flush(self):
        try:
            self.original.flush()
        except Exception:
            pass

    def isatty(self):
        return getattr(self.original, 'isatty', lambda: False)()










if __name__ == '__main__':

    app = QtWidgets.QApplication(['viewFEM - Finite Element Viewer'])
    window = UserInterface()
    window.show()
    app.exec_()


