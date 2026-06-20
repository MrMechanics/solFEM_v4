#
#
#   interfacer.py
#  -----------------
#   This is the interface module. It uses pyqt5
#   to create a graphical user interface for the
#   user to interact with the finite element model
#
#

import os
import sys
import re
import io
import contextlib
import time

sys.path.insert(1, '../Objects')

from viewer import *
from modeler import *
from model_io import save_model_to_mod, load_model_from_mod
from sol_export import export_model_to_sol, SolExportError, default_fe_solution_results
from sol_sets import ALL_ELEMENTS_SET_NAME, ALL_NODES_SET_NAME
from fe_solver import (
    run_fe_solver, FESolverError, sol_file_needs_processor_prompt)
from parts import import_step_file_as_parts
from results import (
    load_out_into_model,
    import_out_payload,
    parse_mode_index,
    mode_subresult_name,
    eigenmode_cache_key,
    STATIC_DISPLAY_FIELDS,
    static_field_index,
    STRESS_SUBRESULTS,
    _normalize_displacement_subresult,
)
from mesher import *
from helper import *
from selector import *
from converter import *
from mesh_progress_dialog import GmshProgressDialog, make_gmsh_progress_callback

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


class Interface(QtWidgets.QMainWindow):
    '''
The main user interface (GUI). This holds all
toolbars and menus. The FE-viewer (Viewer object)
is an OpenGL widget running inside this framework.
'''
    _stdout_line = QtCore.pyqtSignal(str)

    def __init__(self):
        QtWidgets.QMainWindow.__init__(self)

        self.setWindowIcon(QtGui.QIcon('../Icons/icon_view_result.png'))
        self.setWindowTitle('Finite Element Viewer')
        self.statusBar().showMessage('  ready  ')

        self.model = FEmodel(self)
        self.viewer = Viewer(self)

        exit = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_exit.png'),'Exit', self)
        exit.setShortcut('Ctrl+Q')
        exit.setStatusTip('Exit application')
        exit.triggered.connect(self.close)
        
        newsession = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_file.png'),'New Model', self)
        newsession.setStatusTip('Start a new empty model')
        newsession.triggered.connect(self.newModel)

        clearmodel = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_file.png'),'Clear Model', self)
        clearmodel.setStatusTip('Remove all parts, assembly, and analysis data from the current model')
        clearmodel.triggered.connect(self.clearModel)

        openfile = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_open.png'),'Open', self)
        openfile.setStatusTip('Open *.mod model file')
        openfile.triggered.connect(self.openFile)

        openresults = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_results.png'),'Open Results', self)
        openresults.setStatusTip('Open solver results (*.out)')
        openresults.triggered.connect(self.openResultsFile)

        importfrom = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_import.png'),'Import', self)
        importfrom.setStatusTip('Import mesh from file')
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

        selectpoint = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_node.png'),'Select Point', self)
        selectpoint.setStatusTip('Click to select geometry vertices')
        selectpoint.triggered.connect(self.selectPoint)

        selectlines = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_lines.png'),'Select Line', self)
        selectlines.setStatusTip('Click or drag to select lines')
        selectlines.triggered.connect(self.selectLines)

        selectfaces = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_faces.png'),'Select Face', self)
        selectfaces.setStatusTip('Click or drag to select faces')
        selectfaces.triggered.connect(self.selectFaces)

        selectpartpick = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_assembly.png'),'Select Part', self)
        selectpartpick.setStatusTip('Click to select a part instance in the assembly')
        selectpartpick.triggered.connect(self.selectPickPart)

        selectnodes = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_nodes.png'),'Select Node', self)
        selectnodes.setStatusTip('Click or drag to select mesh nodes')
        selectnodes.triggered.connect(self.selectNodes)

        selectelements = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_select_elements.png'),'Select Element', self)
        selectelements.setStatusTip('Click or drag to select mesh elements')
        selectelements.triggered.connect(self.selectElements)

        seedlines = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_seed_lines.png'),'Seed Lines', self)
        seedlines.setStatusTip('Seed lines')
        seedlines.triggered.connect(self.seedLines)

        seedpart = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_seed_geometry.png'),'Seed Part', self)
        seedpart.setStatusTip('Seed geometry')
        seedpart.triggered.connect(self.seedPart)

        meshfaces = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_mesh_face.png'),'Mesh Faces', self)
        meshfaces.setStatusTip('Mesh faces')
        meshfaces.triggered.connect(self.meshFaces)

        meshpart = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_mesh_geometry.png'),'Mesh Part', self)
        meshpart.setStatusTip('Mesh part')
        meshpart.triggered.connect(self.meshPart)

        asm_set_active = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_geometry.png'),'Set active instance', self)
        asm_set_active.setStatusTip('Choose which instance is active (for move/duplicate/remove)')
        asm_set_active.triggered.connect(self.assemblySetActiveInstance)
        asm_translate = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_move_elements.png'),'Translate instance', self)
        asm_translate.setStatusTip('Move the active instance by dx, dy, dz')
        asm_translate.triggered.connect(self.assemblyTranslateActiveInstance)
        asm_rotate = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_rotate_elements.png'),'Rotate instance', self)
        asm_rotate.setStatusTip('Rotate the active instance about a world X, Y, or Z axis')
        asm_rotate.triggered.connect(self.assemblyRotateActiveInstance)
        asm_duplicate = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_copy.png'),'Duplicate instance', self)
        asm_duplicate.setStatusTip('Add another instance of the same part with offset')
        asm_duplicate.triggered.connect(self.assemblyDuplicateActiveInstance)
        asm_remove = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_delete.png'),'Remove instance', self)
        asm_remove.setStatusTip('Remove the active instance from the scene (part definition is kept)')
        asm_remove.triggered.connect(self.assemblyRemoveActiveInstance)

        asm_mate = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_link.png'),
                                      'Mate Plane Faces', self)
        asm_mate.setStatusTip('Mate two planar faces (Shift+click)')
        asm_mate.triggered.connect(self._assembly_mate_planar_faces)
        asm_dist = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_distance.png'),
                                      'Distance Between Parallel Faces', self)
        asm_dist.setStatusTip('Face distance between parallel planar faces')
        asm_dist.triggered.connect(self._assembly_face_distance_planar_faces)
        asm_conc = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_animation_speed.png'),
                                      'Concentric Cylindrical Faces', self)
        asm_conc.setStatusTip('Concentric cylindrical faces')
        asm_conc.triggered.connect(self._assembly_concentric_faces)
        asm_par = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_file.png'),
                                    'Parallel Planar Faces', self)
        asm_par.setStatusTip('Parallel planar faces')
        asm_par.triggered.connect(self._assembly_parallel_planar_faces)
        asm_solve = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_settings.png'),
                                      'Re-solve Assembly Constraints', self)
        asm_solve.setStatusTip(
            'Joint re-solve all assembly mates (grounded instance stays fixed)')
        asm_solve.triggered.connect(self._assembly_solve_all_constraints)

        showseeds = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_seed_lines.png'),
                                      'Show Seeds', self)
        showseeds.setStatusTip('Toggle display of line seeds on geometry')
        showseeds.triggered.connect(self.showSeedsView)

        delete = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_delete.png'),'Delete', self)
        delete.setStatusTip('Delete sets, mesh, material, solutions, boundaries, loads...')
        delete.triggered.connect(self.deleteItem)

        resetview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_reset_view.png'),'Reset View', self)
        resetview.setShortcut('R')
        resetview.setStatusTip('Fit view to model')
        resetview.triggered.connect(self.resetViewFit)

        centerview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_center_view.png'),'Center View', self)
        centerview.setShortcut('C')
        centerview.setStatusTip('Fit and center view on model')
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

        nodesview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_nodes.png'),'Show Nodes', self)
        nodesview.setShortcut('N')
        nodesview.setStatusTip('Toggle view of nodes on/off')
        nodesview.triggered.connect(self.nodesView)

        hide = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_hide_elements.png'),'Hide Elements', self)
        hide.setStatusTip('Hide selected elements')
        hide.triggered.connect(self.hideElements)

        show = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_show_elements.png'),'Show All Elements', self)
        show.setStatusTip('Show all elements in mesh')
        show.triggered.connect(self.showElements)

        wireframe = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_wireframe.png'),'Wireframe', self)
        wireframe.setShortcut('W')
        wireframe.setStatusTip('Change view to wireframe mode')
        wireframe.triggered.connect(self.wireframeView)

        meshwireframe = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_wireframe.png'),
                                         'Mesh wireframe mode', self)
        meshwireframe.setShortcut('Shift+W')
        meshwireframe.setStatusTip(
            'Cycle volume mesh wireframe: skin (boundary) / surface (face mesh) / full (all tets)')
        meshwireframe.triggered.connect(self.cycleMeshWireframeMode)

        shaded = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_shaded.png'),'Shaded', self)
        shaded.setShortcut('S')
        shaded.setStatusTip('Change view to shaded mode')
        shaded.triggered.connect(self.shadedView)

        origin = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_origin_triad.png'),'Origin', self)
        origin.setShortcut('O')
        origin.setStatusTip('Show origin coordinate system')
        origin.triggered.connect(self.showOrigin)
        
        meshtree = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_empty.png'),'Mesh Tree', self)
        meshtree.setShortcut('H')
        meshtree.setStatusTip('Toggle Mesh Tree On/Off')
        meshtree.triggered.connect(self.showMeshTree)

        assemblyview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_assembly.png'),'View Assembly...', self)
        assemblyview.setStatusTip('View assembly')
        assemblyview.triggered.connect(self.viewAssembly)

        partview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_geometry.png'),'Current Part...', self)
        partview.setStatusTip('Select what part to view')
        partview.triggered.connect(self.selectPart)

        solutionview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_solution.png'),'Current Solution...', self)
        solutionview.setStatusTip('Select what solution to view')
        solutionview.triggered.connect(self.selectSolution)

        resultview = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_current_results.png'),'Current Result...', self)
        resultview.setStatusTip(
            'Open result field selector (displacement, stress, or mode)')
        resultview.triggered.connect(self.selectResult)

        highlightnode = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_highlight_node.png'),'Highlight Node', self)
        highlightnode.setStatusTip('Highlight node')
        highlightnode.triggered.connect(self.highlightNode)

        highlightelement = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_highlight_element.png'),'Highlight Element', self)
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

        element = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_new_elements.png'),'Create Elements', self)
        element.setStatusTip('Create new elements')
        element.triggered.connect(self.createElements)

        extrude = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_extrude_elements.png'),'Extrude Elements', self)
        extrude.setStatusTip('Create new elements by extruding from selected elements')
        extrude.triggered.connect(self.extrudeElements)

        convert = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_convert_elements.png'),'Convert Elements', self)
        convert.setStatusTip('Convert elements from one type to another')
        convert.triggered.connect(self.convertElements)

        insert = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_insert_elements.png'),'Insert Element', self)
        insert.setShortcut('I')
        insert.setStatusTip('Insert elements between selected nodes')
        insert.triggered.connect(self.insertElements)

        splitbeams = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_split_beam.png'),'Split Beams', self)
        splitbeams.setStatusTip('Split beam elements into smaller elements')
        splitbeams.triggered.connect(self.splitBeams)

        beamorient = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_beam_orient.png'),'Beam Orientation', self)
        beamorient.setStatusTip('Set orientation on beam elements')
        beamorient.triggered.connect(self.beamOrientation)

        newmesh = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_create_mesh.png'),'Create Mesh', self)
        newmesh.setStatusTip('Create a new mesh from scratch')
        newmesh.triggered.connect(self.createNewMesh)

        resizeelements = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_resize_elements.png'),'Resize Elements', self)
        resizeelements.setStatusTip('Resize selected elements')
        resizeelements.triggered.connect(self.resizeElements)

        getinfo = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_get_info.png'),'Node/Element Info', self)
        getinfo.setStatusTip(
            'Print selected nodes/elements, or mesh nodes on selected face(s), to the terminal')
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

        distance = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_distance.png'),'Measure', self)
        distance.setStatusTip(
            'Print measurements for the current selection (nodes, elements, lines, '
            'faces, points, part) to the terminal')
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

        elementset = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_create_elementset.png'),'Create Elementset', self)
        elementset.setStatusTip('Create an elementset')
        elementset.triggered.connect(self.createElementset)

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

        currentsolution = QtWidgets.QAction(
            QtGui.QIcon('../Icons/icon_current_solution.png'),
            'Current Solution',
            self)
        currentsolution.setStatusTip('Select active FE solution')
        currentsolution.triggered.connect(self.selectActiveFESolution)

        eigenmodes = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_eigenmodes.png'),'Eigenmodes', self)
        eigenmodes.setStatusTip('Eigenmodes solver')
        eigenmodes.triggered.connect(self.solveEigenmodes)

        modal = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_modal_dynamic.png'),'Modal Dynamic', self)
        modal.setStatusTip('Modal Dynamic solver')
        modal.triggered.connect(self.solveModalDynamic)

        plastic = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_static_plastic.png'),'Static Plastic', self)
        plastic.setStatusTip('Static Plastic solver')
        plastic.triggered.connect(self.solveStaticPlastic)

        heattransfer = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_heat_transfer.png'),'Heat Transfer', self)
        heattransfer.setStatusTip('Heat Transfer solver')
        heattransfer.triggered.connect(self.solveHeatTransfer)

        touchlock = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_touch_lock.png'),'TouchLock', self)
        touchlock.setStatusTip(
            'TouchLock: Shift+select two meshed faces on different instances, '
            'then apply (use Assembly tree → Hide for selection to reach covered faces)')
        touchlock.triggered.connect(self.applyTouchLockConstraint)

        spiderlock = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_spider.png'),'Spider', self)
        spiderlock.setStatusTip('Create a spider between one node and a set of nodes')
        spiderlock.triggered.connect(self.createSpider)
        
        uniformload = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_uniform_load.png'),'Uniform Load', self)
        uniformload.setStatusTip('Apply uniform load to nodeset')
        uniformload.triggered.connect(self.applyUniformLoad)

        concentratedload = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_concentrated_load.png'),'Concentrated Load', self)
        concentratedload.setStatusTip('Apply concentrated load to nodeset')
        concentratedload.triggered.connect(self.applyConcentratedLoad)

        pressureload = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_uniform_load.png'),'Pressure', self)
        pressureload.setStatusTip('Apply pressure load to faces or nodeset')
        pressureload.triggered.connect(self.applyPressureLoad)
        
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

        geom_fixed_face = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_boundary.png'),
                                            'Fix selected faces (geometry)', self)
        geom_fixed_face.setStatusTip(
            'Store fixed BC on selected faces by geometry id; nodeset rebuilt on each mesh')
        geom_fixed_face.triggered.connect(self.applyGeometryFixedOnSelectedFaces)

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

        stresslimits = QtWidgets.QAction(
            QtGui.QIcon('../Icons/icon_scale_diagram.png'),
            'Stress Legend Limits',
            self)
        stresslimits.setStatusTip(
            'Set manual min/max limits for stress legend and contour colors')
        stresslimits.triggered.connect(self.setStressLegendLimits)

        animationspeed = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_animation_speed.png'),'Speed', self)
        animationspeed.setStatusTip('Set the frame to frame speed for animations')
        animationspeed.triggered.connect(self.setAnimationSpeed)

        animationonoff = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_start_pause.png'),'Play/Pause', self)
        # Space: play/pause (P is used for point-pick debug tube toggle on the viewer.)
        animationonoff.setShortcut(QtGui.QKeySequence(QtCore.Qt.Key_Space))
        animationonoff.setStatusTip('Turn animation on or off (Space)')
        animationonoff.triggered.connect(self.setAnimationOnOff)

        previousmode = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_previous.png'),'Previous', self)
        previousmode.setStatusTip('Previous solution in results file')
        previousmode.triggered.connect(self.previousSolution)

        nextmode = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_next.png'),'Next', self)
        nextmode.setStatusTip('Next solution in results file')
        nextmode.triggered.connect(self.nextSolution)

        self._results_field_combo = QtWidgets.QComboBox(self)
        self._results_field_combo.setMinimumWidth(220)
        self._results_field_combo.setToolTip(
            'Eigenmode, or static displacement / stress component')
        self._results_field_combo.setEnabled(False)
        self._results_field_combo.currentIndexChanged.connect(
            self._on_results_field_combo_changed)
        self._results_field_combo_action = None

        self._results_solution_combo = QtWidgets.QComboBox(self)
        self._results_solution_combo.setMinimumWidth(160)
        self._results_solution_combo.setToolTip(
            'Analysis solution in the open *.out file (Static, Eigenmodes, …)')
        self._results_solution_combo.setEnabled(False)
        self._results_solution_combo.currentIndexChanged.connect(
            self._on_results_solution_combo_changed)
        self._results_solution_combo_action = None

        self._results_modal_plot_btn = QtWidgets.QToolButton(self)
        self._results_modal_plot_btn.setText('Plot')
        self._results_modal_plot_btn.setToolTip(
            'Plot modal-dynamics time history (matplotlib)')
        self._results_modal_plot_btn.clicked.connect(self._plot_modal_results)
        self._results_modal_plot_btn_action = None

        ic_hl_ns = QtGui.QIcon('../Icons/icon_highlight_nodeset.png')
        ic_hl_es = QtGui.QIcon('../Icons/icon_highlight_elementset.png')
        self._results_nodeset_highlight_btn = QtWidgets.QToolButton(self)
        self._results_nodeset_highlight_btn.setIcon(ic_hl_ns)
        self._results_nodeset_highlight_btn.setText('Highlight Nodeset')
        self._results_nodeset_highlight_btn.setToolButtonStyle(
            QtCore.Qt.ToolButtonTextBesideIcon)
        self._results_nodeset_highlight_btn.setPopupMode(
            QtWidgets.QToolButton.InstantPopup)
        self._results_nodeset_highlight_btn.setToolTip(
            'Highlight a nodeset from the results file (.out / .sol)')
        self._results_nodeset_highlight_menu = QtWidgets.QMenu(self)
        self._results_nodeset_highlight_btn.setMenu(
            self._results_nodeset_highlight_menu)
        self._results_nodeset_highlight_menu.aboutToShow.connect(
            self._populate_results_nodeset_highlight_menu)

        self._results_elementset_highlight_btn = QtWidgets.QToolButton(self)
        self._results_elementset_highlight_btn.setIcon(ic_hl_es)
        self._results_elementset_highlight_btn.setText('Highlight Elementset')
        self._results_elementset_highlight_btn.setToolButtonStyle(
            QtCore.Qt.ToolButtonTextBesideIcon)
        self._results_elementset_highlight_btn.setPopupMode(
            QtWidgets.QToolButton.InstantPopup)
        self._results_elementset_highlight_btn.setToolTip(
            'Highlight an elementset from the results file (.out / .sol)')
        self._results_elementset_highlight_menu = QtWidgets.QMenu(self)
        self._results_elementset_highlight_btn.setMenu(
            self._results_elementset_highlight_menu)
        self._results_elementset_highlight_menu.aboutToShow.connect(
            self._populate_results_elementset_highlight_menu)

        self._results_nodeset_highlight_tb_action = None
        self._results_elementset_highlight_tb_action = None

        eigenref = QtWidgets.QAction(
            QtGui.QIcon('../Icons/icon_wireframe.png'),
            'Undeformed reference',
            self,
        )
        eigenref.setCheckable(True)
        eigenref.setChecked(False)
        eigenref.setStatusTip(
            'Show undeformed mesh wireframe behind deformed results')
        eigenref.triggered.connect(self.toggleEigenUndeformedReference)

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

        _toolbar_names = '''partview solutionview resultview resetview centerview shaded wireframe
            highlightnode highlightelement seedlines seedpart meshfaces meshpart showseeds
            asm_set_active asm_translate asm_rotate asm_duplicate asm_remove
            asm_mate asm_dist asm_conc asm_par asm_solve
            selectpoint selectlines selectfaces selectpartpick selectnodes selectelements origin nodesview delete getinfo distance
            highlightnodeset highlightelementset
            newmesh element extrude insert convert resizeelements rotate
            nodeset elementset material beamsection section applySection
            node fusenodes copynodes movenodes copy mirrorcopy move hide show
            pointmass beamorient splitbeams renumberNodes renumberElements
            currentsolution static eigenmodes modal plastic heattransfer newsolfile runsolver
            touchlock spiderlock displacement uniformload concentratedload pressureload distributedload
            torqueload gravityload dynamicload
            scalefactor scalediagram average stresslimits animationonoff animationspeed eigenref previousmode nextmode
            meshtree'''.split()
        self._ta = {n: locals()[n] for n in _toolbar_names}

        menubar = self.menuBar()
        fileMenu = menubar.addMenu('&File')
        fileMenu.addAction(newsession)
        fileMenu.addAction(clearmodel)
        fileMenu.addAction(importfrom)
        fileMenu.addAction(export)
        fileMenu.addAction(openfile)
        fileMenu.addAction(openresults)
        fileMenu.addAction(savefile)
        fileMenu.addAction(quicksave)
        fileMenu.addAction(exit)
        editMenu = menubar.addMenu('&Edit')
        selectMenu = editMenu.addMenu('&Select')
        selectMenu.addAction(selectpoint)
        selectMenu.addAction(selectlines)
        selectMenu.addAction(selectfaces)
        selectMenu.addAction(selectpartpick)
        selectMenu.addAction(selectnodes)
        selectMenu.addAction(selectelements)
        editMenu.addAction(delete)
        viewMenu = menubar.addMenu('&View')
        viewMenu.addAction(resetview)
        viewMenu.addAction(centerview)
        viewMenu.addAction(wireframe)
        viewMenu.addAction(meshwireframe)
        viewMenu.addAction(shaded)
        viewMenu.addAction(nodesview)
        viewMenu.addAction(origin)
        highlightMenu = viewMenu.addMenu('&Highlight')
        highlightMenu.addAction(highlightnode)
        highlightMenu.addAction(highlightelement)
        highlightMenu.addAction(highlightnodeset)
        highlightMenu.addAction(highlightelementset)
        presetViewMenu = viewMenu.addMenu('&Views')
        presetViewMenu.addAction(viewleft)
        presetViewMenu.addAction(viewfront)
        presetViewMenu.addAction(viewright)
        presetViewMenu.addAction(viewback)
        presetViewMenu.addAction(viewover)
        presetViewMenu.addAction(viewunder)
        presetViewMenu.addAction(viewangled)
        geometryMenu = menubar.addMenu('&Geometry')
        geometryMenu.addAction(asm_set_active)
        geometryMenu.addAction(asm_translate)
        geometryMenu.addAction(asm_rotate)
        geometryMenu.addAction(asm_duplicate)
        geometryMenu.addAction(asm_remove)
        geometryMenu.addSeparator()
        geometryMenu.addAction(distance)
        meshMenu = menubar.addMenu('&Mesh')
        meshMenu.addAction(seedlines)
        meshMenu.addAction(seedpart)
        meshMenu.addAction(meshfaces)
        meshMenu.addAction(meshpart)
        meshMenu.addSeparator()
        meshMenu.addAction(newmesh)
        meshMenu.addAction(getinfo)
        nodeMenu = meshMenu.addMenu('&Nodes')
        nodeMenu.addAction(node)
        nodeMenu.addAction(copynodes)
        nodeMenu.addAction(movenodes)
        nodeMenu.addAction(fusenodes)
        nodeMenu.addAction(distance)
        nodeMenu.addAction(nodeset)
        nodeMenu.addAction(renumberNodes)
        elementMenu = meshMenu.addMenu('&Elements')
        elementMenu.addAction(element)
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
        elementMenu.addAction(renumberElements)
        materialMenu = meshMenu.addMenu('&Materials')
        materialMenu.addAction(material)
        sectionMenu = meshMenu.addMenu('&Sections')
        sectionMenu.addAction(section)
        sectionMenu.addAction(applySection)
        sectionMenu.addAction(beamsection)
        solverMenu = menubar.addMenu('&Solution')
        solverMenu.addAction(solutionview)
        solverMenu.addAction(currentsolution)
        solutionMenu = solverMenu.addMenu('&Solutions')
        solutionMenu.addAction(static)
        solutionMenu.addAction(eigenmodes)
        solutionMenu.addAction(modal)
        solutionMenu.addAction(plastic)
        solutionMenu.addAction(heattransfer)
        constraintsMenu = solverMenu.addMenu('&Constraints')
        constraintsMenu.addAction(touchlock)
        constraintsMenu.addAction(spiderlock)
        boundMenu = solverMenu.addMenu('&Boundaries')
        boundMenu.addAction(displacement)
        boundMenu.addAction(geom_fixed_face)
        loadsMenu = solverMenu.addMenu('&Loads')
        loadsMenu.addAction(uniformload)
        loadsMenu.addAction(concentratedload)
        loadsMenu.addAction(pressureload)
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
        resultMenu.addAction(stresslimits)
        aniMenu = resultMenu.addMenu('&Animation')
        aniMenu.addAction(animationonoff)
        aniMenu.addAction(previousmode)
        aniMenu.addAction(nextmode)
        aniMenu.addAction(animationspeed)
        aniMenu.addAction(eigenref)

        main_toolbar1 = QtWidgets.QToolBar('Main Toolbar Upper')
        main_toolbar1.setIconSize(QtCore.QSize(24,24))
        main_toolbar1.setMovable(False)
        self.main_toolbar1 = main_toolbar1

        main_toolbar2 = QtWidgets.QToolBar('Main Toolbar Middle')
        main_toolbar2.setIconSize(QtCore.QSize(24,24))
        main_toolbar2.setMovable(False)
        self.main_toolbar2 = main_toolbar2

        main_toolbar3 = QtWidgets.QToolBar('Main Toolbar Lower')
        main_toolbar3.setIconSize(QtCore.QSize(24,24))
        main_toolbar3.setMovable(False)
        self.main_toolbar3 = main_toolbar3

        main_toolbar4 = QtWidgets.QToolBar('Main Toolbar Mesh Lower')
        main_toolbar4.setIconSize(QtCore.QSize(24,24))
        main_toolbar4.setMovable(False)
        self.main_toolbar4 = main_toolbar4

        btnViewAssembly = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_assembly.png'),'Switch view between Assembly and Part', self)
        btnViewAssembly.triggered.connect(self.btnViewAssemblyAction)
        btnViewAssembly.setStatusTip('Switch view between Assembly and Part')
        btnViewGeometry = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_geometry.png'),'Change view to Geometry', self)
        btnViewGeometry.triggered.connect(self.btnViewGeometryAction)
        btnViewGeometry.setStatusTip('Change view to Geometry')
        btnViewMesh = QtWidgets.QAction(QtGui.QIcon('../Icons/icon_view_mesh.png'),'Change view to Mesh', self)
        btnViewMesh.triggered.connect(self.btnViewMeshAction)
        btnViewMesh.setStatusTip('Change view to Mesh')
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
        view_toolbar.addAction(btnViewAssembly)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewGeometry)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewMesh)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewSolution)
        view_toolbar.addSeparator()
        view_toolbar.addAction(btnViewResult)
        view_toolbar.addSeparator()

        self.addToolBar(QtCore.Qt.LeftToolBarArea, view_toolbar)

        parentWidget = QtWidgets.QWidget()
        self._viewer_tool_row1 = QtWidgets.QToolBar()
        self._viewer_tool_row1.addWidget(main_toolbar1)
        self._viewer_tool_row2 = QtWidgets.QToolBar()
        self._viewer_tool_row2.addWidget(main_toolbar2)
        self._viewer_tool_row3 = QtWidgets.QToolBar()
        self._viewer_tool_row3.addWidget(main_toolbar3)
        self._viewer_tool_row4 = QtWidgets.QToolBar()
        self._viewer_tool_row4.addWidget(main_toolbar4)

        vbox = QtWidgets.QVBoxLayout()
        vbox.setContentsMargins(0,5,5,5)
        vbox.setSpacing(0)

        vbox.addWidget(self._viewer_tool_row1)
        vbox.addWidget(self._viewer_tool_row2)
        vbox.addWidget(self._viewer_tool_row3)
        vbox.addWidget(self._viewer_tool_row4)

        self.viewer.setSizePolicy( QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding )
        vbox.addWidget(self.viewer)

        self._terminal_log_view = QtWidgets.QPlainTextEdit()
        self._terminal_log_view.setReadOnly(True)
        self._terminal_log_view.setMaximumBlockCount(8)
        self._terminal_log_view.setFixedHeight(118)
        self._terminal_log_view.setPlaceholderText('Terminal output (last 8 lines)')
        _log_font = QtGui.QFont('Consolas')
        if not _log_font.exactMatch():
            _log_font = QtGui.QFont('Courier New')
        _log_font.setPointSize(9)
        self._terminal_log_view.setFont(_log_font)
        self._terminal_log_view.setLineWrapMode(QtWidgets.QPlainTextEdit.WidgetWidth)
        self._terminal_log_view.setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        vbox.addWidget(self._terminal_log_view)

        parentWidget.setLayout(vbox)
        self.setCentralWidget(parentWidget)

        self._setup_model_browser_dock()

        self._stdout_line.connect(self._append_terminal_log_line)
        from terminal_log import install_stdout_tee
        install_stdout_tee(self._stdout_line.emit)

        self.centerWindow()
        self.resize(1200,800)
        self.set_app_mode('geometry')
        self.viewAngled()
        self.refreshModelTrees()

    def _resource_icon(self, filename, standard_pixmap=None):
        path = os.path.normpath(os.path.join(
            os.path.dirname(os.path.abspath(__file__)), '..', 'Icons', filename))
        if os.path.isfile(path):
            return QtGui.QIcon(path)
        if standard_pixmap is not None:
            return self.style().standardIcon(standard_pixmap)
        return QtGui.QIcon()

    def _make_small_tool_button(self, icon, tooltip, handler):
        btn = QtWidgets.QToolButton(self)
        btn.setIcon(icon)
        btn.setIconSize(QtCore.QSize(20, 20))
        btn.setToolTip(tooltip)
        btn.setFixedSize(28, 28)
        btn.setAutoRaise(True)
        btn.setFocusPolicy(QtCore.Qt.NoFocus)
        btn.clicked.connect(handler)
        return btn

    def _setup_model_browser_dock(self):
        self._model_browser_dock = QtWidgets.QDockWidget(self.model.name, self)
        self._model_browser_dock.setObjectName('modelBrowserDock')
        self._model_browser_dock.setAllowedAreas(
            QtCore.Qt.LeftDockWidgetArea | QtCore.Qt.RightDockWidgetArea)

        container = QtWidgets.QWidget()
        outer = QtWidgets.QVBoxLayout(container)
        outer.setContentsMargins(4, 4, 4, 4)
        outer.setSpacing(6)

        name_row = QtWidgets.QHBoxLayout()
        name_row.addWidget(QtWidgets.QLabel('Model:'))
        self._model_name_edit = QtWidgets.QLineEdit(self.model.name)
        self._model_name_edit.setPlaceholderText('Model name')
        self._model_name_edit.editingFinished.connect(self._on_model_name_changed)
        name_row.addWidget(self._model_name_edit, 1)
        outer.addLayout(name_row)

        self._browser_stack = QtWidgets.QStackedWidget()

        geo_page = QtWidgets.QWidget()
        geo_layout = QtWidgets.QVBoxLayout(geo_page)
        geo_layout.setContentsMargins(0, 0, 0, 0)
        geo_layout.setSpacing(4)

        ic_import = self._resource_icon(
            'icon_import.png', QtWidgets.QStyle.SP_DialogOpenButton)
        self._browser_import_btn = self._make_small_tool_button(
            ic_import,
            'Import a file as a new part',
            self._browser_import_part)
        import_row = QtWidgets.QHBoxLayout()
        import_row.addWidget(self._browser_import_btn)
        import_row.addStretch(1)
        geo_layout.addLayout(import_row)

        ic_add = self._resource_icon(
            'icon_add.png', QtWidgets.QStyle.SP_FileDialogNewFolder)
        ic_rem = self._resource_icon(
            'icon_close.png', QtWidgets.QStyle.SP_TrashIcon)
        self._asm_btn_add = self._make_small_tool_button(
            ic_add, 'Place the selected part into the assembly',
            self._browser_add_instance)
        self._asm_btn_remove = self._make_small_tool_button(
            ic_rem, 'Remove selected instance from the assembly',
            self._browser_remove_instance)
        asm_row1 = QtWidgets.QHBoxLayout()
        asm_row1.addWidget(self._asm_btn_add)
        asm_row1.addWidget(self._asm_btn_remove)
        asm_row1.addStretch(1)
        self._assembly_toolbar = QtWidgets.QWidget()
        asm_wrap = QtWidgets.QVBoxLayout(self._assembly_toolbar)
        asm_wrap.setContentsMargins(0, 0, 0, 0)
        asm_wrap.addLayout(asm_row1)
        geo_layout.addWidget(self._assembly_toolbar)

        self._model_tree = QtWidgets.QTreeWidget()
        self._model_tree.setHeaderLabels(['Name', 'Detail'])
        self._model_tree.setAlternatingRowColors(True)
        self._model_tree.setSizePolicy(
            QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self._model_tree.itemSelectionChanged.connect(self._on_model_tree_selection)
        self._model_tree.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
        self._model_tree.customContextMenuRequested.connect(
            self._on_model_tree_context_menu)
        geo_layout.addWidget(self._model_tree, 1)

        sol_page = QtWidgets.QWidget()
        sol_layout = QtWidgets.QVBoxLayout(sol_page)
        sol_layout.setContentsMargins(0, 0, 0, 0)
        sol_layout.setSpacing(4)
        ic_sol_add = self._resource_icon(
            'icon_add.png', QtWidgets.QStyle.SP_FileDialogNewFolder)
        ic_sol_rem = self._resource_icon(
            'icon_close.png', QtWidgets.QStyle.SP_TrashIcon)
        self._btn_add_solution = self._make_small_tool_button(
            ic_sol_add, 'Add analysis solution', self._browser_add_solution)
        self._btn_remove_solution = self._make_small_tool_button(
            ic_sol_rem, 'Remove selected solution', self._browser_remove_solution)
        sol_btn_row = QtWidgets.QHBoxLayout()
        sol_btn_row.addWidget(self._btn_add_solution)
        sol_btn_row.addWidget(self._btn_remove_solution)
        sol_btn_row.addStretch(1)
        self._sol_btn_row_widget = QtWidgets.QWidget()
        self._sol_btn_row_widget.setLayout(sol_btn_row)
        sol_layout.addWidget(self._sol_btn_row_widget)
        self._solutions_tree = QtWidgets.QTreeWidget()
        self._solutions_tree.setHeaderLabels(['Solution', 'Type'])
        self._solutions_tree.setAlternatingRowColors(True)
        self._solutions_tree.setSizePolicy(
            QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self._solutions_tree.itemSelectionChanged.connect(
            self._on_browser_tree_selection)
        self._solutions_tree.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
        self._solutions_tree.customContextMenuRequested.connect(
            self._on_solutions_tree_context_menu)
        sol_layout.addWidget(self._solutions_tree, 1)

        self._browser_stack.addWidget(geo_page)
        self._browser_stack.addWidget(sol_page)
        outer.addWidget(self._browser_stack, 1)

        self._model_browser_dock.setWidget(container)
        self._model_browser_dock.setMinimumWidth(280)
        self.addDockWidget(QtCore.Qt.LeftDockWidgetArea, self._model_browser_dock)
        self._parts_tree = None
        self._assembly_tree = None

    def _update_window_title(self):
        name = getattr(self.model, 'name', 'New Model') or 'New Model'
        path = getattr(self.model, 'file_path', None)
        mod = '*' if getattr(self.model, 'modified', False) else ''
        if path:
            self.setWindowTitle('%s%s — %s' % (name, mod, os.path.basename(path)))
        else:
            self.setWindowTitle('%s%s — Finite Element Viewer' % (name, mod))
        if getattr(self, '_model_browser_dock', None):
            self._model_browser_dock.setWindowTitle(name)
        if getattr(self, '_model_name_edit', None):
            if self._model_name_edit.text() != name:
                self._model_name_edit.setText(name)

    def _on_model_name_changed(self):
        text = self._model_name_edit.text().strip() or 'New Model'
        if text != self.model.name:
            self.model.name = text
            self.model.mark_modified()

    def _tree_section(self, title):
        item = QtWidgets.QTreeWidgetItem([title, ''])
        item.setFlags(item.flags() & ~QtCore.Qt.ItemIsSelectable)
        item.setExpanded(True)
        item.setData(0, QtCore.Qt.UserRole, ('section', title))
        return item

    def refreshModelTrees(self):
        if not getattr(self, '_model_tree', None):
            return
        self._update_window_title()
        mode = getattr(self, 'app_mode', 'geometry')
        if mode in ('geometry', 'mesh'):
            self._browser_stack.setCurrentIndex(0)
            self._assembly_toolbar.setVisible(True)
            self._browser_import_btn.setVisible(True)
            if getattr(self, '_sol_btn_row_widget', None):
                self._sol_btn_row_widget.setVisible(True)
            self._fill_geometry_mesh_tree()
        else:
            self._browser_stack.setCurrentIndex(1)
            self._assembly_toolbar.setVisible(False)
            self._browser_import_btn.setVisible(False)
            show_sol_btns = (mode == 'solutions')
            if getattr(self, '_sol_btn_row_widget', None):
                self._sol_btn_row_widget.setVisible(show_sol_btns)
            if mode == 'results':
                self._fill_results_tree()
            else:
                self._fill_solutions_tree()

    def _tree_section_expanded_state(self, tree):
        state = {}
        if tree is None:
            return state
        for i in range(tree.topLevelItemCount()):
            sec = tree.topLevelItem(i)
            data = sec.data(0, QtCore.Qt.UserRole)
            if isinstance(data, tuple) and data[0] == 'section':
                state[data[1]] = sec.isExpanded()
        return state

    def _apply_tree_section_expanded_state(self, tree, state):
        if tree is None:
            return
        for i in range(tree.topLevelItemCount()):
            sec = tree.topLevelItem(i)
            data = sec.data(0, QtCore.Qt.UserRole)
            if isinstance(data, tuple) and data[0] == 'section':
                sec.setExpanded(state.get(data[1], True))

    def _assembly_instance_row_label(self, inst):
        tags = []
        if inst.id == getattr(self.model, 'assembly_ground_instance_id', None):
            tags.append('ground')
        if getattr(inst, 'fixed', False):
            tags.append('fixed')
        if inst.id in getattr(self.viewer, '_hidden_for_selection', set()):
            tags.append('hidden for selection')
        label = inst.id + ((' (' + ', '.join(tags) + ')') if tags else '')
        label += self.model.part_section_status_suffix(inst.part_name)
        return label

    def _update_assembly_instance_tree_labels(self):
        '''Refresh assembly instance row text without rebuilding the model tree.'''
        tree = getattr(self, '_model_tree', None)
        if tree is None:
            return
        inst_by_id = {inst.id: inst for inst in self.model.part_instances}
        tree.blockSignals(True)
        try:
            for i in range(tree.topLevelItemCount()):
                sec = tree.topLevelItem(i)
                if sec.data(0, QtCore.Qt.UserRole) != ('section', 'Assembly'):
                    continue
                for j in range(sec.childCount()):
                    ch = sec.child(j)
                    data = ch.data(0, QtCore.Qt.UserRole)
                    if not (isinstance(data, tuple) and data[0] == 'instance'):
                        continue
                    inst = inst_by_id.get(data[1])
                    if inst is not None:
                        ch.setText(0, self._assembly_instance_row_label(inst))
        finally:
            tree.blockSignals(False)

    def _fill_geometry_mesh_tree(self):
        tree = self._model_tree
        expanded = self._tree_section_expanded_state(tree)
        tree.blockSignals(True)
        try:
            tree.clear()
            sec_parts = self._tree_section('Parts')
            for name in sorted(self.model.parts.keys()):
                ch = QtWidgets.QTreeWidgetItem([name, 'part'])
                ch.setData(0, QtCore.Qt.UserRole, ('part', name))
                sec_parts.addChild(ch)
            tree.addTopLevelItem(sec_parts)

            sec_asm = self._tree_section('Assembly')
            for inst in self.model.part_instances:
                inst_label = self._assembly_instance_row_label(inst)
                row = QtWidgets.QTreeWidgetItem([inst_label, inst.part_name])
                row.setData(0, QtCore.Qt.UserRole, ('instance', inst.id))
                sec_asm.addChild(row)
            for c in getattr(self.model, 'assembly_constraints', []):
                if c.type == AssemblyConstraint.COINCIDENT_PLANES:
                    lbl = 'Plane mate: %s f%s → %s f%s' % (
                        c.moving_instance_id, c.moving_face_id,
                        c.fixed_instance_id, c.fixed_face_id)
                elif c.type == AssemblyConstraint.PLANE_DISTANCE:
                    lbl = 'Face distance %g: %s f%s → %s f%s' % (
                        float(getattr(c, 'plane_offset', 0.0)),
                        c.moving_instance_id, c.moving_face_id,
                        c.fixed_instance_id, c.fixed_face_id)
                elif c.type == AssemblyConstraint.CONCENTRIC_CYLINDERS:
                    lbl = 'Concentric: %s f%s → %s f%s' % (
                        c.moving_instance_id, c.moving_face_id,
                        c.fixed_instance_id, c.fixed_face_id)
                elif c.type == AssemblyConstraint.PARALLEL_PLANES:
                    lbl = 'Parallel: %s f%s ∥ %s f%s' % (
                        c.moving_instance_id, c.moving_face_id,
                        c.fixed_instance_id, c.fixed_face_id)
                else:
                    lbl = str(c.type)
                res = getattr(c, '_last_residual', None)
                if res is not None:
                    lbl += '  [r=%.3g]' % float(res)
                crow = QtWidgets.QTreeWidgetItem([lbl, 'mate'])
                crow.setData(0, QtCore.Qt.UserRole, ('constraint', c.id))
                sec_asm.addChild(crow)
            tree.addTopLevelItem(sec_asm)

            sec_mat = self._tree_section('Materials')
            for name in sorted(self.model.materials.keys()):
                ch = QtWidgets.QTreeWidgetItem([name, 'material'])
                ch.setData(0, QtCore.Qt.UserRole, ('material', name))
                sec_mat.addChild(ch)
            tree.addTopLevelItem(sec_mat)

            sec_sect = self._tree_section('Sections')
            for name in sorted(self.model.sections.keys()):
                ch = QtWidgets.QTreeWidgetItem([name, 'section'])
                ch.setData(0, QtCore.Qt.UserRole, ('section_def', name))
                sec_sect.addChild(ch)
            tree.addTopLevelItem(sec_sect)

            sec_fem = self._tree_section('Constraints')
            for name, tc in sorted(getattr(self.model, 'constraints', {}).items()):
                if getattr(tc, 'type', '') != 'TouchLock':
                    continue
                g = tc.geometry or {}
                sa, sb = g.get('side_a', {}), g.get('side_b', {})
                lbl = 'TouchLock %s: %s f%s ↔ %s f%s' % (
                    name,
                    sa.get('instance_id', '?'), sa.get('face_id', '?'),
                    sb.get('instance_id', '?'), sb.get('face_id', '?'),
                )
                row = QtWidgets.QTreeWidgetItem([lbl, 'touch lock'])
                row.setData(0, QtCore.Qt.UserRole, ('fem_constraint', name))
                sec_fem.addChild(row)
            tree.addTopLevelItem(sec_fem)

            self._apply_tree_section_expanded_state(tree, expanded)

            if self.model.active_instance_id:
                self._sync_assembly_tree_selection()
            elif self.model.currentPart is not None:
                sel_name = self.model.currentPart.name
                for i in range(sec_parts.childCount()):
                    ch = sec_parts.child(i)
                    if ch.data(0, QtCore.Qt.UserRole) == ('part', sel_name):
                        tree.setCurrentItem(ch)
                        break
        finally:
            tree.blockSignals(False)

    def _fill_solutions_tree(self):
        tree = self._solutions_tree
        tree.blockSignals(True)
        try:
            tree.clear()
            for sid in sorted(
                    self.model.fe_solutions.keys(),
                    key=lambda s: self.model.fe_solutions[s].get('label', s)):
                sol = self.model.fe_solutions[sid]
                res = sol.get('results') or default_fe_solution_results(
                    sol.get('type', 'Static'))
                res_hint = ''
                if sol.get('type') == 'Eigenmodes':
                    res_hint = 'modes:%s' % res.get('modeshapes', '?')
                else:
                    parts = [k for k in (
                        'displacement', 'stress', 'strain',
                        'nodeforce', 'elementforce') if k in res]
                    if parts:
                        res_hint = ','.join(parts)
                root = QtWidgets.QTreeWidgetItem([
                    '%s%s' % (
                        sol.get('label', sid),
                        ' (suppressed)' if bool(sol.get('suppressed', False)) else ''),
                    '%s%s' % (
                        sol.get('type', 'Static'),
                        (' · ' + res_hint) if res_hint else ''),
                ])
                root.setData(0, QtCore.Qt.UserRole, ('solution', sid))
                root.setExpanded(True)

                sec_bc = QtWidgets.QTreeWidgetItem(['Boundaries', ''])
                for bname in sol.get('boundaries') or []:
                    bc = self.model.boundaries.get(bname)
                    if bc is None:
                        continue
                    g = bc.geometry or {}
                    faces = self.model._boundary_face_entries(g)
                    fids = ','.join(str(f['face_id']) for f in faces) if faces else '?'
                    dof_lbl = ''.join(ax for ax, d in zip('xyz', [1, 2, 3]) if d in bc.DOFs)
                    lbl = '%s  f%s  %s=%g' % (bname, fids, dof_lbl or '—', float(bc.displacement))
                    ch = QtWidgets.QTreeWidgetItem([lbl, 'displacement'])
                    ch.setData(0, QtCore.Qt.UserRole, ('boundary', bname))
                    sec_bc.addChild(ch)
                root.addChild(sec_bc)

                sec_ld = QtWidgets.QTreeWidgetItem(['Loads', ''])
                for lname in sol.get('loads') or []:
                    ld = self.model.loads.get(lname)
                    if ld is None:
                        continue
                    g = ld.geometry or {}
                    kind = g.get('kind', getattr(ld, 'type', '?'))
                    mag = float(getattr(ld, 'force', getattr(ld, 'acceleration', 0)))
                    ch = QtWidgets.QTreeWidgetItem(['%s (%s)' % (lname, kind), '%g' % mag])
                    ch.setData(0, QtCore.Qt.UserRole, ('load', lname))
                    sec_ld.addChild(ch)
                root.addChild(sec_ld)

                sec_cn = QtWidgets.QTreeWidgetItem(['Constraints', ''])
                for cname in sorted(getattr(self.model, 'constraints', {}).keys()):
                    ch = QtWidgets.QTreeWidgetItem([cname, 'TouchLock'])
                    ch.setData(0, QtCore.Qt.UserRole, ('fem_constraint', cname))
                    sec_cn.addChild(ch)
                root.addChild(sec_cn)

                tree.addTopLevelItem(root)

            aid = self.model.active_solution_id
            if aid:
                for i in range(tree.topLevelItemCount()):
                    it = tree.topLevelItem(i)
                    if it.data(0, QtCore.Qt.UserRole) == ('solution', aid):
                        tree.setCurrentItem(it)
                        break
        finally:
            tree.blockSignals(False)

    def _fill_results_tree(self):
        """Results-mode browser: mesh sets from ``*.out`` / sibling ``*.sol``."""
        tree = self._solutions_tree
        session = getattr(self.model, 'out_results', None)
        tree.blockSignals(True)
        try:
            tree.clear()
            if session is None:
                root = QtWidgets.QTreeWidgetItem(
                    ['Open a *.out file', ''])
                tree.addTopLevelItem(root)
                return

            fname = os.path.basename(session.path or '') or 'results'
            root = QtWidgets.QTreeWidgetItem([fname, 'out'])
            root.setData(0, QtCore.Qt.UserRole, ('results_file', session.path))
            root.setExpanded(True)

            sol_lbl = session.active_solution or (
                session.solution_names[0] if session.solution_names else '?')
            sec_sol = self._tree_section('Solutions')
            for name in session.solution_names:
                stype = session.solution_type(name) or '?'
                label = name if len(session.solution_names) < 2 else '%s (%s)' % (name, stype)
                ch = QtWidgets.QTreeWidgetItem([label, stype])
                ch.setData(0, QtCore.Qt.UserRole, ('results_solution', name))
                if name == sol_lbl:
                    ch.setSelected(True)
                sec_sol.addChild(ch)
            root.addChild(sec_sol)

            src = session.sets_source
            if src:
                src_row = QtWidgets.QTreeWidgetItem(
                    ['Sets from', os.path.basename(src)])
                src_row.setData(0, QtCore.Qt.UserRole, ('results_sets_source', src))
                root.addChild(src_row)

            sec_ns = self._tree_section('Nodesets')
            for name in sorted(session.nodesets.keys()):
                ids = session.nodesets.get(name) or []
                ch = QtWidgets.QTreeWidgetItem(
                    ['%s' % name, '%d nodes' % len(ids)])
                ch.setData(0, QtCore.Qt.UserRole, ('results_nodeset', name))
                sec_ns.addChild(ch)
            if sec_ns.childCount():
                root.addChild(sec_ns)

            sec_es = self._tree_section('Elementsets')
            for name in sorted(session.elementsets.keys()):
                ids = session.elementsets.get(name) or []
                ch = QtWidgets.QTreeWidgetItem(
                    ['%s' % name, '%d elements' % len(ids)])
                ch.setData(0, QtCore.Qt.UserRole, ('results_elementset', name))
                sec_es.addChild(ch)
            if sec_es.childCount():
                root.addChild(sec_es)

            sec_cn = self._tree_section('Constraints')
            for meta in session.constraints_meta:
                cname = meta.get('name', '?')
                ctype = meta.get('type', '')
                npairs = meta.get('pair_count', len(meta.get('pairs') or []))
                crow = QtWidgets.QTreeWidgetItem(
                    ['%s (%s)' % (cname, ctype),
                     '%d pair(s)' % npairs if ctype == 'TouchLock' else ''])
                crow.setData(0, QtCore.Qt.UserRole, ('results_constraint', cname))
                crow.setExpanded(True)
                if ctype == 'TouchLock':
                    for label, ns_key, nodes_key in (
                        ('Side A (declared)', 'nodeset1', 'nodeset1_nodes'),
                        ('Side B (declared)', 'nodeset2', 'nodeset2_nodes'),
                    ):
                        ns_ref = meta.get(ns_key)
                        ns_name = str(ns_ref) if ns_ref is not None else '?'
                        n_decl = len(meta.get(nodes_key) or [])
                        if ns_ref is not None and ns_ref in session.nodesets:
                            n_decl = len(session.nodesets[ns_ref])
                        elif ns_name in session.nodesets:
                            n_decl = len(session.nodesets[ns_name])
                        row = QtWidgets.QTreeWidgetItem(
                            [label + ': ' + ns_name, '%d nodes' % n_decl])
                        pick_name = None
                        if ns_ref is not None and str(ns_ref) in session.nodesets:
                            pick_name = str(ns_ref)
                        elif ns_name in session.nodesets:
                            pick_name = ns_name
                        if pick_name:
                            row.setData(
                                0, QtCore.Qt.UserRole,
                                ('results_nodeset', pick_name))
                        crow.addChild(row)
                    pa = '%s_pairs_a' % cname
                    pb = '%s_pairs_b' % cname
                    if pa in session.nodesets:
                        na = len(session.nodesets[pa])
                        row = QtWidgets.QTreeWidgetItem(
                            ['Paired A (solver)', pa, '%d nodes' % na])
                        row.setData(
                            0, QtCore.Qt.UserRole, ('results_nodeset', pa))
                        crow.addChild(row)
                    if pb in session.nodesets:
                        nb = len(session.nodesets[pb])
                        row = QtWidgets.QTreeWidgetItem(
                            ['Paired B (solver)', pb, '%d nodes' % nb])
                        row.setData(
                            0, QtCore.Qt.UserRole, ('results_nodeset', pb))
                        crow.addChild(row)
                sec_cn.addChild(crow)
            if sec_cn.childCount():
                root.addChild(sec_cn)

            tree.addTopLevelItem(root)
            if getattr(self, 'app_mode', '') == 'results':
                self._tb_results_highlight_widgets(self.main_toolbar1)
        finally:
            tree.blockSignals(False)

    def _on_browser_tree_selection(self):
        if getattr(self, 'app_mode', '') == 'results':
            self._on_results_tree_selection()
        else:
            self._on_solutions_tree_selection()

    def _on_results_tree_selection(self):
        item = self._solutions_tree.currentItem() if getattr(
            self, '_solutions_tree', None) else None
        if item is None:
            return
        data = item.data(0, QtCore.Qt.UserRole)
        session = getattr(self.model, 'out_results', None)
        if session is None:
            return
        if isinstance(data, tuple) and data[0] == 'results_nodeset':
            self._apply_results_nodeset_highlight(data[1])
        elif isinstance(data, tuple) and data[0] == 'results_elementset':
            self._apply_results_elementset_highlight(data[1])
        elif isinstance(data, tuple) and data[0] == 'results_solution':
            self._set_active_results_solution(data[1])
        elif isinstance(data, tuple) and data[0] == 'results_constraint':
            cname = data[1]
            meta = next(
                (c for c in session.constraints_meta if c.get('name') == cname),
                None)
            if meta:
                print('\n\tConstraint %s (%s): %d pair(s), tolerance %g' % (
                    cname,
                    meta.get('type', '?'),
                    meta.get('pair_count', 0),
                    float(meta.get('tolerance', 0.0)),
                ))

    def _set_active_results_solution(self, solution_name):
        session = getattr(self.model, 'out_results', None)
        if session is None or solution_name not in session.solution_names:
            return
        session.active_solution = solution_name
        session._display_dirty = True
        session._results_build_key = None
        cr = dict(self.model.currentResults or {})
        cr['solution'] = solution_name
        if session.is_eigenmodes(solution_name):
            cr['result'] = 'modeshapes'
            cr['subresult'] = 'Mode1'
            self.viewer.viewFrame = 0
        elif session.is_modaldynamic(solution_name):
            cr['result'] = 'modaldynamic'
            cr['subresult'] = ''
        else:
            cr['result'] = 'displacement'
            cr['subresult'] = 'magnitude'
        self.model.currentResults = cr
        self._refresh_results_solution_selector()
        self._refresh_results_field_selector()
        self._update_results_animation_actions()
        self.viewer.sync_eigen_animation_timer()
        self.viewer.updateDisplayList()
        self.viewer.update()
        self.statusBar().showMessage('  Solution: %s  ' % solution_name)

    def _sync_assembly_tree_selection(self):
        if not getattr(self, '_model_tree', None) or not self.model.active_instance_id:
            return
        tree = self._model_tree
        tree.blockSignals(True)
        try:
            for i in range(tree.topLevelItemCount()):
                sec = tree.topLevelItem(i)
                if sec.data(0, QtCore.Qt.UserRole) != ('section', 'Assembly'):
                    continue
                sec.setExpanded(True)
                for j in range(sec.childCount()):
                    ch = sec.child(j)
                    cd = ch.data(0, QtCore.Qt.UserRole)
                    if (isinstance(cd, tuple) and cd[0] == 'instance'
                            and cd[1] == self.model.active_instance_id):
                        tree.setCurrentItem(ch)
                        tree.scrollToItem(ch)
                        return
        finally:
            tree.blockSignals(False)

    def _on_model_tree_selection(self):
        item = self._model_tree.currentItem() if getattr(self, '_model_tree', None) else None
        if item is None:
            return
        data = item.data(0, QtCore.Qt.UserRole)
        if isinstance(data, tuple) and data[0] == 'part':
            self.model.setCurrentPart(data[1])
        elif isinstance(data, tuple) and data[0] == 'instance':
            preserve_pick = self.model.selectOption in (
                'faces', 'nodes', 'elements', 'point')
            self.model.set_active_instance(
                data[1],
                highlight=not preserve_pick,
                sync_tree=False)
        elif isinstance(data, tuple) and data[0] == 'constraint':
            self._tree_highlight_faces(
                self.model.face_specs_for_assembly_constraint(data[1]))
        elif isinstance(data, tuple) and data[0] == 'fem_constraint':
            self.model.refresh_constraint_display()
            self._tree_highlight_faces(self.model.face_specs_for_fem_constraint(data[1]))

    def _on_solutions_tree_selection(self):
        item = self._solutions_tree.currentItem() if getattr(self, '_solutions_tree', None) else None
        if item is None:
            return
        data = item.data(0, QtCore.Qt.UserRole)
        if isinstance(data, tuple) and data[0] == 'solution':
            self.model.set_active_solution(data[1])
        elif isinstance(data, tuple) and data[0] == 'boundary':
            self._tree_highlight_faces(self.model.face_specs_for_boundary(data[1]))
        elif isinstance(data, tuple) and data[0] == 'load':
            self._tree_highlight_load(data[1])
        elif isinstance(data, tuple) and data[0] == 'fem_constraint':
            self.model.refresh_constraint_display()
            self._tree_highlight_faces(self.model.face_specs_for_fem_constraint(data[1]))

    def _browser_add_solution(self):
        label, ok = QtWidgets.QInputDialog.getText(
            self, 'New solution', 'Solution name:',
            text='Solution %d' % (len(self.model.fe_solutions) + 1))
        if not ok or not label.strip():
            return
        types = ['Static', 'Eigenmodes', 'ModalDynamic', 'StaticPlastic', 'HeatTransfer']
        stype, ok2 = QtWidgets.QInputDialog.getItem(
            self, 'Solution type', 'Type:', types, 0, False)
        if not ok2:
            return
        self.model.add_fe_solution(label.strip(), stype, set_active=True)
        self.refreshModelTrees()

    def _browser_remove_solution(self):
        item = self._solutions_tree.currentItem()
        if item is None:
            return
        data = item.data(0, QtCore.Qt.UserRole)
        while item is not None and not (isinstance(data, tuple) and data[0] == 'solution'):
            item = item.parent()
            data = item.data(0, QtCore.Qt.UserRole) if item else None
        if item is None or data is None or len(self.model.fe_solutions) <= 1:
            QtWidgets.QMessageBox.information(
                self, 'Remove solution', 'At least one solution must remain.')
            return
        if QtWidgets.QMessageBox.question(
                self, 'Remove solution',
                'Remove "%s" and its loads/boundaries?' % self.model.fe_solutions[data[1]].get('label', data[1]),
                QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
                QtWidgets.QMessageBox.No) != QtWidgets.QMessageBox.Yes:
            return
        self.model.remove_fe_solution(data[1])
        self.refreshModelTrees()

    def _on_model_tree_context_menu(self, pos):
        item = self._model_tree.itemAt(pos)
        if item is None:
            item = self._model_tree.currentItem()
        if item is None:
            return
        data = item.data(0, QtCore.Qt.UserRole)
        if isinstance(data, tuple) and data[0] == 'section':
            return
        if isinstance(data, tuple) and data[0] == 'part':
            menu = QtWidgets.QMenu(self)
            menu.addAction('Rename part…', lambda: self._browser_rename_part_named(data[1]))
            menu.addAction('Remove part…', lambda: self._browser_remove_part_named(data[1]))
            menu.exec_(self._model_tree.viewport().mapToGlobal(pos))
        elif isinstance(data, tuple) and data[0] == 'material':
            menu = QtWidgets.QMenu(self)
            menu.addAction('Modify…', lambda: self._material_modify_dialog(data[1]))
            menu.exec_(self._model_tree.viewport().mapToGlobal(pos))
        elif isinstance(data, tuple) and data[0] == 'instance':
            self._assembly_tree_context_menu_at(item, pos)
        elif isinstance(data, tuple) and data[0] == 'constraint':
            self._assembly_tree_context_menu_at(item, pos)
        elif isinstance(data, tuple) and data[0] == 'fem_constraint':
            self._fem_constraint_tree_context_menu(data[1], pos)

    def _on_solutions_tree_context_menu(self, pos):
        item = self._solutions_tree.itemAt(pos)
        menu = QtWidgets.QMenu(self)
        if item is None:
            menu.addAction('Add solution', self._browser_add_solution)
            menu.exec_(self._solutions_tree.viewport().mapToGlobal(pos))
            return
        data = item.data(0, QtCore.Qt.UserRole)
        if isinstance(data, tuple) and data[0] == 'solution':
            sid = data[1]
            suppressed = bool((self.model.fe_solutions.get(sid) or {}).get('suppressed', False))
            menu.addAction('Add solution', self._browser_add_solution)
            menu.addAction(
                'Configure results…',
                lambda: self._browser_configure_solution_results(sid))
            if suppressed:
                menu.addAction('Unsuppress solution', lambda: self._solution_set_suppressed(sid, False))
            else:
                menu.addAction('Suppress solution', lambda: self._solution_set_suppressed(sid, True))
            menu.addAction('Remove solution', self._browser_remove_solution)
        elif isinstance(data, tuple) and data[0] == 'boundary':
            menu.addAction('Modify', lambda: self._boundary_modify(data[1]))
            menu.addAction('Remove', lambda: self._boundary_remove(data[1]))
        elif isinstance(data, tuple) and data[0] == 'load':
            menu.addAction('Modify', lambda: self._load_modify(data[1]))
            menu.addAction('Remove', lambda: self._load_remove(data[1]))
        elif isinstance(data, tuple) and data[0] == 'fem_constraint':
            menu.addAction('Modify', lambda: self._fem_constraint_modify(data[1]))
            menu.addAction('Remove', lambda: self._fem_constraint_remove(data[1]))
        if not menu.isEmpty():
            menu.exec_(self._solutions_tree.viewport().mapToGlobal(pos))

    def _solution_set_suppressed(self, solution_id, suppressed):
        if not self.model.set_solution_suppressed(solution_id, suppressed):
            return
        self.refreshModelTrees()

    def _parts_tree_context_menu(self, pos):
        item = self._model_tree.itemAt(pos) if getattr(self, '_model_tree', None) else None
        if item is None:
            return
        data = item.data(0, QtCore.Qt.UserRole)
        if isinstance(data, tuple) and data[0] == 'part':
            self._on_model_tree_context_menu(pos)

    def _on_parts_tree_selection(self):
        self._on_model_tree_selection()

    def _on_assembly_tree_selection(self):
        self._on_model_tree_selection()

    def _tree_highlight_load(self, load_name):
        specs = self.model.highlight_specs_for_load(load_name)
        if not specs:
            return
        kind_entity = specs[0].get('entity')
        if kind_entity == 'gravity':
            iid = specs[0].get('instance_id')
            if iid:
                self.model.highlight_instance(iid)
            return
        face_specs = [
            s for s in specs
            if s.get('face_id') is not None and s.get('entity') != 'edge']
        if face_specs:
            self._tree_highlight_faces(face_specs)
        else:
            self.model.highlight_faces([])
        edge_specs = [s for s in specs if s.get('entity') == 'edge']
        if edge_specs:
            self.model.selectOption = 'lines'
            self.model.selected_lines.clear()
            self.model.linesSelected = False
            for s in edge_specs:
                part = self.model.parts.get(s['part_name'])
                if part is None:
                    continue
                edge = part.edges.get(int(s['edge_id']))
                if edge is None:
                    continue
                for line in edge.lines.values():
                    self.model.selected_lines[line.number] = line
                self.model.selected_geometry_instance_id = s.get('instance_id')
            self.model.linesSelected = len(self.model.selected_lines) > 0
            self.viewer.viewAssembly = True
            self.viewer.viewGeometry = True
            self.viewer.makeCurrent()
            self.model.selectedFeaturesDisplayList()
            self.viewer.update()
        point_specs = [s for s in specs if s.get('entity') == 'point']
        if point_specs:
            s = point_specs[0]
            from geometries import Point3D
            part = self.model.parts.get(s['part_name'])
            if part is not None:
                pt = s.get('local_point') or [0, 0, 0]
                self.model.selectOption = 'point'
                self.model.selected_geometry_points.clear()
                self.model.selected_geometry_points[0] = Point3D(
                    float(pt[0]), float(pt[1]), float(pt[2]))
                self.model.selected_geometry_instance_id = s.get('instance_id')
                self.viewer.viewGeometry = True
                self.viewer.makeCurrent()
                self.model.selectedFeaturesDisplayList()
                self.viewer.update()

    def _tree_highlight_faces(self, specs):
        '''Highlight face(s) in the viewer when a tree item is selected.'''
        if not specs:
            return
        self.model.highlight_faces(specs)
        if any(s.get('instance_id') for s in specs):
            self.viewer.viewAssembly = True
        self.viewer.viewGeometry = True
        self.viewer.makeCurrent()
        self.model.selectedFeaturesDisplayList()
        self.viewer.update()

    def _displacement_dialog(self, title, dofs_init, value_init):
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle(title)
        layout = QtWidgets.QVBoxLayout(dlg)
        row = QtWidgets.QHBoxLayout()
        cb_x = QtWidgets.QCheckBox('X')
        cb_y = QtWidgets.QCheckBox('Y')
        cb_z = QtWidgets.QCheckBox('Z')
        cb_x.setChecked(1 in dofs_init)
        cb_y.setChecked(2 in dofs_init)
        cb_z.setChecked(3 in dofs_init)
        row.addWidget(cb_x)
        row.addWidget(cb_y)
        row.addWidget(cb_z)
        layout.addLayout(row)
        disp_edit = QtWidgets.QLineEdit(str(value_init))
        form = QtWidgets.QFormLayout()
        form.addRow('Displacement value:', disp_edit)
        layout.addLayout(form)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(dlg.accept)
        buttons.rejected.connect(dlg.reject)
        layout.addWidget(buttons)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return None, None
        dofs = []
        if cb_x.isChecked():
            dofs.append(1)
        if cb_y.isChecked():
            dofs.append(2)
        if cb_z.isChecked():
            dofs.append(3)
        if not dofs:
            QtWidgets.QMessageBox.warning(
                dlg, title, 'Select at least one direction (X, Y, or Z).')
            return None, None
        try:
            val = float(disp_edit.text().strip())
        except ValueError:
            QtWidgets.QMessageBox.warning(dlg, title, 'Invalid displacement value.')
            return None, None
        return dofs, val

    def _boundary_remove(self, boundary_name):
        if self.model.remove_boundary(boundary_name):
            self.model.highlight_faces([])
            self.viewer.makeCurrent()
            self.model.selectedFeaturesDisplayList()
            self.viewer.update()
            self.statusBar().showMessage('  removed boundary %s  ' % boundary_name)

    def _boundary_modify(self, boundary_name):
        bc = self.model.boundaries.get(boundary_name)
        if bc is None:
            return
        dofs, val = self._displacement_dialog(
            'Modify displacement — %s' % boundary_name,
            list(bc.DOFs), float(bc.displacement))
        if dofs is None:
            return
        ok, err = self.model.modify_face_displacement(boundary_name, dofs=dofs, displacement=val)
        if not ok:
            QtWidgets.QMessageBox.warning(self, 'Displacement', err or 'Update failed.')
        else:
            self._tree_highlight_faces(self.model.face_specs_for_boundary(boundary_name))
            self.statusBar().showMessage(
                '  updated %s: DOFs %s = %g  ' % (boundary_name, dofs, val))

    def _fem_constraint_tree_context_menu(self, name, pos, tree=None):
        tree = tree or self._solutions_tree
        menu = QtWidgets.QMenu(self)
        menu.addAction('Modify…', lambda: self._fem_constraint_modify(name))
        menu.addAction('Remove', lambda: self._fem_constraint_remove(name))
        menu.exec_(tree.viewport().mapToGlobal(pos))

    def _fem_constraint_remove(self, constraint_name):
        if self.model.remove_fem_constraint(constraint_name):
            self.model.highlight_faces([])
            self.viewer.makeCurrent()
            self.model.selectedFeaturesDisplayList()
            self.viewer.update()
            self.statusBar().showMessage('  removed %s  ' % constraint_name)

    def _load_direction_dialog(self, title, force_init=1000.0, accel_init=9.81,
                               vx=0.0, vy=0.0, vz=-1.0, show_accel=False):
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle(title)
        layout = QtWidgets.QVBoxLayout(dlg)
        form = QtWidgets.QFormLayout()
        fx = QtWidgets.QLineEdit(str(vx))
        fy = QtWidgets.QLineEdit(str(vy))
        fz = QtWidgets.QLineEdit(str(vz))
        form.addRow('Direction X:', fx)
        form.addRow('Direction Y:', fy)
        form.addRow('Direction Z:', fz)
        if show_accel:
            val_edit = QtWidgets.QLineEdit(str(accel_init))
            form.addRow('Acceleration (m/s²):', val_edit)
        else:
            val_edit = QtWidgets.QLineEdit(str(force_init))
            form.addRow('Force magnitude:', val_edit)
        layout.addLayout(form)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(dlg.accept)
        buttons.rejected.connect(dlg.reject)
        layout.addWidget(buttons)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return None
        try:
            vx_f, vy_f, vz_f = float(fx.text()), float(fy.text()), float(fz.text())
            val = float(val_edit.text())
        except ValueError:
            QtWidgets.QMessageBox.warning(dlg, title, 'Invalid numeric value.')
            return None
        return vx_f, vy_f, vz_f, val

    def _load_remove(self, load_name):
        if self.model.remove_load(load_name):
            self.model.highlight_faces([])
            self.viewer.makeCurrent()
            self.model.selectedFeaturesDisplayList()
            self.viewer.update()
            self.statusBar().showMessage('  removed load %s  ' % load_name)

    def _load_modify(self, load_name):
        ld = self.model.loads.get(load_name)
        if ld is None:
            return
        g = ld.geometry or {}
        d = g.get('direction', [0, 0, -1])
        if ld.type == 'Gravity':
            res = self._load_direction_dialog(
                'Modify gravity — %s' % load_name,
                accel_init=float(ld.acceleration),
                vx=d[0], vy=d[1], vz=d[2], show_accel=True)
            if res is None:
                return
            vx, vy, vz, val = res
            ok, err = self.model.modify_load(
                load_name, direction=(vx, vy, vz), acceleration=val)
        else:
            res = self._load_direction_dialog(
                'Modify load — %s' % load_name,
                force_init=float(ld.force),
                vx=d[0], vy=d[1], vz=d[2])
            if res is None:
                return
            vx, vy, vz, val = res
            ok, err = self.model.modify_load(
                load_name, force=val, direction=(vx, vy, vz))
        if not ok:
            QtWidgets.QMessageBox.warning(self, 'Load', err or 'Update failed.')
        else:
            self.model.refresh_load_display()
            self._tree_highlight_load(load_name)

    def _selected_edge_specs(self, part=None):
        specs = []
        for key, line in self.model.selected_lines.items():
            if isinstance(key, tuple) and len(key) >= 2:
                iid, lid = key[0], int(key[1])
                inst = self.model._part_instance_by_id(iid)
                pname = inst.part_name if inst else (part.name if part else None)
            else:
                lid = int(key) if isinstance(key, int) else int(line.number)
                pname = part.name if part else self.model.currentPart.name
                iid = self.model.instance_id_for_part(pname)
            if pname is None:
                continue
            part_obj = self.model.parts.get(pname)
            if part_obj is None:
                continue
            eid = None
            for eid_cand, edge in part_obj.edges.items():
                if lid in edge.lines:
                    eid = int(eid_cand)
                    break
            if eid is not None:
                specs.append({
                    'part_name': pname,
                    'edge_id': eid,
                    'instance_id': iid,
                })
        return specs

    def _fem_constraint_modify(self, constraint_name):
        tc = self.model.constraints.get(constraint_name)
        if tc is None:
            return
        current_method = str(getattr(tc, 'method', 'lagrange')).strip().lower()
        method_labels = ['Lagrange (exact tie)', 'Penalty (robust fallback)']
        method_values = ['lagrange', 'penalty']
        idx0 = method_values.index(current_method) if current_method in method_values else 0
        m_lbl, ok_m = QtWidgets.QInputDialog.getItem(
            self, 'Modify Touch Lock', 'Constraint method:',
            method_labels, idx0, False)
        if not ok_m:
            return
        method = method_values[method_labels.index(m_lbl)]
        val, ok = QtWidgets.QInputDialog.getDouble(
            self, 'Modify Touch Lock',
            'Pairing tolerance (model units):',
            value=float(tc.tolerance), decimals=6)
        if not ok:
            return
        ok2, err = self.model.modify_touch_lock(
            constraint_name, tolerance=val, method=method)
        if not ok2:
            QtWidgets.QMessageBox.warning(self, 'Touch Lock', err or 'Update failed.')
        else:
            self._tree_highlight_faces(
                self.model.face_specs_for_fem_constraint(constraint_name))
            self.statusBar().showMessage(
                '  updated %s tolerance=%g method=%s  '
                % (constraint_name, val, method))

    def _refresh_assembly_after_mate(self, constraint_id):
        health = self.model._assembly_mate_health()
        self.statusBar().showMessage(
            '  mate %s added; DOF %s (max residual %.3g)  '
            % (constraint_id, health.get('dof_status', '?'),
               float(health.get('max_residual', 0.0))))
        self.model.refresh_constraint_display()
        if hasattr(self, 'refreshModelTrees'):
            self.refreshModelTrees()
        self.viewer.updateDisplayList()
        self.viewer.update()

    def _assembly_mate_planar_faces(self):
        c, err = self.model.try_mate_two_selected_planar_faces()
        if c is None:
            QtWidgets.QMessageBox.warning(self, 'Mate faces', err or 'Could not mate faces.')
            return
        self._refresh_assembly_after_mate(c.id)
        flip = QtWidgets.QMessageBox.question(
            self, 'Mate faces',
            'Flip the mating direction? (180° about the face — use if the part faces the wrong way.)',
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.No)
        if flip == QtWidgets.QMessageBox.Yes:
            ok, ferr = self.model.flip_assembly_constraint(c.id)
            if not ok:
                QtWidgets.QMessageBox.warning(self, 'Mate faces', ferr or 'Flip failed.')
            else:
                self.statusBar().showMessage('  mate %s flipped  ' % c.id)

    def _assembly_face_distance_planar_faces(self):
        val, ok = QtWidgets.QInputDialog.getDouble(
            self, 'Face distance',
            'Offset between parallel planes along the **fixed** face normal (model units).\n'
            'Positive: after alignment, the active instance moves by this amount in +fixed_normal.',
            value=1.0, decimals=6)
        if not ok:
            return
        c, err = self.model.try_plane_distance_two_selected_faces(val)
        if c is None:
            QtWidgets.QMessageBox.warning(self, 'Face distance', err or 'Could not apply constraint.')
            return
        self._refresh_assembly_after_mate(c.id)
        flip = QtWidgets.QMessageBox.question(
            self, 'Face distance',
            'Flip mating direction? (180° about the face — opposite normal pairing.)',
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.No)
        if flip == QtWidgets.QMessageBox.Yes:
            okf, ferr = self.model.flip_assembly_constraint(c.id)
            if not okf:
                QtWidgets.QMessageBox.warning(self, 'Face distance', ferr or 'Flip failed.')
            else:
                self.statusBar().showMessage('  constraint %s flipped  ' % c.id)

    def _assembly_concentric_faces(self):
        c, err = self.model.try_concentric_two_selected_faces()
        if c is None:
            QtWidgets.QMessageBox.warning(self, 'Concentric faces', err or 'Could not apply constraint.')
            return
        self._refresh_assembly_after_mate(c.id)
        flip = QtWidgets.QMessageBox.question(
            self, 'Concentric faces',
            'Flip axis alignment? (Align moving axis to the opposite direction along the fixed axis.)',
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.No)
        if flip == QtWidgets.QMessageBox.Yes:
            okf, ferr = self.model.flip_assembly_constraint(c.id)
            if not okf:
                QtWidgets.QMessageBox.warning(self, 'Concentric faces', ferr or 'Flip failed.')
            else:
                self.statusBar().showMessage('  concentric %s axis flipped  ' % c.id)

    def _assembly_parallel_planar_faces(self):
        c, err = self.model.try_parallel_planar_two_selected_faces()
        if c is None:
            QtWidgets.QMessageBox.warning(self, 'Parallel faces', err or 'Could not apply constraint.')
            return
        self._refresh_assembly_after_mate(c.id)
        flip = QtWidgets.QMessageBox.question(
            self, 'Parallel faces',
            'Flip normal pairing? (Rotate 180° so the moving face aligns to the opposite side of the fixed normal.)',
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.No)
        if flip == QtWidgets.QMessageBox.Yes:
            okf, ferr = self.model.flip_assembly_constraint(c.id)
            if not okf:
                QtWidgets.QMessageBox.warning(self, 'Parallel faces', ferr or 'Flip failed.')
            else:
                self.statusBar().showMessage('  parallel %s flipped  ' % c.id)

    def _assembly_solve_all_constraints(self):
        if not getattr(self.model, 'assembly_constraints', None):
            QtWidgets.QMessageBox.information(self, 'Assembly', 'No assembly constraints.')
            return
        ok, err, info = self.model.solve_assembly_constraints(mode='joint')
        if not ok:
            detail = err or 'Solve failed.'
            health = info.get('health')
            if health:
                detail += '\n\n' + self.model.format_assembly_mate_health(health)
            QtWidgets.QMessageBox.warning(self, 'Assembly solve', detail)
        else:
            self.model.refresh_constraint_display()
            health = info.get('health') or self.model._assembly_mate_health()
            msg = '  assembly joint re-solve (%s)  ' % health.get('dof_status', '?')
            if info.get('cost') is not None:
                msg += ' residual %.4g  ' % info['cost']
            self.statusBar().showMessage(msg)
            if hasattr(self, 'refreshModelTrees'):
                self.refreshModelTrees()

    def _show_assembly_mate_health(self):
        health = self.model._assembly_mate_health()
        text = self.model.format_assembly_mate_health(health)
        QtWidgets.QMessageBox.information(self, 'Assembly mate health', text)
        if hasattr(self, 'refreshModelTrees'):
            self.refreshModelTrees()

    def _assembly_tree_context_menu_at(self, item, pos):
        tree = self._model_tree if getattr(self, '_model_tree', None) else self._assembly_tree
        if item is None:
            item = tree.itemAt(pos)
        if item is None:
            return
        data = item.data(0, QtCore.Qt.UserRole)
        if isinstance(data, tuple) and data[0] == 'instance':
            iid = data[1]
            inst = next((i for i in self.model.part_instances if i.id == iid), None)
            if inst is None:
                return
            menu = QtWidgets.QMenu(self)
            menu.addAction(
                'Duplicate instance…',
                lambda _=False, id_=iid: self._duplicate_instance_with_dialog(id_))
            menu.addAction(
                'Rename instance…',
                lambda _=False, id_=iid: self._browser_rename_instance_id(id_))
            menu.addSeparator()
            hidden_pick = iid in getattr(self.viewer, '_hidden_for_selection', set())
            if hidden_pick:
                menu.addAction(
                    'Show for selection',
                    lambda _=False, id_=iid: self._instance_set_hidden_for_selection(
                        id_, False))
            else:
                menu.addAction(
                    'Hide for selection',
                    lambda _=False, id_=iid: self._instance_set_hidden_for_selection(
                        id_, True))
            menu.addSeparator()
            is_ground = iid == getattr(self.model, 'assembly_ground_instance_id', None)
            if not is_ground:
                menu.addAction(
                    'Set as assembly ground',
                    lambda _=False, id_=iid: self._instance_set_ground(id_))
            if getattr(inst, 'fixed', False):
                menu.addAction(
                    'Unfix instance',
                    lambda _=False, id_=iid: self._instance_set_fixed(id_, False))
            else:
                menu.addAction(
                    'Fix instance',
                    lambda _=False, id_=iid: self._instance_set_fixed(id_, True))
            menu.exec_(tree.viewport().mapToGlobal(pos))
            return
        if isinstance(data, tuple) and data[0] == 'fem_constraint':
            self._fem_constraint_tree_context_menu(data[1], pos, tree=tree)
            return
        if not isinstance(data, tuple) or data[0] != 'constraint':
            return
        cid = data[1]
        c = next((x for x in self.model.assembly_constraints if x.id == cid), None)
        menu = QtWidgets.QMenu(self)
        menu.addAction('Remove', lambda: self._constraint_remove(cid))
        menu.addAction('Remove and restore moving part', lambda: self._constraint_remove(cid, restore=True))
        menu.addSeparator()
        menu.addAction(
            'Re-solve all (joint solver)…', self._assembly_solve_all_constraints)
        menu.addAction('Mate health…', self._show_assembly_mate_health)
        if c is not None and c.type == AssemblyConstraint.CONCENTRIC_CYLINDERS:
            menu.addAction('Flip axis alignment', lambda: self._constraint_flip(cid))
        else:
            menu.addAction('Flip mating direction', lambda: self._constraint_flip(cid))
        if c is not None and c.type == AssemblyConstraint.PLANE_DISTANCE:
            menu.addAction('Set face distance…', lambda: self._constraint_edit_plane_distance(cid))
        a_lt = menu.addAction('Lock translation')
        a_lt.setEnabled(False)
        a_lr = menu.addAction('Lock rotation')
        a_lr.setEnabled(False)
        menu.exec_(tree.viewport().mapToGlobal(pos))

    def _assembly_tree_context_menu(self, pos):
        self._assembly_tree_context_menu_at(None, pos)

    def _constraint_remove(self, cid, restore=False):
        self.model.remove_assembly_constraint(cid, restore_moving_transform=restore)
        self.model.highlight_faces([])
        self.viewer.makeCurrent()
        self.model.selectedFeaturesDisplayList()
        self.viewer.update()
        if hasattr(self, 'refreshModelTrees'):
            self.refreshModelTrees()
        self.statusBar().showMessage('  removed constraint %s  ' % cid)

    def _instance_set_fixed(self, instance_id, fixed):
        self.model.set_instance_fixed(instance_id, fixed)
        state = 'fixed' if fixed else 'unfixed'
        self.statusBar().showMessage('  instance %s %s  ' % (instance_id, state))
        if hasattr(self, 'refreshModelTrees'):
            self.refreshModelTrees()

    def _instance_set_hidden_for_selection(self, instance_id, hidden):
        self.viewer.set_instance_hidden_for_selection(instance_id, hidden)
        self._update_assembly_instance_tree_labels()
        state = 'hidden for selection' if hidden else 'selectable'
        face_mode = self.model.selectOption == 'faces'
        if face_mode and self.model.facesSelected:
            n_faces = len(self.model.selected_faces)
            self.statusBar().showMessage(
                '  instance %s %s (%d face(s) still selected)  '
                % (instance_id, state, n_faces))
        else:
            self.statusBar().showMessage(
                '  instance %s %s  ' % (instance_id, state))

    def _instance_set_ground(self, instance_id):
        if not self.model.set_assembly_ground(instance_id):
            return
        self.statusBar().showMessage('  assembly ground: %s  ' % instance_id)
        if self.model.assembly_constraints:
            ok, err, info = self.model.solve_assembly_constraints(mode='sequential')
            if not ok:
                QtWidgets.QMessageBox.warning(
                    self, 'Assembly ground', err or 'Re-apply mates failed.')
            elif info.get('health'):
                self.statusBar().showMessage(
                    '  ground %s; mates replayed (%s)  '
                    % (instance_id, info['health'].get('dof_status', '?')))
        self.viewer.updateDisplayList()
        self.viewer.update()

    def _constraint_flip(self, cid):
        ok, err = self.model.flip_assembly_constraint(cid)
        if not ok:
            QtWidgets.QMessageBox.warning(self, 'Constraint', err or 'Flip failed.')
        else:
            self.statusBar().showMessage('  flipped constraint %s  ' % cid)
        # Context menu closes before this runs; force GL refresh so the flip is visible
        # without needing a second "Re-solve" click.
        self.model.refresh_constraint_display()
        self.viewer.updateDisplayList()
        self.viewer.repaint()
        QtWidgets.QApplication.processEvents()

    def _constraint_edit_plane_distance(self, cid):
        c = next((x for x in self.model.assembly_constraints if x.id == cid), None)
        if c is None or c.type != AssemblyConstraint.PLANE_DISTANCE:
            return
        val, ok = QtWidgets.QInputDialog.getDouble(
            self, 'Face distance',
            'Offset along fixed face normal (model units):',
            value=float(c.plane_offset), decimals=6)
        if not ok:
            return
        ok2, err = self.model.set_plane_distance_offset(cid, val)
        if not ok2:
            QtWidgets.QMessageBox.warning(self, 'Face distance', err or 'Update failed.')
        else:
            self.statusBar().showMessage('  updated %s offset=%g  ' % (cid, c.plane_offset))

    def _browser_add_instance(self):
        item = self._model_tree.currentItem() if getattr(self, '_model_tree', None) else None
        if not item:
            QtWidgets.QMessageBox.information(self, 'Add instance', 'Select a part in the Parts list first.')
            return
        data = item.data(0, QtCore.Qt.UserRole)
        name = data[1] if isinstance(data, tuple) and data[0] == 'part' else None
        if not name or name not in self.model.parts:
            return
        self.model.add_part_instance(name)
        self.statusBar().showMessage('  placed %s in assembly  ' % name)

    def _browser_remove_instance(self):
        item = self._model_tree.currentItem() if getattr(self, '_model_tree', None) else None
        iid = None
        if item:
            data = item.data(0, QtCore.Qt.UserRole)
            if isinstance(data, tuple) and data[0] == 'instance':
                iid = data[1]
        if not iid:
            inst = self.model._part_instance_by_id(self.model.active_instance_id)
            iid = inst.id if inst else None
        if not iid:
            QtWidgets.QMessageBox.information(self, 'Remove instance', 'Select an instance in the Assembly list.')
            return
        self.model.remove_part_instance(iid)
        self.statusBar().showMessage('  removed %s  ' % iid)

    def _browser_import_part(self):
        self._import_file_to_new_part(add_instance_to_assembly=False)

    def _browser_remove_part_named(self, name):
        if not name or name not in self.model.parts:
            return
        n_inst = sum(1 for i in self.model.part_instances if i.part_name == name)
        if n_inst:
            msg = 'Remove part "%s" and %d instance(s) from the assembly?' % (name, n_inst)
        else:
            msg = 'Remove part "%s" from the model?' % name
        if QtWidgets.QMessageBox.question(
                self, 'Remove part', msg,
                QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
                QtWidgets.QMessageBox.No) != QtWidgets.QMessageBox.Yes:
            return
        self.model.remove_part_definition(name)
        self.statusBar().showMessage('  removed part %s  ' % name)

    def _browser_rename_part_named(self, old_name):
        if not old_name or old_name not in self.model.parts:
            return
        text, ok = QtWidgets.QInputDialog.getText(
            self, 'Rename part', 'New part name:', text=old_name)
        if not ok:
            return
        new_name = text.strip()
        if not new_name or new_name == old_name:
            return
        if new_name in self.model.parts:
            QtWidgets.QMessageBox.warning(
                self, 'Rename part', 'A part named "%s" already exists.' % new_name)
            return
        if not self.model.rename_part(old_name, new_name):
            QtWidgets.QMessageBox.warning(self, 'Rename part', 'Could not rename part.')
            return
        self.statusBar().showMessage('  renamed part %s → %s  ' % (old_name, new_name))

    def _browser_rename_instance_id(self, old_id):
        if not old_id:
            return
        text, ok = QtWidgets.QInputDialog.getText(
            self, 'Rename instance', 'New instance id:', text=old_id)
        if not ok:
            return
        new_id = text.strip()
        if not new_id or new_id == old_id:
            return
        if any(i.id == new_id for i in self.model.part_instances):
            QtWidgets.QMessageBox.warning(
                self, 'Rename instance', 'An instance with id "%s" already exists.' % new_id)
            return
        if not self.model.rename_instance(old_id, new_id):
            QtWidgets.QMessageBox.warning(self, 'Rename instance', 'Could not rename instance.')
            return
        self.statusBar().showMessage('  renamed instance %s → %s  ' % (old_id, new_id))

    def _duplicate_instance_with_dialog(self, iid):
        if not iid:
            return
        text, ok = QtWidgets.QInputDialog.getText(
            self, 'Duplicate instance',
            'Offset dx, dy, dz for new instance:',
            text='50, 0, 0')
        if not ok:
            return
        try:
            parts = [float(x.strip()) for x in text.split(',')]
            if len(parts) != 3:
                raise ValueError
        except ValueError:
            QtWidgets.QMessageBox.warning(
                self, 'Duplicate instance', 'Enter three numbers: dx, dy, dz')
            return
        new_id = self.model.duplicate_instance_offset(iid, parts[0], parts[1], parts[2])
        if new_id:
            self.statusBar().showMessage('  added %s  ' % new_id)
        else:
            QtWidgets.QMessageBox.warning(self, 'Duplicate instance', 'Could not duplicate.')

    def _append_terminal_log_line(self, line):
        view = getattr(self, '_terminal_log_view', None)
        if view is None:
            return
        view.appendPlainText(line)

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

    def _clear_toolbar(self, tb):
        for a in tb.actions():
            tb.removeAction(a)

    def _tb_groups(self, tb, *groups):
        first = True
        for g in groups:
            if not g:
                continue
            if not first:
                tb.addSeparator()
            first = False
            for name in g:
                tb.addAction(self._ta[name])

    def _active_results_solution(self):
        session = getattr(self.model, 'out_results', None)
        if session is None:
            return None
        cr = getattr(self.model, 'currentResults', None) or {}
        return cr.get('solution') or session.active_solution

    def _results_is_eigenmodes(self):
        session = getattr(self.model, 'out_results', None)
        if session is None:
            return False
        return session.is_eigenmodes(self._active_results_solution())

    def _results_is_modaldynamic(self):
        session = getattr(self.model, 'out_results', None)
        if session is None:
            return False
        return session.is_modaldynamic(self._active_results_solution())

    def _tb_results_highlight_widgets(self, tb):
        """Toolbar widgets: Highlight nodeset / elementset (results file sets only)."""
        if self._results_nodeset_highlight_tb_action is None:
            self._results_nodeset_highlight_tb_action = tb.addWidget(
                self._results_nodeset_highlight_btn)
        else:
            owner = self._results_nodeset_highlight_tb_action.parentWidget()
            if owner is not None and owner is not tb:
                owner.removeAction(self._results_nodeset_highlight_tb_action)
            tb.addAction(self._results_nodeset_highlight_tb_action)
        if self._results_elementset_highlight_tb_action is None:
            self._results_elementset_highlight_tb_action = tb.addWidget(
                self._results_elementset_highlight_btn)
        else:
            owner = self._results_elementset_highlight_tb_action.parentWidget()
            if owner is not None and owner is not tb:
                owner.removeAction(self._results_elementset_highlight_tb_action)
            tb.addAction(self._results_elementset_highlight_tb_action)
        session = getattr(self.model, 'out_results', None)
        enabled = session is not None
        self._results_nodeset_highlight_btn.setEnabled(enabled)
        self._results_elementset_highlight_btn.setEnabled(enabled)

    def _populate_results_nodeset_highlight_menu(self):
        menu = self._results_nodeset_highlight_menu
        menu.clear()
        session = getattr(self.model, 'out_results', None)
        if session is None:
            menu.addAction('(open a *.out file first)').setEnabled(False)
            return
        names = sorted(session.nodesets.keys())
        if not names:
            menu.addAction('(no nodesets in results)').setEnabled(False)
            return
        for name in names:
            n = len(session.nodesets.get(name) or [])
            act = menu.addAction('%s  (%d nodes)' % (name, n))
            act.triggered.connect(
                lambda checked=False, nm=name: self._apply_results_nodeset_highlight(nm))

    def _populate_results_elementset_highlight_menu(self):
        menu = self._results_elementset_highlight_menu
        menu.clear()
        session = getattr(self.model, 'out_results', None)
        if session is None:
            menu.addAction('(open a *.out file first)').setEnabled(False)
            return
        names = sorted(session.elementsets.keys())
        if not names:
            menu.addAction('(no elementsets in results)').setEnabled(False)
            return
        for name in names:
            n = len(session.elementsets.get(name) or [])
            act = menu.addAction('%s  (%d elements)' % (name, n))
            act.triggered.connect(
                lambda checked=False, nm=name: self._apply_results_elementset_highlight(nm))

    def _apply_results_nodeset_highlight(self, name):
        session = getattr(self.model, 'out_results', None)
        if session is None:
            QtWidgets.QMessageBox.information(
                self, 'Highlight Nodeset', 'Open a *.out results file first.')
            return
        ids = session.nodesets.get(name)
        if ids is None:
            QtWidgets.QMessageBox.warning(
                self, 'Highlight Nodeset', 'Unknown nodeset: %s' % name)
            return
        self.model.results_highlight_elements = set()
        self.model.results_highlight_nodes = set(int(n) for n in ids)
        session.highlight_nodeset_name = name
        n = len(ids)
        kind = 'paired' if name.endswith('_pairs_a') or name.endswith('_pairs_b') else 'declared'
        self.statusBar().showMessage(
            '  Highlight nodeset "%s" (%s, %d nodes)  ' % (name, kind, n))
        print('\n\tHighlight results nodeset "%s": %d node(s)' % (name, n))
        if n <= 200:
            print('\t  %s' % ', '.join(str(i) for i in sorted(ids)))
        self.viewer.update()

    def _apply_results_elementset_highlight(self, name):
        session = getattr(self.model, 'out_results', None)
        if session is None:
            QtWidgets.QMessageBox.information(
                self, 'Highlight Elementset', 'Open a *.out results file first.')
            return
        ids = session.elementsets.get(name)
        if ids is None:
            QtWidgets.QMessageBox.warning(
                self, 'Highlight Elementset', 'Unknown elementset: %s' % name)
            return
        self.model.results_highlight_nodes = set()
        self.model.results_highlight_elements = set(int(e) for e in ids)
        n = len(ids)
        self.statusBar().showMessage(
            '  Highlight elementset "%s" (%d elements)  ' % (name, n))
        print('\n\tHighlight results elementset "%s": %d element(s)' % (name, n))
        self.viewer.update()

    def _tb_results_navigation_row(self, tb):
        """Row 3: eigen animation (if applicable), prev / field selector / next."""
        is_eigen = self._results_is_eigenmodes()
        for name in ('animationonoff', 'animationspeed'):
            self._ta[name].setVisible(is_eigen)
            if is_eigen:
                tb.addAction(self._ta[name])
        if is_eigen:
            tb.addSeparator()
        tb.addAction(self._ta['previousmode'])
        if self._results_solution_combo_action is None:
            self._results_solution_combo_action = tb.addWidget(
                self._results_solution_combo)
        else:
            owner = self._results_solution_combo_action.parentWidget()
            if owner is not None and owner is not tb:
                owner.removeAction(self._results_solution_combo_action)
            tb.addAction(self._results_solution_combo_action)
        if self._results_field_combo_action is None:
            self._results_field_combo_action = tb.addWidget(self._results_field_combo)
        else:
            owner = self._results_field_combo_action.parentWidget()
            if owner is not None and owner is not tb:
                owner.removeAction(self._results_field_combo_action)
            tb.addAction(self._results_field_combo_action)
        tb.addAction(self._ta['nextmode'])
        is_modal = self._results_is_modaldynamic()
        if self._results_modal_plot_btn_action is None:
            self._results_modal_plot_btn_action = tb.addWidget(
                self._results_modal_plot_btn)
        else:
            owner = self._results_modal_plot_btn_action.parentWidget()
            if owner is not None and owner is not tb:
                owner.removeAction(self._results_modal_plot_btn_action)
            tb.addAction(self._results_modal_plot_btn_action)
        self._results_modal_plot_btn.setVisible(is_modal)
        self._results_modal_plot_btn.setEnabled(is_modal)
        self._refresh_results_solution_selector()
        self._refresh_results_field_selector()
        self._update_results_animation_actions()

    def _refresh_results_solution_selector(self):
        """Fill the solution dropdown when a multi-solution *.out* is open."""
        combo = getattr(self, '_results_solution_combo', None)
        if combo is None:
            return
        combo.blockSignals(True)
        combo.clear()
        session = getattr(self.model, 'out_results', None)
        if session is None or not session.solution_names:
            combo.setEnabled(False)
            combo.blockSignals(False)
            return
        active = session.active_solution or session.solution_names[0]
        for name in session.solution_names:
            stype = session.solution_type(name)
            label = name if not stype else '%s (%s)' % (name, stype)
            combo.addItem(label, name)
        idx = session.solution_names.index(active) if active in session.solution_names else 0
        combo.setCurrentIndex(idx)
        combo.setEnabled(len(session.solution_names) > 1)
        combo.blockSignals(False)

    def _on_results_solution_combo_changed(self, index):
        if index < 0:
            return
        combo = getattr(self, '_results_solution_combo', None)
        if combo is None:
            return
        name = combo.itemData(index)
        if name is None:
            name = combo.itemText(index)
        session = getattr(self.model, 'out_results', None)
        if session is None or name == session.active_solution:
            return
        self._set_active_results_solution(str(name))

    def _update_results_animation_actions(self):
        """Show play/pause and speed only for eigenmode results."""
        is_eigen = self._results_is_eigenmodes()
        for name in ('animationonoff', 'animationspeed'):
            act = self._ta.get(name)
            if act is not None:
                act.setVisible(is_eigen)
        if not is_eigen and getattr(self.viewer, 'viewAnimate', False):
            self.viewer.viewAnimate = False
            self.viewer.sync_eigen_animation_timer()

    @staticmethod
    def _format_eigenmode_hz(hz):
        """Human-readable Hz for the mode selector (e.g. ``200`` or ``1.23e+02``)."""
        v = float(hz)
        if abs(v) >= 100.0 or v == 0.0:
            if abs(v - round(v)) < 1e-4 * max(abs(v), 1.0):
                return '%.0f' % v
            return '%.2f' % v
        if abs(v) >= 1.0:
            return '%.2f' % v
        return '%.4g' % v

    def _refresh_results_field_selector(self):
        """Fill the results dropdown (eigenmodes or static field list)."""
        combo = getattr(self, '_results_field_combo', None)
        if combo is None:
            return
        combo.blockSignals(True)
        combo.clear()
        session = getattr(self.model, 'out_results', None)
        if session is None:
            combo.setEnabled(False)
            combo.blockSignals(False)
            return
        cr = self.model.currentResults or {}
        if self._results_is_eigenmodes():
            sol = self._active_results_solution()
            n_modes = session.num_modes(sol)
            freqs = session.eigenfrequencies(sol)
            combo.setEnabled(n_modes > 0)
            for i in range(n_modes):
                hz = freqs[i] if i < len(freqs) else 0.0
                label = 'Mode %d - %s Hz' % (i + 1, self._format_eigenmode_hz(hz))
                combo.addItem(label, ('mode', i))
            m = parse_mode_index(cr.get('subresult'))
            if 0 <= m < combo.count():
                combo.setCurrentIndex(m)
        elif self._results_is_modaldynamic():
            from modal_plot import modal_plot_entries
            sol = self._active_results_solution()
            entries, _time = modal_plot_entries(session, sol)
            combo.setEnabled(bool(entries))
            for ent in entries:
                entity_kind, entity_id, result_key, component, label = ent
                combo.addItem(label, ('modal', entity_kind, entity_id,
                                      result_key, component))
            sel = cr.get('modal_selection')
            if isinstance(sel, (tuple, list)) and len(sel) >= 5:
                target = tuple(sel[:5])
                for i in range(combo.count()):
                    if combo.itemData(i) == target:
                        combo.setCurrentIndex(i)
                        break
            elif combo.count() > 0:
                combo.setCurrentIndex(0)
        else:
            combo.setEnabled(True)
            for result_type, subresult, label in STATIC_DISPLAY_FIELDS:
                combo.addItem(label, (result_type, subresult))
            idx = static_field_index(
                cr.get('result'), cr.get('subresult'))
            if 0 <= idx < combo.count():
                combo.setCurrentIndex(idx)
        combo.blockSignals(False)
        self._update_results_animation_actions()
        plot_btn = getattr(self, '_results_modal_plot_btn', None)
        if plot_btn is not None:
            is_modal = self._results_is_modaldynamic()
            plot_btn.setVisible(is_modal)
            plot_btn.setEnabled(is_modal and combo.isEnabled())

    def _plot_modal_results(self):
        session = getattr(self.model, 'out_results', None)
        if session is None or not self._results_is_modaldynamic():
            QtWidgets.QMessageBox.information(
                self, 'Modal plot', 'Open a ModalDynamic *.out file first.')
            return
        combo = getattr(self, '_results_field_combo', None)
        if combo is None or combo.currentIndex() < 0:
            return
        data = combo.itemData(combo.currentIndex())
        if not isinstance(data, (tuple, list)) or not data or data[0] != 'modal':
            QtWidgets.QMessageBox.information(
                self, 'Modal plot', 'Select a time-history series in the dropdown.')
            return
        _tag, entity_kind, entity_id, result_key, component = data[:5]
        sol = self._active_results_solution()
        try:
            from modal_plot import plot_modal_series
            plot_modal_series(
                session, sol, entity_kind, entity_id, result_key, component,
                parent=self)
            self.statusBar().showMessage(
                '  Plotted %s  ' % combo.currentText())
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self, 'Modal plot', str(exc))

    def _on_results_field_combo_changed(self, index):
        if index < 0:
            return
        data = self._results_field_combo.itemData(index)
        session = getattr(self.model, 'out_results', None)
        if session is None or data is None:
            return
        if self._results_is_eigenmodes():
            if isinstance(data, (tuple, list)) and data and data[0] == 'mode':
                new_m = int(data[1])
            else:
                new_m = int(data)
            self._set_eigenmode_index(new_m, update_combo=False)
            return
        if self._results_is_modaldynamic():
            if isinstance(data, (tuple, list)) and data and data[0] == 'modal':
                cr = dict(self.model.currentResults or {})
                cr['result'] = 'modaldynamic'
                cr['modal_selection'] = tuple(data)
                self.model.currentResults = cr
            return
        if isinstance(data, (tuple, list)) and len(data) >= 2:
            self._apply_static_field(data[0], data[1], update_combo=False)

    def _apply_static_field(self, result_type, subresult, update_combo=True):
        """Switch static results display to a displacement or stress component."""
        session = getattr(self.model, 'out_results', None)
        if session is None or self._results_is_eigenmodes():
            return
        cr = self.model.currentResults or {}
        result_type = str(result_type)
        subresult = str(subresult)
        if result_type == 'stress' and subresult not in STRESS_SUBRESULTS:
            subresult = 'VonMises'
        if result_type == 'displacement':
            subresult = _normalize_displacement_subresult(subresult)
        cr['result'] = result_type
        cr['subresult'] = subresult
        self.model.currentResults = cr
        if result_type == 'stress':
            self.viewer.viewAveraged = False
        else:
            self.viewer.viewAveraged = False
        self.viewer.viewShaded = True
        session._display_dirty = True
        session._results_build_key = None
        if update_combo:
            self._refresh_results_field_selector()
        self.viewer.updateDisplayList()
        self.viewer.update()
        self.statusBar().showMessage(
            '  %s / %s  ' % (cr.get('solution', ''), subresult))

    def set_app_mode(self, mode):
        allowed = ('geometry', 'mesh', 'solutions', 'results')
        if mode == 'solution':
            mode = 'solutions'
        if mode not in allowed:
            return
        # Allow refreshing results toolbars/widgets even when already in
        # results mode (e.g. opening a second *.out file in same session).
        if getattr(self, 'app_mode', None) == mode and mode != 'results':
            return
        self.app_mode = mode
        t1, t2, t3, t4 = (self.main_toolbar1, self.main_toolbar2,
                          self.main_toolbar3, self.main_toolbar4)
        for tb in (t1, t2, t3, t4):
            self._clear_toolbar(tb)
        if mode == 'geometry':
            self._viewer_tool_row4.setVisible(False)
            self._tb_groups(
                t1,
                ['selectpoint', 'selectlines', 'selectfaces', 'selectpartpick', 'distance'],
                ['resetview', 'centerview', 'origin'],
                ['shaded', 'wireframe', 'showseeds'],
            )
            self._tb_groups(
                t2,
                ['asm_set_active', 'asm_translate', 'asm_rotate', 'asm_remove'],
                ['asm_mate', 'asm_dist', 'asm_conc', 'asm_par', 'asm_solve'],
            )
            self._tb_groups(
                t3,
                ['seedlines', 'seedpart', 'meshfaces', 'meshpart'],
                ['touchlock', 'spiderlock'],
            )
        elif mode == 'mesh':
            self._viewer_tool_row4.setVisible(False)
            self._tb_groups(
                t1,
                ['selectpoint', 'selectlines', 'selectfaces', 'selectpartpick',
                 'selectnodes', 'selectelements'],
                ['highlightnode', 'highlightelement', 'highlightnodeset', 'highlightelementset'],
                ['getinfo', 'distance'],
                ['resetview', 'centerview', 'origin'],
                ['shaded', 'wireframe'],
                ['nodesview', 'hide', 'show'],
            )
            self._tb_groups(
                t2,
                ['newmesh', 'node', 'element', 'nodeset', 'elementset'],
                ['fusenodes', 'copynodes', 'movenodes'],
                ['extrude', 'insert', 'convert', 'copy', 'mirrorcopy', 'move', 'rotate', 'resizeelements'],
            )
            self._tb_groups(
                t3,
                ['pointmass', 'splitbeams', 'beamorient'],
                ['material', 'section', 'beamsection', 'applySection'],
            )
        elif mode == 'solutions':
            self._viewer_tool_row4.setVisible(False)
            self._tb_groups(
                t1,
                ['selectpoint', 'selectlines', 'selectfaces', 'selectpartpick'],
                ['resetview', 'centerview', 'origin'],
                ['shaded', 'wireframe', 'nodesview'],
            )
            self._tb_groups(
                t2,
                ['currentsolution', 'static', 'eigenmodes', 'modal', 'plastic', 'heattransfer'],
                ['newsolfile', 'runsolver'],
            )
            self._tb_groups(
                t3,
                ['displacement'],
                ['uniformload', 'concentratedload', 'pressureload', 'distributedload',
                 'torqueload', 'gravityload', 'dynamicload'],
            )
        else:
            self._viewer_tool_row4.setVisible(False)
            self._clear_toolbar(t1)
            t1.addAction(self._ta['resultview'])
            t1.addSeparator()
            self._tb_results_highlight_widgets(t1)
            self._tb_groups(
                t1,
                ['resetview', 'centerview'],
                ['shaded', 'wireframe', 'origin', 'nodesview', 'meshtree'],
            )
            self._tb_groups(
                t2, ['scalefactor', 'eigenref', 'scalediagram', 'average', 'stresslimits'])
            self._tb_results_navigation_row(t3)
        self.refreshModelTrees()

    # File operations
    # ---------------
    def _confirm_discard_changes(self):
        if not getattr(self.model, 'modified', False):
            return True
        ans = QtWidgets.QMessageBox.question(
            self, 'Unsaved changes',
            'Save changes to the current model before continuing?',
            QtWidgets.QMessageBox.Save | QtWidgets.QMessageBox.Discard | QtWidgets.QMessageBox.Cancel,
            QtWidgets.QMessageBox.Save)
        if ans == QtWidgets.QMessageBox.Cancel:
            return False
        if ans == QtWidgets.QMessageBox.Save:
            if not self.saveFile():
                return False
        return True

    def _replace_model(self, new_model, reset_view=True):
        self.model = new_model
        self.viewer.model = new_model
        if any(
                getattr(p, 'lines', None) or (
                    getattr(p, 'mesh', None)
                    and getattr(p.mesh, 'elements', None)
                )
                for p in new_model.parts.values()
        ):
            new_model._display_needs_rebuild = True
        if reset_view:
            self.viewer.viewAssembly = False
            self.viewer.viewGeometry = True
            self.viewer.viewMesh = False
            self.viewer.reset_scene_display()
        if getattr(self, '_model_name_edit', None):
            self._model_name_edit.setText(new_model.name)
        self.refreshModelTrees()
        self.viewer.updateDisplayList()
        self.viewer.update()
        self._update_window_title()

    def newModel(self):
        if not self._confirm_discard_changes():
            return
        model = FEmodel(self)
        model.name = 'New Model'
        model.file_path = None
        model.modified = False
        self._replace_model(model)
        self.set_app_mode('geometry')
        self.statusBar().showMessage('  new model  ')

    def clearModel(self):
        if not self._confirm_discard_changes():
            return
        keep_name = self.model.name
        self.model.reset_session_content(name=keep_name, clear_file_path=True)
        self.viewer.reset_scene_display()
        self.refreshModelTrees()
        self.viewer.updateDisplayList()
        self.viewer.update()
        self._update_window_title()
        self.set_app_mode('geometry')
        self.statusBar().showMessage('  model cleared  ')

    def openResultsFile(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self,
            'Open results',
            './',
            'Solver results (*.out);;All files (*)',
        )
        if not path:
            return
        try:
            self._run_with_status_dialog(
                title='Open results',
                intro='Loading results file and preparing viewer...',
                work_fn=lambda append: self._load_out_results(path, append_log=append),
            )
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self, 'Open results', str(exc))
            print('\n\tOpen results failed:', exc)

    def _make_status_dialog(self, title, intro):
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle(title)
        dlg.setWindowModality(QtCore.Qt.WindowModal)
        dlg.setMinimumWidth(560)
        dlg.setMaximumWidth(760)
        dlg.setWindowFlags(
            dlg.windowFlags() & ~QtCore.Qt.WindowContextHelpButtonHint
        )
        lay = QtWidgets.QVBoxLayout(dlg)
        lbl = QtWidgets.QLabel(intro)
        lbl.setWordWrap(True)
        lay.addWidget(lbl)
        log = QtWidgets.QPlainTextEdit()
        log.setReadOnly(True)
        log.setMaximumBlockCount(300)
        lay.addWidget(log, 1)
        bar = QtWidgets.QProgressBar()
        bar.setRange(0, 0)  # indeterminate
        bar.setStyleSheet(
            'QProgressBar {'
            '  border: 1px solid #707070;'
            '  border-radius: 5px;'
            '  background: #ececec;'
            '  text-align: center;'
            '}'
            'QProgressBar::chunk {'
            '  background-color: #3d7ea6;'
            '  border-radius: 4px;'
            '}'
        )
        lay.addWidget(bar)
        return dlg, log, bar

    def _run_with_status_dialog(self, title, intro, work_fn):
        dlg, log, _bar = self._make_status_dialog(title, intro)

        def append(line):
            txt = str(line or '').rstrip()
            if not txt:
                return
            log.appendPlainText(txt)
            try:
                sys.__stdout__.write(txt + '\n')
                sys.__stdout__.flush()
            except Exception:
                pass
            QtWidgets.QApplication.processEvents(QtCore.QEventLoop.AllEvents, 25)

        class _DialogStream(io.TextIOBase):
            def __init__(self, cb):
                self._cb = cb
                self._buf = ''

            def write(self, s):
                if not s:
                    return 0
                self._buf += str(s)
                while '\n' in self._buf:
                    line, self._buf = self._buf.split('\n', 1)
                    self._cb(line)
                return len(s)

            def flush(self):
                if self._buf:
                    self._cb(self._buf)
                    self._buf = ''

        stream = _DialogStream(append)
        dlg.show()
        QtWidgets.QApplication.processEvents(QtCore.QEventLoop.AllEvents, 25)
        viewer = getattr(self, 'viewer', None)
        if viewer is not None:
            viewer._suspend_results_rebuild = True
        try:
            with contextlib.redirect_stdout(stream), contextlib.redirect_stderr(stream):
                work_fn(append)
            append('Done.')
        finally:
            if viewer is not None:
                viewer._suspend_results_rebuild = False
            stream.flush()
            dlg.close()

    def _load_out_results(self, path, append_log=None):
        log = append_log or (lambda _msg: None)
        from result_io import load_out_file
        log('Reading file: %s' % os.path.basename(path))
        t0 = time.perf_counter()
        t = t0

        payload = load_out_file(path)
        t1 = time.perf_counter()
        log('  [timing] load_out_file: %.1f ms' % ((t1 - t) * 1000.0))
        t = t1

        part = import_out_payload(self.model, payload, path)
        session = getattr(self.model, 'out_results', None)
        t2 = time.perf_counter()
        log('  [timing] import_out_payload: %.1f ms' % ((t2 - t) * 1000.0))
        t = t2

        if session is not None:
            log('  [info] solutions=%d, nodes=%d, elements=%d, active=%s' % (
                len(session.solution_names),
                len(session.mesh.nodes),
                len(session.mesh.elements),
                session.active_solution,
            ))

        log('Attached results to model.')
        log('Switching viewer to results mode...')
        self.btnViewResultAction(rebuild=False)
        t3 = time.perf_counter()
        log('  [timing] switch_to_results_mode: %.1f ms' % ((t3 - t) * 1000.0))
        t = t3
        self.viewer.viewShaded = True
        self.viewer.viewWireframe = False
        if session is not None and session.is_eigenmodes(session.active_solution):
            self.viewer.viewAveraged = False
            self.viewer.viewFrame = 0
            # Fast-first-open path: show wireframe mode shape immediately.
            self.viewer.viewWireframe = True
            self.viewer.viewShaded = False
            self.viewer.sync_eigen_animation_timer()
            log('Eigenmodes detected: %s' % session.active_solution)
        else:
            self.viewer.viewAveraged = (
                self.model.currentResults.get('result') == 'stress')
        if not self.viewer.modelCentered:
            log('Centering model...')
            self.centerModel()
            t4 = time.perf_counter()
            log('  [timing] center_model: %.1f ms' % ((t4 - t) * 1000.0))
            t = t4
        log('Refreshing result selectors...')
        self._refresh_results_solution_selector()
        self._refresh_results_field_selector()
        self._update_results_animation_actions()
        t5 = time.perf_counter()
        log('  [timing] refresh_selectors: %.1f ms' % ((t5 - t) * 1000.0))
        t = t5
        log('Building first display frame...')
        self.viewer.updateDisplayList()
        t6 = time.perf_counter()
        log('  [timing] updateDisplayList(first frame): %.1f ms' % ((t6 - t) * 1000.0))
        t = t6
        self.viewer.update()
        t7 = time.perf_counter()
        log('  [timing] viewer.update: %.1f ms' % ((t7 - t) * 1000.0))
        log('  [timing] total open-results pipeline: %.1f ms' % ((t7 - t0) * 1000.0))
        log('First display frame ready.')
        self.statusBar().showMessage(
            '  Results: %s (%s) scale %.3g  ' % (
                os.path.basename(path),
                session.active_solution,
                self.model.scale_factor,
            ))
        print('\n\tLoaded results:', path)
        print('\t  Solutions:', ', '.join(session.solution_names))
        print('\t  Nodes:', len(session.mesh.nodes),
              '  Elements:', len(session.mesh.elements))
        if session is not None:
            n_tl = sum(
                1 for c in session.constraints_meta
                if c.get('type') == 'TouchLock')
            print('\t  Nodesets:', len(session.nodesets),
                  '  Elementsets:', len(session.elementsets),
                  '  TouchLock:', n_tl)
            if session.sets_source:
                print('\t  Sets source:', session.sets_source)
        self.refreshModelTrees()

    def openFile(self):
        if not self._confirm_discard_changes():
            return
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, 'Open model', './', 'Model files (*.mod)')
        if not path:
            return
        try:
            loaded = load_model_from_mod(path, self)
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self, 'Open model', str(exc))
            return
        self._replace_model(loaded)
        self.set_app_mode('geometry')
        self.statusBar().showMessage('  opened %s  ' % path)
        note = getattr(loaded, '_mod_load_note', None)
        if note:
            QtWidgets.QMessageBox.information(self, 'Open model', note)

    def saveFile(self):
        path = getattr(self.model, 'file_path', None)
        if not path:
            path, _ = QtWidgets.QFileDialog.getSaveFileName(
                self, 'Save model', './', 'Model files (*.mod)')
            if not path:
                return False
            if not path.lower().endswith('.mod'):
                path += '.mod'
        try:
            save_model_to_mod(self.model, path)
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self, 'Save model', str(exc))
            return False
        self._update_window_title()
        self.statusBar().showMessage('  saved %s  ' % path)
        return True
    def importFrom(self):
        '''
    Import meshes, solutions, boundaries, loads, 
    elementsets and nodesets from a *.sol file,
    *.out file or *.mesh file with the help of PyQt's
    built-in QFileDialog class. 
    '''
        self._import_file_to_new_part(add_instance_to_assembly=True)

    def _allocate_part_name(self, desired):
        desired = (desired or '').strip() or 'part'
        if desired not in self.model.parts:
            return desired
        n = 2
        while '%s-%d' % (desired, n) in self.model.parts:
            n += 1
        return '%s-%d' % (desired, n)

    def _import_file_to_new_part(self, add_instance_to_assembly=False):
        filename = QtWidgets.QFileDialog.getOpenFileName(self, 'Import file', './')[0]
        if not filename:
            return None

        is_step = (
            filename[-4:] in ['.stp', '.STP']
            or filename[-5:] in ['.step', '.STEP'])

        if is_step:
            imported = import_step_file_as_parts(filename, self.model.mesher)
            if not imported:
                return None
            created = []
            for p in imported:
                name = self._allocate_part_name(p.name)
                p.name = name
                self.model.parts[name] = p
                created.append(name)
            self.model.setCurrentPart(created[0])
            if add_instance_to_assembly:
                for name in created:
                    self.model.add_part_instance(name)
            else:
                self.refreshModelTrees()
            self.centerModel()
            self.viewAngled()
            if len(created) > 1:
                self.statusBar().showMessage(
                    '  imported %d parts from STEP  ' % len(created))
            return created[0]

        if filename[-4:] == '.out':
            try:
                self._run_with_status_dialog(
                    title='Import results',
                    intro='Loading results file and preparing viewer...',
                    work_fn=lambda append: self._load_out_results(
                        filename, append_log=append),
                )
                part = getattr(self.model, 'results_part', None)
                if part is None:
                    return None
                return part.name
            except Exception as exc:
                QtWidgets.QMessageBox.warning(self, 'Import results', str(exc))
                return None

        part_name = 'part-' + str(len(self.model.parts) + 1)
        self.model.parts[part_name] = Part(part_name)
        self.model.parts[part_name].mesher = self.model.mesher

        if filename[-4:] == '.sol':
            self.model.parts[part_name].importMesh(filename)
        elif filename[-4:] == '.bdf':
            self.model.parts[part_name].importMesh(filename)
        elif filename[-4:] == '.inp':
            self.model.parts[part_name].importMesh(filename)
        elif filename[-4:] == '.dat':
            self.model.parts[part_name].importMesh(filename)
        elif filename[-4:] == '.mdl':
            print('\n\tImport from *.mdl file not ready.')
        else:
            print('\n\tUnknown file type. Accepted files are:')
            print('\t*.sol, *.bdf, *.inp, *.dat, *.STP, *.STEP, *.mdl')

        self.model.setCurrentPart(part_name)
        if add_instance_to_assembly:
            self.model.add_part_instance(part_name)
        else:
            self.refreshModelTrees()
        self.centerModel()
        self.viewAngled()
        return part_name

    def assemblySetActiveInstance(self):
        if not self.model.part_instances:
            print('\n\tNo instances in the assembly.')
            return
        labels = ['%s  (%s)' % (inst.id, inst.part_name) for inst in self.model.part_instances]
        choice, ok = QtWidgets.QInputDialog.getItem(self, 'Active instance', 'Instance:', labels, 0, False)
        if not ok:
            return
        idx = labels.index(choice)
        iid = self.model.part_instances[idx].id
        self.model.set_active_instance(iid)
        self.statusBar().showMessage('  active: %s  ' % iid)

    def assemblyTranslateActiveInstance(self):
        inst = self.model.get_active_instance()
        if inst is None:
            print('\n\tNo active instance. Use Geometry > Set active instance or the Assembly tree.')
            return
        text, ok = QtWidgets.QInputDialog.getText(self, 'Translate instance',
                                                    'dx, dy, dz (comma-separated, model units):',
                                                    text='10, 0, 0')
        if not ok:
            return
        try:
            parts = [float(x.strip()) for x in text.split(',')]
            if len(parts) != 3:
                raise ValueError
        except ValueError:
            print('\n\tEnter three numbers: dx, dy, dz')
            return
        self.model.translate_active_instance(parts[0], parts[1], parts[2])

    def assemblyRotateActiveInstance(self):
        inst = self.model.get_active_instance()
        if inst is None:
            print('\n\tNo active instance. Select an instance in the Assembly tree or use Geometry > Set active instance.')
            return
        axes = ['X (world)', 'Y (world)', 'Z (world)']
        axis_choice, ok = QtWidgets.QInputDialog.getItem(
            self, 'Rotate instance', 'Axis:', axes, 2, False)
        if not ok:
            return
        axis_key = 'xyz'[axes.index(axis_choice)]
        text, ok = QtWidgets.QInputDialog.getText(
            self, 'Rotate instance', 'Angle (degrees, right-hand rule):', text='90')
        if not ok:
            return
        try:
            angle = float(text.strip().replace(',', '.'))
        except ValueError:
            print('\n\tEnter a numeric angle in degrees.')
            return
        if self.model.rotate_active_instance(angle, axis_key):
            self.statusBar().showMessage('  rotated %s  ' % inst.id)

    def assemblyDuplicateActiveInstance(self):
        inst = self.model.get_active_instance()
        if inst is None:
            print('\n\tNo active instance.')
            return
        self._duplicate_instance_with_dialog(inst.id)

    def assemblyRemoveActiveInstance(self):
        inst = self.model.get_active_instance()
        if inst is None:
            print('\n\tNo active instance.')
            return
        self.model.remove_part_instance(inst.id)
        print('\n\tRemoved instance', inst.id)

    def exportMesh(self):
        print('NOT READY!')

    def quickSaveFile(self):
        if not self.saveFile():
            return



    # Specify what can be selected
    # using the mouse pointer
    # -----------------------------
    def selectPoint(self):
        '''
    Set mouse pointer to select geometry points (vertices).
    '''
        self.model.selectOption = 'point'
        self.viewer.updateSelected()
        self.statusBar().showMessage('  Selecting... points' )

    def selectPickPart(self):
        '''
    Set mouse pointer to select part instances in the assembly.
    '''
        self.model.selectOption = 'part'
        self.viewer.updateSelected()
        self.statusBar().showMessage('  Selecting... part instances' )

    def selectNodes(self):
        '''
    Set mouse pointer to select nodes.
    '''
        if self.model.elementsSelected:
            self.viewer.updateSelected()
        self.model.selectOption = 'nodes'
        self.statusBar().showMessage('  Selecting... nodes' )

    def selectElements(self):
        '''
    Set mouse pointer to select elements.
    '''
        if self.model.nodesSelected:
            self.viewer.updateSelected()
        self.model.selectOption = 'elements'
        self.statusBar().showMessage('  Selecting... elements' )        

    def selectLines(self):
        '''
    Set mouse pointer to select lines.
    '''
        if self.model.linesSelected:
            self.viewer.updateSelected()
        self.model.selectOption = 'lines'
        self.statusBar().showMessage('  Selecting... lines' )

    def selectFaces(self):
        '''
    Set mouse pointer to select faces.
    '''
        if self.model.facesSelected:
            self.viewer.updateSelected()
        self.model.selectOption = 'faces'
        self.statusBar().showMessage('  Selecting... faces' )



    def getNodeElementInfo(self):
        from selection_measure import print_node_element_info
        print_node_element_info(self.model)


    def deleteItem(self):
        print('NOT READY!')




    # Change how the mesh and geometry is viewed
    # ------------------------------------------
    def nodesView(self):
        '''
    Toggle visibility of nodes on and off
    '''
        if self.viewer.viewNodes == True:
            self.viewer.viewNodes = False
        else:
            self.viewer.viewNodes = True
        self.viewer.update()

    def showSeedsView(self):
        '''Toggle display of line seeds on geometry.'''
        self.viewer.viewSeeds = not getattr(self.viewer, 'viewSeeds', False)
        self.viewer.update()
        state = 'on' if self.viewer.viewSeeds else 'off'
        self.statusBar().showMessage('  show seeds %s  ' % state)
    def wireframeView(self):
        '''
    Change to wireframe view.
    '''
        self.viewer.viewShaded = False
        self.viewer.viewWireframe = True
        self.viewer.update()

    def cycleMeshWireframeMode(self):
        '''
    Cycle part volume-mesh wireframe: skin / surface / full.
    '''
        part = self.model.currentPart
        if part is None:
            self.statusBar().showMessage('  no active part  ')
            return
        modes = ('skin', 'surface', 'full')
        try:
            idx = modes.index(part.mesh_wireframe_mode)
        except ValueError:
            idx = 0
        part.mesh_wireframe_mode = modes[(idx + 1) % len(modes)]
        if part.mesh and len(part.mesh.elements) > 0:
            part.generateDisplayLists('mesh')
            self.viewer.updateDisplayList()
        if self.viewer.viewMesh:
            self.viewer.viewWireframe = True
            self.viewer.viewShaded = False
        self.viewer.update()
        self.statusBar().showMessage(
            '  mesh wireframe: %s  ' % part.mesh_wireframe_mode)

    def _iter_selected_faces(self):
        for face in self.model.selected_faces.values():
            yield face

    def _selected_face_specs(self, part=None):
        '''Build face spec dicts from the current face selection.'''
        specs = []
        for key, face in self.model.selected_faces.items():
            if isinstance(key, tuple) and len(key) >= 2:
                iid, fid = key[0], int(key[1])
                inst = self.model._part_instance_by_id(iid)
                pname = inst.part_name if inst is not None else None
                if pname is None and part is not None:
                    pname = part.name
            else:
                fid = int(key) if isinstance(key, int) else int(face.number)
                pname = part.name if part is not None else (
                    self.model.currentPart.name if self.model.currentPart else None)
                iid = self.model.instance_id_for_part(pname) if pname else None
            if pname is None:
                continue
            specs.append({
                'part_name': pname,
                'face_id': fid,
                'instance_id': iid,
            })
        return specs

    def applyGeometryFixedOnSelectedFaces(self):
        '''
    Attach a fixed-BC marker to each selected face (geometry id).
    Nodesets are rebuilt when the part is meshed or via build_nodesets_from_geometry.
    '''
        part = self.model.currentPart
        if part is None:
            QtWidgets.QMessageBox.information(self, 'Fix faces', 'No active part.')
            return
        if not self.model.facesSelected:
            QtWidgets.QMessageBox.information(
                self, 'Fix faces', 'Select one or more faces in geometry mode first.')
            return
        if not part.mesh or not part.mesh.nodes:
            QtWidgets.QMessageBox.warning(
                self, 'Fix faces',
                'Part must be volume-meshed. Use Mesh Part, then apply displacement BCs.')
            return
        specs = self._selected_face_specs(part)
        try:
            bc = self.model.add_displacement_on_faces(specs, [1, 2, 3], 0.0)
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self, 'Fix faces', str(exc))
            return
        n = len(self.model._boundary_face_entries(bc.geometry))
        names = [
            str(getattr(part.faces[int(f['face_id'])], 'stable_id', f['face_id']))
            for f in self.model._boundary_face_entries(bc.geometry)]
        print('\n\tGeometry fixed BC %s on face(s): %s' % (bc.name, ', '.join(names)))
        self.viewer.viewBoundaries = True
        self.viewer.update()
        self.statusBar().showMessage(
            '  fixed (zero displacement) BC on %d face(s)  ' % n)
    def shadedView(self):
        '''
    Change to shaded view.
    '''
        self.viewer.viewShaded = True
        self.viewer.viewWireframe = False
        self.viewer.update()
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

    def selectPart(self):
        print('NOT READY!')
    def selectActiveFESolution(self):
        if not getattr(self.model, 'fe_solutions', None):
            QtWidgets.QMessageBox.information(
                self, 'Current solution', 'No FE solutions are defined.')
            return
        ids = list(self.model.fe_solutions.keys())
        labels = [self.model.fe_solutions[sid].get('label', sid) for sid in ids]
        active = self.model.active_solution_id or ids[0]
        idx0 = ids.index(active) if active in ids else 0
        choice, ok = QtWidgets.QInputDialog.getItem(
            self,
            'Current solution',
            'Active FE solution:',
            labels,
            idx0,
            False,
        )
        if not ok:
            return
        sid = ids[labels.index(choice)]
        self.model.set_active_solution(sid)
        self.refreshModelTrees()
        self.viewer.updateDisplayList()
        self.viewer.update()
        self.statusBar().showMessage(
            '  Active FE solution: %s  ' % self.model.fe_solutions[sid].get('label', sid))
    def selectSolution(self):
        session = getattr(self.model, 'out_results', None)
        if session is None:
            QtWidgets.QMessageBox.information(
                self, 'Current solution', 'Open a *.out results file first.')
            return
        if len(session.solution_names) < 2:
            QtWidgets.QMessageBox.information(
                self, 'Current solution',
                'Only one solution in file: %s' % session.active_solution)
            return
        choice, ok = QtWidgets.QInputDialog.getItem(
            self,
            'Current solution',
            'Solution:',
            session.solution_names,
            session.solution_names.index(session.active_solution),
            False,
        )
        if not ok:
            return
        self._set_active_results_solution(str(choice))

    def selectResult(self):
        if getattr(self.model, 'out_results', None) is None:
            QtWidgets.QMessageBox.information(
                self, 'Current result', 'Open a *.out results file first.')
            return
        if self._results_is_modaldynamic():
            self._plot_modal_results()
            return
        combo = getattr(self, '_results_field_combo', None)
        if combo is not None and combo.isEnabled():
            combo.showPopup()
            return
        self.selectSolution()

    def showElements(self):
        print('NOT READY!')
    def hideElements(self):
        print('NOT READY!')
    def showMeshTree(self):
        print('NOT READY!')
    def viewAssembly(self):
        print('NOT READY!')



    # Camera manipulations
    # --------------------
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
        if e.key() == QtCore.Qt.Key_P and e.modifiers() == QtCore.Qt.NoModifier:
            self.viewer._toggle_pick_debug_volume()
            e.accept()
            return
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
    def centerModel(self):
        '''
    Center/fit the model in the viewer.
    '''
        self.viewer.updateDisplayList()
        # Eigenmodes: keep fit fast by using undeformed mesh bounds directly.
        session = getattr(self.model, 'out_results', None)
        cr = getattr(self.model, 'currentResults', None) or {}
        if (self.viewer.viewResults and session is not None
                and cr.get('result') == 'modeshapes'):
            mesh = getattr(session, 'mesh', None)
            if mesh is not None and getattr(mesh, 'nodes', None):
                bbox = getattr(mesh, '_cached_bbox', None)
                if bbox is None:
                    xs = []
                    ys = []
                    zs = []
                    for n in mesh.nodes.values():
                        xs.append(float(n.coord[0]))
                        ys.append(float(n.coord[1]))
                        zs.append(float(n.coord[2]))
                    bbox = (
                        [min(xs), min(ys), min(zs)],
                        [max(xs), max(ys), max(zs)],
                    )
                    mesh._cached_bbox = bbox
                vmin, vmax = bbox
                scope = {'min': list(vmin), 'max': list(vmax)}
                radius = max(
                    vmax[0] - vmin[0],
                    vmax[1] - vmin[1],
                    vmax[2] - vmin[2],
                    1e-6,
                ) * 0.5
                self.viewer.currentDisplayList['view_scope'] = scope
                self.viewer.currentDisplayList['view_radius'] = radius
                part = getattr(self.model, 'results_part', None)
                if part is not None:
                    part.view_scope = scope
                    part.view_radius = radius
        scope = self.viewer.currentDisplayList.get('view_scope') or {}
        vmin = scope.get('min')
        vmax = scope.get('max')
        if not vmin or not vmax:
            return
        self.viewer.modelCentered = True
        self.viewer.coordSys0_centered = CoordSys3D(
            Point3D(
                -(vmax[0] + vmin[0]) / 2.0,
                -(vmax[1] + vmin[1]) / 2.0,
                -(vmax[2] + vmin[2]) / 2.0,
            ),
            Vector3D(1., 0., 0.),
            Vector3D(0., 1., 0.),
        )

    def resetViewFit(self):
        """Reset camera and fit model in view."""
        self.centerModel()
        self.viewer.camera.reset()
        self.viewer.update()
    def viewLeft(self):
        '''
    View model from the left.
    '''
        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Left')
        self.viewer.camera.position = Point3D(-distanceFromTarget*0.707,0,0)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()
    def viewFront(self):
        '''
    View model from the front.
    '''
        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Front')
        self.viewer.camera.position = Point3D(0,0,distanceFromTarget*0.707)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()
    def viewRight(self):
        '''
    View model from the right.
    '''
        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Right')
        self.viewer.camera.position = Point3D(distanceFromTarget*0.707,0,0)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()
    def viewBack(self):
        '''
    View model from the back.
    '''
        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Back')
        self.viewer.camera.position = Point3D(0,0,-distanceFromTarget*0.707)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()
    def viewOver(self):
        '''
    View model from above.
    '''
        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Over')
        self.viewer.camera.position = Point3D(0,distanceFromTarget*0.707,0)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = Vector3D(0,0,-1)
    def viewUnder(self):
        '''
    View model from under.
    '''
        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Under')
        self.viewer.camera.position = Point3D(0,-distanceFromTarget*0.707,0)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = Vector3D(0,0,1)
    def viewAngled(self):
        '''
    View model at an angle.
    '''
        self.centerModel()
        tangent = math.tan( self.viewer.camera.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.viewer.camera.sceneRadius / tangent
        print('\n\tView Angled')
        self.viewer.camera.position = Point3D(0.505*distanceFromTarget,0.505*distanceFromTarget,0.505*distanceFromTarget)
        self.viewer.camera.target = Point3D(0,0,0)
        self.viewer.camera.up = self.viewer.camera.ground.returnCopy()








    def seedLines(self):
        '''
    Seed selected lines with input from
    the user using a dialog box.
    '''
        if self.model.linesSelected:
            elm_size = 5.
            text, ok = QtWidgets.QInputDialog.getText(self, 'Seed Lines', 'Element size:', text=str(elm_size))
            if ok and (len(self.model.selected_lines) != 0):
                try:
                    elm_size = float(text)
                except ValueError:
                    print(f'\n\tWARNING!!! {text} is not a valid element size')
                else:
                    for l in self.model.selected_lines:
                        self.model.mesher.seedLine(self.model.selected_lines[l],float(text))
                for e in self.model.currentPart.edges:
                    self.model.currentPart.edges[e].updateSeeds()
                self.model.currentPart.generateDisplayLists('geometry',False,False,True)
                self.viewer.updateDisplayList()
        else:
            print('\n\tNo lines selected.')
    def seedPart(self):
        '''
    Seed selected part with input from
    the user using a dialog box.
    '''
        if self.model.currentPart == None:
            print('\n\tNo part currently selected.')
        else:
            elm_size = 5.
            text, ok = QtWidgets.QInputDialog.getText(self, 'Seed Geometry', 'Element size:', text=str(elm_size))
            if ok:
                try:
                    elm_size = float(text)
                except ValueError:
                    print(f'\n\tWARNING!!! {text} is not a valid element size')
                else:
                    for l in self.model.currentPart.lines:
                        self.model.mesher.seedLine(self.model.currentPart.lines[l],float(text))
                for e in self.model.currentPart.edges:
                    self.model.currentPart.edges[e].updateSeeds()
                self.model.currentPart.generateDisplayLists('geometry',False,False,True)
                self.viewer.updateDisplayList()
    def meshFaces(self):
        '''
    Mesh selected faces with input from
    the user using a dialog box.
    '''
        if len(self.model.selected_faces) == 0:
            print('\n\tNo face currently selected.')
        else:
            elm_size = 5.
            text, ok = QtWidgets.QInputDialog.getText(self, 'Mesh Selected Faces', 'Face element size:', text=str(elm_size))
            if ok:
                try:
                    elm_size = float(text)
                except ValueError:
                    print(f'\n\tWARNING!!! {text} is not a valid element size')
                else:
                    for f in self.model.selected_faces:
                        self.model.mesher.meshFace(self.model.selected_faces[f],seeded=True,element_size=float(text))
                        self.model.currentPart.generateDisplayLists('mesh')
                        self.btnViewMeshAction()
    def meshPart(self):
        '''
    Mesh current part with Gmsh (TET4 or TET10) using line seeds and STEP geometry.
    '''
        if self.model.currentPart == None:
            print('\n\tNo part currently selected.')
            return
        part = self.model.currentPart
        if not getattr(part, 'step_source_path', None):
            QtWidgets.QMessageBox.warning(
                self,
                'Mesh Part',
                'This part has no STEP source file.\n'
                'Import geometry from a STEP file before volume meshing.',
            )
            return

        elm_size = 5.0
        text, ok = QtWidgets.QInputDialog.getText(
            self, 'Mesh Current Part',
            'Global element size (lines without seeds use this):',
            text=str(elm_size),
        )
        if not ok:
            return
        try:
            elm_size = float(text)
        except ValueError:
            print(f'\n\tWARNING!!! {text} is not a valid element size')
            return

        order_reply = QtWidgets.QMessageBox.question(
            self,
            'Element order',
            'Use 10-node quadratic tetrahedra (TET10)?\n\n'
            'Yes = TET10\nNo = TET4',
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.Yes,
        )
        element_order = 2 if order_reply == QtWidgets.QMessageBox.Yes else 1

        progress = GmshProgressDialog(self)
        progress.set_progress(0, 'Preparing...')
        progress.show()
        progress_cb = make_gmsh_progress_callback(progress)

        try:
            self.model.mesher.meshSolid(
                part,
                elm_size,
                element_order=element_order,
                progress_cb=progress_cb,
                model=self.model,
            )
        except Exception as exc:
            progress.close()
            print('\n\tVolume meshing failed: %s' % exc)
            QtWidgets.QMessageBox.critical(
                self,
                'Mesh Part',
                'Volume meshing failed:\n%s' % exc,
            )
            return

        progress.set_progress(100, 'Done.')
        progress.close()

        n_el = len(part.mesh.elements)
        n_nd = len(part.mesh.nodes)
        n_matched = sum(
            1 for f in part.faces.values() if getattr(f, 'gmsh_surface_tag', None) is not None
        )
        etype = 'TET10' if element_order >= 2 else 'TET4'
        print(
            f'\n\tMeshed part "{part.name}" with Gmsh: {n_el} {etype} elements, '
            f'{n_nd} nodes, {n_matched}/{len(part.faces)} faces linked to Gmsh surfaces'
        )
        part.generateDisplayLists('mesh')
        self.viewer.updateDisplayList()
        self.refreshModelTrees()
        self.btnViewMeshAction()
        self.statusBar().showMessage(
            '  meshed %s: %d %s elements, %d nodes  ' % (part.name, n_el, etype, n_nd)
        )



    def highlightNode(self):
        print('NOT READY!')
    def highlightElement(self):
        print('NOT READY!')
    def highlightNodeSet(self):
        if getattr(self, 'app_mode', '') == 'results':
            if getattr(self.model, 'out_results', None) is None:
                QtWidgets.QMessageBox.information(
                    self, 'Highlight Nodeset', 'Open a *.out results file first.')
                return
            self._populate_results_nodeset_highlight_menu()
            self._results_nodeset_highlight_btn.showMenu()
            return
        print('\n\tHighlight Nodeset: use Results mode with an open *.out file, '
              'or assign nodesets on the part in Mesh mode.')

    def highlightElementSet(self):
        if getattr(self, 'app_mode', '') == 'results':
            if getattr(self.model, 'out_results', None) is None:
                QtWidgets.QMessageBox.information(
                    self, 'Highlight Elementset', 'Open a *.out results file first.')
                return
            self._populate_results_elementset_highlight_menu()
            self._results_elementset_highlight_btn.showMenu()
            return
        print('\n\tHighlight Elementset: use Results mode with an open *.out file.')
    def createNode(self):
        print('NOT READY!')
    def moveNodes(self):
        print('NOT READY!')
    def fuseNodes(self):
        print('NOT READY!')
    def createPointMass(self):
        print('NOT READY!')
    def createElements(self):
        print('NOT READY!')
    def extrudeElements(self):
        print('NOT READY!')
    def convertElements(self):
        print('NOT READY!')
    def insertElements(self):
        print('NOT READY!')
    def splitBeams(self):
        print('NOT READY!')
    def beamOrientation(self):
        print('NOT READY!')
    def createNewMesh(self):
        print('NOT READY!')
    def resizeElements(self):
        print('NOT READY!')
    def copyNodes(self):
        print('NOT READY!')
    def copyElements(self):
        print('NOT READY!')
    def mirrorCopyElements(self):
        print('NOT READY!')
    def moveElements(self):
        print('NOT READY!')
    def rotateElements(self):
        print('NOT READY!')
    def measureDistance(self):
        from selection_measure import print_measurements
        print_measurements(self.model)
    def renumberNodes(self):
        print('NOT READY!')
    def renumberElements(self):
        print('NOT READY!')
    def createNodeset(self):
        print('NOT READY!')
    def createElementset(self):
        print('NOT READY!')


    def _parse_dialog_float(self, text, field_name, dlg, allow_zero=False):
        try:
            val = float(str(text).strip())
        except ValueError:
            QtWidgets.QMessageBox.warning(dlg, field_name, 'Enter a valid number.')
            return None
        if not allow_zero and val <= 0:
            QtWidgets.QMessageBox.warning(dlg, field_name, '%s must be positive.' % field_name)
            return None
        if allow_zero and val < 0:
            QtWidgets.QMessageBox.warning(dlg, field_name, '%s cannot be negative.' % field_name)
            return None
        return val

    def _create_material_dialog(self):
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle('Create Material')
        layout = QtWidgets.QVBoxLayout(dlg)
        form = QtWidgets.QFormLayout()
        name_edit = QtWidgets.QLineEdit()
        name_edit.setPlaceholderText('e.g. S355 steel')
        e_edit = QtWidgets.QLineEdit('210000')
        nu_edit = QtWidgets.QLineEdit('0.30')
        rho_edit = QtWidgets.QLineEdit('7.85e-9')
        if self.model.materials:
            sample = next(iter(self.model.materials.values()))
            if isinstance(sample, dict):
                if 'Elasticity' in sample:
                    e_edit.setText(str(sample['Elasticity']))
                if 'Poisson ratio' in sample:
                    nu_edit.setText(str(sample['Poisson ratio']))
                if 'Density' in sample:
                    rho_edit.setText(str(sample['Density']))
        form.addRow('Name:', name_edit)
        form.addRow('Elastic modulus (MPa / N/mm^2):', e_edit)
        form.addRow('Poisson ratio:', nu_edit)
        form.addRow('Density (tonne/mm^3):', rho_edit)
        layout.addLayout(form)
        hint = QtWidgets.QLabel(
            'For mm-N-s units: use E in MPa (N/mm^2) and density in tonne/mm^3.')
        hint.setWordWrap(True)
        layout.addWidget(hint)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(dlg.accept)
        buttons.rejected.connect(dlg.reject)
        layout.addWidget(buttons)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        name = name_edit.text().strip()
        E = self._parse_dialog_float(e_edit.text(), 'Elastic modulus', dlg)
        if E is None:
            return
        nu = self._parse_dialog_float(nu_edit.text(), 'Poisson ratio', dlg, allow_zero=True)
        if nu is None:
            return
        if nu >= 0.5:
            QtWidgets.QMessageBox.warning(
                dlg, 'Poisson ratio', 'Poisson ratio must be less than 0.5.')
            return
        rho = self._parse_dialog_float(rho_edit.text(), 'Density', dlg, allow_zero=True)
        if rho is None:
            return
        ok, err = self.model.add_material(name, E, nu, rho)
        if not ok:
            QtWidgets.QMessageBox.warning(self, 'Create Material', err or 'Could not add material.')
            return
        self.statusBar().showMessage('  created material %s  ' % name)

    def _material_modify_dialog(self, material_name):
        mat = self.model.materials.get(material_name)
        if mat is None:
            return
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle('Modify Material')
        layout = QtWidgets.QVBoxLayout(dlg)
        layout.addWidget(QtWidgets.QLabel('Material: %s' % material_name))
        form = QtWidgets.QFormLayout()
        e_edit = QtWidgets.QLineEdit(str(mat.get('Elasticity', '')))
        nu_edit = QtWidgets.QLineEdit(str(mat.get('Poisson ratio', '')))
        rho_edit = QtWidgets.QLineEdit(str(mat.get('Density', '')))
        form.addRow('Elastic modulus (MPa / N/mm^2):', e_edit)
        form.addRow('Poisson ratio:', nu_edit)
        form.addRow('Density (tonne/mm^3):', rho_edit)
        layout.addLayout(form)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(dlg.accept)
        buttons.rejected.connect(dlg.reject)
        layout.addWidget(buttons)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        E = self._parse_dialog_float(e_edit.text(), 'Elastic modulus', dlg)
        if E is None:
            return
        nu = self._parse_dialog_float(nu_edit.text(), 'Poisson ratio', dlg, allow_zero=True)
        if nu is None:
            return
        if nu >= 0.5:
            QtWidgets.QMessageBox.warning(
                dlg, 'Poisson ratio', 'Poisson ratio must be less than 0.5.')
            return
        rho = self._parse_dialog_float(rho_edit.text(), 'Density', dlg, allow_zero=True)
        if rho is None:
            return
        ok, err = self.model.modify_material(material_name, E, nu, rho)
        if not ok:
            QtWidgets.QMessageBox.warning(self, 'Modify Material', err or 'Could not update material.')
            return
        self.statusBar().showMessage('  updated material %s  ' % material_name)

    def _create_section_dialog(self):
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle('Create Section')
        layout = QtWidgets.QVBoxLayout(dlg)
        form = QtWidgets.QFormLayout()
        name_edit = QtWidgets.QLineEdit()
        name_edit.setPlaceholderText('e.g. solid-1')
        type_combo = QtWidgets.QComboBox()
        for label in (
                'SolidSect — solid (3D volume)',
                'RodSect — rod / truss',
                'BeamSect — beam',
                'PlaneSect — plane stress/strain',
                'PlateSect — plate / shell',
                'MassSect — point mass'):
            type_combo.addItem(label)
        mat_combo = QtWidgets.QComboBox()
        for mname in sorted(self.model.materials.keys()):
            mat_combo.addItem(mname)
        form.addRow('Name:', name_edit)
        form.addRow('Type:', type_combo)
        form.addRow('Material:', mat_combo)

        area_edit = QtWidgets.QLineEdit('0.01')
        izz_edit = QtWidgets.QLineEdit('1e-6')
        iyy_edit = QtWidgets.QLineEdit('1e-6')
        thick_edit = QtWidgets.QLineEdit('0.001')
        planestrain_cb = QtWidgets.QCheckBox('Plane strain (otherwise plane stress)')
        m_edit = QtWidgets.QLineEdit('1.0')
        mrx_edit = QtWidgets.QLineEdit('0.0')
        mry_edit = QtWidgets.QLineEdit('0.0')
        mrz_edit = QtWidgets.QLineEdit('0.0')

        prop_form = QtWidgets.QFormLayout()
        prop_form.addRow('Area:', area_edit)
        prop_form.addRow('Izz:', izz_edit)
        prop_form.addRow('Iyy:', iyy_edit)
        prop_form.addRow('Thickness:', thick_edit)
        prop_form.addRow('', planestrain_cb)
        prop_form.addRow('Mass m:', m_edit)
        prop_form.addRow('Mass m_rx:', mrx_edit)
        prop_form.addRow('Mass m_ry:', mry_edit)
        prop_form.addRow('Mass m_rz:', mrz_edit)
        prop_widget = QtWidgets.QWidget()
        prop_widget.setLayout(prop_form)

        prop_rows = {
            'area': (area_edit, prop_form.labelForField(area_edit)),
            'izz': (izz_edit, prop_form.labelForField(izz_edit)),
            'iyy': (iyy_edit, prop_form.labelForField(iyy_edit)),
            'thick': (thick_edit, prop_form.labelForField(thick_edit)),
            'planestrain': (planestrain_cb, None),
            'm': (m_edit, prop_form.labelForField(m_edit)),
            'mrx': (mrx_edit, prop_form.labelForField(mrx_edit)),
            'mry': (mry_edit, prop_form.labelForField(mry_edit)),
            'mrz': (mrz_edit, prop_form.labelForField(mrz_edit)),
        }

        def _sect_type_code():
            return type_combo.currentText().split(' — ')[0].split(' ')[0].strip()

        def _refresh_section_fields():
            st = _sect_type_code()
            mat_combo.setEnabled(st != 'MassSect')
            for key, (widget, label) in prop_rows.items():
                show = False
                if st in ('RodSect', 'BeamSect') and key in ('area', 'izz', 'iyy'):
                    show = key == 'area' or (st == 'BeamSect' and key in ('izz', 'iyy'))
                elif st in ('PlaneSect', 'PlateSect') and key in ('thick', 'planestrain'):
                    show = True
                elif st == 'MassSect' and key in ('m', 'mrx', 'mry', 'mrz'):
                    show = True
                widget.setVisible(show)
                if label is not None:
                    label.setVisible(show)

        type_combo.currentIndexChanged.connect(_refresh_section_fields)
        _refresh_section_fields()

        layout.addLayout(form)
        layout.addWidget(prop_widget)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(dlg.accept)
        buttons.rejected.connect(dlg.reject)
        layout.addWidget(buttons)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        name = name_edit.text().strip()
        stype = _sect_type_code()
        mat = mat_combo.currentText() if mat_combo.isEnabled() else None
        props = {}
        if stype in ('RodSect', 'BeamSect'):
            area = self._parse_dialog_float(area_edit.text(), 'Area', dlg)
            if area is None:
                return
            props['area'] = area
            if stype == 'BeamSect':
                izz = self._parse_dialog_float(izz_edit.text(), 'Izz', dlg, allow_zero=True)
                iyy = self._parse_dialog_float(iyy_edit.text(), 'Iyy', dlg, allow_zero=True)
                if izz is None or iyy is None:
                    return
                props['Izz'] = izz
                props['Iyy'] = iyy
        elif stype in ('PlaneSect', 'PlateSect'):
            th = self._parse_dialog_float(thick_edit.text(), 'Thickness', dlg)
            if th is None:
                return
            props['thickness'] = th
            props['planestrain'] = planestrain_cb.isChecked()
        elif stype == 'MassSect':
            for key, edit in (('m', m_edit), ('m_rx', mrx_edit), ('m_ry', mry_edit), ('m_rz', mrz_edit)):
                val = self._parse_dialog_float(edit.text(), key, dlg, allow_zero=True)
                if val is None:
                    return
                props[key] = val
        ok, err = self.model.add_section(name, stype, mat, props)
        if not ok:
            QtWidgets.QMessageBox.warning(self, 'Create Section', err or 'Could not add section.')
            return
        self.statusBar().showMessage('  created section %s (%s)  ' % (name, stype))

    def _apply_section_dialog(self):
        part = self.model.currentPart
        if part is None:
            QtWidgets.QMessageBox.information(self, 'Apply Section', 'Select or activate a part first.')
            return
        if not self.model.sections:
            QtWidgets.QMessageBox.information(
                self, 'Apply Section', 'Create at least one section first.')
            return
        if part.mesh is None or not part.mesh.elements:
            QtWidgets.QMessageBox.information(
                self, 'Apply Section', 'Mesh the part before assigning sections.')
            return

        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle('Apply Section')
        layout = QtWidgets.QVBoxLayout(dlg)
        form = QtWidgets.QFormLayout()
        sect_combo = QtWidgets.QComboBox()
        for sname in sorted(self.model.sections.keys()):
            ent = self.model.sections[sname]
            detail = ent.get('type', '?') if isinstance(ent, dict) else '?'
            sect_combo.addItem('%s (%s)' % (sname, detail), sname)
        target_combo = QtWidgets.QComboBox()
        target_combo.addItem('Selected mesh elements', 'selected')
        target_combo.addItem('All mesh elements', 'all')
        for es_name in sorted(part.elementsets.keys()):
            target_combo.addItem('Elementset: %s' % es_name, ('elementset', es_name))
        form.addRow('Section:', sect_combo)
        form.addRow('Apply to:', target_combo)
        form.addRow('Part:', QtWidgets.QLabel(part.name))
        layout.addLayout(form)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(dlg.accept)
        buttons.rejected.connect(dlg.reject)
        layout.addWidget(buttons)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        section_name = sect_combo.currentData()
        target_data = target_combo.currentData()
        if isinstance(target_data, tuple):
            target_kind, es_name = target_data
        else:
            target_kind, es_name = target_data, None
        ok, result = self.model.apply_section_assignment(
            part.name, section_name, target_kind, es_name)
        if not ok:
            QtWidgets.QMessageBox.warning(self, 'Apply Section', result or 'Assignment failed.')
            return
        self.viewer.updateDisplayList()
        self.viewer.update()
        self.statusBar().showMessage(
            '  applied section %s to %d element(s)  ' % (section_name, result))

    def newMaterial(self):
        self._create_material_dialog()

    def newSection(self):
        self._create_section_dialog()

    def newBeamSection(self):
        print('NOT READY!')

    def applySection(self):
        self._apply_section_dialog()


    def solveStatic(self):
        print('NOT READY!')
    def solveEigenmodes(self):
        """Export the model to ``*.sol`` and run the FE eigenmodes solver."""
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self,
            'Eigenmodes solver deck',
            '',
            'Solver files (*.sol);;All files (*)',
        )
        if not path:
            return
        if not path.lower().endswith('.sol'):
            path += '.sol'
        try:
            export_model_to_sol(self.model, path)
        except SolExportError as exc:
            QtWidgets.QMessageBox.warning(self, 'Eigenmodes', str(exc))
            return
        except Exception as exc:
            QtWidgets.QMessageBox.critical(
                self, 'Eigenmodes', 'Export failed:\n%s' % exc)
            return
        num_threads = self._prompt_solver_processors('Eigenmodes solver')
        if num_threads is None:
            self.statusBar().showMessage('  Eigenmodes solver cancelled  ')
            return
        try:
            run_fe_solver(path, num_threads=num_threads)
        except FESolverError as exc:
            QtWidgets.QMessageBox.warning(self, 'Eigenmodes', str(exc))
            return
        except Exception as exc:
            QtWidgets.QMessageBox.critical(
                self, 'Eigenmodes',
                'Solver error (%s):\n%s' % (type(exc).__name__, exc))
            return
        out_path = os.path.splitext(path)[0] + '.out'
        reply = QtWidgets.QMessageBox.question(
            self,
            'Eigenmodes',
            'Eigenmodes analysis finished.\nOpen results file now?',
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.Yes)
        if reply == QtWidgets.QMessageBox.Yes and os.path.isfile(out_path):
            try:
                self._load_out_results(out_path)
            except Exception as exc:
                QtWidgets.QMessageBox.warning(self, 'Open results', str(exc))
    def solveModalDynamic(self):
        print('NOT READY!')
    def solveStaticPlastic(self):
        print('NOT READY!')
    def solveHeatTransfer(self):
        print('NOT READY!')
    def applyTouchLockConstraint(self):
        '''
        TouchLock between two meshed faces on different assembly instances.

        Select faces first (Shift+click for the second). Use Assembly tree
        right-click → Hide for selection on instances that block picking.
        '''
        if len(self.model.part_instances) < 2:
            QtWidgets.QMessageBox.information(
                self, 'Touch Lock',
                'Add at least two part instances to the assembly first.')
            return
        parsed, err = self.model._parse_two_assembly_face_selection()
        if parsed is None:
            QtWidgets.QMessageBox.information(
                self, 'Touch Lock',
                (err or 'Select two faces on different instances.') + '\n\n'
                'Workflow:\n'
                '1. Right-click an instance in the Assembly tree → Hide for selection\n'
                '2. Click the contact face on the visible instance\n'
                '3. Show for selection on that instance; hide the other if needed\n'
                '4. Shift+click the second contact face\n'
                '5. Click TouchLock again')
            self.viewer.viewAssembly = True
            self.viewer.viewGeometry = True
            self.model.selectOption = 'faces'
            self.statusBar().showMessage(
                '  TouchLock: Shift+select two faces on different instances  ')
            return
        self._show_touchlock_constraint_dialog()

    def _show_touchlock_constraint_dialog(self):
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle('Touch Lock constraint')
        layout = QtWidgets.QVBoxLayout(dlg)
        layout.addWidget(QtWidgets.QLabel(
            'Lock coincident nodes between the two selected face surfaces:'))
        row = QtWidgets.QHBoxLayout()
        cb_x = QtWidgets.QCheckBox('X')
        cb_y = QtWidgets.QCheckBox('Y')
        cb_z = QtWidgets.QCheckBox('Z')
        cb_x.setChecked(True)
        cb_y.setChecked(True)
        cb_z.setChecked(True)
        row.addWidget(cb_x)
        row.addWidget(cb_y)
        row.addWidget(cb_z)
        layout.addLayout(row)
        tol_edit = QtWidgets.QLineEdit('')
        tol_edit.setPlaceholderText('auto from model size if empty')
        method_combo = QtWidgets.QComboBox()
        method_combo.addItem('Lagrange (default, exact tie)', 'lagrange')
        method_combo.addItem('Penalty (robust fallback)', 'penalty')
        method_combo.setCurrentIndex(0)
        form = QtWidgets.QFormLayout()
        form.addRow('Pairing tolerance:', tol_edit)
        form.addRow('Constraint method:', method_combo)
        layout.addLayout(form)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(dlg.accept)
        buttons.rejected.connect(dlg.reject)
        layout.addWidget(buttons)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return

        dofs = []
        if cb_x.isChecked():
            dofs.append(1)
        if cb_y.isChecked():
            dofs.append(2)
        if cb_z.isChecked():
            dofs.append(3)
        if not dofs:
            QtWidgets.QMessageBox.warning(
                self, 'Touch Lock', 'Select at least one direction (X, Y, or Z).')
            return

        tolerance = None
        text = tol_edit.text().strip()
        if text:
            try:
                tolerance = float(text)
            except ValueError:
                QtWidgets.QMessageBox.warning(
                    self, 'Touch Lock', 'Invalid tolerance value.')
                return
        method = method_combo.currentData() or 'lagrange'

        self.statusBar().showMessage('  Building TouchLock nodesets...  ')
        QtWidgets.QApplication.processEvents()
        tc, err = self.model.try_touch_lock_two_selected_faces(
            dofs=dofs, tolerance=tolerance, method=method)
        if tc is None:
            QtWidgets.QMessageBox.warning(self, 'Touch Lock', err or 'Could not apply Touch Lock.')
            return

        self.viewer.viewConstraints = True
        if not self.viewer.viewGeometry and not self.viewer.viewMesh:
            self.viewer.viewAssembly = True
        self.viewer.update()
        if hasattr(self, 'refreshModelTrees'):
            self.refreshModelTrees()
        geom = tc.geometry or {}
        sa = geom.get('side_a', {})
        sb = geom.get('side_b', {})
        n_pairs = getattr(tc, 'preview_pair_count', None)
        pair_txt = ('%d pairs' % n_pairs) if n_pairs is not None else 'pairs?'
        msg = (
            'TouchLock %s: %s face %s ↔ %s face %s (%d + %d nodes, %s, tol %g, %s)'
            % (
                tc.name,
                sa.get('instance_id', '?'), sa.get('face_id', '?'),
                sb.get('instance_id', '?'), sb.get('face_id', '?'),
                len(tc.nodeset1), len(tc.nodeset2),
                pair_txt,
                float(tc.tolerance),
                str(getattr(tc, 'method', 'lagrange')),
            )
        )
        self.statusBar().showMessage('  %s  ' % msg)
        print('\n\t%s' % msg)

    def createSpider(self):
        print('NOT READY!')
    def applyUniformLoad(self):
        part = self.model.currentPart
        if part is None:
            QtWidgets.QMessageBox.information(self, 'Uniform load', 'No active part.')
            return
        if not self.model.facesSelected and not self.model.linesSelected:
            QtWidgets.QMessageBox.information(
                self, 'Uniform load',
                'Select face(s) and/or line(s) first (Shift+click in assembly).')
            return
        if not part.mesh or not part.mesh.nodes:
            QtWidgets.QMessageBox.warning(
                self, 'Uniform load', 'Volume-mesh the part first.')
            return
        res = self._load_direction_dialog('Uniform load', force_init=1000.0, vz=-1.0)
        if res is None:
            return
        vx, vy, vz, force = res
        face_specs = self._selected_face_specs(part)
        edge_specs = self._selected_edge_specs(part)
        try:
            ld = self.model.add_uniform_load(
                face_specs, edge_specs, force, (vx, vy, vz))
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self, 'Uniform load', str(exc))
            return
        self.viewer.viewLoads = True
        self.viewer.viewGeometry = True
        if len(self.model.part_instances) > 0:
            self.viewer.viewAssembly = True
        self.model.refresh_load_display(part)
        self.viewer.update()
        self.statusBar().showMessage('  uniform load %s  ' % ld.name)

    def applyConcentratedLoad(self):
        part = self.model.currentPart
        if part is None:
            QtWidgets.QMessageBox.information(self, 'Point load', 'No active part.')
            return
        if not self.model.selected_geometry_points:
            QtWidgets.QMessageBox.information(
                self, 'Point load', 'Select a geometry point first.')
            return
        if not part.mesh:
            QtWidgets.QMessageBox.warning(
                self, 'Point load', 'Volume-mesh the part first.')
            return
        res = self._load_direction_dialog('Point load', force_init=1000.0, vz=-1.0)
        if res is None:
            return
        vx, vy, vz, force = res
        pt = next(iter(self.model.selected_geometry_points.values()))
        # Point pick keys are (line_id, point_index), not (instance_id, …).
        iid = self.model.selected_geometry_instance_id
        if not iid:
            iid = self.model.active_instance_id
        if not iid:
            iid = self.model.instance_id_for_part(part.name)
        local = [pt.x(), pt.y(), pt.z()]
        try:
            ld = self.model.add_point_load(
                part.name, iid, local, force, (vx, vy, vz))
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self, 'Point load', str(exc))
            return
        self.viewer.viewLoads = True
        self.viewer.viewGeometry = True
        if len(self.model.part_instances) > 0:
            self.viewer.viewAssembly = True
        self.model.refresh_load_display(part)
        self.viewer.update()
        self.statusBar().showMessage('  point load %s  ' % ld.name)

    def applyPressureLoad(self):
        print('NOT READY!')

    def applyDistributedLoad(self):
        print('NOT READY!')
    def applyTorqueLoad(self):
        print('NOT READY!')
    def applyGravityLoad(self):
        part = self.model.currentPart
        if part is None:
            QtWidgets.QMessageBox.information(self, 'Gravity', 'No active part.')
            return
        if not part.mesh or not part.mesh.elements:
            QtWidgets.QMessageBox.warning(
                self, 'Gravity', 'Volume-mesh the part first.')
            return
        iid = self.model.instance_id_for_part(part.name)
        res = self._load_direction_dialog(
            'Gravity load', accel_init=9.81, vx=0.0, vy=0.0, vz=-1.0, show_accel=True)
        if res is None:
            return
        vx, vy, vz, accel = res
        try:
            ld = self.model.add_gravity_load(part.name, iid, accel, (vx, vy, vz))
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self, 'Gravity', str(exc))
            return
        self.viewer.viewLoads = True
        self.viewer.viewGeometry = True
        self.viewer.update()
        self.statusBar().showMessage('  gravity load %s  ' % ld.name)
    def applyDynamicLoad(self):
        print('NOT READY!')
    def applyDisplacement(self):
        '''
        Apply displacement boundary on selected face(s). Requires a volume mesh.
        '''
        part = self.model.currentPart
        if part is None:
            QtWidgets.QMessageBox.information(
                self, 'Displacement', 'No active part.')
            return
        if not self.model.facesSelected:
            QtWidgets.QMessageBox.information(
                self, 'Displacement',
                'Select one or more faces in geometry or mesh mode first.')
            return
        if not part.mesh or not part.mesh.nodes:
            QtWidgets.QMessageBox.warning(
                self, 'Displacement',
                'Part "%s" must be volume-meshed before applying displacement BCs.\n'
                'Use Mesh Part first.' % part.name)
            return

        dofs, displacement = self._displacement_dialog(
            'Displacement boundary', [1, 2, 3], 0.0)
        if dofs is None:
            return

        specs = self._selected_face_specs(part)
        try:
            bc = self.model.add_displacement_on_faces(specs, dofs, displacement)
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self, 'Displacement', str(exc))
            return

        n_faces = len(self.model._boundary_face_entries(bc.geometry))
        self.viewer.viewBoundaries = True
        if not self.viewer.viewGeometry and not self.viewer.viewMesh:
            self.viewer.viewGeometry = True
        if hasattr(self, 'refreshModelTrees'):
            self.refreshModelTrees()
        self.viewer.update()
        msg = 'Displacement %s on %d face(s), DOF(s) %s = %g' % (
            bc.name, n_faces, dofs, displacement)
        self.statusBar().showMessage('  %s  ' % msg)
        print('\n\t%s' % msg)
    def newSolFile(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self,
            'Write sol-file',
            '',
            'Solver files (*.sol);;All files (*)',
        )
        if not path:
            return
        if not path.lower().endswith('.sol'):
            path = path + '.sol'
        try:
            export_model_to_sol(self.model, path)
        except SolExportError as exc:
            QtWidgets.QMessageBox.warning(
                self, 'Write sol-file', str(exc))
            print('\n\tExport failed:', exc)
            return
        except Exception as exc:
            QtWidgets.QMessageBox.critical(
                self, 'Write sol-file',
                'Unexpected error:\n%s' % exc)
            print('\n\tExport error:', exc)
            return
        self.statusBar().showMessage('  Wrote %s  ' % path)
        print('\n\tWrote solver file:', path)
        QtWidgets.QMessageBox.information(
            self,
            'Write sol-file',
            'Solver file written:\n%s' % path)

    def _browser_configure_solution_results(self, solution_id):
        sol = self.model.fe_solutions.get(solution_id)
        if sol is None:
            return
        stype = sol.get('type', 'Static')
        if stype not in ('Static', 'Eigenmodes'):
            QtWidgets.QMessageBox.information(
                self,
                'Configure results',
                'Result configuration is only available for Static and '
                'Eigenmodes solutions in this version.')
            return

        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle('Results for %s' % sol.get('label', solution_id))
        layout = QtWidgets.QVBoxLayout(dlg)

        cur = dict(sol.get('results') or default_fe_solution_results(stype))

        if stype == 'Eigenmodes':
            layout.addWidget(QtWidgets.QLabel(
                'Eigenmodes post-processing written to the .sol file:'))
            spin = QtWidgets.QSpinBox()
            spin.setRange(1, 200)
            spin.setValue(int(cur.get('modeshapes', 10)))
            layout.addWidget(QtWidgets.QLabel('Number of mode shapes (MODESHAPES):'))
            layout.addWidget(spin)
            boxes = {}
        else:
            layout.addWidget(QtWidgets.QLabel(
                'Select result types for the .sol file. Plot uses nodeset / '
                'elementset names (all_nodes, all_elements); component is the '
                'solver index (1–6, 999 = magnitude).'))

            def _add_row(parent_layout, title, key, plot_set, default_component):
                row = QtWidgets.QHBoxLayout()
                cb = QtWidgets.QCheckBox(title)
                spec = cur.get(key)
                cb.setChecked(spec is not None)
                component = QtWidgets.QSpinBox()
                component.setRange(1, 999)
                comp_val = (spec or {}).get('result DOF')
                if comp_val is None and isinstance((spec or {}).get('plot'), int):
                    comp_val = spec['plot']
                component.setValue(int(comp_val if comp_val is not None else default_component))
                row.addWidget(cb)
                row.addWidget(QtWidgets.QLabel('set %s, component' % plot_set))
                row.addWidget(component)
                parent_layout.addLayout(row)
                boxes[key] = (cb, plot_set, component)

            _add_row(layout, 'Displacement', 'displacement', ALL_NODES_SET_NAME, 1)
            _add_row(layout, 'Stress', 'stress', ALL_ELEMENTS_SET_NAME, 4)
            _add_row(layout, 'Strain', 'strain', ALL_ELEMENTS_SET_NAME, 4)
            _add_row(layout, 'Nodal force', 'nodeforce', ALL_NODES_SET_NAME, 999)
            _add_row(layout, 'Element force', 'elementforce', ALL_ELEMENTS_SET_NAME, 4)

        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        buttons.accepted.connect(dlg.accept)
        buttons.rejected.connect(dlg.reject)
        layout.addWidget(buttons)

        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return

        if stype == 'Eigenmodes':
            sol['results'] = {'modeshapes': int(spin.value())}
        else:
            new_results = {}
            for key, (cb, plot_set, component) in boxes.items():
                if cb.isChecked():
                    new_results[key] = {
                        'plot': plot_set,
                        'result DOF': int(component.value()),
                    }
            sol['results'] = new_results
        self.model.mark_modified()
        self.refreshModelTrees()
    def _prompt_solver_processors(self, title='FE solver'):
        """Ask how many processors to use for MKL PARDISO-backed solves."""
        from linear_solve import default_solver_thread_count, pypardiso_available

        max_cpus = default_solver_thread_count()
        default = max_cpus
        note = (
            'Used for parallel matrix assembly and sparse direct solves '
            '(static stiffness and eigenmode shift-invert) via Intel MKL PARDISO.')
        if not pypardiso_available():
            note += (
                '\n\npypardiso is not available; the solver will use '
                'SciPy SuperLU (single-threaded).')
        val, ok = QtWidgets.QInputDialog.getInt(
            self,
            title,
            'Number of processors:\n\n%s' % note,
            default,
            1,
            max_cpus,
            1)
        if not ok:
            return None
        return int(val)

    def runSolver(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self,
            'Run solver',
            '',
            'Solver files (*.sol);;All files (*)',
        )
        if not path:
            return
        num_threads = None
        if sol_file_needs_processor_prompt(path):
            num_threads = self._prompt_solver_processors('FE solver')
            if num_threads is None:
                self.statusBar().showMessage('  Solver cancelled  ')
                return
        try:
            self._run_with_status_dialog(
                title='FE solver',
                intro='Running solver. Status output is shown below.',
                work_fn=lambda append: (
                    append('Starting solver for: %s' % os.path.basename(path)),
                    append(
                        'Solver processors: %d' % num_threads
                        if num_threads is not None else
                        'No Static / Eigenmodes solution in deck'),
                    run_fe_solver(path, num_threads=num_threads)
                ),
            )
        except FESolverError as exc:
            QtWidgets.QMessageBox.warning(self, 'FE solver', str(exc))
            print('\n\tFE solver failed:', exc)
            return
        except Exception as exc:
            QtWidgets.QMessageBox.critical(
                self, 'FE solver',
                'Unexpected error (%s):\n%s' % (type(exc).__name__, exc))
            print('\n\tFE solver error (%s): %s' % (type(exc).__name__, exc))
            return
        self.statusBar().showMessage('  Solver finished: %s  ' % path)
        out_path = os.path.splitext(path)[0] + '.out'
        msg = 'Analysis completed.\nResults written next to:\n%s' % path
        if os.path.isfile(out_path):
            msg += '\n\nOpen %s to view results.' % os.path.basename(out_path)
        QtWidgets.QMessageBox.information(self, 'FE solver', msg)
    def setScaleFactor(self):
        if getattr(self.model, 'out_results', None) is None:
            QtWidgets.QMessageBox.information(
                self, 'Scale factor', 'Open a *.out results file first.')
            return
        cur = float(getattr(self.model, 'scale_factor', 20.0))
        val, ok = QtWidgets.QInputDialog.getDouble(
            self, 'Displacement scale factor',
            'Multiply plotted displacements by:',
            cur, 0.0, 1.0e9, 2)
        if not ok:
            return
        self.model.scale_factor = float(val)
        session = getattr(self.model, 'out_results', None)
        if session is not None:
            session._display_dirty = True
            session._results_build_key = None
            session._eigen_bounds_key = None
            cr = self.model.currentResults or {}
            if cr.get('result') == 'modeshapes':
                session._eigen_dl_cache.pop(
                    eigenmode_cache_key(
                        cr.get('solution') or session.active_solution,
                        parse_mode_index(cr.get('subresult')),
                        float(val),
                        self.viewer.viewUndeformedReference,
                    ),
                    None,
                )
        self.viewer.makeCurrent()
        self.viewer.updateDisplayList()
        self.viewer.update()
        if session is not None and cr.get('result') != 'modeshapes':
            from results import (
                max_displacement_extent,
                resolve_results_solution_name,
            )
            sol = resolve_results_solution_name(
                session, session.mesh, self.model)
            extent = max_displacement_extent(session.mesh, sol, float(val))
            self.statusBar().showMessage(
                '  Scale %.3g  |  peak plotted motion %.4g  ' % (val, extent))
    def setShearBendingDiagram(self):
        print('NOT READY!')
    def viewAverage(self):
        if getattr(self.model, 'out_results', None) is None:
            QtWidgets.QMessageBox.information(
                self, 'Stress contour', 'Open a *.out results file first.')
            return
        self.model.currentResults['result'] = 'stress'
        if self.model.currentResults.get('subresult') not in STRESS_SUBRESULTS:
            self.model.currentResults['subresult'] = 'VonMises'
        self.viewer.viewAveraged = not self.viewer.viewAveraged
        self.viewer.viewShaded = True
        session = getattr(self.model, 'out_results', None)
        if session is not None:
            session._display_dirty = True
            session._results_build_key = None
        self.viewer.updateDisplayList()
        self.viewer.update()
        if self.viewer.viewAveraged:
            self.statusBar().showMessage('  Von Mises stress (nodal average)  ')
        else:
            self.statusBar().showMessage('  Von Mises stress (per element)  ')
    def setStressLegendLimits(self):
        if getattr(self.model, 'out_results', None) is None:
            QtWidgets.QMessageBox.information(
                self, 'Stress limits', 'Open a *.out results file first.')
            return
        cr = self.model.currentResults or {}
        cur_min = cr.get('legend_limit_min')
        cur_max = cr.get('legend_limit_max')

        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle('Stress legend limits')
        lay = QtWidgets.QVBoxLayout(dlg)
        lay.addWidget(QtWidgets.QLabel(
            'Set manual stress limits.\n'
            'Values below min are light grey, values above max are dark grey.\n'
            'Leave a field blank to use automatic limits.'))
        form = QtWidgets.QFormLayout()
        ed_min = QtWidgets.QLineEdit('' if cur_min is None else str(cur_min))
        ed_max = QtWidgets.QLineEdit('' if cur_max is None else str(cur_max))
        ed_min.setPlaceholderText('auto')
        ed_max.setPlaceholderText('auto')
        form.addRow('Lower limit:', ed_min)
        form.addRow('Upper limit:', ed_max)
        lay.addLayout(form)
        bb = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return

        txt_min = ed_min.text().strip()
        txt_max = ed_max.text().strip()
        try:
            vmin = None if txt_min == '' else float(txt_min)
            vmax = None if txt_max == '' else float(txt_max)
        except ValueError:
            QtWidgets.QMessageBox.warning(
                self, 'Stress limits', 'Limits must be numeric or blank.')
            return
        if vmin is not None and vmax is not None and vmin >= vmax:
            QtWidgets.QMessageBox.warning(
                self, 'Stress limits', 'Lower limit must be less than upper limit.')
            return

        if self.model.currentResults is None:
            self.model.currentResults = {}
        self.model.currentResults['legend_limit_min'] = vmin
        self.model.currentResults['legend_limit_max'] = vmax

        session = getattr(self.model, 'out_results', None)
        if session is not None:
            session._display_dirty = True
            session._results_build_key = None
        self.viewer.updateDisplayList()
        self.viewer.update()
        if vmin is None and vmax is None:
            self.statusBar().showMessage('  Stress legend limits: auto  ')
        else:
            self.statusBar().showMessage(
                '  Stress legend limits: min=%s max=%s  ' % (
                    'auto' if vmin is None else ('%.4g' % vmin),
                    'auto' if vmax is None else ('%.4g' % vmax)))
    def setAnimationSpeed(self):
        if getattr(self.model, 'out_results', None) is None:
            QtWidgets.QMessageBox.information(
                self, 'Animation speed', 'Open a *.out results file first.')
            return
        if self.model.currentResults.get('result') != 'modeshapes':
            QtWidgets.QMessageBox.information(
                self, 'Animation speed',
                'Animation speed applies to eigenmode results.')
            return
        default = 0.05
        speeds = getattr(self.viewer, 'viewAnimationSpeed', None)
        if speeds:
            try:
                default = float(speeds[0])
            except (TypeError, ValueError):
                pass
        val, ok = QtWidgets.QInputDialog.getDouble(
            self,
            'Animation speed',
            'Seconds between frames:',
            default,
            0.001,
            10.0,
            4,
        )
        if not ok:
            return
        import math
        pi = math.pi
        self.viewer.viewAnimationSpeed = [
            float(val) + (float(val) * 0.25) * math.sin((pi * i) / 12)
            for i in range(7)]
        self.viewer.viewAnimationSpeed = self.viewer.viewAnimationSpeed[::-1]
        self.viewer.viewAnimationSpeed += self.viewer.viewAnimationSpeed[:0:-1]
        self.viewer.sync_eigen_animation_timer()
        print('\n\tAnimation frame interval (s): %.4f' % float(val))

    def toggleEigenUndeformedReference(self, checked=None):
        if checked is None:
            self.viewer.viewUndeformedReference = (
                not self.viewer.viewUndeformedReference)
        else:
            self.viewer.viewUndeformedReference = bool(checked)
        act = self._ta.get('eigenref')
        if act is not None:
            act.setChecked(self.viewer.viewUndeformedReference)
        session = getattr(self.model, 'out_results', None)
        if session is not None:
            session._display_dirty = True
        self.viewer.updateDisplayList()
        self.viewer.update()
        if self.viewer.viewUndeformedReference:
            self.statusBar().showMessage('  Undeformed reference wireframe ON  ')
        else:
            self.statusBar().showMessage('  Undeformed reference wireframe OFF  ')

    def setAnimationOnOff(self):
        if getattr(self.model, 'out_results', None) is None:
            QtWidgets.QMessageBox.information(
                self, 'Animation', 'Open a *.out results file first.')
            return
        if self.model.currentResults.get('result') != 'modeshapes':
            QtWidgets.QMessageBox.information(
                self, 'Animation',
                'Animation applies to eigenmode (modeshapes) results.')
            return
        self.viewer.viewAnimate = not self.viewer.viewAnimate
        self.viewer.sync_eigen_animation_timer()
        self.viewer.update()

    def previousSolution(self):
        if self._results_is_eigenmodes():
            self._step_eigenmode(-1)
            return
        if self._results_is_modaldynamic():
            self._step_modal_series(-1)
            return
        self._step_solution(-1)

    def nextSolution(self):
        if self._results_is_eigenmodes():
            self._step_eigenmode(1)
            return
        if self._results_is_modaldynamic():
            self._step_modal_series(1)
            return
        self._step_solution(1)

    def _step_modal_series(self, delta):
        combo = getattr(self, '_results_field_combo', None)
        if combo is None or combo.count() < 2:
            return
        idx = combo.currentIndex() + int(delta)
        if idx < 0 or idx >= combo.count():
            return
        combo.setCurrentIndex(idx)
        self._plot_modal_results()

    def _step_solution(self, delta):
        session = getattr(self.model, 'out_results', None)
        if session is None:
            QtWidgets.QMessageBox.information(
                self, 'Results', 'Open a *.out results file first.')
            return
        names = list(session.solution_names)
        if len(names) < 2:
            QtWidgets.QMessageBox.information(
                self, 'Results',
                'Only one solution in file: %s' % session.active_solution)
            return
        sol = (self.model.currentResults or {}).get(
            'solution') or session.active_solution
        try:
            idx = names.index(sol)
        except ValueError:
            idx = 0
        new_idx = idx + int(delta)
        if new_idx < 0:
            print('\n\tFirst solution in file: %s' % names[0])
            return
        if new_idx >= len(names):
            print('\n\tLast solution in file: %s' % names[-1])
            return
        choice = names[new_idx]
        self._set_active_results_solution(choice)

    def _step_eigenmode(self, delta):
        session = getattr(self.model, 'out_results', None)
        if session is None or not session.is_eigenmodes():
            QtWidgets.QMessageBox.information(
                self, 'Eigenmodes', 'Open eigenmode *.out results first.')
            return
        if self.model.currentResults.get('result') != 'modeshapes':
            self.model.currentResults['result'] = 'modeshapes'
        sol = self.model.currentResults.get('solution') or session.active_solution
        n_modes = session.num_modes(sol)
        if n_modes < 1:
            QtWidgets.QMessageBox.information(
                self, 'Eigenmodes', 'No eigenmodes in this results file.')
            return
        m = parse_mode_index(self.model.currentResults.get('subresult'))
        new_m = m + int(delta)
        if new_m < 0:
            print('\n\tMode 1 is the first eigenmode.')
            return
        if new_m >= n_modes:
            print('\n\tMode %d is the last eigenmode available.' % n_modes)
            return
        self._set_eigenmode_index(new_m)

    def _set_eigenmode_index(self, new_m, update_combo=True):
        session = getattr(self.model, 'out_results', None)
        sol = self._active_results_solution()
        if session is None or not session.is_eigenmodes(sol):
            return
        if self.model.currentResults.get('result') != 'modeshapes':
            self.model.currentResults['result'] = 'modeshapes'
        n_modes = session.num_modes(sol)
        new_m = int(new_m)
        if new_m < 0 or new_m >= n_modes:
            return
        self.model.currentResults['subresult'] = mode_subresult_name(new_m)
        self.model.currentResults['solution'] = sol
        session.active_solution = sol
        session._display_dirty = True
        session._eigen_bounds_key = None
        self.viewer.viewFrame = 0
        if update_combo:
            self._refresh_results_field_selector()
        self.viewer.updateDisplayList()
        self.viewer.update()
        freqs = session.eigenfrequencies(sol)
        hz = freqs[new_m] if new_m < len(freqs) else 0.0
        self.statusBar().showMessage(
            '  %s  |  Mode %d / %d  (%.4g Hz)  ' % (
                sol, new_m + 1, n_modes, hz))

    def btnViewAssemblyAction(self):
        if self.viewer.viewAssembly == True:
            self.viewer.viewAssembly = False
        else:
            self.viewer.viewAssembly = True
        self.model.selectOption = 'lines'
        self.viewer.updateSelected()
        self.viewer.updateDisplayList()
        self.statusBar().showMessage('  ASSEMBLY  ')
        self.viewer.apply_background_preset('pre')
        self.viewer.update()

    def btnViewGeometryAction(self):
        self.set_app_mode('geometry')
        self.viewer.viewGeometry = True
        self.viewer.viewMesh = False
        self.viewer.viewResults = False
        self.viewer.viewBoundaries = False
        self.viewer.viewLoads = False
        self.viewer.viewConstraints = False
        self.viewer.viewSolutions = False
        self.model.selectOption = 'lines'
        self.viewer.updateSelected()
        self.viewer.updateDisplayList()
        self.statusBar().showMessage('  GEOMETRY  ')
        self.viewer.apply_background_preset('pre')
        self.viewer.update()
        
    def btnViewMeshAction(self):
        self.set_app_mode('mesh')
        self.viewer.viewGeometry = False
        self.viewer.viewMesh = True
        self.viewer.viewResults = False
        self.viewer.viewBoundaries = False
        self.viewer.viewLoads = False
        self.viewer.viewConstraints = False
        self.viewer.viewSolutions = False
        self.model.selectOption = 'nodes'
        self.viewer.updateSelected()
        self.viewer.updateDisplayList()
        self.statusBar().showMessage('  MESH  ')
        self.viewer.apply_background_preset('pre')
        self.viewer.update()
        
    def btnViewSolutionAction(self):
        self.set_app_mode('solutions')
        self.viewer.viewResults = False
        self.viewer.viewGeometry = True
        self.viewer.viewMesh = False
        self.viewer.viewBoundaries = True
        self.viewer.viewLoads = True
        self.viewer.viewConstraints = True
        self.viewer.viewSolutions = True
        self.model.refresh_load_display()
        self.model.refresh_boundary_display()
        self.model.refresh_constraint_display()
        self.viewer.updateDisplayList()
        self.statusBar().showMessage('  SOLUTIONS  ')
        self.viewer.apply_background_preset('pre')
        self.viewer.update()
        
    def btnViewResultAction(self, rebuild=True):
        self.set_app_mode('results')
        self.viewer.viewGeometry = False
        self.viewer.viewMesh = False
        self.viewer.viewResults = True
        self.viewer.viewBoundaries = False
        self.viewer.viewLoads = False
        self.viewer.viewConstraints = False
        self.viewer.viewSolutions = False
        if getattr(self.model, 'out_results', None) is None:
            self.statusBar().showMessage('  RESULTS (open a *.out file)  ')
        else:
            self.viewer.viewShaded = True
            session = getattr(self.model, 'out_results', None)
            if session is not None and self._results_is_eigenmodes():
                self.viewer.viewAveraged = False
                self.viewer.viewFrame = 0
            else:
                res = (self.model.currentResults or {}).get('result')
                self.viewer.viewAveraged = (res == 'stress')
        self.viewer.sync_eigen_animation_timer()
        self._refresh_results_field_selector()
        self._update_results_animation_actions()
        if rebuild:
            self.viewer.updateDisplayList()
        self.viewer.updateSelected()
        self.statusBar().showMessage('  RESULTS  ')
        self.viewer.apply_background_preset('post')
        self.viewer.update()



























if __name__ == '__main__':

    app = QtWidgets.QApplication(['Finite Element Viewer'])
    window = Interface()
    window.show()
    app.exec_()

