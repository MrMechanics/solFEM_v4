#
#
#   modeler.py
#  -----------------
#   This is the modeler module. This is where all
#   individual parts are combined into one large
#   Finite Element model. It is also where the
#   Finite Element model is manipulated to apply
#   constraints, loads, boundary conditions, etc.,
#   for setting up an analysis.
#   
#   It lets you send the model directly to the
#   solver, or to generate a *.sol file which can
#   also be run in the solver. It also imports
#   mesh and some other data from *.sol, *.dat, 
#   *.mdl, *.inp, and *.bdf files, as well as
#   geometry from *.step files, and results from
#   *.out files.
#

import math

import numpy as np

try:
    from scipy.optimize import least_squares
except ImportError:
    least_squares = None

from mesher import *
from parts import *
from meshes import *
from elements import *
from nodes import *
from loads import *
from boundaries import *
from constraints import *
from geometries import Point3D, Vector3D, Matrix4x4


class PartInstance(object):
    '''
    One placed occurrence of a Part in the assembly scene graph.
    `part_name` is a key into FEmodel.parts. `transform` maps part
    local coordinates to world coordinates (column-major 4x4, OpenGL style).
    '''
    def __init__(self, instance_id, part_name):
        self.id = instance_id
        self.part_name = part_name
        self.transform = Matrix4x4()
        self.visible = True
        # User lock: instance does not move (constraints / translate / rotate skip it).
        self.fixed = False


class AssemblyConstraint(object):
    '''
    Records a geometric relationship between part instances (assembly).
    First use-case: two planar faces forced coincident by moving one instance.
    '''
    COINCIDENT_PLANES = 'coincident_planes'
    PLANE_DISTANCE = 'plane_distance'
    PARALLEL_PLANES = 'parallel_planes'
    CONCENTRIC_CYLINDERS = 'concentric_cylinders'

    def __init__(self, cid, ctype, fixed_instance_id, fixed_face_id,
                 moving_instance_id, moving_face_id):
        self.id = cid
        self.type = ctype
        self.fixed_instance_id = fixed_instance_id
        self.fixed_face_id = int(fixed_face_id)
        self.moving_instance_id = moving_instance_id
        self.moving_face_id = int(moving_face_id)
        # When True, align moving face normal to **opposite** of fixed (typical mating).
        self.opposed_normals = True
        # Signed offset along fixed-plane normal (``PLANE_DISTANCE`` only); model units.
        self.plane_offset = 0.0
        # ``CONCENTRIC_CYLINDERS``: align moving axis to ``-a_fixed`` instead of ``+a_fixed``.
        self.axis_align_flip = False
        # Reserved for a future constraint solver / DOF removal.
        self.lock_translation = False
        self.lock_rotation = False
        # Transform of the moving instance **before** the last apply (for flip / re-apply).
        self.moving_transform_snapshot = None


class FEmodel(object):
    '''
Class describing the Finite Element model.
Combining all parts with materials, sections,
constraints, loads, boundary conditions, etc.,
for the Finite Element Analysis.
'''
    def __init__(self, interface):

        self.interface = interface
        self.mesher = Mesher()
        
        # Default material library for mm-N-s workflow:
        # E in MPa (= N/mm^2), density in tonne/mm^3 (= N*s^2/mm^4).
        self.materials = {
            'S235 steel': {'Elasticity': 210000.0, 'Poisson ratio': 0.30, 'Density': 7.85e-9},
            'S355 steel': {'Elasticity': 210000.0, 'Poisson ratio': 0.30, 'Density': 7.85e-9},
            '42CrMo4 Steel': {'Elasticity': 210000.0, 'Poisson ratio': 0.29, 'Density': 7.85e-9},
            'AISI 4330 Steel': {'Elasticity': 205000.0, 'Poisson ratio': 0.29, 'Density': 7.85e-9},
            '6061-T6 Aluminum': {'Elasticity': 68900.0, 'Poisson ratio': 0.33, 'Density': 2.70e-9},
            '7075-T6 Aluminum': {'Elasticity': 71700.0, 'Poisson ratio': 0.33, 'Density': 2.81e-9},
            'Copper': {'Elasticity': 117000.0, 'Poisson ratio': 0.34, 'Density': 8.96e-9},
            'Ferrite': {'Elasticity': 141000.0, 'Poisson ratio': 0.29, 'Density': 4.80e-9},
            'ABS Plastic': {'Elasticity': 2200.0, 'Poisson ratio': 0.35, 'Density': 1.05e-9},
            'PVC Plastic': {'Elasticity': 3000.0, 'Poisson ratio': 0.38, 'Density': 1.40e-9},
            'FR4 PCB': {'Elasticity': 22000.0, 'Poisson ratio': 0.14, 'Density': 1.85e-9},
            'Grade2 Titanium': {'Elasticity': 105000.0, 'Poisson ratio': 0.34, 'Density': 4.51e-9},
        }
        self.sections = {}
        self.parts = {}
        self.assemblies = {}
        self.part_instances = []
        self._next_instance_serial = 1
        self.active_instance_id = None

        self.currentAssembly = None
        self.currentPart = None
        self.currentSolution = None
        self.currentResults = {'solution': None, 'result': None, 'subresult': None}
        self.results_highlight_nodes = set()
        self.results_highlight_elements = set()

        self.nodesSelected = False
        self.selected_nodes = {}
        self.elementsSelected = False
        self.selected_elements = {}
        self.linesSelected = False
        self.selected_lines = {}
        self.facesSelected = False
        self.selected_faces = {}
        self.volumesSelected = False
        self.selected_volumes = {}
        self.selected_geometry_points = {}
        self.selectOption = 'lines'
        self.selected_geometry_instance_id = None
        self.selected_mesh_instance_id = None

        self.assembly_constraints = []
        self._next_constraint_serial = 1
        self.assembly_ground_instance_id = None
        self._selected_face_overlay_specs = []

        self.boundaries = {}
        self._next_boundary_serial = 1

        self.constraints = {}
        self._next_fem_constraint_serial = 1

        self.loads = {}
        self._next_load_serial = 1

        self.name = 'New Model'
        self.file_path = None
        self.modified = False
        self.fe_solutions = {}
        self.active_solution_id = None
        self._next_solution_serial = 1

        self.results = {}
        self.scaleShearBendDiagram = 1.
        self.scale_factor = 20.
        self.colors = {'selected_lines': (1.00, 0.00, 0.00, 1.0),
                       'selected_faces': (166 / 255.0, 55 / 255.0, 55 / 255.0, 1.0),
                       'loads':          (0.6875, 0.3984375, 0.375, 1.0),
                       'displacements':  (0.4140625, 0.48828125, 0.5546875, 1.0),
                       'constraints':    (0.7890625, 0.55859375, 0.2578125, 1.0)}
        self.displayLists = {'selected_nodes': None,
                             'selected_elements': None,
                             'selected_lines': None,
                             'selected_faces': None,
                             'selected_volumes': None,
                             'selected_geometry_points': None,
                             'constraints': None,
                             'solutions': {}}

        self._ensure_default_solution()

    def mark_modified(self):
        self.modified = True
        if hasattr(self.interface, '_update_window_title'):
            self.interface._update_window_title()

    def add_material(self, name, elasticity, poisson_ratio, density=0.0):
        name = str(name).strip()
        if not name:
            return False, 'Material name is required.'
        if name in self.materials:
            return False, 'A material named "%s" already exists.' % name
        try:
            E = float(elasticity)
            nu = float(poisson_ratio)
            rho = float(density)
        except (TypeError, ValueError):
            return False, 'Invalid numeric material property.'
        if E <= 0:
            return False, 'Elastic modulus must be positive.'
        if nu < 0.0 or nu >= 0.5:
            return False, 'Poisson ratio must be in [0, 0.5).'
        if rho < 0:
            return False, 'Density cannot be negative.'
        self.materials[name] = {
            'Elasticity': E,
            'Poisson ratio': nu,
            'Density': rho,
        }
        self.mark_modified()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True, None

    def modify_material(self, name, elasticity=None, poisson_ratio=None, density=None):
        name = str(name).strip()
        if name not in self.materials:
            return False, 'Unknown material "%s".' % name
        mat = dict(self.materials[name])
        try:
            if elasticity is not None:
                mat['Elasticity'] = float(elasticity)
            if poisson_ratio is not None:
                mat['Poisson ratio'] = float(poisson_ratio)
            if density is not None:
                mat['Density'] = float(density)
        except (TypeError, ValueError):
            return False, 'Invalid numeric material property.'
        E = float(mat.get('Elasticity', 0.0))
        nu = float(mat.get('Poisson ratio', 0.0))
        rho = float(mat.get('Density', 0.0))
        if E <= 0:
            return False, 'Elastic modulus must be positive.'
        if nu < 0.0 or nu >= 0.5:
            return False, 'Poisson ratio must be in [0, 0.5).'
        if rho < 0:
            return False, 'Density cannot be negative.'
        self.materials[name] = mat
        self.mark_modified()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True, None

    def add_section(self, name, sect_type, material_name, properties=None):
        name = str(name).strip()
        sect_type = str(sect_type).strip()
        if not name:
            return False, 'Section name is required.'
        if name in self.sections:
            return False, 'A section named "%s" already exists.' % name
        allowed = ('SolidSect', 'RodSect', 'BeamSect', 'PlaneSect', 'PlateSect', 'MassSect')
        if sect_type not in allowed:
            return False, 'Unknown section type: %s' % sect_type
        props = dict(properties or {})
        mat = None if sect_type == 'MassSect' else str(material_name or '').strip()
        if sect_type != 'MassSect':
            if not mat:
                return False, 'Select a material for this section.'
            if mat not in self.materials:
                return False, 'Material "%s" is not defined.' % mat
        try:
            if sect_type == 'RodSect':
                props['area'] = float(props['area'])
                if props['area'] <= 0:
                    return False, 'Area must be positive.'
            elif sect_type == 'BeamSect':
                props['area'] = float(props['area'])
                props['Izz'] = float(props.get('Izz', 0.0))
                props['Iyy'] = float(props.get('Iyy', 0.0))
                if props['area'] <= 0:
                    return False, 'Area must be positive.'
            elif sect_type in ('PlaneSect', 'PlateSect'):
                props['thickness'] = float(props['thickness'])
                if props['thickness'] <= 0:
                    return False, 'Thickness must be positive.'
                props['planestrain'] = bool(props.get('planestrain', False))
            elif sect_type == 'MassSect':
                for key in ('m', 'm_rx', 'm_ry', 'm_rz'):
                    props[key] = float(props.get(key, 0.0))
                    if props[key] < 0:
                        return False, 'Mass values cannot be negative.'
        except (TypeError, ValueError, KeyError):
            return False, 'Invalid section property value.'
        entry = {'type': sect_type, 'properties': props}
        if sect_type != 'MassSect':
            entry['material'] = mat
        else:
            entry['material'] = None
        self.sections[name] = entry
        self.mark_modified()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True, None

    def _mesh_element_ids_for_section_target(self, part, target_kind, elementset_name=None):
        if part is None or part.mesh is None or not part.mesh.elements:
            return []
        if target_kind == 'all':
            return list(part.mesh.elements.keys())
        if target_kind == 'selected':
            return [
                eid for eid in self.selected_elements.keys()
                if eid in part.mesh.elements
            ]
        if target_kind == 'elementset':
            es = part.elementsets.get(elementset_name) or []
            return [eid for eid in es if eid in part.mesh.elements]
        return []

    def part_section_status_suffix(self, part_name):
        """
        Tree label suffix for assembly instances: section assignment on mesh elements.

        Returns ``' (missing section)'``, ``' (assigned section)'``, or ``''`` if there
        is no volume mesh.
        """
        part = self.parts.get(part_name)
        if part is None or part.mesh is None or not getattr(part.mesh, 'elements', None):
            return ''
        missing = False
        for el in part.mesh.elements.values():
            if not getattr(el, 'section', None):
                missing = True
                break
        if missing:
            return ' (missing section)'
        return ' (assigned section)'

    def apply_section_assignment(self, part_name, section_name, target_kind,
                                 elementset_name=None):
        part = self.parts.get(part_name)
        if part is None:
            return False, 'No active part.'
        if section_name not in self.sections:
            return False, 'Section "%s" is not defined.' % section_name
        if part.mesh is None or not part.mesh.elements:
            return False, 'Part has no mesh. Mesh the part first.'
        eids = self._mesh_element_ids_for_section_target(
            part, target_kind, elementset_name)
        if not eids:
            if target_kind == 'selected':
                return False, 'No mesh elements selected.'
            if target_kind == 'elementset':
                return False, 'Elementset is empty or undefined.'
            return False, 'No elements to assign.'
        for eid in eids:
            part.mesh.elements[eid].section = section_name
        self.mark_modified()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True, len(eids)

    def _ensure_default_solution(self):
        if self.fe_solutions:
            if self.active_solution_id is None:
                self.active_solution_id = next(iter(self.fe_solutions.keys()))
            return self.active_solution_id
        sid = self.add_fe_solution(
            'Solution 1', 'Static', set_active=True, mark_modified=False)
        self._migrate_items_to_active_solution()
        return sid

    def add_fe_solution(self, label=None, sol_type='Static', set_active=True, mark_modified=True):
        sid = 'sol_%d' % self._next_solution_serial
        self._next_solution_serial += 1
        try:
            from sol_export import default_fe_solution_results
            default_results = default_fe_solution_results(sol_type)
        except ImportError:
            default_results = {}
        entry = {
            'id': sid,
            'label': str(label or sid),
            'type': str(sol_type),
            'suppressed': False,
            'boundaries': [],
            'loads': [],
            'fem_constraints': [],
            'results': default_results,
        }
        self.fe_solutions[sid] = entry
        if set_active:
            self.active_solution_id = sid
        if mark_modified:
            self.mark_modified()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return sid

    def remove_fe_solution(self, solution_id):
        if solution_id not in self.fe_solutions:
            return False
        if len(self.fe_solutions) <= 1:
            return False
        sol = self.fe_solutions.pop(solution_id)
        for bname in list(sol.get('boundaries') or []):
            self.remove_boundary(bname)
        for lname in list(sol.get('loads') or []):
            self.remove_load(lname)
        if self.active_solution_id == solution_id:
            self.active_solution_id = next(iter(self.fe_solutions.keys()))
        self.mark_modified()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def set_active_solution(self, solution_id):
        if solution_id in self.fe_solutions:
            self.active_solution_id = solution_id

    def set_solution_suppressed(self, solution_id, suppressed=True):
        sol = self.fe_solutions.get(solution_id)
        if sol is None:
            return False
        new_state = bool(suppressed)
        if bool(sol.get('suppressed', False)) == new_state:
            return True
        sol['suppressed'] = new_state
        self.mark_modified()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def _attach_to_active_solution(self, category, item_name):
        sid = self._ensure_default_solution()
        sol = self.fe_solutions[sid]
        lst = sol.get(category)
        if lst is not None and item_name not in lst:
            lst.append(item_name)
            self.mark_modified()

    def _detach_from_solutions(self, category, item_name):
        for sol in self.fe_solutions.values():
            lst = sol.get(category)
            if lst is not None and item_name in lst:
                lst.remove(item_name)

    def _migrate_items_to_active_solution(self):
        sid = self._ensure_default_solution()
        sol = self.fe_solutions[sid]
        for name in self.boundaries:
            if name not in sol['boundaries']:
                sol['boundaries'].append(name)
        for name in self.loads:
            if name not in sol['loads']:
                sol['loads'].append(name)




    def clear_selection_and_display_state(self):
        '''Clear pick/highlight state and viewer overlay display lists.'''
        self.nodesSelected = False
        self.elementsSelected = False
        self.linesSelected = False
        self.facesSelected = False
        self.volumesSelected = False
        self.selected_nodes.clear()
        self.selected_elements.clear()
        self.selected_lines.clear()
        self.selected_faces.clear()
        self.selected_volumes.clear()
        self.selected_geometry_points.clear()
        self.selected_geometry_instance_id = None
        self.selected_mesh_instance_id = None
        self._selected_face_overlay_specs = []
        for key in ('selected_nodes', 'selected_elements', 'selected_lines',
                    'selected_faces', 'selected_volumes', 'selected_geometry_points',
                    'constraints'):
            self.displayLists[key] = None

    def reset_session_content(self, name=None, clear_file_path=True):
        '''
        Remove parts, assembly, and analysis data from the current model.
        Default material library is kept. Used by Clear Model / New Model.
        '''
        self.parts.clear()
        self.part_instances.clear()
        self.assemblies.clear()
        self.assembly_constraints = []
        self.assembly_ground_instance_id = None
        self.active_instance_id = None
        self.currentAssembly = None
        self.currentPart = None
        self.sections.clear()
        self.boundaries.clear()
        self.loads.clear()
        self.constraints.clear()
        self.results.clear()
        self.fe_solutions.clear()
        self.active_solution_id = None
        self._next_instance_serial = 1
        self._next_constraint_serial = 1
        self._next_boundary_serial = 1
        self._next_load_serial = 1
        self._next_fem_constraint_serial = 1
        self._next_solution_serial = 1
        self.clear_selection_and_display_state()
        self._ensure_default_solution()
        if name is not None:
            self.name = str(name)
        if clear_file_path:
            self.file_path = None
        self.modified = False

    def setCurrentPart(self,part_name):
        '''
    Sets the current Part to part_name so the FEmodel knows what
    part is currently active, and the viewer knows what part to
    render if not viewing assembly.
    '''
        self.currentPart = self.parts[part_name]
        self.interface.viewer.updateDisplayList()

    def add_part_instance(self, part_name, transform=None):
        '''
        Register a PartInstance referencing an existing Part.
        Returns the new instance id.
        '''
        if part_name not in self.parts:
            raise ValueError('Unknown part: %s' % part_name)
        iid = 'inst-%d' % self._next_instance_serial
        self._next_instance_serial += 1
        inst = PartInstance(iid, part_name)
        if transform is not None:
            inst.transform = transform.returnCopy()
        self.part_instances.append(inst)
        self.active_instance_id = iid
        self.ensure_assembly_ground()
        self.interface.viewer.updateDisplayList()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return iid

    def remove_part_instance(self, instance_id):
        self.part_instances = [i for i in self.part_instances if i.id != instance_id]
        self.assembly_constraints = [
            c for c in self.assembly_constraints
            if c.fixed_instance_id != instance_id and c.moving_instance_id != instance_id]
        if self.assembly_ground_instance_id == instance_id:
            self.assembly_ground_instance_id = None
            self.ensure_assembly_ground()
        if self.active_instance_id == instance_id:
            self.active_instance_id = self.part_instances[-1].id if self.part_instances else None
        self.interface.viewer.updateDisplayList()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()

    def get_active_instance(self):
        for inst in self.part_instances:
            if inst.id == self.active_instance_id:
                return inst
        return None

    def set_active_instance(self, instance_id, highlight=True, sync_tree=True):
        for inst in self.part_instances:
            if inst.id == instance_id:
                self.active_instance_id = instance_id
                self.setCurrentPart(inst.part_name)
                if highlight:
                    self.highlight_instance(instance_id)
                iface = self.interface
                if sync_tree and hasattr(iface, '_sync_assembly_tree_selection'):
                    iface._sync_assembly_tree_selection()
                return True
        return False

    def highlight_part_lines(self, part, instance_id=None):
        '''Highlight all geometry lines of a part (whole instance or current part).'''
        if part is None:
            return
        self.selectOption = 'part'
        self.selected_faces.clear()
        self.facesSelected = False
        self.displayLists['selected_faces'] = None
        self._selected_face_overlay_specs = []
        self.selected_geometry_points.clear()
        self.displayLists['selected_geometry_points'] = None

        self.selected_lines.clear()
        for lid, line in part.lines.items():
            self.selected_lines[lid] = line
        self.linesSelected = len(self.selected_lines) > 0
        self.selected_geometry_instance_id = instance_id

        if self.interface is not None:
            viewer = self.interface.viewer
            if instance_id is not None:
                viewer.viewAssembly = True
            if not viewer.viewMesh:
                viewer.viewGeometry = True
            viewer.makeCurrent()
            self.selectedFeaturesDisplayList()
            viewer.update()

    def highlight_instance(self, instance_id):
        '''Highlight all geometry lines of an assembly instance in red.'''
        inst = self._part_instance_by_id(instance_id)
        if inst is None:
            return
        part = self.parts.get(inst.part_name)
        if part is None:
            return
        self.highlight_part_lines(part, instance_id)

    def translate_active_instance(self, dx, dy, dz):
        inst = self.get_active_instance()
        if inst is None:
            return False
        if getattr(inst, 'fixed', False):
            return False
        t = Matrix4x4.translation(Vector3D(dx, dy, dz))
        inst.transform = t * inst.transform
        self.interface.viewer.updateDisplayList()
        return True

    def rotate_active_instance(self, angle_degrees, axis):
        '''
        Rotate the active instance about a **world** axis through the origin
        (angle in degrees, axis one of 'x', 'y', 'z').
        '''
        inst = self.get_active_instance()
        if inst is None:
            return False
        if getattr(inst, 'fixed', False):
            return False
        ax = (axis or 'z').lower().strip()
        if ax == 'x':
            av = Vector3D(1.0, 0.0, 0.0)
        elif ax == 'y':
            av = Vector3D(0.0, 1.0, 0.0)
        elif ax == 'z':
            av = Vector3D(0.0, 0.0, 1.0)
        else:
            return False
        rad = math.radians(float(angle_degrees))
        R = Matrix4x4.rotationAroundOrigin(rad, av.normalized())
        inst.transform = R * inst.transform
        self.interface.viewer.updateDisplayList()
        return True

    def duplicate_active_instance_offset(self, dx, dy, dz):
        inst = self.get_active_instance()
        if inst is None:
            return None
        return self.duplicate_instance_offset(inst.id, dx, dy, dz)

    def duplicate_instance_offset(self, instance_id, dx, dy, dz):
        inst = self._instance_by_id(instance_id)
        if inst is None:
            return None
        t = Matrix4x4.translation(Vector3D(dx, dy, dz))
        new_xform = t * inst.transform.returnCopy()
        return self.add_part_instance(inst.part_name, transform=new_xform)

    def rename_instance(self, old_id, new_id):
        old_id = (old_id or '').strip()
        new_id = (new_id or '').strip()
        if not old_id or not new_id or old_id == new_id:
            return False
        if any(i.id == new_id for i in self.part_instances):
            return False
        for inst in self.part_instances:
            if inst.id == old_id:
                inst.id = new_id
                if self.active_instance_id == old_id:
                    self.active_instance_id = new_id
                for c in self.assembly_constraints:
                    if c.fixed_instance_id == old_id:
                        c.fixed_instance_id = new_id
                    if c.moving_instance_id == old_id:
                        c.moving_instance_id = new_id
                self.interface.viewer.updateDisplayList()
                if hasattr(self.interface, 'refreshModelTrees'):
                    self.interface.refreshModelTrees()
                return True
        return False

    def rename_part(self, old_name, new_name):
        old_name = (old_name or '').strip()
        new_name = (new_name or '').strip()
        if not old_name or not new_name or old_name == new_name:
            return False
        if old_name not in self.parts:
            return False
        if new_name in self.parts:
            return False
        part = self.parts.pop(old_name)
        part.name = new_name
        self.parts[new_name] = part
        for inst in self.part_instances:
            if inst.part_name == old_name:
                inst.part_name = new_name
        self.interface.viewer.updateDisplayList()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def viewer_center_matrix(self):
        '''Viewer model-centering transform (translation only), matching the GL stack.'''
        v = self.interface.viewer
        if not getattr(v, 'modelCentered', True):
            return Matrix4x4()
        vs = v.currentDisplayList.get('view_scope') or {}
        if 'max' not in vs or 'min' not in vs:
            return Matrix4x4()
        tx = -(vs['max'][0] + vs['min'][0]) / 2.0
        ty = -(vs['max'][1] + vs['min'][1]) / 2.0
        tz = -(vs['max'][2] + vs['min'][2]) / 2.0
        return Matrix4x4.translation(Vector3D(tx, ty, tz))

    def instance_scene_transform(self, inst):
        '''Part local → OpenGL scene space (centering ∘ instance), same as picking.'''
        Tc = self.viewer_center_matrix()
        if inst is None:
            return Tc
        return Tc * inst.transform

    def _instance_by_id(self, iid):
        return next((i for i in self.part_instances if i.id == iid), None)

    @staticmethod
    def _mat4x4_to_numpy(M):
        m = M.m
        return np.array(
            [[m[0], m[4], m[8], m[12]],
             [m[1], m[5], m[9], m[13]],
             [m[2], m[6], m[10], m[14]],
             [m[3], m[7], m[11], m[15]]],
            dtype=np.float64)

    @staticmethod
    def _numpy_to_mat4x4(A):
        a = np.asarray(A, dtype=np.float64)
        M = Matrix4x4()
        M.m[0] = a[0, 0]
        M.m[4] = a[0, 1]
        M.m[8] = a[0, 2]
        M.m[12] = a[0, 3]
        M.m[1] = a[1, 0]
        M.m[5] = a[1, 1]
        M.m[9] = a[1, 2]
        M.m[13] = a[1, 3]
        M.m[2] = a[2, 0]
        M.m[6] = a[2, 1]
        M.m[10] = a[2, 2]
        M.m[14] = a[2, 3]
        M.m[3] = a[3, 0]
        M.m[7] = a[3, 1]
        M.m[11] = a[3, 2]
        M.m[15] = a[3, 3]
        return M

    @staticmethod
    def _rodrigues_R(w):
        w = np.asarray(w, dtype=np.float64).reshape(3)
        th = float(np.linalg.norm(w))
        if th < 1e-14:
            return np.eye(3, dtype=np.float64)
        k = w / th
        x, y, z = k[0], k[1], k[2]
        K = np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]], dtype=np.float64)
        s = math.sin(th)
        c = math.cos(th)
        return np.eye(3) + s * K + (1.0 - c) * (K @ K)

    @staticmethod
    def _compose_delta_scene(W0, t, rotvec):
        '''Left-multiply baseline scene pose by small translation ``t`` and rotvec.'''
        R = FEmodel._rodrigues_R(rotvec)
        D = np.eye(4, dtype=np.float64)
        D[:3, :3] = R
        D[:3, 3] = np.asarray(t, dtype=np.float64).reshape(3)
        return D @ W0

    def _assembly_solve_characteristic_length(self):
        try:
            vr = float(self.interface.viewer.currentDisplayList.get('view_radius', 2.0))
        except (TypeError, AttributeError, ValueError):
            vr = 2.0
        return max(abs(vr), 1e-6)

    def _set_instance_transform_from_scene_W(self, inst, W_np):
        Tc = self.viewer_center_matrix()
        Tc_inv = self._inverse_pure_translation(Tc)
        inst.transform = Tc_inv * self._numpy_to_mat4x4(W_np)

    def _assembly_constraint_prepare_one(self, c):
        '''
        Numeric reference data in part-local coords for one constraint.
        Returns ``(data_dict, None)`` or ``(None, error_message)``.
        '''
        fi = self._instance_by_id(c.fixed_instance_id)
        mi = self._instance_by_id(c.moving_instance_id)
        if fi is None or mi is None:
            return None, 'Instance missing.'
        part_f = self.parts.get(fi.part_name)
        part_m = self.parts.get(mi.part_name)
        if part_f is None or part_m is None:
            return None, 'Part missing.'
        if c.fixed_face_id not in part_f.faces or c.moving_face_id not in part_m.faces:
            return None, 'Face missing.'
        ff = part_f.faces[c.fixed_face_id]
        fm = part_m.faces[c.moving_face_id]
        if c.type in (
                AssemblyConstraint.COINCIDENT_PLANES,
                AssemblyConstraint.PLANE_DISTANCE,
                AssemblyConstraint.PARALLEL_PLANES):
            p_f, n_f = self._plane_reference_part_local(part_f, ff)
            p_m, n_m = self._plane_reference_part_local(part_m, fm)
            if p_f is None or n_f is None or p_m is None or n_m is None:
                return None, 'Plane reference unavailable.'
            return ({
                'kind': 'plane',
                'ctype': c.type,
                'pf': np.array([p_f.x(), p_f.y(), p_f.z()], dtype=np.float64),
                'nf': np.array([n_f.x(), n_f.y(), n_f.z()], dtype=np.float64),
                'pm': np.array([p_m.x(), p_m.y(), p_m.z()], dtype=np.float64),
                'nm': np.array([n_m.x(), n_m.y(), n_m.z()], dtype=np.float64),
                'opposed': bool(getattr(c, 'opposed_normals', True)),
                'offset': float(getattr(c, 'plane_offset', 0.0)),
            }, None)
        if c.type == AssemblyConstraint.CONCENTRIC_CYLINDERS:
            C_f, a_f = self._cylinder_reference_part_local(part_f, ff)
            C_m, a_m = self._cylinder_reference_part_local(part_m, fm)
            if C_f is None or a_f is None or C_m is None or a_m is None:
                return None, 'Cylinder axis unavailable.'
            return ({
                'kind': 'cyl',
                'pf': np.array([C_f.x(), C_f.y(), C_f.z()], dtype=np.float64),
                'nf': np.array([a_f.x(), a_f.y(), a_f.z()], dtype=np.float64),
                'pm': np.array([C_m.x(), C_m.y(), C_m.z()], dtype=np.float64),
                'nm': np.array([a_m.x(), a_m.y(), a_m.z()], dtype=np.float64),
                'axis_flip': bool(getattr(c, 'axis_align_flip', False)),
            }, None)
        return None, 'Unknown constraint type.'

    @staticmethod
    def _transform_scene(W, p_local, n_local):
        R = W[:3, :3]
        t = W[:3, 3]
        p = R @ p_local + t
        n = R @ n_local
        ln = float(np.linalg.norm(n))
        if ln < 1e-15:
            return p, n
        return p, n / ln

    @staticmethod
    def _plane_constraint_residuals(Wf, Wm, dat, inv_L):
        pf, nf = FEmodel._transform_scene(Wf, dat['pf'], dat['nf'])
        pm, nm = FEmodel._transform_scene(Wm, dat['pm'], dat['nm'])
        opposed = dat['opposed']
        ntar = -nf if opposed else nf
        # Cross is zero for parallel **or antiparallel** nm vs ntar; flip mate needs signed sense.
        r_cross = np.cross(nm, ntar)
        r_dot = 1.0 - float(np.dot(nm, ntar))
        r_align = np.concatenate([r_cross, np.array([r_dot], dtype=np.float64)])
        if dat['ctype'] == AssemblyConstraint.PARALLEL_PLANES:
            return r_align
        off = float(dat['offset']) if dat['ctype'] == AssemblyConstraint.PLANE_DISTANCE else 0.0
        gap = float(np.dot(pm - pf, nf))
        r_g = (gap - off) * inv_L
        return np.concatenate([r_align, np.array([r_g], dtype=np.float64)])

    @staticmethod
    def _cyl_constraint_residuals(Wf, Wm, dat, inv_L):
        Cf, af = FEmodel._transform_scene(Wf, dat['pf'], dat['nf'])
        Cm, am = FEmodel._transform_scene(Wm, dat['pm'], dat['nm'])
        if dat['axis_flip']:
            tgt = -af
        else:
            tgt = af
        lt = float(np.linalg.norm(tgt))
        if lt > 1e-15:
            tgt = tgt / lt
        r_ax = np.cross(am, tgt)
        r_ax_dot = 1.0 - float(np.dot(am, tgt))
        a_ref = af / max(float(np.linalg.norm(af)), 1e-15)
        dvec = Cm - Cf
        perp = dvec - np.dot(dvec, a_ref) * a_ref
        return np.concatenate(
            [r_ax, np.array([r_ax_dot], dtype=np.float64), perp * inv_L])

    def ensure_assembly_ground(self):
        '''Pick the assembly ground instance (first instance if unset).'''
        if not self.part_instances:
            self.assembly_ground_instance_id = None
            return None
        gid = getattr(self, 'assembly_ground_instance_id', None)
        if gid and self._instance_by_id(gid) is not None:
            return gid
        gid = self.part_instances[0].id
        self.assembly_ground_instance_id = gid
        return gid

    def set_assembly_ground(self, instance_id):
        '''Set which instance is grounded (removed from the pose solver).'''
        if self._instance_by_id(instance_id) is None:
            return False
        self.assembly_ground_instance_id = instance_id
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def _instance_is_solver_fixed(self, inst):
        if inst is None:
            return True
        if getattr(inst, 'fixed', False):
            return True
        gid = getattr(self, 'assembly_ground_instance_id', None)
        return gid is not None and inst.id == gid

    @staticmethod
    def _constraint_equation_count(dat):
        if dat['kind'] == 'cyl':
            return 7
        if dat['ctype'] == AssemblyConstraint.PARALLEL_PLANES:
            return 4
        return 5

    def _constraint_residual_vector(self, c, dat, Wf, Wm, inv_L):
        if dat['kind'] == 'plane':
            return self._plane_constraint_residuals(Wf, Wm, dat, inv_L)
        return self._cyl_constraint_residuals(Wf, Wm, dat, inv_L)

    def _apply_one_constraint_analytical(self, c, allow_skip_fixed_moving=False):
        '''Move ``c.moving_instance_id`` to satisfy one mate vs the fixed face.'''
        fixed_inst = self._instance_by_id(c.fixed_instance_id)
        moving_inst = self._instance_by_id(c.moving_instance_id)
        if fixed_inst is None or moving_inst is None:
            return False, 'Instance missing.'
        if self._instance_is_solver_fixed(moving_inst):
            if allow_skip_fixed_moving:
                return True, ''
            why = 'fixed' if getattr(moving_inst, 'fixed', False) else 'grounded'
            return False, (
                'Mate %s would move %s (%s). That instance cannot move. '
                'For a new mate, set the moving part active in the Assembly tree; '
                'for replay, unfix it or change the assembly ground.'
                % (c.id, moving_inst.id, why))
        part_f = self.parts.get(fixed_inst.part_name)
        part_m = self.parts.get(moving_inst.part_name)
        if part_f is None or part_m is None:
            return False, 'Part missing.'
        if c.fixed_face_id not in part_f.faces or c.moving_face_id not in part_m.faces:
            return False, 'Face missing.'
        ff = part_f.faces[c.fixed_face_id]
        fm = part_m.faces[c.moving_face_id]
        if c.type == AssemblyConstraint.PARALLEL_PLANES:
            ok, err = self.apply_parallel_planes_orientation_to_moving(
                fixed_inst, moving_inst, ff, fm,
                opposed_normals=c.opposed_normals)
        elif c.type == AssemblyConstraint.CONCENTRIC_CYLINDERS:
            ok, err = self.apply_concentric_cylinders_to_moving(
                fixed_inst, moving_inst, ff, fm,
                axis_align_flip=getattr(c, 'axis_align_flip', False))
        elif c.type in (
                AssemblyConstraint.COINCIDENT_PLANES,
                AssemblyConstraint.PLANE_DISTANCE):
            off = 0.0 if c.type == AssemblyConstraint.COINCIDENT_PLANES else float(
                getattr(c, 'plane_offset', 0.0))
            ok, err = self.apply_parallel_planes_to_moving(
                fixed_inst, moving_inst, ff, fm,
                opposed_normals=c.opposed_normals,
                offset_along_fixed_normal=off)
        else:
            return False, 'Unknown constraint type.'
        return ok, err or ''

    def _assembly_mate_health(self):
        '''Residual norms and DOF summary for the current assembly poses.'''
        self.ensure_assembly_ground()
        prepared = []
        for c in self.assembly_constraints:
            dat, err = self._assembly_constraint_prepare_one(c)
            if dat is None:
                prepared.append((c, None, err or 'Invalid'))
            else:
                prepared.append((c, dat, None))
        touched = set()
        for c in self.assembly_constraints:
            touched.add(c.fixed_instance_id)
            touched.add(c.moving_instance_id)
        n_dof = 6 * sum(
            1 for i in self.part_instances
            if i.id in touched and not self._instance_is_solver_fixed(i))
        n_eq = sum(
            self._constraint_equation_count(dat)
            for _c, dat, err in prepared if dat is not None)
        if n_dof == 0:
            dof_status = 'no_free_bodies'
        elif n_eq > n_dof + 2:
            dof_status = 'over-defined'
        elif n_eq + 3 < n_dof:
            dof_status = 'under-defined'
        else:
            dof_status = 'well-defined'
        L = self._assembly_solve_characteristic_length()
        inv_L = 1.0 / L
        W_snap = {}
        for iid in touched:
            inst = self._instance_by_id(iid)
            if inst is not None:
                W_snap[iid] = self._mat4x4_to_numpy(self.instance_scene_transform(inst))
        rows = []
        max_res = 0.0
        for c, dat, err in prepared:
            if dat is None:
                rows.append({
                    'id': c.id,
                    'type': c.type,
                    'residual': None,
                    'ok': False,
                    'error': err,
                })
                continue
            Wf = W_snap.get(c.fixed_instance_id)
            Wm = W_snap.get(c.moving_instance_id)
            if Wf is None or Wm is None:
                rows.append({
                    'id': c.id,
                    'type': c.type,
                    'residual': None,
                    'ok': False,
                    'error': 'pose missing',
                })
                continue
            r = self._constraint_residual_vector(c, dat, Wf, Wm, inv_L)
            rn = float(np.linalg.norm(r))
            max_res = max(max_res, rn)
            tol = 0.15 if c.type == AssemblyConstraint.PARALLEL_PLANES else 0.08
            rows.append({
                'id': c.id,
                'type': c.type,
                'residual': rn,
                'ok': rn < tol,
                'error': None,
            })
        health = {
            'ground_id': self.assembly_ground_instance_id,
            'n_constraints': len(self.assembly_constraints),
            'n_equations': n_eq,
            'n_dof': n_dof,
            'dof_status': dof_status,
            'constraints': rows,
            'max_residual': max_res,
        }
        self._store_constraint_residuals(health)
        return health

    def _store_constraint_residuals(self, health):
        for c in self.assembly_constraints:
            c._last_residual = None
        for row in (health or {}).get('constraints') or []:
            c = next(
                (x for x in self.assembly_constraints if x.id == row.get('id')), None)
            if c is not None and row.get('residual') is not None:
                c._last_residual = float(row['residual'])

    def format_assembly_mate_health(self, health):
        if not health:
            return ''
        lines = [
            'Ground: %s' % (health.get('ground_id') or '(none)'),
            'DOF status: %s (%d equations, %d pose DOF)' % (
                health.get('dof_status', '?'),
                int(health.get('n_equations', 0)),
                int(health.get('n_dof', 0))),
            'Max constraint residual: %.4g' % float(health.get('max_residual', 0.0)),
            '',
        ]
        for row in health.get('constraints') or []:
            if row.get('residual') is None:
                lines.append('  %s: %s' % (row.get('id'), row.get('error') or 'failed'))
            else:
                mark = 'OK' if row.get('ok') else 'HIGH'
                lines.append('  %s (%s): residual %.4g [%s]' % (
                    row.get('id'), row.get('type'), row['residual'], mark))
        if health.get('dof_status') in ('under-defined', 'over-defined'):
            lines.append('')
            lines.append(
                'Tip: mate from the ground instance outward; the active instance is the one that moves.')
        return '\n'.join(lines)

    def _apply_new_assembly_constraint(self, c):
        '''Apply only the newly added mate (does not replay earlier mates).'''
        self.ensure_assembly_ground()
        ok, err = self._apply_one_constraint_analytical(c)
        if not ok:
            return False, err or 'Mate failed.', {}
        self.interface.viewer.updateDisplayList()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        health = self._assembly_mate_health()
        return True, '', {'method': 'sequential', 'health': health}

    def _solve_assembly_sequential(self):
        '''Apply mates in creation order (SolidWorks-style mate stacking).'''
        self.ensure_assembly_ground()
        if not self.assembly_constraints:
            return True, '', {}
        backup = {
            i.id: i.transform.returnCopy()
            for i in self.part_instances}
        for c in self.assembly_constraints:
            ok, err = self._apply_one_constraint_analytical(
                c, allow_skip_fixed_moving=True)
            if not ok:
                for inst in self.part_instances:
                    inst.transform = backup[inst.id].returnCopy()
                self.interface.viewer.updateDisplayList()
                health = self._assembly_mate_health()
                return False, err or 'Sequential mate failed.', {
                    'method': 'sequential', 'health': health}
        self.interface.viewer.updateDisplayList()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        health = self._assembly_mate_health()
        return True, '', {'method': 'sequential', 'health': health}

    def solve_assembly_constraints(self, mode='sequential'):
        '''
        ``mode='sequential'`` (default): apply mates in order; only the moving
        instance of each mate is adjusted. ``mode='joint'``: simultaneous
        nonlinear solve for re-solve-all.
        '''
        if not self.assembly_constraints:
            return True, '', {}
        self.ensure_assembly_ground()
        if mode == 'sequential':
            return self._solve_assembly_sequential()
        return self._solve_assembly_joint()

    def _solve_assembly_joint(self):
        '''
        Adjust all non-grounded, non-fixed touched instances jointly
        (nonlinear least squares in scene space).
        '''
        if least_squares is None:
            return False, 'Install scipy for joint assembly re-solve.', {}
        touched = set()
        for c in self.assembly_constraints:
            touched.add(c.fixed_instance_id)
            touched.add(c.moving_instance_id)
        variables = [
            i for i in self.part_instances
            if i.id in touched and not self._instance_is_solver_fixed(i)]
        if not variables:
            health = self._assembly_mate_health()
            return True, '', {
                'note': 'all_constrained_instances_fixed',
                'method': 'joint',
                'health': health,
            }
        prepared = []
        for c in self.assembly_constraints:
            dat, err = self._assembly_constraint_prepare_one(c)
            if dat is None:
                return False, err or 'Invalid constraint.', {}
            prepared.append((c, dat))
        W0 = {
            i.id: self._mat4x4_to_numpy(self.instance_scene_transform(i))
            for i in self.part_instances if i.id in touched}
        var_index = {inst.id: k for k, inst in enumerate(variables)}
        L = self._assembly_solve_characteristic_length()
        inv_L = 1.0 / L
        lam = 1e-7 / max(L * L, 1e-12)
        backup = {i.id: i.transform.returnCopy() for i in variables}

        def scene_W(iid, xvec):
            inst = self._instance_by_id(iid)
            base = W0[iid]
            if inst is None:
                return base
            if self._instance_is_solver_fixed(inst):
                return base
            ix = var_index.get(iid)
            if ix is None:
                return base
            o = ix * 6
            return self._compose_delta_scene(base, xvec[o:o + 3], xvec[o + 3:o + 6])

        def constraint_blocks(xvec):
            blocks = []
            for _c, dat in prepared:
                Wf = scene_W(_c.fixed_instance_id, xvec)
                Wm = scene_W(_c.moving_instance_id, xvec)
                if dat['kind'] == 'plane':
                    blocks.append(self._plane_constraint_residuals(Wf, Wm, dat, inv_L))
                else:
                    blocks.append(self._cyl_constraint_residuals(Wf, Wm, dat, inv_L))
            return blocks

        def residual_vector(xvec):
            blocks = constraint_blocks(xvec)
            r = np.concatenate(blocks) if blocks else np.zeros(0, dtype=np.float64)
            if lam > 0.0:
                r = np.concatenate([r, np.sqrt(lam) * xvec])
            return r

        x0 = np.zeros(6 * len(variables), dtype=np.float64)
        b0 = constraint_blocks(x0)
        n0_c = float(np.linalg.norm(np.concatenate(b0))) if b0 else 0.0
        n_c = len(self.assembly_constraints)
        n_v = len(variables)
        # Cap work: large nfev was causing multi-second stalls on small assemblies.
        max_nfev = int(min(5000, max(350, 900 * n_v * max(1, n_c))))
        try:
            res = least_squares(
                residual_vector, x0, method='trf', max_nfev=max_nfev,
                ftol=1e-8, xtol=1e-8, gtol=1e-8)
        except Exception as ex:
            for inst in variables:
                inst.transform = backup[inst.id].returnCopy()
            self.interface.viewer.updateDisplayList()
            health = self._assembly_mate_health()
            return False, str(ex), {'method': 'joint', 'health': health}
        x_sol = res.x
        b_sol = constraint_blocks(x_sol)
        nf_c = float(np.linalg.norm(np.concatenate(b_sol))) if b_sol else 0.0
        msg = (getattr(res, 'message', None) or '').lower()
        nfev = int(getattr(res, 'nfev', 0) or 0)
        hit_eval_cap = (
            (not res.success and nfev >= max_nfev - 2)
            or 'function evaluation' in msg
            or 'maximum number' in msg)
        # Accept if scipy converged, or hit eval cap but constraint residuals shrank enough.
        constraint_ok = nf_c <= max(1.2e-1, 2.5 * max(n0_c, 1e-14))
        improved = (nf_c <= n0_c * 1.05 + 1e-14) or (
            n0_c < 1e-7 and nf_c < 5e-6)
        ok_result = bool(
            res.success
            or (hit_eval_cap and improved and constraint_ok)
            or (improved and nf_c < 5e-2))
        if not ok_result:
            for inst in variables:
                inst.transform = backup[inst.id].returnCopy()
            self.interface.viewer.updateDisplayList()
            health = self._assembly_mate_health()
            return False, (getattr(res, 'message', None) or 'Solver did not converge.'), {
                'cost': nf_c, 'initial_cost': n0_c, 'method': 'joint', 'health': health}
        if res.success and nf_c > max(0.22, 5.0 * max(n0_c, 1e-14)):
            for inst in variables:
                inst.transform = backup[inst.id].returnCopy()
            self.interface.viewer.updateDisplayList()
            health = self._assembly_mate_health()
            return False, 'Assembly constraints could not be satisfied; poses reverted.', {
                'cost': nf_c, 'initial_cost': n0_c, 'method': 'joint', 'health': health}
        for inst in variables:
            ix = var_index[inst.id]
            o = ix * 6
            Wi = self._compose_delta_scene(W0[inst.id], x_sol[o:o + 3], x_sol[o + 3:o + 6])
            self._set_instance_transform_from_scene_W(inst, Wi)
        self.interface.viewer.updateDisplayList()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        health = self._assembly_mate_health()
        return True, '', {
            'cost': nf_c, 'initial_cost': n0_c,
            'message': getattr(res, 'message', ''),
            'solver_success': bool(res.success),
            'method': 'joint',
            'health': health,
        }

    @staticmethod
    def _inverse_pure_translation(T):
        M = Matrix4x4()
        M.m = list(T.m)
        M.m[12] = -T.m[12]
        M.m[13] = -T.m[13]
        M.m[14] = -T.m[14]
        return M

    @staticmethod
    def _plane_reference_from_mesh(face):
        '''
        Plane from tessellated face (OpenCascade import uses type ``occ``, no ``normal_v``).
        Uses mesh centroid and area-weighted sum of triangle normals.
        '''
        gm = getattr(face, 'g_mesh', None) or {}
        nodes = gm.get('nodes') or {}
        elms = gm.get('elements') or {}
        if len(nodes) < 3 or not elms:
            return None, None
        acc = [0.0, 0.0, 0.0]
        for c in nodes.values():
            acc[0] += float(c[0])
            acc[1] += float(c[1])
            acc[2] += float(c[2])
        invn = 1.0 / max(len(nodes), 1)
        p = Point3D(acc[0] * invn, acc[1] * invn, acc[2] * invn)
        n_sum = Vector3D(0.0, 0.0, 0.0)
        for _eid, tri in elms.items():
            try:
                i, j, k = int(tri[0]), int(tri[1]), int(tri[2])
                p0 = nodes[i]
                p1 = nodes[j]
                p2 = nodes[k]
            except (KeyError, TypeError, ValueError, IndexError):
                continue
            v0 = Vector3D(float(p0[0]), float(p0[1]), float(p0[2]))
            v1 = Vector3D(float(p1[0]), float(p1[1]), float(p1[2]))
            v2 = Vector3D(float(p2[0]), float(p2[1]), float(p2[2]))
            e1 = v1 - v0
            e2 = v2 - v0
            n_sum = n_sum + (e1 ^ e2)
        if n_sum.length() < 1e-20:
            return None, None
        n = n_sum.normalized()
        return p, n

    def _plane_reference_part_local(self, part, face):
        '''
        Reference point and unit normal in part-local coordinates for mating.
        Uses legacy STEP plane data when present; otherwise fits a plane from
        the display mesh (``occ`` / tessellated import).
        '''
        ft = getattr(face, 'type', None)
        if ft == 'plane' and hasattr(face, 'normal_v') and face.normal_v is not None:
            n = face.normal_v.normalized()
            if n.length() < 1e-12:
                return None, None
            if getattr(face, 'centroid', None) is None:
                try:
                    face.getFacePoints()
                except Exception:
                    pass
            if getattr(face, 'centroid', None) is not None:
                p = face.centroid.returnCopy()
            else:
                p, _ = self._plane_reference_from_mesh(face)
                if p is None:
                    return None, None
            return p, n
        p, n = self._plane_reference_from_mesh(face)
        if p is not None and n is not None:
            return p, n
        return None, None

    @staticmethod
    def _vertices_numpy_from_face(face):
        '''Unique mesh vertices as (N,3) float64, or None.'''
        gm = getattr(face, 'g_mesh', None) or {}
        nodes = gm.get('nodes') or {}
        if not nodes:
            return None
        return np.array([np.asarray(v, dtype=np.float64)[:3] for v in nodes.values()],
                        dtype=np.float64)

    @staticmethod
    def _cylinder_axis_direction_from_mesh(face):
        '''
        Unit axis from tessellated face: smallest eigenvector of ``Σ w n nᵀ``
        (area-weighted triangle normals). Returns ``(a_np (3,), or None)``.
        '''
        gm = getattr(face, 'g_mesh', None) or {}
        nodes = gm.get('nodes') or {}
        elms = gm.get('elements') or {}
        if len(nodes) < 3 or not elms:
            return None
        M = np.zeros((3, 3), dtype=np.float64)
        for _eid, tri in elms.items():
            try:
                i, j, k = int(tri[0]), int(tri[1]), int(tri[2])
                p0 = np.array(nodes[i], dtype=np.float64)[:3]
                p1 = np.array(nodes[j], dtype=np.float64)[:3]
                p2 = np.array(nodes[k], dtype=np.float64)[:3]
            except (KeyError, TypeError, ValueError, IndexError):
                continue
            e1 = p1 - p0
            e2 = p2 - p0
            cr = np.cross(e1, e2)
            area = 0.5 * np.linalg.norm(cr)
            if area < 1e-18:
                continue
            n = cr / (2.0 * area)
            M += area * np.outer(n, n)
        if np.linalg.norm(M) < 1e-24:
            return None
        evals, evecs = np.linalg.eigh(M)
        ev = sorted(float(x) for x in evals)
        lam0, lam1, lam2 = ev[0], ev[1], ev[2]
        if lam2 < 1e-20:
            return None
        if lam1 < lam0 * 4.0:
            return None
        if lam0 > 0.35 * lam1:
            return None
        axis_idx = int(np.argmin(evals))
        a = evecs[:, axis_idx].astype(np.float64)
        ln = np.linalg.norm(a)
        if ln < 1e-12:
            return None
        return a / ln

    @staticmethod
    def _axis_point_from_vertices_numpy(pts, a):
        '''
        Point on the cylinder axis: 2D circle fit in the plane ⟂ ``a`` through the
        mesh centroid. ``pts`` is (N,3), ``a`` is (3,) unit. Returns (3,) ndarray.
        '''
        if pts.shape[0] < 3:
            vbar = np.mean(pts, axis=0)
            return vbar - a * float(np.dot(vbar, a))
        vbar = np.mean(pts, axis=0)
        a = np.asarray(a, dtype=np.float64).reshape(3)
        a = a / max(np.linalg.norm(a), 1e-15)
        tmp = np.array([1.0, 0.0, 0.0], dtype=np.float64)
        if abs(float(np.dot(a, tmp))) > 0.9:
            tmp = np.array([0.0, 1.0, 0.0], dtype=np.float64)
        e1 = np.cross(a, tmp)
        e1 = e1 / max(np.linalg.norm(e1), 1e-15)
        e2 = np.cross(a, e1)
        rel = pts - vbar
        u = np.dot(rel, e1)
        w = np.dot(rel, e2)
        if np.std(u) + np.std(w) < 1e-14 * (np.max(np.abs(u)) + np.max(np.abs(w)) + 1.0):
            return vbar - a * float(np.dot(vbar, a))
        Z = u * u + w * w
        A = np.column_stack([u, w, np.ones(len(u))])
        try:
            sol, *_ = np.linalg.lstsq(A, Z, rcond=None)
            p0, p1, _p2 = sol
            cx, cy = 0.5 * float(p0), 0.5 * float(p1)
        except np.linalg.LinAlgError:
            cx, cy = 0.0, 0.0
        return vbar + cx * e1 + cy * e2

    @staticmethod
    def _cylinder_reference_from_mesh(face):
        '''
        Point **on the cylinder axis** and unit axis direction (part-local).
        Axis direction from normal covariance; axis point from circle fit of
        vertices projected onto plane ⟂ axis (mesh centroid alone is off-axis
        for partial cylinders).
        '''
        pts = FEmodel._vertices_numpy_from_face(face)
        if pts is None or pts.shape[0] < 3:
            return None, None
        a = FEmodel._cylinder_axis_direction_from_mesh(face)
        if a is None:
            return None, None
        p = FEmodel._axis_point_from_vertices_numpy(pts, a)
        return Point3D(float(p[0]), float(p[1]), float(p[2])), Vector3D(
            float(a[0]), float(a[1]), float(a[2]))

    def _cylinder_reference_part_local(self, part, face):
        '''
        A point on the cylinder axis and unit axis direction in part-local coords.
        '''
        ft = getattr(face, 'type', None)
        pts = self._vertices_numpy_from_face(face)
        if ft == 'cylindrical' and hasattr(face, 'normal_v') and face.normal_v is not None:
            a = face.normal_v.normalized()
            if a.length() < 1e-12:
                return None, None
            a_np = np.array([a.x(), a.y(), a.z()], dtype=np.float64)
            if pts is not None and pts.shape[0] >= 3:
                p = self._axis_point_from_vertices_numpy(pts, a_np)
                return Point3D(float(p[0]), float(p[1]), float(p[2])), a
            if getattr(face, 'centroid', None) is None:
                try:
                    face.getFacePoints()
                except Exception:
                    pass
            arr = getattr(face, 'points', None)
            if arr is not None and hasattr(arr, 'shape') and arr.shape[0] >= 3:
                pfit = self._axis_point_from_vertices_numpy(
                    np.asarray(arr, dtype=np.float64)[:, :3], a_np)
                return Point3D(float(pfit[0]), float(pfit[1]), float(pfit[2])), a
            if getattr(face, 'centroid', None) is not None:
                c = face.centroid
                cv = np.array([c.x(), c.y(), c.z()], dtype=np.float64)
                p = cv - a_np * float(np.dot(cv, a_np))
                return Point3D(float(p[0]), float(p[1]), float(p[2])), a
            return None, None
        if ft == 'occ':
            return self._cylinder_reference_from_mesh(face)
        return None, None

    @staticmethod
    def _rotation_align_unit_vectors_at_point(n_from, n_to, pivot):
        '''Rigid rotation (4×4) that aligns unit vector n_from to n_to; pivot fixed.'''
        n_from = n_from.normalized()
        n_to = n_to.normalized()
        axis = n_from ^ n_to
        s = axis.length()
        c = max(-1.0, min(1.0, n_from * n_to))
        if s < 1e-10:
            if c > 0.0:
                return Matrix4x4()
            orth = Vector3D(1.0, 0.0, 0.0)
            if abs(n_from * orth) > 0.9:
                orth = Vector3D(0.0, 1.0, 0.0)
            axis180 = (orth ^ n_from).normalized()
            return Matrix4x4.rotation(math.pi, axis180, pivot)
        axis_u = axis * (1.0 / s)
        angle = math.atan2(s, c)
        return Matrix4x4.rotation(angle, axis_u, pivot)

    def apply_parallel_planes_to_moving(self, fixed_inst, moving_inst,
                                        fixed_face, moving_face,
                                        opposed_normals=True,
                                        offset_along_fixed_normal=0.0):
        '''
        Rotate + translate ``moving_inst`` so ``moving_face`` is parallel to
        ``fixed_face`` and lies in a plane offset from the fixed plane by
        ``offset_along_fixed_normal`` along the fixed face normal (scene space).
        ``offset_along_fixed_normal=0`` is coincident.
        '''
        if fixed_inst is None or moving_inst is None or fixed_inst.id == moving_inst.id:
            return False, 'Need two different instances.'
        part_f = self.parts.get(fixed_inst.part_name)
        part_m = self.parts.get(moving_inst.part_name)
        if part_f is None or part_m is None:
            return False, 'Part not found.'
        p_f, n_f = self._plane_reference_part_local(part_f, fixed_face)
        p_m, n_m = self._plane_reference_part_local(part_m, moving_face)
        if p_f is None or p_m is None:
            return False, (
                'Could not build a plane from one or both faces. '
                'They need tessellation (re-import STEP) or legacy STEP plane data.')

        W_f = self.instance_scene_transform(fixed_inst)
        W_m = self.instance_scene_transform(moving_inst)
        p_fix = W_f * p_f
        p_mov = W_m * p_m
        n_fix = (W_f * n_f).normalized()
        n_mov = (W_m * n_m).normalized()

        target = -n_fix if opposed_normals else n_fix
        R_pivot = self._rotation_align_unit_vectors_at_point(n_mov, target, p_mov)
        n_ref = n_fix.normalized()
        # Pivot is on the moving face; rotation leaves p_mov fixed.
        slide = (p_fix - p_mov) * n_ref + float(offset_along_fixed_normal)
        D = Matrix4x4.translation(n_ref * slide) * R_pivot

        Tc = self.viewer_center_matrix()
        Tc_inv = self._inverse_pure_translation(Tc)
        moving_inst.transform = Tc_inv * D * Tc * moving_inst.transform
        self.interface.viewer.updateDisplayList()
        return True, ''

    def apply_coincident_planes_to_moving(self, fixed_inst, moving_inst,
                                          fixed_face, moving_face, opposed_normals=True):
        '''Same as ``apply_parallel_planes_to_moving`` with zero offset.'''
        return self.apply_parallel_planes_to_moving(
            fixed_inst, moving_inst, fixed_face, moving_face,
            opposed_normals=opposed_normals, offset_along_fixed_normal=0.0)

    def apply_parallel_planes_orientation_to_moving(self, fixed_inst, moving_inst,
                                                    fixed_face, moving_face,
                                                    opposed_normals=True):
        '''
        Rotate ``moving_inst`` only so the moving face normal is parallel to the
        fixed face normal (same or opposed per ``opposed_normals``). Does not
        translate to make planes coincident or offset.
        '''
        if fixed_inst is None or moving_inst is None or fixed_inst.id == moving_inst.id:
            return False, 'Need two different instances.'
        part_f = self.parts.get(fixed_inst.part_name)
        part_m = self.parts.get(moving_inst.part_name)
        if part_f is None or part_m is None:
            return False, 'Part not found.'
        _pf, n_f = self._plane_reference_part_local(part_f, fixed_face)
        p_m, n_m = self._plane_reference_part_local(part_m, moving_face)
        if _pf is None or p_m is None:
            return False, (
                'Could not build a plane from one or both faces. '
                'They need tessellation (re-import STEP) or legacy STEP plane data.')

        W_f = self.instance_scene_transform(fixed_inst)
        W_m = self.instance_scene_transform(moving_inst)
        p_mov = W_m * p_m
        n_fix = (W_f * n_f).normalized()
        n_mov = (W_m * n_m).normalized()

        target = -n_fix if opposed_normals else n_fix
        R = self._rotation_align_unit_vectors_at_point(n_mov, target, p_mov)

        Tc = self.viewer_center_matrix()
        Tc_inv = self._inverse_pure_translation(Tc)
        moving_inst.transform = Tc_inv * R * Tc * moving_inst.transform
        self.interface.viewer.updateDisplayList()
        return True, ''

    def add_coincident_planes_constraint(self, fixed_instance_id, fixed_face_id,
                                         moving_instance_id, moving_face_id,
                                         opposed_normals=True):
        '''
        Snapshot the moving instance, apply coincidence, register constraint.
        The **active** instance should be the one that moves (``moving_instance_id``).
        '''
        fixed_inst = next((i for i in self.part_instances if i.id == fixed_instance_id), None)
        moving_inst = next((i for i in self.part_instances if i.id == moving_instance_id), None)
        if fixed_inst is None or moving_inst is None:
            return None, 'Instance not found.'
        if self._instance_is_solver_fixed(moving_inst):
            return None, (
                'Cannot move the grounded or fixed instance (%s). '
                'Set another instance as active (moving), or change the assembly ground.'
                % moving_inst.id)
        part_f = self.parts.get(fixed_inst.part_name)
        part_m = self.parts.get(moving_inst.part_name)
        if part_f is None or part_m is None:
            return None, 'Part not found.'
        if fixed_face_id not in part_f.faces or moving_face_id not in part_m.faces:
            return None, 'Face id not found on part.'
        ff = part_f.faces[fixed_face_id]
        fm = part_m.faces[moving_face_id]
        pre = moving_inst.transform.returnCopy()
        _probe = AssemblyConstraint(
            '_probe', AssemblyConstraint.COINCIDENT_PLANES,
            fixed_instance_id, fixed_face_id, moving_instance_id, moving_face_id)
        _probe.opposed_normals = bool(opposed_normals)
        _dat, err = self._assembly_constraint_prepare_one(_probe)
        if _dat is None:
            return None, err or 'Could not build plane references.'
        cid = 'ac-%d' % self._next_constraint_serial
        self._next_constraint_serial += 1
        c = AssemblyConstraint(cid, AssemblyConstraint.COINCIDENT_PLANES,
                               fixed_instance_id, fixed_face_id,
                               moving_instance_id, moving_face_id)
        c.opposed_normals = bool(opposed_normals)
        c.moving_transform_snapshot = pre
        self.assembly_constraints.append(c)
        ok_s, serr, _ = self._apply_new_assembly_constraint(c)
        if not ok_s:
            self.assembly_constraints = [x for x in self.assembly_constraints if x.id != cid]
            if hasattr(self.interface, 'refreshModelTrees'):
                self.interface.refreshModelTrees()
            return None, serr or 'Assembly solve failed.'
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return c, ''

    def add_plane_distance_constraint(self, fixed_instance_id, fixed_face_id,
                                      moving_instance_id, moving_face_id,
                                      offset, opposed_normals=True):
        '''
        Parallel planes separated by ``offset`` (model units) along the fixed face
        normal in scene space. Positive offset translates the moving instance along
        ``+n_fixed`` after the usual alignment step.
        '''
        fixed_inst = next((i for i in self.part_instances if i.id == fixed_instance_id), None)
        moving_inst = next((i for i in self.part_instances if i.id == moving_instance_id), None)
        if fixed_inst is None or moving_inst is None:
            return None, 'Instance not found.'
        part_f = self.parts.get(fixed_inst.part_name)
        part_m = self.parts.get(moving_inst.part_name)
        if part_f is None or part_m is None:
            return None, 'Part not found.'
        if fixed_face_id not in part_f.faces or moving_face_id not in part_m.faces:
            return None, 'Face id not found on part.'
        ff = part_f.faces[fixed_face_id]
        fm = part_m.faces[moving_face_id]
        if self._instance_is_solver_fixed(moving_inst):
            return None, (
                'Cannot move the grounded or fixed instance (%s). '
                'Set another instance as active (moving), or change the assembly ground.'
                % moving_inst.id)
        pre = moving_inst.transform.returnCopy()
        off = float(offset)
        _probe = AssemblyConstraint(
            '_probe', AssemblyConstraint.PLANE_DISTANCE,
            fixed_instance_id, fixed_face_id, moving_instance_id, moving_face_id)
        _probe.opposed_normals = bool(opposed_normals)
        _probe.plane_offset = off
        _dat, err = self._assembly_constraint_prepare_one(_probe)
        if _dat is None:
            return None, err or 'Could not build plane references.'
        cid = 'ac-%d' % self._next_constraint_serial
        self._next_constraint_serial += 1
        c = AssemblyConstraint(cid, AssemblyConstraint.PLANE_DISTANCE,
                               fixed_instance_id, fixed_face_id,
                               moving_instance_id, moving_face_id)
        c.opposed_normals = bool(opposed_normals)
        c.plane_offset = off
        c.moving_transform_snapshot = pre
        self.assembly_constraints.append(c)
        ok_s, serr, _ = self._apply_new_assembly_constraint(c)
        if not ok_s:
            self.assembly_constraints = [x for x in self.assembly_constraints if x.id != cid]
            if hasattr(self.interface, 'refreshModelTrees'):
                self.interface.refreshModelTrees()
            return None, serr or 'Assembly solve failed.'
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return c, ''

    def add_parallel_planes_constraint(self, fixed_instance_id, fixed_face_id,
                                       moving_instance_id, moving_face_id,
                                       opposed_normals=True):
        '''Parallel flat faces: rotation only (normals aligned).'''
        fixed_inst = next((i for i in self.part_instances if i.id == fixed_instance_id), None)
        moving_inst = next((i for i in self.part_instances if i.id == moving_instance_id), None)
        if fixed_inst is None or moving_inst is None:
            return None, 'Instance not found.'
        part_f = self.parts.get(fixed_inst.part_name)
        part_m = self.parts.get(moving_inst.part_name)
        if part_f is None or part_m is None:
            return None, 'Part not found.'
        if fixed_face_id not in part_f.faces or moving_face_id not in part_m.faces:
            return None, 'Face id not found on part.'
        ff = part_f.faces[fixed_face_id]
        fm = part_m.faces[moving_face_id]
        if self._instance_is_solver_fixed(moving_inst):
            return None, (
                'Cannot move the grounded or fixed instance (%s). '
                'Set another instance as active (moving), or change the assembly ground.'
                % moving_inst.id)
        pre = moving_inst.transform.returnCopy()
        _probe = AssemblyConstraint(
            '_probe', AssemblyConstraint.PARALLEL_PLANES,
            fixed_instance_id, fixed_face_id, moving_instance_id, moving_face_id)
        _probe.opposed_normals = bool(opposed_normals)
        _dat, err = self._assembly_constraint_prepare_one(_probe)
        if _dat is None:
            return None, err or 'Could not build plane references.'
        cid = 'ac-%d' % self._next_constraint_serial
        self._next_constraint_serial += 1
        c = AssemblyConstraint(cid, AssemblyConstraint.PARALLEL_PLANES,
                               fixed_instance_id, fixed_face_id,
                               moving_instance_id, moving_face_id)
        c.opposed_normals = bool(opposed_normals)
        c.moving_transform_snapshot = pre
        self.assembly_constraints.append(c)
        ok_s, serr, _ = self._apply_new_assembly_constraint(c)
        if not ok_s:
            self.assembly_constraints = [x for x in self.assembly_constraints if x.id != cid]
            if hasattr(self.interface, 'refreshModelTrees'):
                self.interface.refreshModelTrees()
            return None, serr or 'Assembly solve failed.'
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return c, ''

    def apply_concentric_cylinders_to_moving(self, fixed_inst, moving_inst,
                                             fixed_face, moving_face,
                                             axis_align_flip=False):
        '''
        Rigidly adjust ``moving_inst`` so the cylindrical ``moving_face`` axis is
        coincident with ``fixed_face`` (same infinite axis in scene space).
        Uses mesh centroids as reference points on each patch after axis alignment.
        '''
        if fixed_inst is None or moving_inst is None or fixed_inst.id == moving_inst.id:
            return False, 'Need two different instances.'
        part_f = self.parts.get(fixed_inst.part_name)
        part_m = self.parts.get(moving_inst.part_name)
        if part_f is None or part_m is None:
            return False, 'Part not found.'
        C_f, a_f_loc = self._cylinder_reference_part_local(part_f, fixed_face)
        C_m, a_m_loc = self._cylinder_reference_part_local(part_m, moving_face)
        if C_f is None or C_m is None or a_f_loc is None or a_m_loc is None:
            return False, (
                'Could not get a cylinder axis from one or both faces. '
                'Use cylindrical STEP faces or curved faces that read as a clear cylinder '
                '(tessellated import).')

        W_f = self.instance_scene_transform(fixed_inst)
        W_m = self.instance_scene_transform(moving_inst)
        C_fix = W_f * C_f
        C_mov = W_m * C_m
        a_fix = (W_f * a_f_loc).normalized()
        a_mov = (W_m * a_m_loc).normalized()

        target = -a_fix if axis_align_flip else a_fix
        pivot = C_mov
        R = self._rotation_align_unit_vectors_at_point(a_mov, target, pivot)
        a_ref = a_fix.normalized()
        d_vec = (C_fix - C_mov)
        slide = d_vec - a_ref * (d_vec * a_ref)
        D = Matrix4x4.translation(slide) * R

        Tc = self.viewer_center_matrix()
        Tc_inv = self._inverse_pure_translation(Tc)
        moving_inst.transform = Tc_inv * D * Tc * moving_inst.transform
        self.interface.viewer.updateDisplayList()
        return True, ''

    def add_concentric_cylinders_constraint(self, fixed_instance_id, fixed_face_id,
                                            moving_instance_id, moving_face_id,
                                            axis_align_flip=False):
        fixed_inst = next((i for i in self.part_instances if i.id == fixed_instance_id), None)
        moving_inst = next((i for i in self.part_instances if i.id == moving_instance_id), None)
        if fixed_inst is None or moving_inst is None:
            return None, 'Instance not found.'
        if self._instance_is_solver_fixed(moving_inst):
            return None, (
                'Cannot move the grounded or fixed instance (%s). '
                'Set another instance as active (moving), or change the assembly ground.'
                % moving_inst.id)
        part_f = self.parts.get(fixed_inst.part_name)
        part_m = self.parts.get(moving_inst.part_name)
        if part_f is None or part_m is None:
            return None, 'Part not found.'
        if fixed_face_id not in part_f.faces or moving_face_id not in part_m.faces:
            return None, 'Face id not found on part.'
        ff = part_f.faces[fixed_face_id]
        fm = part_m.faces[moving_face_id]
        pre = moving_inst.transform.returnCopy()
        aflip = bool(axis_align_flip)
        _probe = AssemblyConstraint(
            '_probe', AssemblyConstraint.CONCENTRIC_CYLINDERS,
            fixed_instance_id, fixed_face_id, moving_instance_id, moving_face_id)
        _probe.axis_align_flip = aflip
        _dat, err = self._assembly_constraint_prepare_one(_probe)
        if _dat is None:
            return None, err or 'Could not build cylinder axes.'
        cid = 'ac-%d' % self._next_constraint_serial
        self._next_constraint_serial += 1
        c = AssemblyConstraint(cid, AssemblyConstraint.CONCENTRIC_CYLINDERS,
                               fixed_instance_id, fixed_face_id,
                               moving_instance_id, moving_face_id)
        c.axis_align_flip = aflip
        c.moving_transform_snapshot = pre
        self.assembly_constraints.append(c)
        ok_s, serr, _ = self._apply_new_assembly_constraint(c)
        if not ok_s:
            self.assembly_constraints = [x for x in self.assembly_constraints if x.id != cid]
            if hasattr(self.interface, 'refreshModelTrees'):
                self.interface.refreshModelTrees()
            return None, serr or 'Assembly solve failed.'
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return c, ''

    def _resolve_mate_roles(self, iid_a, fid_a, iid_b, fid_b):
        '''
        Return ``(fixed_id, fixed_fid, mov_id, mov_fid)`` from two face picks.
        The moving instance is the active assembly instance, or the last
        geometry face pick if it is one of the two instances.
        '''
        active = self.active_instance_id
        if active == iid_a:
            return iid_b, fid_b, iid_a, fid_a
        if active == iid_b:
            return iid_a, fid_a, iid_b, fid_b
        sid = getattr(self, 'selected_geometry_instance_id', None)
        if sid == iid_a:
            return iid_b, fid_b, iid_a, fid_a
        if sid == iid_b:
            return iid_a, fid_a, iid_b, fid_b
        return None

    def try_mate_two_selected_planar_faces(self):
        '''
        Use two selected faces (face pick mode, Shift+click in assembly) and the
        **active** instance as the one to move. Registers a coincident-plane constraint.
        '''
        if len(self.part_instances) < 2:
            return None, 'Need at least two instances in the assembly.'
        if not self.selected_faces or len(self.selected_faces) != 2:
            return None, 'Select exactly two faces (Shift+click), one per instance.'
        specs = []
        for k, face in self.selected_faces.items():
            if isinstance(k, tuple) and len(k) == 2:
                specs.append((k[0], k[1], face))
            else:
                return None, 'In assembly mode, pick faces with Shift so each is tied to an instance.'
        (iid_a, fid_a, fa), (iid_b, fid_b, fb) = specs
        if iid_a is None or iid_b is None:
            return None, 'Each selected face must belong to an assembly instance.'
        if iid_a == iid_b:
            return None, 'Pick one face on each of two different instances.'
        roles = self._resolve_mate_roles(iid_a, fid_a, iid_b, fid_b)
        if roles is None:
            return None, (
                'The moving instance must be one of the two selected faces. '
                'Click the instance in the Assembly tree (or pick its face last) '
                'before mating.')
        fixed_id, fixed_fid, mov_id, mov_fid = roles
        return self.add_coincident_planes_constraint(
            fixed_id, fixed_fid, mov_id, mov_fid, opposed_normals=True)

    def try_plane_distance_two_selected_faces(self, offset):
        '''Same selection rules as mate; ``offset`` along fixed face normal (scene).'''
        if len(self.part_instances) < 2:
            return None, 'Need at least two instances in the assembly.'
        if not self.selected_faces or len(self.selected_faces) != 2:
            return None, 'Select exactly two faces (Shift+click), one per instance.'
        specs = []
        for k, face in self.selected_faces.items():
            if isinstance(k, tuple) and len(k) == 2:
                specs.append((k[0], k[1], face))
            else:
                return None, 'In assembly mode, pick faces with Shift so each is tied to an instance.'
        (iid_a, fid_a, fa), (iid_b, fid_b, fb) = specs
        if iid_a is None or iid_b is None:
            return None, 'Each selected face must belong to an assembly instance.'
        if iid_a == iid_b:
            return None, 'Pick one face on each of two different instances.'
        roles = self._resolve_mate_roles(iid_a, fid_a, iid_b, fid_b)
        if roles is None:
            return None, (
                'The moving instance must be one of the two selected faces. '
                'Click the instance in the Assembly tree (or pick its face last) '
                'before mating.')
        fixed_id, fixed_fid, mov_id, mov_fid = roles
        return self.add_plane_distance_constraint(
            fixed_id, fixed_fid, mov_id, mov_fid, offset, opposed_normals=True)

    def try_parallel_planar_two_selected_faces(self):
        '''
        Same selection as mate: two flat faces (Shift+click), one per instance;
        **active** instance rotates so its face is parallel to the other (no slide).
        '''
        if len(self.part_instances) < 2:
            return None, 'Need at least two instances in the assembly.'
        if not self.selected_faces or len(self.selected_faces) != 2:
            return None, 'Select exactly two faces (Shift+click), one per instance.'
        specs = []
        for k, face in self.selected_faces.items():
            if isinstance(k, tuple) and len(k) == 2:
                specs.append((k[0], k[1], face))
            else:
                return None, 'In assembly mode, pick faces with Shift so each is tied to an instance.'
        (iid_a, fid_a, fa), (iid_b, fid_b, fb) = specs
        if iid_a is None or iid_b is None:
            return None, 'Each selected face must belong to an assembly instance.'
        if iid_a == iid_b:
            return None, 'Pick one face on each of two different instances.'
        roles = self._resolve_mate_roles(iid_a, fid_a, iid_b, fid_b)
        if roles is None:
            return None, (
                'The moving instance must be one of the two selected faces. '
                'Click the instance in the Assembly tree (or pick its face last) '
                'before mating.')
        fixed_id, fixed_fid, mov_id, mov_fid = roles
        return self.add_parallel_planes_constraint(
            fixed_id, fixed_fid, mov_id, mov_fid, opposed_normals=True)

    def try_concentric_two_selected_faces(self):
        '''
        Same selection as plane mate: two faces (Shift+click), one per instance;
        **active** instance moves. Both faces must yield a usable cylinder axis.
        '''
        if len(self.part_instances) < 2:
            return None, 'Need at least two instances in the assembly.'
        if not self.selected_faces or len(self.selected_faces) != 2:
            return None, 'Select exactly two faces (Shift+click), one per instance.'
        specs = []
        for k, face in self.selected_faces.items():
            if isinstance(k, tuple) and len(k) == 2:
                specs.append((k[0], k[1], face))
            else:
                return None, 'In assembly mode, pick faces with Shift so each is tied to an instance.'
        (iid_a, fid_a, fa), (iid_b, fid_b, fb) = specs
        if iid_a is None or iid_b is None:
            return None, 'Each selected face must belong to an assembly instance.'
        if iid_a == iid_b:
            return None, 'Pick one face on each of two different instances.'
        roles = self._resolve_mate_roles(iid_a, fid_a, iid_b, fid_b)
        if roles is None:
            return None, (
                'The moving instance must be one of the two selected faces. '
                'Click the instance in the Assembly tree (or pick its face last) '
                'before mating.')
        fixed_id, fixed_fid, mov_id, mov_fid = roles
        return self.add_concentric_cylinders_constraint(
            fixed_id, fixed_fid, mov_id, mov_fid, axis_align_flip=False)

    def reapply_assembly_constraint(self, c):
        '''Replay all assembly mates in order from current poses.'''
        if c.type not in (
                AssemblyConstraint.COINCIDENT_PLANES,
                AssemblyConstraint.PLANE_DISTANCE,
                AssemblyConstraint.PARALLEL_PLANES,
                AssemblyConstraint.CONCENTRIC_CYLINDERS):
            return False, 'Unknown constraint type.'
        ok, msg, _ = self.solve_assembly_constraints(mode='sequential')
        return ok, msg

    def flip_assembly_constraint(self, cid):
        c = next((x for x in self.assembly_constraints if x.id == cid), None)
        if c is None:
            return False, 'Constraint not found.'
        if c.type == AssemblyConstraint.CONCENTRIC_CYLINDERS:
            c.axis_align_flip = not getattr(c, 'axis_align_flip', False)
            ok, err = self.reapply_assembly_constraint(c)
            if not ok:
                c.axis_align_flip = not c.axis_align_flip
            return ok, err
        if c.type in (
                AssemblyConstraint.COINCIDENT_PLANES,
                AssemblyConstraint.PLANE_DISTANCE,
                AssemblyConstraint.PARALLEL_PLANES):
            c.opposed_normals = not c.opposed_normals
            ok, err = self.reapply_assembly_constraint(c)
            if not ok:
                c.opposed_normals = not c.opposed_normals
            return ok, err
        return False, 'Flip does not apply to this constraint.'

    def set_plane_distance_offset(self, cid, new_offset):
        '''Update offset for a ``PLANE_DISTANCE`` constraint and re-apply from snapshot.'''
        c = next((x for x in self.assembly_constraints if x.id == cid), None)
        if c is None:
            return False, 'Constraint not found.'
        if c.type != AssemblyConstraint.PLANE_DISTANCE:
            return False, 'Not a face-distance constraint.'
        old_off = float(c.plane_offset)
        c.plane_offset = float(new_offset)
        ok, err, _ = self.solve_assembly_constraints(mode='sequential')
        if not ok:
            c.plane_offset = old_off
            self.solve_assembly_constraints(mode='sequential')
        return ok, err

    def set_instance_fixed(self, instance_id, fixed):
        '''Mark an assembly instance as user-fixed (no motion from constraints or translate/rotate).'''
        inst = self._instance_by_id(instance_id)
        if inst is None:
            return False
        inst.fixed = bool(fixed)
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def remove_assembly_constraint(self, cid, restore_moving_transform=False):
        c = next((x for x in self.assembly_constraints if x.id == cid), None)
        if c is None:
            return False
        if restore_moving_transform and c.moving_transform_snapshot is not None:
            moving_inst = next((i for i in self.part_instances if i.id == c.moving_instance_id), None)
            if moving_inst is not None:
                moving_inst.transform = c.moving_transform_snapshot.returnCopy()
                self.interface.viewer.updateDisplayList()
        self.assembly_constraints = [x for x in self.assembly_constraints if x.id != cid]
        if (not restore_moving_transform) and self.assembly_constraints:
            self.solve_assembly_constraints(mode='sequential')
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def remove_part_definition(self, part_name):
        if part_name not in self.parts:
            return False
        self.part_instances = [i for i in self.part_instances if i.part_name != part_name]
        if self.active_instance_id and not any(
                i.id == self.active_instance_id for i in self.part_instances):
            self.active_instance_id = self.part_instances[-1].id if self.part_instances else None
        del self.parts[part_name]
        if self.currentPart is not None and getattr(self.currentPart, 'name', None) == part_name:
            if self.parts:
                first = sorted(self.parts.keys())[0]
                self.setCurrentPart(first)
            else:
                self.currentPart = None
        self.interface.viewer.updateDisplayList()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def compute_assembly_view_bounds(self):
        if not self.part_instances:
            return {'max': [1., 1., 1.], 'min': [-1., -1., -1.]}, 2.0
        gx_min = gx_max = gy_min = gy_max = gz_min = gz_max = None
        for inst in self.part_instances:
            if not inst.visible:
                continue
            part = self.parts.get(inst.part_name)
            if part is None or not hasattr(part, 'x_min'):
                continue
            for x in (part.x_min, part.x_max):
                for y in (part.y_min, part.y_max):
                    for z in (part.z_min, part.z_max):
                        p = inst.transform * Point3D(x, y, z)
                        px, py, pz = p.x(), p.y(), p.z()
                        if gx_min is None:
                            gx_min = gx_max = px
                            gy_min = gy_max = py
                            gz_min = gz_max = pz
                        else:
                            gx_min = min(gx_min, px)
                            gx_max = max(gx_max, px)
                            gy_min = min(gy_min, py)
                            gy_max = max(gy_max, py)
                            gz_min = min(gz_min, pz)
                            gz_max = max(gz_max, pz)
        if gx_min is None:
            return {'max': [1., 1., 1.], 'min': [-1., -1., -1.]}, 2.0
        scope = {'max': [gx_max, gy_max, gz_max], 'min': [gx_min, gy_min, gz_min]}
        radius = max(gx_max - gx_min, gy_max - gy_min, gz_max - gz_min) * 0.5
        if radius < 1e-6:
            radius = 2.0
        return scope, radius

    def selectedFeaturesDisplayList(self):
        '''
    Create a displaylist for the currently selected
    lines, faces, nodes or elements.
    '''
#        print('INSIDE selectedFeaturesDisplayList()')
        if self.selectOption in ('lines', 'part'):
            line_items = [
                (lid, ln) for lid, ln in self.selected_lines.items()
                if ln is not None and hasattr(ln, 'points')
            ]
            if line_items:
                self.linesSelected = True
                self.displayLists['selected_lines'] = glGenLists(1)
                glNewList(self.displayLists['selected_lines'], GL_COMPILE)
                glLineWidth(5.0)
                glColor3f(self.colors['selected_lines'][0],
                          self.colors['selected_lines'][1],
                          self.colors['selected_lines'][2])
                glBegin(GL_LINES)
                for _lid, line in line_items:
                    for point in range(len(line.points) - 1):
                        coord = line.points[point]
                        glVertex3f(coord.x(), coord.y(), coord.z())
                        coord = line.points[point + 1]
                        glVertex3f(coord.x(), coord.y(), coord.z())
                glEnd()
                glEndList()
            else:
                self.linesSelected = False
                self.displayLists['selected_lines'] = None        
            
        if self.selectOption == 'faces':
            self._selected_face_overlay_specs = []
            use_overlay = any(isinstance(k, tuple) for k in self.selected_faces.keys())
            inst_ids = set()
            for k in self.selected_faces.keys():
                if isinstance(k, tuple) and len(k) >= 1:
                    if k[0] is not None:
                        inst_ids.add(k[0])
            if len(inst_ids) > 1:
                use_overlay = True
            if len(self.selected_faces) != 0:
                self.facesSelected = True
                if use_overlay:
                    self.displayLists['selected_faces'] = None
                    for k, face in self.selected_faces.items():
                        if isinstance(k, tuple) and len(k) == 2:
                            iid = k[0]
                        else:
                            iid = self.selected_geometry_instance_id
                        self._selected_face_overlay_specs.append((iid, face))
                else:
                    self.displayLists['selected_faces'] = glGenLists(1)
                    glNewList(self.displayLists['selected_faces'], GL_COMPILE)
                    glColor3f(self.colors['selected_faces'][0],
                              self.colors['selected_faces'][1],
                              self.colors['selected_faces'][2])
                    for f in self.selected_faces:
                        face = self.selected_faces[f]
                        gm = face.g_mesh
                        nodes = gm.get('nodes') if gm else None
                        elms = gm.get('elements', {}) if gm else {}
                        if not nodes or not elms:
                            continue
                        for e in elms:
                            glBegin(GL_TRIANGLES)
                            elm = elms[e]
                            glVertex3f(nodes[elm[0]][0], nodes[elm[0]][1], nodes[elm[0]][2])
                            glVertex3f(nodes[elm[1]][0], nodes[elm[1]][1], nodes[elm[1]][2])
                            glVertex3f(nodes[elm[2]][0], nodes[elm[2]][1], nodes[elm[2]][2])
                            glEnd()
                            glBegin(GL_TRIANGLES)
                            glVertex3f(nodes[elm[2]][0], nodes[elm[2]][1], nodes[elm[2]][2])
                            glVertex3f(nodes[elm[1]][0], nodes[elm[1]][1], nodes[elm[1]][2])
                            glVertex3f(nodes[elm[0]][0], nodes[elm[0]][1], nodes[elm[0]][2])
                            glEnd()
                    glEndList()
                
        if self.selectOption == 'point':
            if len(self.selected_geometry_points) != 0:
                self.displayLists['selected_geometry_points'] = glGenLists(1)
                glNewList(self.displayLists['selected_geometry_points'], GL_COMPILE)
                glPointSize(14.0)
                glColor3f(self.colors['selected_lines'][0],
                          self.colors['selected_lines'][1],
                          self.colors['selected_lines'][2])
                glBegin(GL_POINTS)
                for key in self.selected_geometry_points:
                    pt = self.selected_geometry_points[key]
                    glVertex3f(pt.x(), pt.y(), pt.z())
                glEnd()
                glEndList()
            else:
                self.displayLists['selected_geometry_points'] = None

        if self.selectOption == 'nodes':
            if len(self.selected_nodes) != 0:
                self.nodesSelected = True
                self.displayLists['selected_nodes'] = glGenLists(1)
                glNewList(self.displayLists['selected_nodes'], GL_COMPILE)
                glPointSize(14.0)
                glColor3f(self.colors['selected_lines'][0],
                          self.colors['selected_lines'][1],
                          self.colors['selected_lines'][2])
                glBegin(GL_POINTS)
                for _nid, node in self.selected_nodes.items():
                    c = node.coord
                    glVertex3f(c[0], c[1], c[2])
                glEnd()
                glEndList()
            else:
                self.displayLists['selected_nodes'] = None

        if self.selectOption == 'elements':
            if len(self.selected_elements) != 0:
                self.elementsSelected = True
                self.displayLists['selected_elements'] = glGenLists(1)
                glNewList(self.displayLists['selected_elements'], GL_COMPILE)
                glLineWidth(3.0)
                glColor3f(self.colors['selected_lines'][0],
                          self.colors['selected_lines'][1],
                          self.colors['selected_lines'][2])
                glBegin(GL_LINES)
                for _eid, el in self.selected_elements.items():
                    try:
                        enodes = el.nodes
                    except AttributeError:
                        continue
                    n = len(enodes)
                    for i in range(n):
                        for j in range(i + 1, n):
                            a = enodes[i].coord
                            b = enodes[j].coord
                            glVertex3f(a[0], a[1], a[2])
                            glVertex3f(b[0], b[1], b[2])
                glEnd()
                glEndList()
            else:
                self.displayLists['selected_elements'] = None


    def instance_id_for_part(self, part_name, preferred_instance_id=None):
        '''Return an assembly instance id for ``part_name``, or ``None`` if none exist.'''
        if preferred_instance_id is not None:
            inst = self._part_instance_by_id(preferred_instance_id)
            if inst is not None and inst.part_name == part_name:
                return preferred_instance_id
        matches = [i.id for i in self.part_instances if i.part_name == part_name]
        if not matches:
            return None
        if len(matches) == 1:
            return matches[0]
        if self.active_instance_id in matches:
            return self.active_instance_id
        return matches[0]

    def highlight_faces(self, face_specs):
        '''
        Select faces for viewer overlay.

        Each spec is a dict with ``part_name``, ``face_id``, and optional
        ``instance_id`` (for assembly transforms).
        '''
        self.selectOption = 'faces'
        self.selected_faces.clear()
        self.linesSelected = False
        self.selected_lines.clear()
        self.selected_geometry_points.clear()
        for spec in face_specs or []:
            pname = spec.get('part_name')
            fid = spec.get('face_id')
            if pname is None or fid is None:
                continue
            part = self.parts.get(pname)
            if part is None:
                continue
            fid = int(fid)
            if fid not in part.faces:
                continue
            face = part.faces[fid]
            iid = self._coerce_instance_id(spec.get('instance_id'))
            if iid is not None:
                key = (iid, fid)
            else:
                key = fid
            self.selected_faces[key] = face
        self.facesSelected = len(self.selected_faces) > 0
        if len(self.selected_faces) == 1:
            only_key = next(iter(self.selected_faces.keys()))
            if isinstance(only_key, tuple) and only_key[0] is not None:
                self.selected_geometry_instance_id = only_key[0]

    def _boundary_face_entries(self, geometry):
        '''Return a list of per-face dicts from displacement BC geometry.'''
        if not geometry:
            return []
        if geometry.get('entity') == 'faces':
            return list(geometry.get('faces') or [])
        if geometry.get('face_id') is not None:
            return [geometry]
        return []

    def face_specs_for_boundary(self, boundary_name):
        bc = self.boundaries.get(boundary_name)
        if bc is None:
            return []
        specs = []
        for f in self._boundary_face_entries(bc.geometry or {}):
            pname = f.get('part_name')
            if pname is None or f.get('face_id') is None:
                continue
            specs.append({
                'part_name': pname,
                'face_id': f.get('face_id'),
                'instance_id': f.get('instance_id') or self.instance_id_for_part(pname),
            })
        return specs

    def face_specs_for_fem_constraint(self, constraint_name):
        tc = self.constraints.get(constraint_name)
        if tc is None or getattr(tc, 'type', '') != 'TouchLock':
            return []
        specs = []
        for side_key in ('side_a', 'side_b'):
            side = (tc.geometry or {}).get(side_key) or {}
            if side.get('part_name') is not None and side.get('face_id') is not None:
                specs.append({
                    'part_name': side['part_name'],
                    'face_id': side['face_id'],
                    'instance_id': side.get('instance_id'),
                })
        return specs

    def face_specs_for_assembly_constraint(self, constraint_id):
        c = next((x for x in self.assembly_constraints if x.id == constraint_id), None)
        if c is None:
            return []
        specs = []
        for iid, fid in (
                (c.fixed_instance_id, c.fixed_face_id),
                (c.moving_instance_id, c.moving_face_id)):
            inst = self._part_instance_by_id(iid)
            if inst is None:
                continue
            specs.append({
                'part_name': inst.part_name,
                'face_id': int(fid),
                'instance_id': iid,
            })
        return specs

    def add_displacement_on_faces(self, face_specs, dofs, displacement=0.0):
        '''
        One :class:`Displacement` BC covering one or more faces (same part).

        ``face_specs`` is a list of dicts with ``part_name``, ``face_id``,
        and optional ``instance_id``.
        '''
        from mesh_geometry import nodes_on_face, _nodes_on_face_projection

        if not face_specs:
            raise ValueError('No faces specified for displacement BC.')
        part_names = set(s['part_name'] for s in face_specs)
        if len(part_names) > 1:
            raise RuntimeError(
                'Select faces on a single part for one displacement boundary. '
                '(Apply separately for each part.)')

        part_name = next(iter(part_names))
        part = self.parts.get(part_name)
        if part is None:
            raise KeyError('Unknown part %s' % part_name)
        if not part.mesh or not part.mesh.nodes:
            raise RuntimeError(
                'Part "%s" must be volume-meshed before applying displacement BCs.'
                % part.name)

        face_entries = []
        all_nodes = set()
        dofs_key = [int(d) for d in dofs]

        for spec in face_specs:
            face_id = int(spec['face_id'])
            if face_id not in part.faces:
                raise KeyError('Unknown face id %s on part %s' % (face_id, part.name))
            face = part.faces[face_id]
            nodeset = nodes_on_face(part, face)
            if not nodeset:
                # Fallback when face->surface mapping is stale: force projection.
                nodeset = _nodes_on_face_projection(part, face)
            if not nodeset:
                raise RuntimeError(
                    'No mesh nodes found on face %d. Remesh or check face–Gmsh mapping.'
                    % face_id)
            all_nodes.update(int(n) for n in nodeset)
            iid = spec.get('instance_id')
            if iid is None:
                iid = self.instance_id_for_part(part.name)
            face_entries.append({
                'part_name': part.name,
                'face_id': face_id,
                'instance_id': iid,
                'stable_id': getattr(face, 'stable_id', None),
            })

        name = 'disp_%d' % self._next_boundary_serial
        self._next_boundary_serial += 1
        ns_name = 'bc_%s' % name
        nodeset_list = sorted(all_nodes)
        geometry = {
            'entity': 'faces',
            'faces': face_entries,
            'part_name': part.name,
            'nodeset_name': ns_name,
        }
        bc = Displacement(name, nodeset_list, displacement, dofs_key, geometry=geometry)
        self.boundaries[name] = bc
        self._attach_to_active_solution('boundaries', name)
        part.nodesets[ns_name] = list(nodeset_list)

        cond_data = {
            'DOFs': dofs_key,
            'value': float(displacement),
            'boundary': name,
            'nodeset_name': ns_name,
        }
        for f in face_entries:
            part.add_face_condition(
                f['face_id'], 'displacement', dict(cond_data), cond_id=name)

        self.refresh_boundary_display(part)
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return bc

    def add_face_displacement(self, part, face_id, dofs, displacement=0.0, instance_id=None):
        '''Apply displacement on a single face (wrapper around :meth:`add_displacement_on_faces`).'''
        if instance_id is None:
            instance_id = self.instance_id_for_part(part.name)
        return self.add_displacement_on_faces(
            [{
                'part_name': part.name,
                'face_id': int(face_id),
                'instance_id': instance_id,
            }],
            dofs,
            displacement,
        )

    def remove_boundary(self, boundary_name):
        bc = self.boundaries.pop(boundary_name, None)
        if bc is None:
            return False
        self._detach_from_solutions('boundaries', boundary_name)
        old_dl = getattr(bc, 'display_list', None)
        if old_dl is not None and self.interface is not None:
            try:
                self.interface.viewer.makeCurrent()
                from OpenGL.GL import glDeleteLists
                glDeleteLists(old_dl, 1)
            except Exception:
                pass
        parts_touched = set()
        for f in self._boundary_face_entries(bc.geometry or {}):
            part = self.parts.get(f.get('part_name'))
            if part is None:
                continue
            fid = f.get('face_id')
            if fid is not None:
                part.remove_face_condition(fid, boundary_name)
            parts_touched.add(part.name)
        geom = bc.geometry or {}
        ns = geom.get('nodeset_name')
        pname = geom.get('part_name')
        if ns and pname:
            part = self.parts.get(pname)
            if part is not None and ns in part.nodesets:
                del part.nodesets[ns]
        for pname in parts_touched:
            self.refresh_boundary_display(self.parts.get(pname))
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def modify_face_displacement(self, boundary_name, dofs=None, displacement=None):
        bc = self.boundaries.get(boundary_name)
        if bc is None or getattr(bc, 'type', '') != 'Displacement':
            return False, 'Unknown displacement boundary.'
        if dofs is not None:
            bc.DOFs = [int(d) for d in dofs]
        if displacement is not None:
            bc.displacement = float(displacement)
        geom = bc.geometry or {}
        part = self.parts.get(geom.get('part_name'))
        if part is not None:
            for f in self._boundary_face_entries(geom):
                fid = f.get('face_id')
                if fid is None:
                    continue
                for entry in part.face_conditions.get(int(fid), []):
                    if entry.get('id') == boundary_name:
                        data = entry.get('data') or {}
                        data['DOFs'] = list(bc.DOFs)
                        data['value'] = float(bc.displacement)
                        entry['data'] = data
                        break
            self.refresh_boundary_display(part)
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True, ''

    def refresh_boundary_display(self, part=None):
        '''Rebuild per-boundary display lists (cones) for the given part or all parts.'''
        from boundary_display import build_boundary_display_list

        viewer = self.interface.viewer if self.interface is not None else None
        if viewer is not None:
            viewer.makeCurrent()

        for bc in self.boundaries.values():
            if getattr(bc, 'type', '') != 'Displacement':
                continue
            g = bc.geometry or {}
            pname = g.get('part_name')
            if part is not None and pname != part.name:
                continue
            if not self._boundary_face_entries(g):
                continue
            p = self.parts.get(pname)
            if p is None:
                continue
            old_dl = getattr(bc, 'display_list', None)
            if old_dl is not None and viewer is not None:
                try:
                    from OpenGL.GL import glDeleteLists
                    glDeleteLists(old_dl, 1)
                except Exception:
                    pass
            if viewer is not None:
                bc.display_list = build_boundary_display_list(p, [bc])
            else:
                bc.display_list = None

        if part is not None:
            part.displayLists['boundaries'] = None
        else:
            for p in self.parts.values():
                p.displayLists['boundaries'] = None

        if viewer is not None:
            viewer.update()

    def refresh_geometry_boundary_nodesets(self, part):
        '''Update node lists on geometry-linked boundaries after remeshing.'''
        from mesh_geometry import nodes_on_face, nodes_on_face_strict

        if part is None or not part.mesh:
            return
        for bc in self.boundaries.values():
            if getattr(bc, 'type', '') != 'Displacement':
                continue
            geom = bc.geometry or {}
            if geom.get('part_name') != part.name:
                continue
            entries = self._boundary_face_entries(geom)
            if not entries:
                continue
            all_nodes = set()
            for f in entries:
                face = part.faces.get(int(f['face_id']))
                if face is None:
                    continue
                all_nodes.update(nodes_on_face(part, face))
            bc.nodeset = sorted(all_nodes)
            ns_name = geom.get('nodeset_name') or ('bc_%s' % bc.name)
            geom['nodeset_name'] = ns_name
            part.nodesets[ns_name] = list(bc.nodeset)
        self.refresh_boundary_display(part)

    def _parse_two_assembly_face_selection(self):
        """
        Return ``((iid_a, fid_a, face_a), (iid_b, fid_b, face_b)), None`` or
        ``None, error_message`` from two Shift-selected assembly faces.
        """
        if len(self.part_instances) < 2:
            return None, 'Need at least two instances in the assembly.'
        if not self.selected_faces or len(self.selected_faces) != 2:
            return None, 'Select exactly two faces (Shift+click), one per instance.'
        specs = []
        for k, face in self.selected_faces.items():
            if isinstance(k, tuple) and len(k) == 2:
                specs.append((k[0], k[1], face))
            else:
                return None, (
                    'In assembly mode, pick faces with Shift so each is tied to an instance.')
        (iid_a, fid_a, fa), (iid_b, fid_b, fb) = specs
        if iid_a is None or iid_b is None:
            return None, 'Each selected face must belong to an assembly instance.'
        if iid_a == iid_b:
            return None, 'Pick one face on each of two different instances.'
        return ((iid_a, int(fid_a), fa), (iid_b, int(fid_b), fb)), None

    def _part_instance_by_id(self, instance_id):
        return next((i for i in self.part_instances if i.id == instance_id), None)

    def _default_touchlock_tolerance(self, part_a, part_b):
        diags = []
        for part in (part_a, part_b):
            scope = getattr(part, 'view_scope', None)
            if scope:
                d = float(np.linalg.norm(
                    np.array(scope['max']) - np.array(scope['min'])))
                diags.append(d)
        if diags:
            return max(max(diags) * 0.02, 1e-5)
        return 1e-3

    def _assembly_contact_points(self, inst, part, node_ids):
        """World-space (x, y, z) for part-local mesh nodes on an assembly instance."""
        from constraint_display import transform_point_column_major
        from nodes import node_xyz

        out = []
        m = None
        if inst is not None and getattr(inst, 'transform', None) is not None:
            m = inst.transform.m
        for nid in node_ids:
            node = part.mesh.nodes.get(int(nid))
            if node is None:
                continue
            x, y, z = node_xyz(node)
            if m is not None:
                x, y, z = transform_point_column_major(m, (x, y, z))
            out.append((float(x), float(y), float(z)))
        return out

    def _assembly_min_gap_between_node_lists(
            self, inst_a, part_a, nodes_a, inst_b, part_b, nodes_b):
        from constraints import touchlock_min_gap_points

        pa = self._assembly_contact_points(inst_a, part_a, nodes_a)
        pb = self._assembly_contact_points(inst_b, part_b, nodes_b)
        return touchlock_min_gap_points(pa, pb)

    def add_touch_lock_between_faces(
            self, instance_a_id, face_a_id, instance_b_id, face_b_id,
            dofs=None, tolerance=None, method='lagrange'):
        """
        Create a :class:`TouchLock` between two meshed faces on assembly instances.
        """
        from mesh_geometry import nodes_on_face_strict
        from constraint_display import (
            display_sample_points_on_face,
            transform_point_column_major,
        )

        if dofs is None:
            dofs = [1, 2, 3]
        dofs = [int(d) for d in dofs]

        inst_a = self._part_instance_by_id(instance_a_id)
        inst_b = self._part_instance_by_id(instance_b_id)
        if inst_a is None or inst_b is None:
            raise KeyError('Unknown assembly instance for touch lock.')

        part_a = self.parts.get(inst_a.part_name)
        part_b = self.parts.get(inst_b.part_name)
        if part_a is None or part_b is None:
            raise KeyError('Part missing for touch lock instances.')

        face_a_id = int(face_a_id)
        face_b_id = int(face_b_id)
        if face_a_id not in part_a.faces or face_b_id not in part_b.faces:
            raise KeyError('Unknown face id on part for touch lock.')

        if not part_a.mesh or not part_b.mesh:
            raise RuntimeError(
                'Both parts must be volume-meshed before applying TouchLock.')

        face_a = part_a.faces[face_a_id]
        face_b = part_b.faces[face_b_id]
        nodes_a = nodes_on_face_strict(part_a, face_a)
        nodes_b = nodes_on_face_strict(part_b, face_b)
        if len(nodes_a) == 0:
            nodes_a = nodes_on_face(part_a, face_a)
        if len(nodes_b) == 0:
            nodes_b = nodes_on_face(part_b, face_b)
        if len(nodes_a) == 0:
            raise RuntimeError(
                'No mesh nodes on face %d of %s. Remesh that part.'
                % (face_a_id, part_a.name))
        if len(nodes_b) == 0:
            raise RuntimeError(
                'No mesh nodes on face %d of %s. Remesh that part.'
                % (face_b_id, part_b.name))

        min_gap = self._assembly_min_gap_between_node_lists(
            inst_a, part_a, nodes_a, inst_b, part_b, nodes_b)
        if tolerance is None:
            size_tol = self._default_touchlock_tolerance(part_a, part_b)
            tolerance = max(size_tol, min_gap * 1.25 + 1e-6)
        tolerance = float(tolerance)
        if tolerance < min_gap * 0.999:
            raise RuntimeError(
                'TouchLock tolerance %.6g is smaller than the closest distance '
                'between the two contact surfaces (%.6g). Increase tolerance or '
                'check assembly positioning.' % (tolerance, min_gap))

        name = 'touch_%d' % self._next_fem_constraint_serial
        self._next_fem_constraint_serial += 1
        ns_a = 'tl_%s_a' % name
        ns_b = 'tl_%s_b' % name
        part_a.nodesets[ns_a] = list(nodes_a)
        part_b.nodesets[ns_b] = list(nodes_b)

        geometry = {
            'side_a': {
                'instance_id': instance_a_id,
                'part_name': part_a.name,
                'face_id': face_a_id,
                'nodeset_name': ns_a,
            },
            'side_b': {
                'instance_id': instance_b_id,
                'part_name': part_b.name,
                'face_id': face_b_id,
                'nodeset_name': ns_b,
            },
            'method': str(method or 'lagrange').strip().lower(),
        }

        from constraints import touchlock_count_pairs_at_tolerance

        pa = self._assembly_contact_points(inst_a, part_a, nodes_a)
        pb = self._assembly_contact_points(inst_b, part_b, nodes_b)
        n_pairs = touchlock_count_pairs_at_tolerance(pa, pb, tolerance)

        tc = TouchLock(
            name, nodes_a, nodes_b, dofs, tolerance,
            geometry=geometry, method=method)
        tc.min_interface_gap = min_gap
        tc.preview_pair_count = n_pairs
        self.constraints[name] = tc
        print(
            '\n\tTouchLock "%s": %d expected pair(s), tolerance %g, '
            'minimum surface gap %g'
            % (name, n_pairs, tolerance, min_gap))

        part_a.add_face_condition(
            face_a_id, 'touchlock',
            {
                'constraint': name,
                'nodeset_name': ns_a,
                'DOFs': dofs,
                'tolerance': tolerance,
                'method': str(getattr(tc, 'method', 'lagrange')),
            },
            cond_id=name,
        )
        part_b.add_face_condition(
            face_b_id, 'touchlock',
            {
                'constraint': name,
                'nodeset_name': ns_b,
                'DOFs': dofs,
                'tolerance': tolerance,
                'method': str(getattr(tc, 'method', 'lagrange')),
            },
            cond_id=name + '_b',
        )
        self.refresh_constraint_display()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return tc

    def remove_fem_constraint(self, constraint_name):
        tc = self.constraints.pop(constraint_name, None)
        if tc is None:
            return False
        self._detach_from_solutions('fem_constraints', constraint_name)
        if getattr(tc, 'type', '') == 'TouchLock':
            geom = tc.geometry or {}
            for side_key, suffix in (('side_a', ''), ('side_b', '_b')):
                side = geom.get(side_key) or {}
                part = self.parts.get(side.get('part_name'))
                if part is None:
                    continue
                fid = side.get('face_id')
                cid = constraint_name + suffix
                if fid is not None:
                    part.remove_face_condition(fid, cid)
                ns = side.get('nodeset_name')
                if ns and ns in part.nodesets:
                    del part.nodesets[ns]
        self.refresh_constraint_display()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def modify_touch_lock(self, constraint_name, tolerance=None, dofs=None, method=None):
        tc = self.constraints.get(constraint_name)
        if tc is None or getattr(tc, 'type', '') != 'TouchLock':
            return False, 'Unknown TouchLock constraint.'
        if tolerance is not None:
            tc.tolerance = float(tolerance)
        if dofs is not None:
            tc.NFS = [0] * 6
            for dof in range(6):
                if (dof + 1) in dofs:
                    tc.NFS[dof] = 1
        if method is not None:
            m = str(method).strip().lower()
            if m not in ('lagrange', 'penalty'):
                m = 'lagrange'
            tc.method = m
            geom = tc.geometry or {}
            geom['method'] = m
            tc.geometry = geom
        geom = tc.geometry or {}
        for side_key, suffix in (('side_a', ''), ('side_b', '_b')):
            side = geom.get(side_key) or {}
            part = self.parts.get(side.get('part_name'))
            if part is None:
                continue
            fid = side.get('face_id')
            if fid is None:
                continue
            cid = constraint_name + suffix
            for entry in part.face_conditions.get(int(fid), []):
                if entry.get('id') == cid:
                    data = entry.get('data') or {}
                    if tolerance is not None:
                        data['tolerance'] = float(tc.tolerance)
                    if dofs is not None:
                        data['DOFs'] = [int(d) for d in dofs]
                    if method is not None:
                        data['method'] = str(tc.method)
                    entry['data'] = data
                    break
        self.refresh_constraint_display()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True, ''

    def try_touch_lock_two_selected_faces(self, dofs=None, tolerance=None, method='lagrange'):
        '''Apply TouchLock from the current two-face assembly selection.'''
        parsed, err = self._parse_two_assembly_face_selection()
        if parsed is None:
            return None, err
        (iid_a, fid_a, _fa), (iid_b, fid_b, _fb) = parsed
        try:
            tc = self.add_touch_lock_between_faces(
                iid_a, fid_a, iid_b, fid_b,
                dofs=dofs, tolerance=tolerance, method=method)
        except Exception as exc:
            return None, str(exc)
        return tc, ''

    def refresh_constraint_display(self):
        '''Rebuild OpenGL display list for TouchLock surface markers.'''
        from constraint_display import build_constraint_display_list

        old_dl = self.displayLists.get('constraints')
        if not self.constraints:
            self.displayLists['constraints'] = None
        elif self.interface is not None:
            viewer = self.interface.viewer
            viewer.makeCurrent()
            if old_dl is not None:
                try:
                    from OpenGL.GL import glDeleteLists
                    glDeleteLists(old_dl, 1)
                except Exception:
                    pass
            self.displayLists['constraints'] = build_constraint_display_list(self)
        if self.interface is not None:
            self.interface.viewer.update()

    def refresh_geometry_touchlock_nodesets(self, part=None):
        '''Update TouchLock nodesets and glyphs after remeshing.'''
        from mesh_geometry import nodes_on_face, nodes_on_face_strict
        from constraint_display import world_glyph_points_for_touchlock

        parts_touched = set()
        for tc in self.constraints.values():
            if getattr(tc, 'type', '') != 'TouchLock':
                continue
            geom = tc.geometry or {}
            for side_key in ('side_a', 'side_b'):
                side = geom.get(side_key) or {}
                pname = side.get('part_name')
                if part is not None and pname != part.name:
                    continue
                p = self.parts.get(pname)
                if p is None:
                    continue
                fid = side.get('face_id')
                face = p.faces.get(fid)
                if face is None:
                    continue
                nodes = nodes_on_face_strict(p, face)
                if len(nodes) == 0:
                    nodes = nodes_on_face(p, face)
                ns = side.get('nodeset_name') or ('tl_%s_%s' % (
                    tc.name, 'a' if side_key == 'side_a' else 'b'))
                side['nodeset_name'] = ns
                p.nodesets[ns] = list(nodes)
                if side_key == 'side_a':
                    tc.nodeset1 = list(nodes)
                else:
                    tc.nodeset2 = list(nodes)
                parts_touched.add(pname)
            tc.glyph_points = world_glyph_points_for_touchlock(self, tc)
        if parts_touched:
            self.refresh_constraint_display()
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()

    def _load_direction_vector(self, vx, vy, vz):
        return [float(vx), float(vy), float(vz)]

    @staticmethod
    def _coerce_instance_id(iid):
        '''Return a string assembly instance id, or None if the value is invalid.'''
        if iid is None:
            return None
        if isinstance(iid, np.ndarray):
            if iid.size != 1:
                return None
            iid = iid.item()
        if isinstance(iid, (list, tuple, dict)):
            return None
        return str(iid)

    def _resolve_load_instance_id(self, preferred, part_name):
        '''Pick a valid instance id for a load (never use ``or`` on unknown types).'''
        for cand in (
                preferred,
                self.selected_geometry_instance_id,
                self.active_instance_id):
            iid = self._coerce_instance_id(cand)
            if iid is not None and any(
                    inst.id == iid for inst in self.part_instances):
                return iid
        return self.instance_id_for_part(part_name)

    @staticmethod
    def _as_node_id_list(nodes):
        '''Normalize mesh node tags to a plain list of ints.'''
        if nodes is None:
            return []
        if isinstance(nodes, np.ndarray):
            return [int(n) for n in nodes.ravel().tolist()]
        return [int(n) for n in nodes]

    def highlight_specs_for_load(self, load_name):
        '''Viewer highlight specs (faces/lines/point) for a load tree row.'''
        ld = self.loads.get(load_name)
        if ld is None:
            return []
        g = ld.geometry or {}
        kind = g.get('kind')
        specs = []
        if kind == 'uniform':
            for f in g.get('faces') or []:
                specs.append({
                    'part_name': f.get('part_name'),
                    'face_id': f.get('face_id'),
                    'instance_id': f.get('instance_id'),
                })
            for e in g.get('edges') or []:
                specs.append({
                    'part_name': e.get('part_name'),
                    'edge_id': e.get('edge_id'),
                    'instance_id': e.get('instance_id'),
                    'entity': 'edge',
                })
        elif kind == 'point':
            specs.append({
                'part_name': g.get('part_name'),
                'face_id': None,
                'instance_id': g.get('instance_id'),
                'entity': 'point',
                'local_point': g.get('local_point'),
            })
        elif kind == 'gravity':
            specs.append({
                'part_name': g.get('part_name'),
                'instance_id': g.get('instance_id'),
                'entity': 'gravity',
            })
        return specs

    def add_uniform_load(self, face_specs, edge_specs, force, direction):
        '''Uniform :class:`Force` on face(s) and/or edge(s) of one part.'''
        from mesh_geometry import nodes_on_face, _nodes_on_edge

        face_specs = list(face_specs or [])
        edge_specs = list(edge_specs or [])
        if not face_specs and not edge_specs:
            raise ValueError('Select at least one face or line.')
        part_names = set()
        for s in face_specs + edge_specs:
            part_names.add(s['part_name'])
        if len(part_names) > 1:
            raise RuntimeError('Uniform load must be on a single part.')

        part_name = next(iter(part_names))
        part = self.parts.get(part_name)
        if not part or not part.mesh:
            raise RuntimeError('Part must be volume-meshed before applying loads.')

        all_nodes = set()
        face_entries = []
        edge_entries = []
        for spec in face_specs:
            fid = int(spec['face_id'])
            face = part.faces.get(fid)
            if face is None:
                raise KeyError('Unknown face %s' % fid)
            nodes = self._as_node_id_list(nodes_on_face(part, face))
            if len(nodes) == 0:
                raise RuntimeError('No mesh nodes on face %d.' % fid)
            all_nodes.update(nodes)
            iid = self._resolve_load_instance_id(
                spec.get('instance_id'), part_name)
            face_entries.append({
                'part_name': part_name, 'face_id': fid, 'instance_id': iid,
            })
        for spec in edge_specs:
            eid = int(spec['edge_id'])
            edge = part.edges.get(eid)
            if edge is None:
                raise KeyError('Unknown edge %s' % eid)
            nodes = self._as_node_id_list(_nodes_on_edge(part, edge))
            if len(nodes) == 0:
                raise RuntimeError('No mesh nodes on edge %d.' % eid)
            all_nodes.update(nodes)
            iid = self._resolve_load_instance_id(
                spec.get('instance_id'), part_name)
            edge_entries.append({
                'part_name': part_name, 'edge_id': eid, 'instance_id': iid,
            })

        direction = self._load_direction_vector(*direction)
        vx, vy, vz = direction
        name = 'load_%d' % self._next_load_serial
        self._next_load_serial += 1
        ns_name = 'load_%s' % name
        nodeset = sorted(all_nodes)
        instance_id = (
            (face_entries or edge_entries)[0].get('instance_id'))
        geometry = {
            'kind': 'uniform',
            'part_name': part_name,
            'instance_id': instance_id,
            'faces': face_entries,
            'edges': edge_entries,
            'nodeset_name': ns_name,
            'direction': direction,
            'magnitude': float(force),
        }
        ld = Force(name, nodeset, float(force), vx, vy, vz, geometry=geometry)
        self.loads[name] = ld
        self._attach_to_active_solution('loads', name)
        part.nodesets[ns_name] = list(nodeset)
        cond = {'load': name, 'nodeset_name': ns_name, 'direction': direction, 'force': float(force)}
        for f in face_entries:
            part.add_face_condition(f['face_id'], 'uniform_load', dict(cond), cond_id=name)
        for e in edge_entries:
            part.add_edge_condition(e['edge_id'], 'uniform_load', dict(cond), cond_id=name)
        self.refresh_load_display(part)
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return ld

    def add_point_load(self, part_name, instance_id, local_point, force, direction):
        '''Concentrated :class:`ForceConcentrated` at a geometry point.'''
        part = self.parts.get(part_name)
        if part is None:
            raise KeyError('Unknown part')
        if not part.mesh:
            raise RuntimeError('Part must be meshed for point loads.')
        pt = np.asarray(local_point, dtype=np.float64).ravel()[:3]
        best_nt, best_d = None, float('inf')
        for nt, node in part.mesh.nodes.items():
            c = np.array(node.coord[:3], dtype=np.float64)
            d = float(np.linalg.norm(c - pt))
            if d < best_d:
                best_d, best_nt = d, int(nt)
        if best_nt is None:
            raise RuntimeError('No mesh nodes on part.')
        mc = part.mesh.nodes[best_nt].coord
        display_at = [float(mc[0]), float(mc[1]), float(mc[2])]
        direction = self._load_direction_vector(*direction)
        vx, vy, vz = direction
        name = 'load_%d' % self._next_load_serial
        self._next_load_serial += 1
        ns_name = 'load_%s' % name
        geometry = {
            'kind': 'point',
            'part_name': part_name,
            'instance_id': self._resolve_load_instance_id(
                instance_id, part_name),
            'local_point': display_at,
            'pick_point': [float(pt[0]), float(pt[1]), float(pt[2])],
            'node': best_nt,
            'nodeset_name': ns_name,
            'direction': direction,
            'magnitude': float(force),
        }
        ld = ForceConcentrated(name, [best_nt], float(force), vx, vy, vz, geometry=geometry)
        self.loads[name] = ld
        self._attach_to_active_solution('loads', name)
        part.nodesets[ns_name] = [best_nt]
        self.refresh_load_display(part)
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return ld

    def add_gravity_load(self, part_name, instance_id, acceleration, direction):
        '''Gravity load on all volume elements of a meshed part.'''
        part = self.parts.get(part_name)
        if not part or not part.mesh or not part.mesh.elements:
            raise RuntimeError('Part must be volume-meshed for gravity.')
        element_ids = list(part.mesh.elements.keys())
        direction = self._load_direction_vector(*direction)
        vx, vy, vz = direction
        name = 'load_%d' % self._next_load_serial
        self._next_load_serial += 1
        geometry = {
            'kind': 'gravity',
            'part_name': part_name,
            'instance_id': self._resolve_load_instance_id(
                instance_id, part_name),
            'element_ids': element_ids,
            'direction': direction,
            'acceleration': float(acceleration),
        }
        ld = Gravity(name, element_ids, float(acceleration), vx, vy, vz, geometry=geometry)
        self.loads[name] = ld
        self._attach_to_active_solution('loads', name)
        self.refresh_load_display(part)
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return ld

    def remove_load(self, load_name):
        ld = self.loads.pop(load_name, None)
        if ld is None:
            return False
        self._detach_from_solutions('loads', load_name)
        old_dl = getattr(ld, 'display_list', None)
        if old_dl is not None and self.interface is not None:
            try:
                self.interface.viewer.makeCurrent()
                from OpenGL.GL import glDeleteLists
                glDeleteLists(old_dl, 1)
            except Exception:
                pass
        g = ld.geometry or {}
        pname = g.get('part_name')
        part = self.parts.get(pname) if pname else None
        if part is not None:
            ns = g.get('nodeset_name')
            if ns and ns in part.nodesets:
                del part.nodesets[ns]
            for f in g.get('faces') or []:
                part.remove_face_condition(f.get('face_id'), load_name)
            for e in g.get('edges') or []:
                part.remove_edge_condition(e.get('edge_id'), load_name)
            self.refresh_load_display(part)
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True

    def modify_load(self, load_name, force=None, direction=None, acceleration=None):
        ld = self.loads.get(load_name)
        if ld is None:
            return False, 'Unknown load.'
        g = ld.geometry or {}
        if direction is not None:
            g['direction'] = self._load_direction_vector(*direction)
            vx, vy, vz = g['direction']
            ld.vector = [[vx], [vy], [vz]]
        if force is not None and ld.type in ('Force', 'ForceConcentrated'):
            ld.force = float(force)
            g['magnitude'] = float(force)
        if acceleration is not None and ld.type == 'Gravity':
            ld.acceleration = float(acceleration)
            g['acceleration'] = float(acceleration)
        ld.geometry = g
        part = self.parts.get(g.get('part_name'))
        if part is not None:
            self.refresh_load_display(part)
        if hasattr(self.interface, 'refreshModelTrees'):
            self.interface.refreshModelTrees()
        return True, ''

    def refresh_load_display(self, part=None):
        from load_display import build_load_display_list

        viewer = self.interface.viewer if self.interface is not None else None
        if viewer is not None:
            viewer.makeCurrent()
        for ld in self.loads.values():
            g = ld.geometry or {}
            pname = g.get('part_name')
            iid = self._coerce_instance_id(g.get('instance_id'))
            if self.part_instances:
                if iid is None or not any(
                        inst.id == iid for inst in self.part_instances):
                    g['instance_id'] = self._resolve_load_instance_id(
                        None, pname)
            if part is not None and pname != part.name:
                continue
            p = self.parts.get(pname)
            if p is None:
                continue
            old_dl = getattr(ld, 'display_list', None)
            if old_dl is not None and viewer is not None:
                try:
                    from OpenGL.GL import glDeleteLists
                    glDeleteLists(old_dl, 1)
                except Exception:
                    pass
            if viewer is not None:
                ld.display_list = build_load_display_list(p, [ld])
            else:
                ld.display_list = None
        if viewer is not None:
            viewer.update()


    