#
#
#   solver.py
#  -----------
#
#   This is the solver module. It generates a FEmodel object, by reading
#   data from the InputFile object, unless the FEmodel already exists.
#   It also has the functions necessary to build stiffness matrices, 
#   mass matrices and load vectors. After building the FEModel object, 
#   the requested solutions are calculated using the solutions objects.
#   Once solutions are finished calculated, results are stored in
#   *.res, *.out (msgpack) and *.csv files.
#

import os
import numpy as np
import scipy.sparse as sp
import sys

sys.path.insert(1, '../Objects')

from timeit import time
from reader import *
from sol_sets import (
    normalize_solution_result_spec,
    resolve_elementset,
    resolve_nodeset,
)

from nodes import *
from materials import *
from sections import *
from elements import *
from meshes import *
from loads import *
from boundaries import *
from constraints import *
from dampings import *
from tables import *
from solutions import *
from linear_solve import configure_solver_threads, pypardiso_available, configured_solver_threads
from eigen_solve import print_eigen_solver_banner






class Solver(object):
    '''
Base class for finite element model. It first instantiates
all nodes, materials, sections, elements, meshes, loads,
boundaries and solutions listed in the SolFileData object
if necessary. It assembles the global stiffness matrix and
mass matrix, and then runs the solutions as they are set up
by the user.
'''
    def __init__(self,inputobj):

        self.name = inputobj.name
        self.gaussQuad = GaussQuad()

        self.nodesets = {}
        self.elementsets = {}
        self.nodes = {}
        self.materials = {None: 0}
        self.sections = {}
        self.elements = {}
        self.meshes = {}
        self.loads = {}
        self.boundaries = {}
        self.constraints = {}
        self.dampings = {}
        self.tables = {}
        self.solutions = {}

        self._modal_bases = {}

        # set up all node / element sets (numeric or named ids)
        for key in inputobj.nodesets:
            self.nodesets[key] = list(inputobj.nodesets[key])

        for key in inputobj.elementsets:
            self.elementsets[key] = list(inputobj.elementsets[key])
        
        # instantiate all Node objects listed in *.sol-file
        for key in inputobj.nodes:
            self.nodes[key] = Node(key,*inputobj.nodes[key]['coord'])
        self._normalize_node_coords_for_elements()

        # instantiate all Material objects listed in *.sol-file
        for key in inputobj.materials:
            properties = []
            if inputobj.materials[key]['type'] == 'Isotropic':
                if 'E-modulus' in inputobj.materials[key]['properties']:
                    properties.append(inputobj.materials[key]['properties']['E-modulus'])
                if 'poisson ratio' in inputobj.materials[key]['properties']:
                    properties.append(inputobj.materials[key]['properties']['poisson ratio'])
                if 'density' in inputobj.materials[key]['properties']:
                    properties.append(inputobj.materials[key]['properties']['density'])
                if 'thermal expansion coefficient' in inputobj.materials[key]['properties']:
                    properties.append(inputobj.materials[key]['properties']['thermal expansion coefficient'])
                if 'conductivity' in inputobj.materials[key]['properties']:
                    properties.append(inputobj.materials[key]['properties']['conductivity'])
                if 'specific heat' in inputobj.materials[key]['properties']:
                    properties.append(inputobj.materials[key]['properties']['specific heat'])
            self.materials[key] = globals()[inputobj.materials[key]['type']](key, *properties)

        # instantiate all Section objects listed in *.sol-file
        for key in inputobj.sections:
            properties = []
            if inputobj.sections[key]['type'] == 'MassSect':
                properties.append(inputobj.sections[key]['properties']['m_x'])
                properties.append(inputobj.sections[key]['properties']['m_y'])
                properties.append(inputobj.sections[key]['properties']['m_z'])
                properties.append(inputobj.sections[key]['properties']['m_rx'])
                properties.append(inputobj.sections[key]['properties']['m_ry'])
                properties.append(inputobj.sections[key]['properties']['m_rz'])
            elif inputobj.sections[key]['type'] == 'RodSect':
                if 'area' in inputobj.sections[key]['properties']:
                    properties.append(inputobj.sections[key]['properties']['area'])
                else:
                    pass
            elif inputobj.sections[key]['type'] == 'BeamSect':
                if 'area' in inputobj.sections[key]['properties']:
                    properties.append(inputobj.sections[key]['properties']['area'])
                if 'Izz' in inputobj.sections[key]['properties']:
                    properties.append(inputobj.sections[key]['properties']['Izz'])
                if 'Iyy' in inputobj.sections[key]['properties']:
                    properties.append(inputobj.sections[key]['properties']['Iyy'])
            elif inputobj.sections[key]['type'] in ['PlaneSect', 'PlateSect']:
                if 'thickness' in inputobj.sections[key]['properties']:
                    properties.append(inputobj.sections[key]['properties']['thickness'])
            else:
                pass
            self.sections[key] = globals()[inputobj.sections[key]['type']](key, \
                        self.materials[inputobj.sections[key]['material']], *properties)

        # instantiate all Element objects listed in *.sol-file
        for key in inputobj.elements:
            for node in range(len(inputobj.elements[key]['nodes'])):
                inputobj.elements[key]['nodes'][node] = \
                    self.nodes[inputobj.elements[key]['nodes'][node]]
        fe_only = getattr(self, '_fe_static_only', False)
        if fe_only:
            from fe_solver import FE_ELEMENT_TYPES
        for key in inputobj.elements:
            etype = inputobj.elements[key]['type']
            if fe_only and etype not in FE_ELEMENT_TYPES:
                print('\n\tERROR: FE solver does not support element type:', etype)
                raise RuntimeError('Unsupported element type for FE solver')
            if etype in ['TRI6N', 'QUAD4N', 'QUAD8N', \
                         'TET10N', 'HEX8N', 'HEX20N']:
                self.elements[key] = globals()[inputobj.elements[key]['type']](key, \
                                        self.sections[inputobj.elements[key]['section']], \
                                        inputobj.elements[key]['nodes'], self.gaussQuad)
            else:
                self.elements[key] = globals()[inputobj.elements[key]['type']](key, \
                                        self.sections[inputobj.elements[key]['section']], \
                                        inputobj.elements[key]['nodes'])
            for node in inputobj.elements[key]['nodes']:
                node.free = False

        # apply beam orientation to any Element given a specified beam orientation
        for key in inputobj.beamOrients:
            for element in self.elements:
                if self.elements[element].number in self.elementsets[inputobj.beamOrients[key]['elementset']]:
                    if self.elements[element].type == inputobj.beamOrients[key]['type'] == 'BEAM2N2D':
                        self.elements[element].setOrientation({'x-vec': inputobj.beamOrients[key]['x-vec']})
                    if self.elements[element].type == inputobj.beamOrients[key]['type'] == 'BEAM2N':
                        self.elements[element].setOrientation({'x-vec': inputobj.beamOrients[key]['x-vec'],
                                                               'y-vec': inputobj.beamOrients[key]['y-vec']})
        for element in self.elements:
            if not hasattr(self.elements[element],'T_elm') and self.elements[element].type in ['BEAM2N2D', 'BEAM2N']:
                self.elements[element].setOrientation()
        # add cross section information to any Beam or Rod element where that is specified
        for element in self.elements:
            if 'CrossSection' in inputobj.sections[inputobj.elements[element]['section']]:
                self.elements[element].crossSection = inputobj.sections[inputobj.elements[element]['section']]['CrossSection']
            
        # create an element set 0 which includes all Element objects listed in *.sol-file
        # to be used as default mesh if mesh is not specified for a given solution
        self.elementsets[0] = []
        for key in self.elements:
            self.elementsets[0].append(key)

        # instantiate all Mesh objects listed in *.sol-file
        self.meshes[0] = 1
        for key in inputobj.meshes:
            if inputobj.meshes[key] == 'all':
                if self.meshes[0] == 1:
                    # Build node subset from element nodes only, so that nodes
                    # belonging to other part instances (not in any element) are
                    # not included. Including stray nodes produces zero-stiffness
                    # rows and makes the system singular.
                    _all_nodes = {}
                    for _eid, _el in self.elements.items():
                        for _nd in _el.nodes:
                            _all_nodes[_nd.number] = _nd
                    self.meshes[0] = Mesh(_all_nodes, self.elements)
                    self.meshes[0].solutions.append(key)
                else:
                    self.meshes[0].solutions.append(key)
            else:
                elmsets = []
                for i in range(len(inputobj.meshes[key])):
                    es = resolve_elementset(self.elementsets, inputobj.meshes[key][i])
                    for j in range(len(es)):
                        if es[j] in elmsets:
                            pass
                        else:
                            elmsets.append(es[j])
                elmsets.sort()
                if elmsets == self.elementsets[0]:
                    if self.meshes[0] == 1:
                        _all_nodes = {}
                        for _eid, _el in self.elements.items():
                            for _nd in _el.nodes:
                                _all_nodes[_nd.number] = _nd
                        self.meshes[0] = Mesh(_all_nodes, self.elements)
                        self.meshes[0].solutions.append(key)
                    else:
                        self.meshes[0].solutions.append(key)
                else:
                    exists = False
                    for mesh in self.meshes:
                        if self.meshes[mesh] == 1:
                            pass
                        else:
                            tmplist = list(self.meshes[mesh].elements.keys())
                            tmplist.sort()
                            if tmplist == elmsets:
                                exists = True
                                self.meshes[mesh].solutions.append(key)
                    if exists == False:
                        tmpelms = {}
                        for j in range(len(elmsets)):
                            tmpelms[elmsets[j]] = self.elements[elmsets[j]]
                        tmpnodes = {}
                        for j in tmpelms:
                            for k in range(len(tmpelms[j].nodes)):
                                if tmpelms[j].nodes[k] in tmpnodes:
                                    pass
                                else:
                                    tmpnodes[tmpelms[j].nodes[k].number] = tmpelms[j].nodes[k]
                        self.meshes[len(self.meshes)] = Mesh(tmpnodes,tmpelms)
                        self.meshes[len(self.meshes)-1].solutions.append(key)

        # check if mesh is 2D or 3D
        for mesh in self.meshes:
            self.meshes[mesh].is3D = True
            for element in self.meshes[mesh].elements:
                if self.meshes[mesh].elements[element].type in ['ROD2N2D', 'BEAM2N2D', 'TRI3N',
                                                                'TRI6N', 'QUAD4N', 'QUAD8N']:
                    self.meshes[mesh].is3D = False
                    break
                else:
                    break

        # check for loose nodes that have not been set with a NFS, and then give them
        # NFS = [1,1,0,0,0,1] if 2D, and NFS = [1,1,1,1,1,1] if 3D.
        ref_mesh_key = 0
        for mk in self.meshes:
            if self.meshes[mk] != 1:
                ref_mesh_key = mk
                break
        is3d = True
        if self.meshes.get(ref_mesh_key) not in (None, 1):
            is3d = bool(self.meshes[ref_mesh_key].is3D)
        for nid in self.nodes:
            if self.nodes[nid].free:
                if is3d:
                    self.nodes[nid].NFS = [1, 1, 1, 1, 1, 1]
                else:
                    self.nodes[nid].NFS = [1, 1, 0, 0, 0, 1]

        # instantiate all Load objects listed in *.sol-file
        for key in inputobj.loads:
            if inputobj.loads[key]['type'] in ['Force', 'ForceConcentrated', 'ForceDynamic', 'Acceleration']:
                ns = resolve_nodeset(self.nodesets, inputobj.loads[key]['nodeset'])
                self.loads[key] = globals()[inputobj.loads[key]['type']](key, \
                            ns, inputobj.loads[key]['force'], \
                            *inputobj.loads[key]['vector'])
            elif inputobj.loads[key]['type'] == 'Gravity':
                es = resolve_elementset(self.elementsets, inputobj.loads[key]['elementset'])
                self.loads[key] = globals()[inputobj.loads[key]['type']](key, \
                            es, inputobj.loads[key]['acceleration'], \
                            *inputobj.loads[key]['vector'])
            elif inputobj.loads[key]['type'] == 'ForceDistributed':
                es = resolve_elementset(self.elementsets, inputobj.loads[key]['elementset'])
                self.loads[key] = globals()[inputobj.loads[key]['type']](key, \
                            es, inputobj.loads[key]['force'], \
                            *inputobj.loads[key]['vector'])
            elif inputobj.loads[key]['type'] == 'Torque':
                ns = resolve_nodeset(self.nodesets, inputobj.loads[key]['nodeset'])
                self.loads[key] = globals()[inputobj.loads[key]['type']](key, \
                            ns, inputobj.loads[key]['torque'], \
                            *inputobj.loads[key]['vector'])
            elif inputobj.loads[key]['type'] == 'Pressure':
                ns = resolve_nodeset(self.nodesets, inputobj.loads[key]['nodeset'])
                self.loads[key] = globals()[inputobj.loads[key]['type']](key, \
                            ns, inputobj.loads[key]['pressure'], \
                            *inputobj.loads[key]['vector'])
            else:
                pass

        # instantiate all Boundary objects listed in *.sol-file
        for key in inputobj.boundaries:
            ns = resolve_nodeset(self.nodesets, inputobj.boundaries[key]['nodeset'])
            self.boundaries[key] = globals()[inputobj.boundaries[key]['type']](key, \
                        ns, inputobj.boundaries[key]['value'], \
                        inputobj.boundaries[key]['DOFs'])

        # instantiate all Constraint objects listed in *.sol-file
        for key in inputobj.constraints:
            ns1 = resolve_nodeset(self.nodesets, inputobj.constraints[key]['nodeset1'])
            ns2 = resolve_nodeset(self.nodesets, inputobj.constraints[key]['nodeset2'])
            if inputobj.constraints[key]['type'] == 'TouchLock':
                self.constraints[key] = globals()[inputobj.constraints[key]['type']](key, \
                            ns1, ns2, \
                            inputobj.constraints[key]['DOFs'], \
                            inputobj.constraints[key]['tolerance'],
                            method=inputobj.constraints[key].get('method', 'lagrange'))
            else:
                self.constraints[key] = globals()[inputobj.constraints[key]['type']](key, \
                            ns1, ns2, \
                            inputobj.constraints[key]['DOFs'])

        # instantiate all Damping objects listed in *.sol-file
        for key in inputobj.dampings:
            self.dampings[key] = globals()[inputobj.dampings[key]['type']](key, \
                        inputobj.dampings[key]['damping_ratio'])

        # instantiate all Table objects listed in *.sol-file
        # and assign each table to boundary, load, material or damping
        for key in inputobj.tables:
            if inputobj.tables[key]['type'] == 'AccelTable':
                target = inputobj.tables[key]['boundary']
            elif inputobj.tables[key]['type'] == 'ForceTable':
                target = inputobj.tables[key]['load']
            elif inputobj.tables[key]['type'] == 'StressStrainTable':
                target = inputobj.tables[key]['material']
            elif inputobj.tables[key]['type'] == 'DampingTable':
                target = inputobj.tables[key]['damping']
            else:
                pass
            self.tables[key] = globals()[inputobj.tables[key]['type']](key, \
                        inputobj.tables[key]['filename'], target)
            if inputobj.tables[key]['type'] == 'AccelTable':
                self.loads[target].table = self.tables[key]
            elif inputobj.tables[key]['type'] == 'ForceTable':
                self.loads[target].table = self.tables[key]
            elif inputobj.tables[key]['type'] == 'StressStrainTable':
                self.materials[target].table = self.tables[key]
            elif inputobj.tables[key]['type'] == 'DampingTable':
                self.dampings[target].table = self.tables[key]
            else:
                pass

        # assemble stiffness and mass matrices so they are ready
        # for the solutions that need them
        print('\n\n\n    |------^------^------^------^------^------^------|')
        print('\t\t'+self.name)
        print('    |------^------^------^------^------^------^------|\n')
        print('\t', len(inputobj.solutions), 'solution(s)\n')

        if os.path.exists(self.name+'.res'):
            print('\tOverwriting solution file '+self.name+'.res\n')
        fobj = open(self.name+'.res', 'w')
        fobj.write('\n\n    |------^------^------^------^------^------^------|\n')
        fobj.write('\t\t\t'+self.name+'\n')
        fobj.write('    |------^------^------^------^------^------^------|\n\n')
        fobj.close()

        for mesh in self.meshes:
            print('\tAssembling stiffness matrix for solution(s):\n\n')
            for solution in range(len(self.meshes[mesh].solutions)):
                print('\t> '+self.meshes[mesh].solutions[solution])
            fobj = open(self.name+'.res', 'a')
            fobj.write('\t\tStiffness matrix for solution(s):\n\n\t\t')
            for solution in range(len(self.meshes[mesh].solutions)):
                fobj.write('\t> '+str(self.meshes[mesh].solutions[solution])+'\n\t\t')
            fobj.write('\n')
            assm_time_start = time.time()
            [self.meshes[mesh].NFAT, self.meshes[mesh].NFMT, self.meshes[mesh].nDOFs] = \
                                            self.nodeFreedomMapTable(self.meshes[mesh].nodes)
            self.meshes[mesh].K = []
            try:
                from linear_solve import configured_solver_threads
                nthr = configured_solver_threads()
            except Exception:
                nthr = None
            if nthr is not None and nthr > 1:
                print(
                    '\tParallel assembly enabled (%d workers, %d elements)'
                    % (nthr, len(self.meshes[mesh].elements)))
            self.assembleStiffnessMatrix(self.meshes[mesh])
            self.meshes[mesh].needMassMatrix = False
            for solution in self.meshes[mesh].solutions:
                if inputobj.solutions[solution]['type'] in ['Eigenmodes', 'ModalDynamic']:
                    self.meshes[mesh].needMassMatrix = True
                elif inputobj.solutions[solution]['type'] in ['Static', 'StaticPlastic']:
                    for load in range(len(inputobj.solutions[solution]['loads'])):
                        if inputobj.loads[inputobj.solutions[solution]['loads'][load]]['type'] == 'Gravity':
                            self.meshes[mesh].needMassMatrix = True
                else:
                    pass
            if self.meshes[mesh].needMassMatrix == True:
                self.assembleMassMatrix(self.meshes[mesh])
            assm_time_stop = time.time()
            self.assm_time = assm_time_stop - assm_time_start
            print('\n\tAssembly time: %.3f seconds\n' % (self.assm_time))
            print('\tModel has', len(self.meshes[mesh].nodes), 'nodes,', \
                        len(self.meshes[mesh].elements), 'elements, and\n\t', \
                        self.meshes[mesh].nDOFs, 'degrees of freedom\n')
            print('    |------^------^------^------^------^------^------|\n\n')
            fobj.write('\n\t\tAssembly time: %.3f seconds\n\n\n' % (self.assm_time))
            fobj.write('\t\tModel has '+str(len(self.meshes[mesh].nodes))+str(' nodes, ')+ \
                        str(len(self.meshes[mesh].elements))+' elements, and\n\t\t'+ \
                        str(self.meshes[mesh].nDOFs)+' degrees of freedom\n')
            fobj.close()

            # instantiate and run all solution objects listed in the *.sol-file
            # in such an order that they will use the same mesh stiffness and
            # mass matrices to save time and memory
            for solution in self.meshes[mesh].solutions:
                if getattr(self, '_fe_static_only', False):
                    from fe_solver import FE_SOLUTION_TYPES
                    if inputobj.solutions[solution]['type'] not in FE_SOLUTION_TYPES:
                        skipped = getattr(self, '_fe_skipped_solutions', None)
                        if skipped is not None and solution not in skipped:
                            skipped.append(solution)
                        continue
                self.solutions[solution] = globals()[inputobj.solutions[solution]['type']](solution,self.meshes[mesh])
                self.solutions[solution].loads = {}
                for load in inputobj.solutions[solution]['loads']:
                    self.solutions[solution].loads[load] = self.loads[load]
                    if self.solutions[solution].loads[load].type == 'Acceleration':
                        self.solutions[solution].hasBaseMotion = True
                self.solutions[solution].boundaries = {}
                for BC in inputobj.solutions[solution]['boundaries']:
                    self.solutions[solution].boundaries[BC] = self.boundaries[BC]
                self.solutions[solution].constraints = {}
                for constr in inputobj.solutions[solution]['constraints']:
                    self.solutions[solution].constraints[constr] = self.constraints[constr]
                self.solutions[solution].dampings = {}
                for damp in inputobj.solutions[solution]['dampings']:
                    self.solutions[solution].dampings[damp] = self.dampings[damp]
                self.solutions[solution].results = {}
                self.solutions[solution].nodesets = {}
                self.solutions[solution].elementsets = {}
                for result in inputobj.solutions[solution]['results']:
                    spec = inputobj.solutions[solution]['results'][result]
                    if isinstance(spec, dict):
                        spec = normalize_solution_result_spec(result, dict(spec))
                    self.solutions[solution].results[result] = spec
                    if result in ['displacement', 'nodeforce', 'acceleration', 'velocity', 'frf_accel', 'elementforce', 'stress', 'strain']:
                        for pltxt in self.solutions[solution].results[result]:
                            if pltxt not in ('plot', 'text'):
                                continue
                            ref = self.solutions[solution].results[result][pltxt]
                            if result in ['displacement', 'nodeforce', 'acceleration', 'velocity', 'frf_accel']:
                                if ref in self.nodesets and ref not in self.solutions[solution].nodesets:
                                    self.solutions[solution].nodesets[ref] = self.nodesets[ref]
                            elif result in ['stress', 'strain', 'elementforce']:
                                if ref in self.elementsets and ref not in self.solutions[solution].elementsets:
                                    self.solutions[solution].elementsets[ref] = self.elementsets[ref]

                # run static solution
                if self.solutions[solution].type == 'Static':
                    sol_time_start = time.time()
                    print('\n\n    |------^------^------^------^------^------^------|')
                    print('\tStarting solution:', solution, '(Static)')
                    print('    |------^------^------^------^------^------^------|\n')
                    configure_solver_threads()
                    if pypardiso_available():
                        nthr = configured_solver_threads()
                        if nthr is not None:
                            print(
                                '\tStatic solver: pypardiso / MKL PARDISO (%d processors)'
                                % nthr)
                        else:
                            print(
                                '\tStatic solver: pypardiso / MKL PARDISO '
                                '(default processor count)')
                    else:
                        print(
                            '\tStatic solver: pypardiso not available, '
                            'using SciPy SuperLU')
                    print('\tApplying multipoint constraints...')
                    self.solutions[solution].applyConstraints()
                    print('\tApplying boundary conditions...')
                    self.solutions[solution].applyBoundaryConditions()
                    print('\tAssembling load vector...')
                    self.solutions[solution].assembleLoadVector()
                    print('\tCalculating displacements...')
                    self.solutions[solution].calcDisplacements()
                    print('\tCalculating node forces...')
                    self.solutions[solution].calcNodeForces()
                    self.solutions[solution].calcElementForces()
                    self.solutions[solution].calcElementStrains()
                    print('\tWriting results to file...')
                    self.solutions[solution].writeResults(self.name)
                    sol_time_stop = time.time()
                    sol_time = sol_time_stop - sol_time_start
                    print('\n\tSolution time: %.3f seconds\n' % (sol_time))

                # run Eigenmodes solution
                elif self.solutions[solution].type == 'Eigenmodes':
                    sol_time_start = time.time()
                    print('\n\n    |------^------^------^------^------^------^------|')
                    print('       Starting solution:', solution, '(Eigenmodes)')
                    print('    |------^------^------^------^------^------^------|\n')
                    configure_solver_threads()
                    print_eigen_solver_banner()
                    print('\tApplying multipoint constraints...')
                    self.solutions[solution].applyConstraints()
                    print('\tApplying boundary conditions...')
                    self.solutions[solution].applyBoundaryConditions()
                    print('\tCalculating eigenmodes...')
                    self.solutions[solution].calcEigenvalues()
                    from modal_basis import build_modal_basis_from_state
                    from modes_io import default_modes_path, save_modes_file
                    basis = build_modal_basis_from_state(
                        self.solutions[solution], solution)
                    basis.apply_to_solution(self.solutions[solution])
                    self._modal_bases[solution] = basis
                    modes_path = default_modes_path(self.name, solution)
                    save_modes_file(modes_path, basis, deck_name=self.name)
                    print('\tWriting results to file...')
                    self.solutions[solution].writeResults(self.name)
                    sol_time_stop = time.time()
                    sol_time = sol_time_stop - sol_time_start
                    print('\n\tSolution time: %.3f seconds\n' % (sol_time))

                # run ModalDynamic solution
                elif self.solutions[solution].type == 'ModalDynamic':
                    sol_time_start = time.time()
                    print('\n\n    |------^------^------^------^------^------^------|')
                    print('      Starting solution:', solution, '(ModalDynamic)')
                    print('    |------^------^------^------^------^------^------|\n')
                    print('\tApplying multipoint constraints...')
                    self.solutions[solution].applyConstraints()
                    print('\tApplying boundary conditions...')
                    self.solutions[solution].applyBoundaryConditions()
                    print('\tAssembling load vector...')
                    self.solutions[solution].assembleLoadVector()
                    modes_source = inputobj.solutions[solution].get('modes_source')
                    basis, restarted = self.solutions[solution].ensure_modal_basis(
                        self.name,
                        self._modal_bases,
                        modes_source=modes_source)
                    if not restarted:
                        configure_solver_threads()
                        print_eigen_solver_banner()
                    self._modal_bases[basis.source_solution] = basis
                    print('\tCalculating modal response...')
                    self.solutions[solution].calcDisplacements()
                    print('\tWriting results to file...')
                    self.solutions[solution].writeResults(self.name)
                    self.solutions[solution].exportToCSV(self.name)
                    sol_time_stop = time.time()
                    sol_time = sol_time_stop - sol_time_start
                    print('\n\tSolution time: %.3f seconds\n' % (sol_time))

                # run non-linear StaticPlastic solution
                elif self.solutions[solution].type == 'StaticPlastic':
                    pass
                else:
                    print('\n\tUnknown solution type:', self.solutions[solution].type, '\n')

    
            print('\tDeleting stiffness matrices...')
            del self.meshes[mesh].K
            for solution in self.meshes[mesh].solutions:
                if hasattr(self.solutions[solution], 'K_11'):
                    # print out stiffness-matrix by
                    # uncommenting the next 5 lines
                    # (not including MPCs!).
#                   print('\n\tStiffness matrix:')
#                   for row in range(self.solutions[solution].K_11.shape[0]):
#                       for col in range(self.solutions[solution].K_11.shape[0]):
#                           print(self.solutions[solution].K_11[row,col], end=' ')
#                       print(' ')
#                   print('\n\tMass matrix:')
#                   for row in range(self.solutions[solution].M_11.shape[0]):
#                       for col in range(self.solutions[solution].M_11.shape[0]):
#                           print(self.solutions[solution].M_11[row,col], end=' ')
#                       print(' ')
                    del self.solutions[solution].K_11
                if hasattr(self.solutions[solution], 'K_12'):
                    del self.solutions[solution].K_12
                if hasattr(self.solutions[solution], 'K_22'):
                    del self.solutions[solution].K_22
                if hasattr(self.solutions[solution], 'K_mpc'):
                    del self.solutions[solution].K_mpc
            for element in self.meshes[mesh].elements:
                del self.meshes[mesh].elements[element].K
                if hasattr(self.meshes[mesh].elements[element],'T_elm'):
                    del self.meshes[mesh].elements[element].T_elm
            if self.meshes[mesh].needMassMatrix == True:
                for solution in self.meshes[mesh].solutions:
                    if hasattr(self.solutions[solution], 'M_11'):
                        del self.solutions[solution].M_11
                    if hasattr(self.solutions[solution], 'M_12'):
                        del self.solutions[solution].M_12
                    if hasattr(self.solutions[solution], 'M_22'):
                        del self.solutions[solution].M_22
                    if hasattr(self.solutions[solution], 'M'):
                        del self.solutions[solution].M
                print('\tDeleting mass matrices...')
                # print out mass-matrix by
                # uncommenting the next 8 lines
                # (not including MPCs!).
#               print('\n\tMass matrix:')
#               for row in range(self.meshes[mesh].solutions.M_11):
#                   for col in range(self.meshes[mesh].solutions.M_11):
#                       if row == col:
#                           print(self.meshes[mesh].solutions.M_11[row], end=' ')
#                       else:
#                           print(0.0, end=' ')
#                   print(' ')
                del self.meshes[mesh].M
                for element in self.meshes[mesh].elements:
                    del self.meshes[mesh].elements[element].M
            print('\n\n    |------^------^------^------^------^------^------|\n')
            fobj = open(self.name+'.res', 'a')
            fobj.write('\n\n    |------^------^------^------^------^------^------|\n\n')
            fobj.write('    |------^------^------^------^------^------^------|\n\n')
            fobj.close()
        from result_io import save_solver_out
        save_solver_out(self)



    def _normalize_node_coords_for_elements(self):
        """
        Tet/hex element kernels expect coord[i] as [value]; .sol and Gmsh use flat [x,y,z].
        """
        for node in self.nodes.values():
            c = node.coord
            if len(c) >= 3 and not isinstance(c[0], (list, tuple)):
                node.coord = [[float(c[0])], [float(c[1])], [float(c[2])]]

    def nodeFreedomMapTable(self,nodes):
        '''
    Set up node freedom map table. Every element needs
    this to set up an element freedom table, which is
    used for assembling element stiffness matrices into
    the global stiffness matrix.
    
    self.NFAT           - node freedom allocation table
    self.nodes[i].NFS   - node freedom signature
    self.NFMT           - node freedom map table
    self.nDOFs          - total degrees of freedom for model
    '''
        NFAT = {}
        for i in nodes:
            NFAT[i] = nodes[i].NFS

        NFMT = {}
        m = 0
        for i in nodes:
            NFMT[nodes[i].number] = m
            k = 0
            for j in range(6):
                if NFAT[i][j] == 1:
                    k += 1
            m += k
        nDOFs = m

        return [NFAT, NFMT, nDOFs]


    def assembleStiffnessMatrix(self, mesh):
        '''
    Assemble the global stiffness matrix. First set up
    element freedom tables for each element using self.NFAT
    and self.NFMT as input. Then merge all element stiffness
    matrices into mesh.K matrix using their element
    freedom tables.
    '''
        from parallel_assembly import assemble_stiffness_matrix

        assemble_stiffness_matrix(mesh)
        n_workers = getattr(mesh, '_assembly_stiffness_workers', 1)
        if n_workers > 1:
            print(
                '\tStiffness assembly: %d worker threads (%d elements)'
                % (n_workers, len(mesh.elements)))


    def assembleMassMatrix(self, mesh):
        '''
    Assemble the global mass matrix by merging
    all element mass matrices into mesh.M matrix
    using their element freedom tables. mesh.M
    only has values on the diagonal and is
    therefore stored as a vector to save memory.
    '''
        from parallel_assembly import assemble_mass_matrix

        print('\n\tAssembling mass matrix...')
        assemble_mass_matrix(mesh)
        n_workers = getattr(mesh, '_assembly_mass_workers', 1)
        if n_workers > 1:
            print(
                '\tMass assembly: %d worker threads (%d elements)'
                % (n_workers, len(mesh.elements)))
        if mesh.totalMass[0] == mesh.totalMass[1]:
            print('\tTotal Mass: %.4E' % (mesh.totalMass[0]))
        else:
            print('\tSomething wrong with mass matrix...')
            print('\tMass:', mesh.totalMass[0])






    

if __name__ == '__main__':

    print('\n\n\tFinite Element Solver v3.0')
    print('\t--------------------------\n')
    print('\tThis finite element solver takes input solver files (.sol)')
    print('\tand generates displacement, stress, strain and more results')
    print('\tas requested in the solver files.')

    fname = input('\n\n\tsolver-file: ')
    inputobj = SolFileData(fname)
    if inputobj.input_error == False:
        model = Solver(inputobj)
    else:
        print('\n\tSolver aborted because of input error(s).')


