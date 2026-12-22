#
#
#	solutions.py
#  --------------
#
#	This file holds all solutions objects. It takes matrices
#	from the FEModel objects and calculates results which are
#	stored in text-file and binary (for ploting in viewFEM).
#


import os
import numpy as np
import scipy.sparse as sp
import matplotlib.pyplot as plt

from signaler import *
from math import sqrt
from timeit import time
from scipy.sparse.linalg import ArpackNoConvergence
from scipy.linalg import eigh
from scipy.integrate import cumulative_trapezoid
from resultfields import (
    enrichElementFieldResults, scalarKeys, resolveSubresult,
    fieldKeysForElementType, extremeNodalFieldValues, TEXT_HEADER_LABELS,
    HISTORY_NODE_RESULTS, HISTORY_ELEMENT_RESULTS,
    NODE_DOF_NAMES, strainTreeKey, historyFieldKeys,
    as1d, complexParts, levelLabel,
)
from modesio import (
    writeModFile as write_mod_file,
    applyModPackage, computeBaseMotionTransforms,
)





class HistoryResultMixin(object):
    '''
    Shared node/element history (ModalDynamic) and FRF (SteadyState) result
    collection: plot vs text targets, extra displacement DOFs for stress/strain,
    and per-element field recovery from a nodal displacement history.
    '''

    def _requestedSetMembers(self, result, kind):
        '''kind is 'plot' or 'text'. Returns the nodeset/elementset members.'''
        if result not in self.results or kind not in self.results[result]:
            return []
        set_id = self.results[result][kind]
        if result in HISTORY_NODE_RESULTS:
            src = self.nodesets
        else:
            src = self.elementsets
        if set_id not in src:
            return []
        return list(src[set_id])

    def _requestedNodes(self, result):
        nodes = []
        seen = set()
        for kind in ('plot', 'text'):
            for node in self._requestedSetMembers(result, kind):
                if node not in seen:
                    seen.add(node)
                    nodes.append(node)
        return nodes

    def _requestedElements(self, result):
        elements = []
        seen = set()
        for kind in ('plot', 'text'):
            for elm in self._requestedSetMembers(result, kind):
                if elm not in seen:
                    seen.add(elm)
                    elements.append(elm)
        return elements

    def _recordPlotTargets(self):
        self.plot_nodes = {res: [] for res in HISTORY_NODE_RESULTS}
        self.plot_elements = {res: [] for res in HISTORY_ELEMENT_RESULTS}
        for res in HISTORY_NODE_RESULTS:
            nodes = self._requestedSetMembers(res, 'plot')
            self.plot_nodes[res] = sorted(n for n in nodes if n in self.mesh.nodes)
        for res in HISTORY_ELEMENT_RESULTS:
            elms = self._requestedSetMembers(res, 'plot')
            self.plot_elements[res] = sorted(e for e in elms if e in self.mesh.elements)
        if getattr(self, 'hasBaseMotion', False):
            acc = self.plot_nodes.setdefault('acceleration', [])
            if 0 not in acc:
                self.plot_nodes['acceleration'] = [0] + acc

    def _nodeDofGdofs(self, node):
        mapping = {}
        if node not in self.mesh.nodes:
            return mapping
        m = 0
        for nfs in range(6):
            if self.mesh.nodes[node].NFS[nfs] == 1:
                mapping[NODE_DOF_NAMES[nfs]] = self.mesh.NFMT[node] + m
                m += 1
        return mapping

    def _collectUserNodeMaps(self):
        '''node -> {dof_name: gdof} for each requested node result.'''
        maps = {res: {} for res in HISTORY_NODE_RESULTS}
        for result in HISTORY_NODE_RESULTS:
            only_dof = None
            if result in self.results and 'result DOF' in self.results[result]:
                only_dof = self.results[result]['result DOF'] - 1
            for node in self._requestedNodes(result):
                if node not in self.mesh.nodes:
                    continue
                mapping = self._nodeDofGdofs(node)
                if only_dof is not None:
                    want = NODE_DOF_NAMES[only_dof] if 0 <= only_dof < 6 else None
                    if want in mapping:
                        mapping = {want: mapping[want]}
                    else:
                        print('\n\tWARNING:\n\tSelected DOF for results at node', node, 'is not available')
                        print('\tfor this type of element. Calculating results for all DOFs in node.')
                maps[result][node] = mapping
        return maps

    def _extraDispGdofsForElements(self):
        gdofs = []
        seen = set()
        elm_ids = set(self._requestedElements('stress')) | set(self._requestedElements('strain'))
        for eid in elm_ids:
            elm = self.mesh.elements.get(eid)
            if elm is None:
                continue
            for node_obj in elm.nodes:
                for gdof in self._nodeDofGdofs(node_obj.number).values():
                    if gdof not in seen:
                        seen.add(gdof)
                        gdofs.append(gdof)
        return gdofs

    def _elementNodalU(self, element, u_by_gdof, index):
        u = []
        for node_obj in element.nodes:
            for gdof in self._nodeDofGdofs(node_obj.number).values():
                series = u_by_gdof.get(gdof)
                if series is None:
                    u.append(0.0)
                else:
                    u.append(series[index])
        return np.asarray(u)

    def _extractElementScalars(self, element, scratch, field, keys):
        sol_data = element.solutions.get(scratch, {})
        if field not in sol_data or 'nodal' not in sol_data[field]:
            return None
        return extremeNodalFieldValues(sol_data[field]['nodal'], keys)

    def _recoverElementHistories(self, u_by_gdof, n_samples, complex_u=False):
        '''
        Fill self.stress / self.strain from displacement history at element nodes.
        Real (ModalDynamic): one scalar series per component.
        Complex (SteadyState): REAL / IMAG / MAGN / PHASE per tensor component.
        '''
        want_stress = 'stress' in self.results
        want_strain = 'strain' in self.results
        self.stress = {}
        self.strain = {}
        if not (want_stress or want_strain):
            return
        elm_ids = sorted(set(self._requestedElements('stress')) |
                         set(self._requestedElements('strain')))
        if not elm_ids:
            return
        print('\tCalculating element stresses/strains...')
        scratch = self.name + '_hist'
        include_invariants = not complex_u
        for eid in elm_ids:
            elm = self.mesh.elements.get(eid)
            if elm is None:
                continue
            stress_keys = historyFieldKeys(elm.type, 'stress', include_invariants) if want_stress else []
            strain_keys = historyFieldKeys(elm.type, 'strain', include_invariants) if want_strain else []
            if want_stress and stress_keys:
                if complex_u:
                    self.stress[eid] = {k: {'REAL': np.zeros(n_samples),
                                            'IMAG': np.zeros(n_samples)}
                                        for k in stress_keys}
                else:
                    self.stress[eid] = {k: np.zeros(n_samples) for k in stress_keys}
            if want_strain and strain_keys:
                store_keys = [strainTreeKey(k) for k in strain_keys]
                if complex_u:
                    self.strain[eid] = {k: {'REAL': np.zeros(n_samples),
                                            'IMAG': np.zeros(n_samples)}
                                        for k in store_keys}
                else:
                    self.strain[eid] = {k: np.zeros(n_samples) for k in store_keys}

            for i in range(n_samples):
                u = self._elementNodalU(elm, u_by_gdof, i)
                if elm.solutions is None:
                    elm.solutions = {}
                if complex_u:
                    u_re = np.real(u).astype(float)
                    u_im = np.imag(u).astype(float)
                    for part, u_part in (('REAL', u_re), ('IMAG', u_im)):
                        elm.solutions[scratch] = {}
                        elm.calcStrain(u_part, want_strain, want_stress, scratch)
                        enrichElementFieldResults(elm, scratch)
                        if want_stress and eid in self.stress:
                            vals = self._extractElementScalars(elm, scratch, 'stress', stress_keys)
                            if vals is not None:
                                for k in stress_keys:
                                    self.stress[eid][k][part][i] = float(vals.get(k, 0.0))
                        if want_strain and eid in self.strain:
                            vals = self._extractElementScalars(elm, scratch, 'strain', strain_keys)
                            if vals is not None:
                                for k in strain_keys:
                                    self.strain[eid][strainTreeKey(k)][part][i] = float(vals.get(k, 0.0))
                    elm.solutions.pop(scratch, None)
                else:
                    elm.solutions[scratch] = {}
                    elm.calcStrain(np.real(u).astype(float), want_strain, want_stress, scratch)
                    enrichElementFieldResults(elm, scratch)
                    if want_stress and eid in self.stress:
                        vals = self._extractElementScalars(elm, scratch, 'stress', stress_keys)
                        if vals is not None:
                            for k in stress_keys:
                                self.stress[eid][k][i] = float(vals.get(k, 0.0))
                    if want_strain and eid in self.strain:
                        vals = self._extractElementScalars(elm, scratch, 'strain', strain_keys)
                        if vals is not None:
                            for k in strain_keys:
                                self.strain[eid][strainTreeKey(k)][i] = float(vals.get(k, 0.0))
                    elm.solutions.pop(scratch, None)

        if complex_u:
            for store in (self.stress, self.strain):
                for eid in store:
                    for k in store[eid]:
                        re = store[eid][k]['REAL']
                        im = store[eid][k]['IMAG']
                        store[eid][k]['MAGN'] = np.hypot(re, im)
                        store[eid][k]['PHASE'] = np.degrees(np.arctan2(im, re))

    def _storeComplexNodeMap(self, dest, node_map, series, free_row):
        for node, dofs in node_map.items():
            dest[node] = {}
            for dof, gdof in dofs.items():
                if gdof not in free_row:
                    continue
                c = np.asarray(series[free_row[gdof], :]).reshape(-1)
                dest[node][dof] = complexParts(c)


class Solution(object):
    '''
Base class for Finite Element solver. Takes
input in the form of vectors and matrices,
and generates results as requested.
'''
    def __init__(self,name,mesh):
        self.name = name
        self.mesh = mesh


    def _build_free_fixed_index(self, n_total):
        '''Free unknowns first, then fixed DOFs. Tied slave DOFs are omitted.'''
        eliminated = set(getattr(self, 'dependentDOFs', {}) or {})
        self.index11 = []
        for DOF in range(n_total):
            if DOF not in self.fixedDOFs and DOF not in eliminated:
                self.index11.append(DOF)
        self.n_free = len(self.index11)
        for DOF in sorted(self.fixedDOFs.keys()):
            self.index11.append(DOF)


    def _apply_touchlock_elimination(self):
        '''
        Fold each tied slave degree of freedom into its master, the way
        CalculiX eliminates a dependent DOF. A tie to a fixed DOF becomes
        a fixed value instead.
        '''
        ties = dict(getattr(self, 'dependentDOFs', {}) or {})
        self.K_tied = None
        self.M_tied = None
        if not ties:
            self.dependentDOFs = {}
            return
        kept = {}
        for slave, master in ties.items():
            slave_fixed = slave in self.fixedDOFs
            master_fixed = master in self.fixedDOFs
            if slave_fixed and master_fixed:
                continue
            if master_fixed:
                self.fixedDOFs[slave] = self.fixedDOFs[master]
                continue
            if slave_fixed:
                self.fixedDOFs[master] = self.fixedDOFs[slave]
                continue
            kept[slave] = master
        self.dependentDOFs = kept
        if not kept:
            return
        n = self.mesh.K.shape[0]
        slaves = set(kept)
        rows = []
        cols = []
        data = []
        slaves_of = {}
        for slave, master in kept.items():
            slaves_of.setdefault(master, []).append(slave)
        for dof in range(n):
            if dof in slaves:
                continue
            rows.append(dof)
            cols.append(dof)
            data.append(1.0)
            for slave in slaves_of.get(dof, []):
                rows.append(slave)
                cols.append(dof)
                data.append(1.0)
        T = sp.coo_matrix((data, (rows, cols)), shape=(n, n)).tocsc()
        self.K_tied = (T.T.dot(self.mesh.K).dot(T)).tocsc()
        self.K_tied = (0.5 * (self.K_tied + self.K_tied.T)).tocsc()
        self.M_tied = np.asarray(self.mesh.M, dtype=float).copy()
        for slave, master in kept.items():
            self.M_tied[master] += self.M_tied[slave]
            self.M_tied[slave] = 0.0


    def _scatter_reduced_displacement(self, u_free, u_fixed):
        '''Put the reduced solution back on every mesh DOF. Tied slaves copy the master.'''
        u = np.zeros(self.mesh.nDOFs)
        free = [dof for dof in self.index11[:self.n_free] if dof < self.mesh.nDOFs]
        u[free] = np.asarray(u_free, dtype=float).reshape(-1)[:len(free)]
        fixed_ids = [dof for dof in self.index11[self.n_free:] if dof < self.mesh.nDOFs]
        u_fixed = np.asarray(u_fixed, dtype=float).reshape(-1)
        for i, dof in enumerate(fixed_ids):
            u[dof] = u_fixed[i]
        for slave, master in getattr(self, 'dependentDOFs', {}).items():
            if slave < self.mesh.nDOFs and master < self.mesh.nDOFs:
                u[slave] = u[master]
        return u


    def applyBoundaryConditions(self):
        '''
    Applies boundary conditions specified in the input
    file to the global stiffness and mass matrices.

    self.K_11		- Part of stiffness matrix arranged
                      so as to exclude DOFs
                      found in self.fixedDOFs.
    self.K_12		- Part of stiffness matrix arranged
                      with regards to boundary 
                      displacements found in
                      self.fixedDOFs.
    self.K_22		- Part of stiffness matrix arranged
                      so as to include only DOFs found
                      in self.fixedDOFs.
    self.M_11		- Part of Mass matrix arranged so
                      as to not include DOFs from
                      self.fixedDOFs. Used with K11 to
                      solve eigenfrequencies and 
                      eigenvectors.
    self.fixedDOFs 	- DOFs with a fixed displacement.
    self.mesh.NFMT	- Node Freedom Map Table.
    self.index11	- List of DOFs for sorting K_11,
                      K_12 and M_11, given K, K_mpc
                      and M.
    '''
        self.fixedDOFs = {}
        for bound in self.boundaries:
            self.boundaries[bound].setDegreeOfFreedomBoundary(self.mesh)
            for DOF in self.boundaries[bound].fixed:
                self.fixedDOFs[DOF] = self.boundaries[bound].fixed[DOF]
        self._apply_touchlock_elimination()

        # JointHarmonic deletes the fixed DOFs and applies F = -m*a on the
        # free ones. It never forms the base-motion coupling K_12, which is
        # one column per fixed DOF and is only used by ModalDynamic.
        if self.type == 'JointHarmonic':
            return

        if hasattr(self,'K_mpc'):
            self._build_free_fixed_index(self.mesh.nDOFs+len(self.MPCs))
            nf = self.n_free
            self.K_11 = self.K_mpc[self.index11[:nf],:][:,self.index11[:nf]]
            self.K_12 = self.K_mpc[self.index11,:][:,self.index11][range(0, nf),:] \
                                    [:,range(nf, len(self.index11))]
            if self.type in ['Eigenmodes', 'ModalDynamic', 'SteadyState']:
                if len(self.fixedDOFs) > 0:
                    self.K_22 = self.K_mpc[self.index11,:][:,self.index11][range(nf, len(self.index11)),:] \
                                            [:,range(nf, len(self.index11))]
        else:
            self._build_free_fixed_index(self.mesh.nDOFs)
            nf = self.n_free
            K_src = self.K_tied if getattr(self, 'K_tied', None) is not None else self.mesh.K
            self.K_11 = K_src[self.index11[:nf],:][:,self.index11[:nf]]
            self.K_12 = K_src[self.index11,:][:,self.index11][range(0, nf),:] \
                                    [:,range(nf, len(self.index11))]
            if self.type in ['Eigenmodes', 'ModalDynamic', 'SteadyState']:
                if len(self.fixedDOFs) > 0:
                    self.K_22 = K_src[self.index11,:][:,self.index11][range(nf, len(self.index11)),:] \
                                            [:,range(nf, len(self.index11))]

        if self.mesh.needMassMatrix == True:
            nf = self.n_free
            if hasattr(self,'K_mpc'):
                M = self.mesh.M
                M = np.append(M,np.zeros(len(self.MPCs)))
                M = sp.diags(M,0)
                M = M.tocsc()
                self.M_11 = M[self.index11[:nf],:][:,self.index11[:nf]]
                if self.type in ['Eigenmodes', 'ModalDynamic', 'SteadyState']:
                    if len(self.fixedDOFs) > 0:
                        self.M_12 = M[self.index11,:][:,self.index11][range(0, nf),:] \
                                            [:,range(nf, len(self.index11))]
                        self.M_22 = M[self.index11,:][:,self.index11][range(nf, len(self.index11)),:] \
                                            [:,range(nf, len(self.index11))]
            else:
                mass_diag = self.M_tied if getattr(self, 'M_tied', None) is not None else self.mesh.M
                M = sp.diags(mass_diag,0)
                M = M.tocsc()
                self.M_11 = M[self.index11[:nf],:][:,self.index11[:nf]]
                if self.type in ['Eigenmodes', 'ModalDynamic', 'SteadyState']:
                    if len(self.fixedDOFs) > 0:
                        self.M_12 = M[self.index11,:][:,self.index11][range(0, nf),:] \
                                            [:,range(nf, len(self.index11))]
                        self.M_22 = M[self.index11,:][:,self.index11][range(nf, len(self.index11)),:] \
                                            [:,range(nf, len(self.index11))]


    def applyConstraints(self):
        '''
    Use constraints input from FEModel to create
    lagrange multipliers that are applied to the
    global stiffness matrix.

    self.mesh.K			- Global stiffness matrix.
    self.K_mpc			- Global stiffness matrix
                          with multipoint
                          constraints applied.
    self.MPCs			- DOFs that have lagrange
                          multipliers.	
    '''
        self.MPCs = {}
        self.dependentDOFs = {}
        MPC_count = 0
        for constr in self.constraints:
            self.constraints[constr].setupNodePairs(self.mesh)
            self.constraints[constr].lagrangeMultipliers(self.mesh)
            if getattr(self.constraints[constr], 'type', '') == 'TouchLock':
                # CalculiX *TIE for matching nodes: u_slave = u_master, and the
                # slave degree of freedom is removed. No Lagrange row is added,
                # so the stiffness stays symmetric.
                for pair in self.constraints[constr].lagrange.values():
                    slave, master = int(pair[0]), int(pair[1])
                    if slave != master:
                        self.dependentDOFs[slave] = master
            else:
                for MPC in self.constraints[constr].lagrange:
                    self.MPCs[MPC_count] = self.constraints[constr].lagrange[MPC]
                    MPC_count += 1
        if self.dependentDOFs:
            print('\tTouchLock elimination: %d tied degrees of freedom removed (symmetric stiffness).' %
                  len(self.dependentDOFs))

        if len(self.MPCs) != 0:
            row = []
            col = []
            data = []
            for elm in self.mesh.elements:
                elmDOFs = len(self.mesh.elements[elm].K)
                for j in range(elmDOFs):
                    for k in range(elmDOFs):
                        row.append(self.mesh.elements[elm].EFT[k])
                        col.append(self.mesh.elements[elm].EFT[j])
                        data.append(self.mesh.elements[elm].K[j][k])
            for MPC in range(len(self.MPCs)):
                row.append(self.mesh.nDOFs+MPC)
                col.append(self.MPCs[MPC][0])
                data.append(1.)
                row.append(self.mesh.nDOFs+MPC)
                col.append(self.MPCs[MPC][1])
                data.append(-1.)
                row.append(self.MPCs[MPC][0])
                col.append(self.mesh.nDOFs+MPC)
                data.append(1.)
                row.append(self.MPCs[MPC][1])
                col.append(self.mesh.nDOFs+MPC)
                data.append(-1.)
            self.K_mpc = sp.coo_matrix((np.array(data),(np.array(row),np.array(col))), \
                                        shape=(self.mesh.nDOFs+len(self.MPCs),self.mesh.nDOFs+len(self.MPCs)))
            self.K_mpc = self.K_mpc.tocsc()





class Static(Solution):
    '''
Static solver. Solves for displacements
given the stiffness matrix, K, and the
stiffness matrix modified for loads and
constraints, K_11 and K_12, as well as 
the force vector F.
'''
    def __init__(self,name,mesh):
        self.type = 'Static'
        super(Static,self).__init__(name,mesh)


    def assembleLoadVector(self):
        '''
    Assemble the load vector from loads defined in
    the input file.
    '''
        self.F = np.zeros((self.mesh.nDOFs+len(self.MPCs),1))
        for j in self.loads:
            if self.loads[j].type == 'Gravity':
                self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT,self.mesh.elements)
            elif self.loads[j].type == 'ForceDistributed':
                self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT,self.mesh.elements,self.fixedDOFs,self.MPCs)
            elif self.loads[j].type == 'Torque':
                self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT,self.mesh.nodes)
            elif self.loads[j].type in ('Force', 'ForceConcentrated', 'ForceDynamic', 'Acceleration'):
                self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT,self.mesh.nodes)
            else:
                self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT)
            for k in range(self.mesh.nDOFs):
                self.F[k] += self.loads[j].F[k]


    def calcDisplacements(self):
        '''
    Calculate displacements for FE-model
    using the scipy sparsity matrix solver.
    
        K u  =  F

    [ K_11  K_12 ] [ u_1 ] = [ F_1 ]
    [ K_21  K_22 ] [ u_2 ]   [ F_2 ]

    [ K_11   0   ] [ u_1 ] = [ F_1 - K_12 u_2 ]
    [  0     I   ] [ u_2 ]   [ 		 u_2	  ]

    self.u			- Global displacement vector.
    u_2				- Displacement vector of known
                      displacements as found in
                      self.fixedDOFs.
    u_1				- Displacement vector of unknown
                      displacements.
    self.F			- Global load vector.
    F_1				- Load vector of known external
                      forces applied.
    F_2				- Load vector of reaction forces
                      on fixed boundary points found
                      in self.fixedDOFs. Not used in
                      calculation.
    self.mesh.K		- Global stiffness matrix.
    self.K_11		- Part of global stiffness matrix
                      rearranged to exclude fixed
                      boundary DOFs.
    self.K_12		- Part of rearranged global
                      stiffness matrix.
    '''
        u_2 = []
        for DOF in sorted(self.fixedDOFs.keys()):
            u_2.append(self.fixedDOFs[DOF])
        u_2 = np.array(u_2)

        deps = getattr(self, 'dependentDOFs', None) or {}
        if deps:
            Fwork = np.asarray(self.F, dtype=float).reshape(-1).copy()
            for slave, master in deps.items():
                if master < len(Fwork):
                    Fwork[master] += Fwork[slave]
            free = self.index11[:self.n_free]
            F_1 = Fwork[free]
            u_fixed_ids = self.index11[self.n_free:]
            u_2 = np.array([self.fixedDOFs[dof] for dof in u_fixed_ids]) if u_fixed_ids else np.zeros(0)
            rhs = F_1 - self.K_12.dot(u_2) if u_2.size else F_1
            u_1 = sp.linalg.spsolve(self.K_11, rhs)
            self.u = self._scatter_reduced_displacement(u_1, u_2)
        else:
            F_1 = []
            for DOF in range(self.mesh.nDOFs+len(self.MPCs)):
                if DOF not in self.fixedDOFs:
                    F_1.append(self.F[DOF][0])
            F_1 = np.array(F_1)

            if hasattr(self,'K_mpc'):
                u_1 = sp.linalg.spsolve(self.K_11,F_1-self.K_12.dot(u_2))
            else:
                u_1 = sp.linalg.spsolve(self.K_11,F_1-self.K_12.dot(u_2))

            self.u = []
            count_1 = 0
            count_2 = 0
            for DOF in range(self.mesh.nDOFs):
                if DOF in self.fixedDOFs:
                    self.u.append(u_2[count_2])
                    count_2 += 1
                else:
                    self.u.append(u_1[count_1])
                    count_1 += 1
            self.u = np.array(self.u)

        for node in self.mesh.nodes:
            if self.name not in self.mesh.nodes[node].solutions:
                self.mesh.nodes[node].solutions[self.name] = {}
            self.mesh.nodes[node].solutions[self.name]['displacement'] = [0., 0., 0., 0., 0., 0., 0.]
            m = 0
            for nfs in range(len(self.mesh.nodes[node].NFS)):
                if self.mesh.nodes[node].NFS[nfs] == 1:
                    self.mesh.nodes[node].solutions[self.name]['displacement'][nfs] = self.u[self.mesh.NFMT[node]+m]
                    m += 1
                else:
                    self.mesh.nodes[node].solutions[self.name]['displacement'][nfs] = 0.0

            self.mesh.nodes[node].solutions[self.name]['displacement'][6] = \
                sqrt(self.mesh.nodes[node].solutions[self.name]['displacement'][0]**2 + \
                     self.mesh.nodes[node].solutions[self.name]['displacement'][1]**2 + \
                     self.mesh.nodes[node].solutions[self.name]['displacement'][2]**2)


    def calcNodeForces(self):
        '''
    Calculate node forces for FE-model.
    '''
        self.F = self.mesh.K.dot(self.u)
        self.F = np.reshape(self.F,(len(self.F),1))
        for j in self.loads:
            if self.loads[j].type == 'ForceDistributed':
                self.F -= self.loads[j].F

        self.reactionForces = {}
        for BC in self.boundaries:
            for node in self.boundaries[BC].nodeset:
                if node not in self.reactionForces:
                    self.reactionForces[node] = []

        for node in self.mesh.nodes:
            if 'nodeforce' in self.mesh.nodes[node].solutions[self.name]:
                pass
            elif node in self.reactionForces:
                self.mesh.nodes[node].solutions[self.name]['nodeforce'] = [0., 0., 0., 0., 0., 0., 0.]
                m = 0
                for nfs in range(6):
                    if self.mesh.nodes[node].NFS[nfs] == 1:
                        self.mesh.nodes[node].solutions[self.name]['nodeforce'][nfs] = float(self.F[self.mesh.NFMT[node]+m][0])
                        m += 1
                self.mesh.nodes[node].solutions[self.name]['nodeforce'][6] = \
                            sqrt(self.mesh.nodes[node].solutions[self.name]['nodeforce'][0]**2 + \
                                 self.mesh.nodes[node].solutions[self.name]['nodeforce'][1]**2 + \
                                 self.mesh.nodes[node].solutions[self.name]['nodeforce'][2]**2)
                self.reactionForces[node] = self.mesh.nodes[node].solutions[self.name]['nodeforce']
            elif 'nodeforce' in self.results:
                for pltxt in self.results['nodeforce']:
                    if node in self.nodesets[self.results['nodeforce'][pltxt]]:
                        self.mesh.nodes[node].solutions[self.name]['nodeforce'] = [0., 0., 0., 0., 0., 0., 0.]
                        m = 0
                        for nfs in range(6):
                            if self.mesh.nodes[node].NFS[nfs] == 1:
                                self.mesh.nodes[node].solutions[self.name]['nodeforce'][nfs] = float(self.F[self.mesh.NFMT[node]+m][0])
                                m += 1
                        self.mesh.nodes[node].solutions[self.name]['nodeforce'][6] = \
                                    sqrt(self.mesh.nodes[node].solutions[self.name]['nodeforce'][0]**2 + \
                                         self.mesh.nodes[node].solutions[self.name]['nodeforce'][1]**2 + \
                                         self.mesh.nodes[node].solutions[self.name]['nodeforce'][2]**2)
            else:
                pass


    def calcElementForces(self):
        '''
    Calculate element forces for FE-model.
    '''
        if 'elementforce' in self.results:
            print('\tCalculating element forces...')
            for pltxt in self.results['elementforce']:
                for element in self.elementsets[self.results['elementforce'][pltxt]]:
                    if self.mesh.elements[element].type in ['ROD2N2D', 'ROD2N', 'BEAM2N2D', 'BEAM2N']:
                        if self.name not in self.mesh.elements[element].solutions:
                            self.mesh.elements[element].solutions[self.name] = {}
                        u = []
                        for node in range(len(self.mesh.elements[element].nodes)):
                            dof = 0
                            for nfs in self.mesh.elements[element].nodes[node].NFS:
                                if nfs == 1:
                                    u.append(self.u[self.mesh.NFMT[self.mesh.elements[element].nodes[node].number]+dof])
                                    dof += 1
                        self.mesh.elements[element].calcForces(u,self.name)
                    else:
                        pass


    def calcElementStrains(self):
        '''
    Calculate element stresses/strains for 
    elements as requested in input file.
    '''
        strain = False
        stress = False
        if 'strain' in self.results:
            strain = True
        if 'stress' in self.results:
            stress = True
        if stress or strain:
            print('\tCalculating element stresses/strains...')

        if strain:
            for pltxt in self.results['strain']:
                for element in self.elementsets[self.results['strain'][pltxt]]:
                    if self.name not in self.mesh.elements[element].solutions:
                        self.mesh.elements[element].solutions[self.name] = {}
                    u = []
                    for node in range(len(self.mesh.elements[element].nodes)):
                        dof = 0
                        for nfs in self.mesh.elements[element].nodes[node].NFS:
                            if nfs == 1:
                                u.append(self.u[self.mesh.NFMT[self.mesh.elements[element].nodes[node].number]+dof])
                                dof += 1
                    self.mesh.elements[element].calcStrain(u,strain,stress,self.name)
                    enrichElementFieldResults(self.mesh.elements[element], self.name)
        if stress:
            for pltxt in self.results['stress']:
                for element in self.elementsets[self.results['stress'][pltxt]]:
                    if self.name not in self.mesh.elements[element].solutions:
                        self.mesh.elements[element].solutions[self.name] = {}
                    if 'stress' in self.mesh.elements[element].solutions[self.name]:
                        pass
                    else:
                        u = []
                        for node in range(len(self.mesh.elements[element].nodes)):
                            dof = 0
                            for nfs in self.mesh.elements[element].nodes[node].NFS:
                                if nfs == 1:
                                    u.append(self.u[self.mesh.NFMT[self.mesh.elements[element].nodes[node].number]+dof])
                                    dof += 1
                        self.mesh.elements[element].calcStrain(u,strain,stress,self.name)
                        enrichElementFieldResults(self.mesh.elements[element], self.name)

        if strain:
            print('\t...average element strains...')
            for element in self.mesh.elements:
                if self.name in self.mesh.elements[element].solutions:
                    if ('strain' in self.mesh.elements[element].solutions[self.name]):
                        for elm_node in range(len(self.mesh.elements[element].nodes)):
                            node_number = self.mesh.elements[element].nodes[elm_node].number
                            nodal = self.mesh.elements[element].solutions[self.name]['strain']['nodal'][elm_node+1]
                            keys = scalarKeys(nodal)
                            if 'avg_strain' not in self.mesh.nodes[node_number].solutions[self.name]:
                                avg = {k: 0. for k in keys}
                                avg['elm_count'] = 0
                                self.mesh.nodes[node_number].solutions[self.name]['avg_strain'] = avg
                            avg = self.mesh.nodes[node_number].solutions[self.name]['avg_strain']
                            for k in keys:
                                if k not in avg:
                                    avg[k] = 0.
                                avg[k] += nodal[k]
                            avg['elm_count'] += 1
            for node in self.mesh.nodes:
                if 'avg_strain' in self.mesh.nodes[node].solutions[self.name]:
                    avg = self.mesh.nodes[node].solutions[self.name]['avg_strain']
                    count = avg['elm_count']
                    if count != 1:
                        for k in list(avg.keys()):
                            if k != 'elm_count':
                                avg[k] /= count
                    del avg['elm_count']

        if stress:
            print('\t...average element stresses...')
            for element in self.mesh.elements:
                if self.name in self.mesh.elements[element].solutions:
                    if ('stress' in self.mesh.elements[element].solutions[self.name]):
                        for elm_node in range(len(self.mesh.elements[element].nodes)):
                            node_number = self.mesh.elements[element].nodes[elm_node].number
                            nodal = self.mesh.elements[element].solutions[self.name]['stress']['nodal'][elm_node+1]
                            keys = scalarKeys(nodal)
                            if 'avg_stress' not in self.mesh.nodes[node_number].solutions[self.name]:
                                avg = {k: 0. for k in keys}
                                avg['elm_count'] = 0
                                self.mesh.nodes[node_number].solutions[self.name]['avg_stress'] = avg
                            avg = self.mesh.nodes[node_number].solutions[self.name]['avg_stress']
                            for k in keys:
                                if k not in avg:
                                    avg[k] = 0.
                                avg[k] += nodal[k]
                            avg['elm_count'] += 1
            for node in self.mesh.nodes:
                if 'avg_stress' in self.mesh.nodes[node].solutions[self.name]:
                    avg = self.mesh.nodes[node].solutions[self.name]['avg_stress']
                    count = avg['elm_count']
                    if count != 1:
                        for k in list(avg.keys()):
                            if k != 'elm_count':
                                avg[k] /= count
                    del avg['elm_count']


    def writeElementFieldText(self, fobj, field, title):
        '''
    Write ELEMENT STRESSES / STRAINS tables to .res, grouped by
    element family so beam / 2D / 3D columns match the plot fields.
        '''
        if field not in self.results or 'text' not in self.results[field]:
            return

        # Group element IDs by their column schema
        groups = {}  # tuple(keys) -> [element_ids]
        for element in self.elementsets[self.results[field]['text']]:
            elm = self.mesh.elements[element]
            keys = tuple(fieldKeysForElementType(elm.type, field))
            groups.setdefault(keys, []).append(element)

        # Stable order: 3D continuum, 2D continuum, beams, other
        def group_rank(keys):
            k0 = keys[0] if keys else ''
            if 'S_zz' in keys:
                return 0
            if 'S_xx' in keys:
                return 1
            if 'Axial' in keys:
                return 2
            return 3

        for keys in sorted(groups.keys(), key=group_rank):
            elms = sorted(groups[keys])
            n = len(keys)
            # Build dynamic table frame: ELEMENT + n value columns
            col_w = 12
            elm_w = 9
            parts = ['-' * elm_w] + ['-' * col_w for _ in range(n)]
            content_w = elm_w + n * col_w + n  # fields + internal pipes
            top = '  |' + '-' * content_w + '|'
            mid = '  |' + '^'.join(parts) + '|'
            fmt_parts = ['{' + str(i) + ':' + str(elm_w if i == 0 else col_w) + '}'
                         for i in range(n + 1)]
            template = '  |' + '|'.join(fmt_parts) + '|'

            header = [' ELEMENT'] + [
                TEXT_HEADER_LABELS.get(k, k[:col_w].rjust(col_w)) for k in keys
            ]
            header = [header[0][:elm_w].ljust(elm_w)] + [
                h[:col_w].rjust(col_w) for h in header[1:]
            ]

            subtitle = title
            if 'S_zz' in keys:
                subtitle = title + ' (3D continuum)'
            elif 'S_xx' in keys:
                subtitle = title + ' (2D continuum)'
            elif 'Axial' in keys:
                subtitle = title + ' (beam)'

            fobj.write('\n\n\t\t' + subtitle + ':\n')
            fobj.write(top + '\n')
            fobj.write(template.format(*header) + '\n')
            fobj.write(mid + '\n')

            for element in elms:
                elm = self.mesh.elements[element]
                row = ['  %04d' % element]
                if (self.name not in elm.solutions or
                        field not in elm.solutions[self.name]):
                    row.extend(['    N/A     ' for _ in keys])
                else:
                    nodal = elm.solutions[self.name][field]['nodal']
                    extremes = extremeNodalFieldValues(nodal, keys)
                    for k in keys:
                        row.append(' %6.3E' % (extremes[k]))
                # Pad cells to widths
                row[0] = row[0][:elm_w].ljust(elm_w)
                row[1:] = [c[:col_w].rjust(col_w) for c in row[1:]]
                fobj.write(template.format(*row) + '\n')

                # Preserve plot data; delete text-only results
                if (('plot' in self.results[field]) and
                        (element in self.elementsets[self.results[field]['plot']])):
                    pass
                else:
                    if field in elm.solutions.get(self.name, {}):
                        del elm.solutions[self.name][field]

            fobj.write(mid + '\n')


    def writeResults(self,filename):
        '''
    Writes results summary to file in ascii format
    and deletes all results not to be saved in binary 
    format using pickle for plotting in viewer.
    '''
        if os.path.exists(filename+'.res'):
            fobj = open(filename+'.res', 'a')
            fobj.write('\n\n\n    |------^------^------^------^------^------^------|\n')
            fobj.write('\t\t\tSOLUTION: '+self.name+' (Static)\n')
            fobj.write('    |------^------^------^------^------^------^------|\n\n')
            max_disp = 0.0
            max_disp_node = 0
            for node in self.mesh.nodes:
                if self.name in self.mesh.nodes[node].solutions:
                    if 'displacement' in self.mesh.nodes[node].solutions[self.name]:
                        if self.mesh.nodes[node].solutions[self.name]['displacement'][6] > max_disp:
                            max_disp = self.mesh.nodes[node].solutions[self.name]['displacement'][6]
                            max_disp_node = self.mesh.nodes[node].number
            fobj.write('\n\n\t\t\t MAXIMUM DISPLACEMENT (node '+str(max_disp_node)+'):\n\t\t\t\t%6.3E\n\n' % (max_disp))
            max_stress = 0.0
            max_stress_elm = 0
            if 'stress' in self.results:
                for element in self.mesh.elements:
                    if self.name in self.mesh.elements[element].solutions:
                        if ('stress' in self.mesh.elements[element].solutions[self.name]):
                            for node in range(len(self.mesh.elements[element].solutions[self.name]['stress']['nodal'])):
                                if self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['VonMises'] > max_stress:
                                    max_stress = self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['VonMises']
                                    max_stress_elm = self.mesh.elements[element].number
                fobj.write('\t\t MAXIMUM VONMISES STRESS (element '+str(max_stress_elm)+'):\n\t\t\t\t%6.3E\n\n' % (max_stress))

            line11 = '  |-------------------------------------------------------------|'
            line12 = '  |---------^------------^------------^------------^------------|'
            line21 = '  |---------------------------------------------------------------------------------------------------|'
            line22 = '  |--------^------------^------------^------------^------------^------------^------------^------------|'
            line31 = '  |--------------------------------------------------------------------------------------|'
            line32 = '  |--------^------------^------------^------------^------------^------------^------------|'
            line41 = '  |-------------------------------------------------------------------------------------------------------------------------------------------------------|'
            line42 = '  |--------^------------^------------^------------^------------^------------^------------^------------^------------^------------^------------^------------|'
            template1 = '  |{0:9}|{1:12}|{2:12}|{3:12}|{4:12}|'
            template2 = '  |{0:8}|{1:12}|{2:12}|{3:12}|{4:12}|{5:12}|{6:12}|{7:12}|'
            template3 = '  |{0:8}|{1:12}|{2:12}|{3:12}|{4:12}|{5:12}|{6:12}|'
            template4 = '  |{0:8}|{1:12}|{2:12}|{3:12}|{4:12}|{5:12}|{6:12}|{7:12}|{8:12}|{9:12}|{10:12}|{11:12}|'

            header = ('  NODE', '     X', '     Y', '     Z', '     RX', '     RY', '     RZ')
            fobj.write('\n\n\t\tREACTION FORCES:\n')
            fobj.write(line31+'\n')
            fobj.write(template3.format(*header)+'\n')
            fobj.write(line32+'\n')
            xyz_sum = [0., 0., 0., 0., 0., 0.]
            sumForce = ['  SUM ']
            count = 1
            for node in sorted(self.reactionForces):
                nodeRes  = ['  %04d' % node]
                for xyz in range(6):
                    nodeRes.append(' %6.3E' % (self.reactionForces[node][xyz]))
                    xyz_sum[xyz] += self.reactionForces[node][xyz]
                if count < 8:
                    fobj.write(template3.format(*nodeRes)+'\n')
                    count += 1
                elif count == 8:
                    fobj.write('  |   ...  |    ....    |    ....    |    ....    |    ....    |    ....    |    ....    |\n')
                    count += 1
                else:
                    pass
            fobj.write(line32+'\n')
            for xyz in range(6):
                sumForce.append(' %6.3E' % (xyz_sum[xyz]))
            fobj.write(template3.format(*sumForce)+'\n')
            fobj.write(line32+'\n')
            

            for res in self.results:
                if res == 'displacement' and ('text' in self.results['displacement']):
                    header = ('  NODE', '  MAGN', '     X', '     Y', '     Z', '     RX', '     RY', '     RZ')
                    fobj.write('\n\n\t\tNODE DISPLACEMENTS:\n')
                    fobj.write(line21+'\n')
                    fobj.write(template2.format(*header)+'\n')
                    fobj.write(line22+'\n')
                    for node in self.nodesets[self.results[res]['text']]:
                        nodeRes = ['  %04d' % (node)]
                        nodeRes.append(' %6.3E' % (self.mesh.nodes[node].solutions[self.name]['displacement'][6]))
                        for xyz in range(6):
                            nodeRes.append(' %6.3E' % (self.mesh.nodes[node].solutions[self.name]['displacement'][xyz]))
                        fobj.write(template2.format(*nodeRes)+'\n')
                    fobj.write(line22+'\n')

                elif res == 'nodeforce' and ('text' in self.results['nodeforce']):
                    header = ('  NODE', '  MAGN', '     X', '     Y', '     Z', '     RX', '     RY', '     RZ')
                    fobj.write('\n\n\t\tNODE FORCES:\n')
                    fobj.write(line21+'\n')
                    fobj.write(template2.format(*header)+'\n')
                    fobj.write(line22+'\n')
                    for node in self.nodesets[self.results[res]['text']]:
                        nodeRes = ['  %04d' % (node)]
                        nodeRes.append(' %6.3E' % (self.mesh.nodes[node].solutions[self.name]['nodeforce'][6]))
                        for xyz in range(6):
                            nodeRes.append(' %6.3E' % (self.mesh.nodes[node].solutions[self.name]['nodeforce'][xyz]))
                        fobj.write(template2.format(*nodeRes)+'\n')
                        if ('plot' in self.results['nodeforce']) and \
                            (node in self.nodesets[self.results[res]['plot']]):
                            pass
                        else:
                            del self.mesh.nodes[node].solutions[self.name]['nodeforce']
                    fobj.write(line22+'\n')

                elif res == 'elementforce' and ('text' in self.results['elementforce']):
                    header = (' ELEMENT', '   FX   ', '   FY1', '   FZ1', '   MX1', '    MY1', '    MZ1', '    FY2', '   FZ2', '   MX2', '    MY2', '    MZ2')
                    fobj.write('\n\n\t\tELEMENT FORCES:\n')
                    fobj.write(line41+'\n')
                    fobj.write(template4.format(*header)+'\n')
                    fobj.write(line42+'\n')
                    for element in self.elementsets[self.results[res]['text']]:
                        if self.mesh.elements[element].type in ['ROD2N2D', 'ROD2N', 'BEAM2N2D', 'BEAM2N']:
                            elmRes = ['  %04d' % (element)]
                            for i in range(11):
                                elmRes.append(' %6.3E' % (self.mesh.elements[element].solutions[self.name]['elementforce'][i]))
                            fobj.write(template4.format(*elmRes)+'\n')
                        else:
                            elmRes = ['  %04d' % (element)]
                            for i in range(11):
                                elmRes.append('    N/A     ')
                            fobj.write(template4.format(*elmRes)+'\n')
                        if ('plot' in self.results['elementforce']) and \
                            (element in self.elementsets[self.results[res]['plot']]):
                            pass
                        else:
                            # Keep forces if stress/strain solids need them for plotting
                            keep = False
                            for fld in ('stress', 'strain'):
                                if fld in self.results and 'plot' in self.results[fld]:
                                    if element in self.elementsets[self.results[fld]['plot']]:
                                        keep = True
                                        break
                            if (not keep) and 'elementforce' in self.mesh.elements[element].solutions[self.name]:
                                del self.mesh.elements[element].solutions[self.name]['elementforce']
                                if 'beam_section_props' in self.mesh.elements[element].solutions[self.name]:
                                    del self.mesh.elements[element].solutions[self.name]['beam_section_props']
                    fobj.write(line41+'\n')

                elif res == 'strain' and ('text' in self.results['strain']):
                    self.writeElementFieldText(fobj, 'strain', 'ELEMENT STRAINS')

                elif res == 'stress' and ('text' in self.results['stress']):
                    self.writeElementFieldText(fobj, 'stress', 'ELEMENT STRESSES')

                else:
                    pass

            fobj.write('\n\n\n')
            fobj.close()

        else:
            print('ERROR: problem writing to solution file '+filename+'.res')





class StaticPlastic(Solution):
    '''
Non-linear Static solver with material
plasticity.
'''
    def __init__(self,name,mesh):
        self.type = 'StaticPlastic'
        super(StaticPlastic,self).__init__(name,mesh)





class Eigenmodes(Solution):
    '''
Eigenmodes solver. Solves for eigenfrequencies
given the modified stiffness matrix, K_11, and the
modified mass matrix, M_11.
'''
    def __init__(self,name,mesh):
        self.type = 'Eigenmodes'
        super(Eigenmodes,self).__init__(name,mesh)
        self.is3D = True
        for element in mesh.elements:
            if mesh.elements[element].type in ['ROD2N2D', 'BEAM2N2D', 'TRI3N',
                                'TRI6N', 'QUAD4N', 'QUAD8N']:
                self.is3D = False
                break


    def calcCenterOfMass(self):
        '''
    Calculate the center of mass for the
    mesh used in this solution.
    '''
        self.mesh.centerOfMass = np.array([[0.],[0.],[0.]])
        for element in self.mesh.elements:
            for node in range(len(self.mesh.elements[element].nodes)):
                self.mesh.centerOfMass += self.mesh.elements[element].M[0][0]*np.array(self.mesh.elements[element].nodes[node].coord)
        self.mesh.centerOfMass = self.mesh.centerOfMass*(1.0/self.mesh.totalMass[0])


    def calcInertiaTensor(self):
        '''
    Calculate the inertia tensor for the
    mesh used in this solution. Both about
    the origin and about the center of mass.
    '''
        Ixx = 0.
        Iyy = 0.
        Izz = 0.
        Ixy = 0.
        Ixz = 0.
        Iyz = 0.
        for element in self.mesh.elements:
            for node in range(len(self.mesh.elements[element].nodes)):
                Ixx += self.mesh.elements[element].M[0][0]*(self.mesh.elements[element].nodes[node].coord[1][0]**2 + \
                                                            self.mesh.elements[element].nodes[node].coord[2][0]**2)
                Iyy += self.mesh.elements[element].M[0][0]*(self.mesh.elements[element].nodes[node].coord[0][0]**2 + \
                                                            self.mesh.elements[element].nodes[node].coord[2][0]**2)
                Izz += self.mesh.elements[element].M[0][0]*(self.mesh.elements[element].nodes[node].coord[0][0]**2 + \
                                                            self.mesh.elements[element].nodes[node].coord[1][0]**2)
                Ixy += self.mesh.elements[element].M[0][0]*(self.mesh.elements[element].nodes[node].coord[0][0]*self.mesh.elements[element].nodes[node].coord[1][0])
                Ixz += self.mesh.elements[element].M[0][0]*(self.mesh.elements[element].nodes[node].coord[0][0]*self.mesh.elements[element].nodes[node].coord[2][0])
                Iyz += self.mesh.elements[element].M[0][0]*(self.mesh.elements[element].nodes[node].coord[1][0]*self.mesh.elements[element].nodes[node].coord[2][0])
        self.mesh.inertiaOrigin = np.array([[ Ixx,-Ixy,-Ixz],
                                            [-Ixy, Iyy,-Iyz],
                                            [-Ixz,-Iyz, Izz]])
        Ixx = 0.
        Iyy = 0.
        Izz = 0.
        Ixy = 0.
        Ixz = 0.
        Iyz = 0.
        for element in self.mesh.elements:
            for node in range(len(self.mesh.elements[element].nodes)):
                Ixx += self.mesh.elements[element].M[0][0]*((self.mesh.elements[element].nodes[node].coord[1][0]-self.mesh.centerOfMass[1][0])**2 + \
                                                            (self.mesh.elements[element].nodes[node].coord[2][0]-self.mesh.centerOfMass[2][0])**2)
                Iyy += self.mesh.elements[element].M[0][0]*((self.mesh.elements[element].nodes[node].coord[0][0]-self.mesh.centerOfMass[0][0])**2 + \
                                                            (self.mesh.elements[element].nodes[node].coord[2][0]-self.mesh.centerOfMass[2][0])**2)
                Izz += self.mesh.elements[element].M[0][0]*((self.mesh.elements[element].nodes[node].coord[0][0]-self.mesh.centerOfMass[0][0])**2 + \
                                                            (self.mesh.elements[element].nodes[node].coord[1][0]-self.mesh.centerOfMass[1][0])**2)
                Ixy += self.mesh.elements[element].M[0][0]*((self.mesh.elements[element].nodes[node].coord[0][0]-self.mesh.centerOfMass[0][0])\
                                                           *(self.mesh.elements[element].nodes[node].coord[1][0]-self.mesh.centerOfMass[1][0]))
                Ixz += self.mesh.elements[element].M[0][0]*((self.mesh.elements[element].nodes[node].coord[0][0]-self.mesh.centerOfMass[0][0])\
                                                           *(self.mesh.elements[element].nodes[node].coord[2][0]-self.mesh.centerOfMass[2][0]))
                Iyz += self.mesh.elements[element].M[0][0]*((self.mesh.elements[element].nodes[node].coord[1][0]-self.mesh.centerOfMass[1][0])\
                                                           *(self.mesh.elements[element].nodes[node].coord[2][0]-self.mesh.centerOfMass[2][0]))
        self.mesh.inertiaCenterOfMass = np.array([[ Ixx,-Ixy,-Ixz],
                                                  [-Ixy, Iyy,-Iyz],
                                                  [-Ixz,-Iyz, Izz]])


    def calcEigenvalues(self):
        '''
    Calculate selected number of eigenvalues
    using the scipy sparsity matrix solver.
    
        ([K] - w2[M])[D] = [0]

    self.K_11				- Stiffness matrix of model
                              modified to exclude DOFs
                              listed in self.fixedDOFs.
    self.M_11				- Mass matrix of model
                              modified to exclude DOFs
                              listed in self.fixedDOFs.
    self.X					- Mass normalized eigenvectors
                              modified to exclude DOFs
                              listed in self.fixedDOFs.
    self.fixedDOFs			- List of fixed DOFs.
    self.mesh.nDOFs			- Total number of DOFs.
    self.eigenvalues		- List of caluclated
                              eigenvalues.
    self.eigenfrequencies	- self.eigenvalues converted
                              to frequencies.
                                eigf = sqrt(eigv)/2pi
    self.eigenvectors		- Eigenvectors used to
                              build displaylists in
                              viewer showing the
                              eigenmodes in the model
                              corresponding to their
                              eigenfrequencies.
    '''
        try:
            from pardisolu import solve_generalized_eigenpairs
            self.eigenvalues, self.eigenvectors, backend = solve_generalized_eigenpairs(
                self.K_11, self.M_11, self.results['modeshapes'],
                indefinite=bool(getattr(self, 'MPCs', None)))
            print('\tEigen solver: %s' % backend)
        except sp.linalg.ArpackNoConvergence as ee:
            eigs = ee.eigenvalues
            svecs = ee.eigenvectors
            output('only %d eigenvalues converged!' % len(eigs))

        self.eigenfrequencies = []
        for i in range(len(self.eigenvalues)):
            if self.eigenvalues[i] <= 0.:
                print('\tfound negative eigenvalues!!!')
                self.eigenfrequencies.append(sqrt(abs(self.eigenvalues[i])/(2.0*3.14159)))
            else:
                self.eigenfrequencies.append(sqrt(self.eigenvalues[i])/(2.0*3.14159))

        self.X = self.eigenvectors.copy()
        deps = getattr(self, 'dependentDOFs', None) or {}
        if deps:
            nmodes = self.X.shape[1]
            full = np.zeros((self.mesh.nDOFs, nmodes))
            free = [dof for dof in self.index11[:self.n_free] if dof < self.mesh.nDOFs]
            full[free, :] = self.X
            for slave, master in deps.items():
                if slave < self.mesh.nDOFs and master < self.mesh.nDOFs:
                    full[slave, :] = full[master, :]
            self.eigenvectors = full
        else:
            for DOF in range(self.mesh.nDOFs):
                if DOF not in self.fixedDOFs:
                    pass
                else:
                    self.eigenvectors = np.insert(self.eigenvectors,DOF,0.,axis=0)

        # One static solution per fixed DOF. Only an Acceleration load
        # (enforced support motion) needs it. A Gravity load does not.
        if getattr(self, 'needBaseMotion', True):
            print('\tBase-motion transforms: %d fixed DOFs...' % len(self.fixedDOFs))
            computeBaseMotionTransforms(self)
        else:
            self.T1 = None
            self.T2 = None
            self.m_w2 = None
            print('\tSkipping base-motion transforms (%d fixed DOFs).' % len(self.fixedDOFs))
            print('\tNo Acceleration load uses them. A Gravity load on the fixed base does not need this step.')


    def writeModFile(self, basename):
        '''Write Eigenmodes handoff package <basename>.mod for ModalDynamic.'''
        self._source_sol_name = basename
        return write_mod_file(self, basename)


    def calcModalEffectiveMass(self):
        '''
    Calculate the modal effective mass for
    every eigenmode in all six directions
    (X, Y, Z, ROTX, ROTY, ROTZ) using the 
    normalized eigenvectors.
    '''
        nModes = self.results['modeshapes']
        nDOFs = self.mesh.nDOFs+len(self.MPCs)
        NFMT = self.mesh.NFMT
        NFAT = self.mesh.NFAT

        self.massOfFixedDOFs = np.zeros(3)
        self.centerOfFixedDOFs = np.zeros(3)
        x_count = 0
        y_count = 0
        z_count = 0
        for DOF in self.fixedDOFs:
            Nodes = sorted(NFMT.keys())
            previous_node = Nodes[0]
            for node in Nodes:
                if previous_node == node:
                    pass
                elif NFMT[previous_node] <= DOF < NFMT[node]:
                    dof_count = 0
                    for dof in range(6):
                        if NFAT[previous_node][dof] == 1:
                            if NFMT[previous_node]+dof_count == DOF:
                                if dof_count == 0:
                                    self.centerOfFixedDOFs[0] += self.mesh.nodes[previous_node].coord[0][0]
                                    self.massOfFixedDOFs[0] += self.mesh.M[DOF]
                                    x_count += 1
                                elif dof_count == 1:
                                    self.centerOfFixedDOFs[1] += self.mesh.nodes[previous_node].coord[1][0]
                                    self.massOfFixedDOFs[1] += self.mesh.M[DOF]
                                    y_count += 1
                                elif dof_count == 2:
                                    self.centerOfFixedDOFs[2] += self.mesh.nodes[previous_node].coord[2][0]
                                    self.massOfFixedDOFs[2] += self.mesh.M[DOF]
                                    z_count += 1
                                else:
                                    pass
                            dof_count += 1
                elif node == Nodes[-1] and DOF > NFMT[node]:
                    dof_count = 0
                    for dof in range(6):
                        if NFAT[node][dof] == 1:
                            if NFMT[node]+dof_count == DOF:
                                if dof_count == 0:
                                    self.centerOfFixedDOFs[0] += self.mesh.nodes[node].coord[0][0]
                                    self.massOfFixedDOFs[0] += self.mesh.M[DOF]
                                    x_count += 1
                                elif dof_count == 1:
                                    self.centerOfFixedDOFs[1] += self.mesh.nodes[node].coord[1][0]
                                    self.massOfFixedDOFs[1] += self.mesh.M[DOF]
                                    y_count += 1
                                elif dof_count == 2:
                                    self.centerOfFixedDOFs[2] += self.mesh.nodes[node].coord[2][0]
                                    self.massOfFixedDOFs[2] += self.mesh.M[DOF]
                                    z_count += 1
                                else:
                                    pass
                            dof_count += 1
                else:
                    pass
                previous_node = node

        if x_count != 0:
            self.centerOfFixedDOFs[0] /= x_count
        if y_count != 0:
            self.centerOfFixedDOFs[1] /= y_count
        if z_count != 0:
            self.centerOfFixedDOFs[2] /= z_count
        x_c0 = self.centerOfFixedDOFs[0]
        y_c0 = self.centerOfFixedDOFs[1]
        z_c0 = self.centerOfFixedDOFs[2]

        # Define e, the 6x1 matrix with a single non-zero element
        e = [np.array([[1.], [0.], [0.], [0.], [0.], [0.]]),
             np.array([[0.], [1.], [0.], [0.], [0.], [0.]]),
             np.array([[0.], [0.], [1.], [0.], [0.], [0.]]),
             np.array([[0.], [0.], [0.], [1.], [0.], [0.]]),
             np.array([[0.], [0.], [0.], [0.], [1.], [0.]]),
             np.array([[0.], [0.], [0.], [0.], [0.], [1.]])]

        # Calculate the base excitation vectors
        excitation_vectors = np.zeros((nDOFs,6))
        for node in self.mesh.nodes:
            dx = self.mesh.nodes[node].coord[0][0] - x_c0
            dy = self.mesh.nodes[node].coord[1][0] - y_c0
            dz = self.mesh.nodes[node].coord[2][0] - z_c0
            v = np.array([[1., 0., 0., 0., dz, -dy],
                          [0., 1., 0., -dz, 0., dx],
                          [0., 0., 1., dy, -dx, 0.],
                          [0., 0., 0., 1., 0., 0.],
                          [0., 0., 0., 0., 1., 0.],
                          [0., 0., 0., 0., 0., 1.]])
            n_dof = 0
            for dof in range(6):
                if NFAT[node][dof] == 1:
                    DOF = NFMT[node] + n_dof
                    n_dof += 1
                    if dof == 0:
                        T = v.dot(e[0])
                        for i in range(6):
                            excitation_vectors[DOF][i] += T[i][0]
                    elif dof == 1:
                        T = v.dot(e[1])
                        for i in range(6):
                            excitation_vectors[DOF][i] += T[i][0]
                    elif dof == 2:
                        T = v.dot(e[2])
                        for i in range(6):
                            excitation_vectors[DOF][i] += T[i][0]
                    elif dof == 3:
                        T = v.dot(e[3])
                        excitation_vectors[DOF][dof] += T[dof][0]
#						for i in range(6):
#							excitation_vectors[DOF][i] += T[i][0]
                    elif dof == 4:
                        T = v.dot(e[4])
                        excitation_vectors[DOF][dof] += T[dof][0]
#						for i in range(6):
#							excitation_vectors[DOF][i] += T[i][0]
                    elif dof == 5:
                        T = v.dot(e[5])
                        excitation_vectors[DOF][dof] += T[dof][0]
#						for i in range(6):
#							excitation_vectors[DOF][i] += T[i][0]
                    else:
                        pass
                else:
                    pass
        # nDOFs already includes MPC lagrange DOFs. index11 lists free DOFs
        # first, then fixed; keep only the free partition to match M_11 / X.
        for slave, master in getattr(self, 'dependentDOFs', {}).items():
            if slave < len(excitation_vectors) and master < len(excitation_vectors):
                excitation_vectors[master] += excitation_vectors[slave]
        excitation_vectors = excitation_vectors[self.index11]
        n_free = getattr(self, 'n_free', nDOFs-len(self.fixedDOFs))
        excitation_vectors = excitation_vectors[:n_free]
        
        # Calculate the modal effective masses
        self.modalMass = {}
        for mode in range(nModes):
            self.modalMass[mode+1] = [0., 0., 0., 0., 0., 0.]
            for dof in range(6):
                self.modalMass[mode+1][dof] = (self.X[:,mode] @ self.M_11 @ excitation_vectors[:,dof])**2


    def _elementVolume(self, element):
        '''Estimate element volume (or equivalent for shells/beams) for SED.'''
        et = element.type
        if et in ('MASS1N', 'MASS1N2D'):
            return 0.0
        if et in ('SHELL3N', 'SHELL4N', 'SHELL6N', 'SHELL8N',
                  'TRI3N', 'TRI6N', 'QUAD4N', 'QUAD8N'):
            area = None
            if et == 'SHELL3N' and hasattr(element, 'membraneB'):
                area = abs(element.membraneB()[0])
            elif hasattr(element, 'elementArea'):
                area = abs(element.elementArea())
            if area is not None and hasattr(element.section, 'thickness'):
                return area * float(element.section.thickness)
        if et in ('ROD2N', 'ROD2N2D', 'BEAM2N', 'BEAM2N2D'):
            if hasattr(element, 'length') and hasattr(element.section, 'area'):
                return abs(float(element.section.area) * float(element.length))
        # Solids / general: reconstruct from lumped translational mass
        if hasattr(element, 'M') and element.M is not None:
            dens = float(element.section.material.density)
            if dens > 0.0:
                return float(element.M[0][0]) * len(element.nodes) / dens
        return 1.0


    def calcStrainEnergyDensity(self):
        '''
    Element strain energy density for each eigenmode using the
    mass-normalized eigenvectors:

        U_e = 1/2 * φ_e^T * K_e * φ_e
        SED_e = U_e / V_e

    Stored as self.energydensity[mode] = {'element': {...}, 'nodal': {...}}.
    '''
        if 'energydensity' not in self.results:
            return
        if not hasattr(self, 'eigenvectors'):
            return

        nModes = int(self.results['modeshapes'])
        self.energydensity = {}

        for mode in range(nModes):
            phi = self.eigenvectors[:, mode]
            elem_sed = {}
            for eid, el in self.mesh.elements.items():
                if el.type in ('MASS1N', 'MASS1N2D'):
                    continue
                if not hasattr(el, 'K') or el.K is None:
                    continue
                if not hasattr(el, 'EFT') or len(el.EFT) == 0:
                    continue
                try:
                    ue = np.array([phi[d] for d in el.EFT], dtype=float)
                    Ue = 0.5 * float(ue.dot(el.K).dot(ue))
                except Exception:
                    continue
                V = self._elementVolume(el)
                elem_sed[eid] = (Ue / V) if V > 1.0e-30 else 0.0

            nodal_sum = {}
            nodal_cnt = {}
            for eid, sed in elem_sed.items():
                for node in self.mesh.elements[eid].nodes:
                    n = node.number
                    nodal_sum[n] = nodal_sum.get(n, 0.0) + sed
                    nodal_cnt[n] = nodal_cnt.get(n, 0) + 1
            nodal_sed = {n: nodal_sum[n] / nodal_cnt[n] for n in nodal_sum}
            self.energydensity[mode] = {'element': elem_sed, 'nodal': nodal_sed}


    def writeResults(self,filename):
        '''
    Writes results summary to *.res-file with
    eigenfrequencies, mass, center of mass,
    inertia tensor and modal effective mass.
    '''
        if os.path.exists(filename+'.res'):
            fobj = open(filename+'.res', 'a')
            fobj.write('\n\n\n    |------^------^------^------^------^------^------|\n')
            fobj.write('\t\t\tSOLUTION: '+self.name+' ('+self.type+')\n')
            fobj.write('    |------^------^------^------^------^------^------|\n\n')
            fobj.write('\n\t\t\t TOTAL MASS:\n\t\t\t %6.3E\n' % (self.mesh.totalMass[0]))
            self.calcCenterOfMass()
            fobj.write('\n\t\t   CENTER OF MASS:\n\t\t [ %.2f, %.2f, %.2f ]\n' % (self.mesh.centerOfMass[0][0], \
                                                                                  self.mesh.centerOfMass[1][0], \
                                                                                  self.mesh.centerOfMass[2][0]))
            self.calcInertiaTensor()
            fobj.write('\n\t\t   INERTIA TENSOR (ABOUT ORIGIN):' % (self.mesh.totalMass[0]))
            fobj.write('\n\t\t [ %.4E, %.4E, %.4E ]' % (self.mesh.inertiaOrigin[0][0], \
                                                          self.mesh.inertiaOrigin[0][1], \
                                                          self.mesh.inertiaOrigin[0][2]))
            fobj.write('\n\t\t [ %.4E, %.4E, %.4E ]' % (self.mesh.inertiaOrigin[1][0], \
                                                          self.mesh.inertiaOrigin[1][1], \
                                                          self.mesh.inertiaOrigin[1][2]))
            fobj.write('\n\t\t [ %.4E, %.4E, %.4E ]' % (self.mesh.inertiaOrigin[2][0], \
                                                          self.mesh.inertiaOrigin[2][1], \
                                                          self.mesh.inertiaOrigin[2][2]))
            fobj.write('\n\n\t\t   INERTIA TENSOR (ABOUT CENTER OF MASS):' % (self.mesh.totalMass[0]))
            fobj.write('\n\t\t [ %.4E, %.4E, %.4E ]' % (self.mesh.inertiaCenterOfMass[0][0], \
                                                          self.mesh.inertiaCenterOfMass[0][1], \
                                                          self.mesh.inertiaCenterOfMass[0][2]))
            fobj.write('\n\t\t [ %.4E, %.4E, %.4E ]' % (self.mesh.inertiaCenterOfMass[1][0], \
                                                          self.mesh.inertiaCenterOfMass[1][1], \
                                                          self.mesh.inertiaCenterOfMass[1][2]))
            fobj.write('\n\t\t [ %.4E, %.4E, %.4E ]' % (self.mesh.inertiaCenterOfMass[2][0], \
                                                          self.mesh.inertiaCenterOfMass[2][1], \
                                                          self.mesh.inertiaCenterOfMass[2][2]))
            self.calcModalEffectiveMass()
            line11 = '  |-----------------------------------------------------------------------------------------------------|'
            line12 = '  |------^----------------^------------^------------^------------^------------^------------^------------|'
            line13 = '  |-----------------------^------------^------------^------------^------------^------------^------------|'
            template1 = '  |{0:6}|{1:16}|{2:12}|{3:12}|{4:12}|{5:12}|{6:12}|{7:12}|'
            template2 = '  |{0:23}|{1:12}|{2:12}|{3:12}|{4:12}|{5:12}|{6:12}|'
            for i in self.results:
                if i == 'modeshapes':
                    header = (' MODE ', ' EIGENFREQUENCY ', '  M_EFF_X', '  M_EFF_Y', '  M_EFF_Z', '  M_EFF_RX', '  M_EFF_RY', '  M_EFF_RZ')
                    fobj.write('\n\n\n\t\tEIGENMODES / EIGENFREQUENCY / MODAL EFFECTIVE MASS\n')
                    fobj.write(line11+'\n')
                    fobj.write(template1.format(*header)+'\n')
                    fobj.write(line12+'\n')
                    m_effX_total = 0.
                    m_effY_total = 0.
                    m_effZ_total = 0.
                    m_effRX_total = 0.
                    m_effRY_total = 0.
                    m_effRZ_total = 0.
                    for j in range(self.results[i]):
                        nodeRes = ['  %03d' % (j+1)]
                        nodeRes.append('    %.4E' % (self.eigenfrequencies[j]))
                        nodeRes.append(' %.4E' % (self.modalMass[j+1][0]))
                        m_effX_total += self.modalMass[j+1][0]
                        nodeRes.append(' %.4E' % (self.modalMass[j+1][1]))
                        m_effY_total += self.modalMass[j+1][1]
                        nodeRes.append(' %.4E' % (self.modalMass[j+1][2]))
                        m_effZ_total += self.modalMass[j+1][2]
                        nodeRes.append(' %.4E' % (self.modalMass[j+1][3]))
                        m_effRX_total += self.modalMass[j+1][3]
                        nodeRes.append(' %.4E' % (self.modalMass[j+1][4]))
                        m_effRY_total += self.modalMass[j+1][4]
                        nodeRes.append(' %.4E' % (self.modalMass[j+1][5]))
                        m_effRZ_total += self.modalMass[j+1][5]
                        fobj.write(template1.format(*nodeRes)+'\n')
                    fobj.write(line12+'\n')
                    nodeRes = ['  SUM MODAL EFF. MASS']
                    nodeRes.append(' %.4E' % (m_effX_total))
                    nodeRes.append(' %.4E' % (m_effY_total))
                    nodeRes.append(' %.4E' % (m_effZ_total))
                    nodeRes.append(' %.4E' % (m_effRX_total))
                    nodeRes.append(' %.4E' % (m_effRY_total))
                    nodeRes.append(' %.4E' % (m_effRZ_total))
                    fobj.write(template2.format(*nodeRes)+'\n')
                    nodeRes = [' (% OF NON-FIXED MASS)']
                    nodeRes.append(' %.2f' % (100*m_effX_total/(self.mesh.totalMass[0] - self.massOfFixedDOFs[0])))
                    nodeRes.append(' %.2f' % (100*m_effY_total/(self.mesh.totalMass[0] - self.massOfFixedDOFs[1])))
                    nodeRes.append(' %.2f' % (100*m_effZ_total/(self.mesh.totalMass[0] - self.massOfFixedDOFs[2])))
                    nodeRes.append('  ...')
                    nodeRes.append('  ...')
                    nodeRes.append('  ...')
                    fobj.write(template2.format(*nodeRes)+'\n')
                    fobj.write(line13+'\n')
                else:
                    pass

            fobj.write('\n\n\n')
            fobj.close()

        else:
            print('WARNING: problem writing to solution file...')





class ModalDynamic(HistoryResultMixin, Eigenmodes):
    '''
Modal dynamics solver. Calculates eigenvalues
and eigenvectors for use in a transient dynamic
analysis. Takes dynamic forces with fixed nodes
boundary condition, or applies acceleration to
fixed nodes boundary condition.

Results can be requested for displacement (comes
as relative displacement if accelerated base),
velocity, acceleration, stress and strain.
'''
    def __init__(self,name,mesh):
        super(ModalDynamic,self).__init__(name,mesh)
        self.type = 'ModalDynamic'
        self.hasBaseMotion = False
        self.initial_conditions = []
        self.modesFromModFile = False


    def calcEigenvalues(self):
        '''
    ModalDynamic no longer solves the eigenproblem. Modes must come from
    a prior Eigenmodes solution in the same *.sol (in-memory / *.mod) or
    via EIGENSOL + sibling *.mod.
    '''
        raise RuntimeError(
            'ModalDynamic does not compute eigenmodes. '
            'Run an Eigenmodes solution in the same *.sol first, '
            'or set EIGENSOL to an Eigenmodes *.sol that produced a *.mod file.')


    def applyModesPackage(self, pkg, n_modes=None):
        '''Attach modes from an in-memory or loaded *.mod package.'''
        if n_modes is None and 'modeshapes' in self.results:
            n_modes = self.results['modeshapes']
        return applyModPackage(self, pkg, n_modes=n_modes)


    def buildInitialState(self, n_free):
        '''
    Build free-DOF initial displacement/velocity vectors from INITIAL
    keywords (nodeset + ux,uy,uz[,rx,ry,rz]). Unspecified DOFs remain zero.
    '''
        init_disp = np.zeros((n_free, 1))
        init_velc = np.zeros((n_free, 1))
        if not self.initial_conditions:
            return init_disp, init_velc

        # Map global DOF -> row in free-DOF vector (index11[:n_free])
        free_dofs = self.index11[:n_free]
        free_row = {dof: i for i, dof in enumerate(free_dofs)}

        for ic in self.initial_conditions:
            nodeset_id = ic['nodeset']
            if nodeset_id not in self.nodesets:
                print('\n\tERROR:\n\tINITIAL %s references undefined nodeset %s' %
                      (ic['type'], nodeset_id))
                continue
            values = ic['values']
            # values[0..5] -> X,Y,Z,RX,RY,RZ (missing trailing components = 0)
            comps = list(values) + [0.] * (6 - len(values))
            target = init_disp if ic['type'] == 'Displacement' else init_velc
            for node in self.nodesets[nodeset_id]:
                if node not in self.mesh.nodes:
                    continue
                k = 0
                for nfs in range(6):
                    if self.mesh.nodes[node].NFS[nfs] == 1:
                        gdof = self.mesh.NFMT[node] + k
                        if gdof in free_row:
                            target[free_row[gdof], 0] = comps[nfs]
                        k += 1
        return init_disp, init_velc


    def assembleLoadVector(self):
        '''
    Assemble the load vector from loads defined in
    the input file.
    
    self.F		- Load vector assembled from input
                  directly from *.sol-file.
    self.t		- The time steps for the load as
                  listed in *.tab-file.
    self.n		- Number of time steps.
    self.dt 	- Size of one time step.
    self.time	- Total time of self.t.
    self.forces - Loads as a function of time (self.t).
    self.accel  - Base acceleration as a function
                  of time (self.t).
    '''
        self.F = np.zeros((self.mesh.nDOFs+len(self.MPCs),1))
        for j in self.loads:
            if self.loads[j].type in ['Acceleration', 'ForceDynamic']:
                self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT,self.mesh.nodes)
            else:
                print('\n\tUNKNOWN LOAD TYPE FOR MODAL DYNAMCS:', self.loads[j].type)
            for k in range(self.mesh.nDOFs):
                self.F[k] += self.loads[j].F[k]

            if self.loads[j].table.time[0] == 0.:
                time = self.loads[j].table.time[-1]
                n = len(self.loads[j].table.time)
                dt = time/n
                if self.hasBaseMotion:
                    self.accel = self.loads[j].table.accel
                else:
                    self.force = self.loads[j].table.force
                if hasattr(self,'time'):
                    print('\n\tERROR!!!')
                    print('\tCan only use one force/acceleration table in one analysis.')
                    self.loadError = True
                else:
                    self.t = self.loads[j].table.time
                    self.time = time
                    self.n = n
                    self.dt = dt
            else:
                print('\n\tERROR!!!')
                print('\n\tAcceleration/Force input table must start at time t = 0.')


    def newmarkCoefficients(self,dt):
        '''
    Calculates the Newmark coefficients used
    for iteration when calculating the displacements.
    '''
        alpha=0.25
        beta=0.5

        a0=1/(alpha*(dt**2))
        a1=beta/(alpha*dt)
        a2=1/(alpha*dt)
        a3=(1/(2*alpha))-1
        a4=(beta/alpha)-1
        a5=(dt/2)*((beta/alpha)-2)
        a6=dt*(1-beta)
        a7=beta*dt

        return [a0,a1,a2,a3,a4,a5,a6,a7]


    def calcDisplacements(self):
        '''
    Calculates displacements of only selected
    nodes specified in *.sol-file, using modal
    dynamics.

    self.K_11		- Stiffness matrix of model
                      modified to exclude DOFs
                      listed in self.fixedDOFs.
    self.M_11		- Mass matrix of model
                      modified to exclude DOFs
                      listed in self.fixedDOFs.
    self.fixedDOFs	- List of fixed DOFs.
    self.mesh.nDOFs	- Total number of DOFs.
    self.F			- Load vector
    F_1				- Load vector of known external
                      forces applied.
    self.nModes 	- Number of eigenmodes
    self.X		 	- Eigenvectors excluding DOFs
                      listed in self.fixedDOFs.

    init_disp		- Initial displacements (set to zero)
    init_velc		- Initial velocities (also set to zero)
    q0				- Initial displacements in modal coordinates
    dq_dt0			- Initial velocities in modal coordinates
    Q				- Load vector in modal coordinates

    '''
        L = self.mesh.nDOFs+len(self.MPCs)
        M = self.mesh.nDOFs+len(self.MPCs)-len(self.fixedDOFs)
        N = len(self.fixedDOFs)
        self.nModes = len(self.X[0])
        evecs_s = sp.csc_matrix(self.X)
        self.omega = np.sqrt(self.eigenvalues)

        # declare variables
        F_1 = 0
        q0 = 0
        dq_dt0 = 0
        Q = 0

        # set Newmark coefficients
        [a0,a1,a2,a3,a4,a5,a6,a7] = self.newmarkCoefficients(self.dt)

        # set damping ratio
        for damp in self.dampings:
            if len(self.dampings) > 1:
                print('\n\tWARNING!!!\n\tMore than one damping specified for solution.')
                print('\tWill use damping:', self.dampings[damp].name)
            self.dampRatio = []
            if self.dampings[damp].type == 'Viscous':
                self.dampRatio = [self.dampings[damp].dampRatio for i in range(self.nModes)]
            else:
                for mode in range(self.nModes):
                    for freq in range(len(self.dampings[damp].table.frequency)):
                        if self.eigenfrequencies[mode] < self.dampings[damp].table.frequency[freq]:
                            self.dampRatio.append(self.dampings[damp].table.dampRatio[freq-1])
                            break
                        if freq == len(self.dampings[damp].table.frequency)-1:
                            self.dampRatio.append(self.dampings[damp].table.dampRatio[freq])
            break


        if self.hasBaseMotion:
            # modal dynamics with base acceleration
            A_2 = np.asarray(self.F[self.index11]).reshape(-1)
            free_dofs = self.index11[:M]
            free_dof_row = {dof: i for i, dof in enumerate(free_dofs)}
            index11_pos = {dof: i for i, dof in enumerate(self.index11)}

            # Build enforced base motion as dense (n, N). Column k matches
            # index11[M+k]; avoid Python .index() and per-sample COO appends.
            accel = np.asarray(self.accel, dtype=float).reshape(-1)
            enf_accl = np.zeros((self.n, N))
            enf_velc = np.zeros((self.n, N))
            enf_disp = np.zeros((self.n, N))
            for r in range(M, L):
                scale = A_2[r]
                if scale == 0.:
                    continue
                col = r - M
                enf_accl[:, col] = scale * accel
                enf_dv = cumulative_trapezoid(enf_accl[:, col])
                enf_velc[1:self.n, col] = enf_dv * self.dt
                enf_du = cumulative_trapezoid(enf_velc[:, col])
                enf_disp[1:self.n, col] = enf_du * self.dt

            # Classical modal form (mass-normalized): M_Q ~= I, K_Q ~= diag(w^2)
            C_Q = np.array([2. * self.dampRatio[i] * self.omega[i] for i in range(self.nModes)])
            KH_diag = self.omega**2 + a0 + a1 * C_Q
            inv_KH_diag = 1. / KH_diag

            # Modal participation: FP(t) = -X.T @ m_w2 @ a_enf(t)
            # Precompute once, then scale by each time sample.
            PhiT_mw2 = evecs_s.T.dot(self.m_w2)  # (nModes, N)
            if sp.issparse(PhiT_mw2):
                PhiT_mw2 = PhiT_mw2.toarray()
            else:
                PhiT_mw2 = np.asarray(PhiT_mw2)
            FP_hist = -PhiT_mw2.dot(enf_accl.T)  # (nModes, n)

            # variables in which to save
            # the requested results
            node_maps = self._collectUserNodeMaps()
            self.displacement = {n: dict(dofs) for n, dofs in node_maps['displacement'].items()}
            self.velocity = {n: dict(dofs) for n, dofs in node_maps['velocity'].items()}
            self.acceleration = {n: dict(dofs) for n, dofs in node_maps['acceleration'].items()}
            self._recordPlotTargets()

            res_dofs = {'displacement': [], 'velocity': [], 'acceleration': []}
            for result, store in (('displacement', self.displacement),
                                  ('velocity', self.velocity),
                                  ('acceleration', self.acceleration)):
                for node in store:
                    for gdof in store[node].values():
                        if gdof not in res_dofs[result]:
                            res_dofs[result].append(gdof)
            extra_disp = self._extraDispGdofsForElements()
            for gdof in extra_disp:
                if gdof not in res_dofs['displacement']:
                    res_dofs['displacement'].append(gdof)

            # Pre-extract eigenvector rows for requested free DOFs (dense).
            X_dense = self.X
            phi_disp = {dof: X_dense[free_dof_row[dof], :] for dof in res_dofs['displacement'] if dof in free_dof_row}
            phi_velc = {dof: X_dense[free_dof_row[dof], :] for dof in res_dofs['velocity'] if dof in free_dof_row}
            phi_accl = {dof: X_dense[free_dof_row[dof], :] for dof in res_dofs['acceleration'] if dof in free_dof_row}

            disp = {dof: np.zeros((self.n, 1)) for dof in phi_disp}
            velc = {dof: np.zeros((self.n, 1)) for dof in phi_velc}
            accl = {dof: np.zeros((self.n, 1)) for dof in phi_accl}

            q = np.zeros(self.nModes)
            qd = np.zeros(self.nModes)
            qdd = np.zeros(self.nModes)

            n_min1 = self.n - 1
            for i in range(n_min1):
                FP = FP_hist[:, i]
                FH = (a0 * q + a2 * qd + a3 * qdd) + C_Q * (a1 * q + a4 * qd + a5 * qdd) + FP
                qn = inv_KH_diag * FH
                qddn = a0 * (qn - q) - a2 * qd - a3 * qdd
                qdn = qd + a6 * qdd + a7 * qddn
                q, qd, qdd = qn, qdn, qddn

                for dof, phi in phi_disp.items():
                    disp[dof][i + 1, 0] = phi.dot(q)
                for dof, phi in phi_velc.items():
                    velc[dof][i + 1, 0] = phi.dot(qd)
                for dof, phi in phi_accl.items():
                    accl[dof][i + 1, 0] = phi.dot(qdd)

            # Sparse result matrices only for DOFs that were requested.
            def pack_result_matrix(result_dict):
                if not result_dict:
                    return sp.csc_matrix((self.n, M))
                time_idx = np.arange(self.n, dtype=np.int32)
                coo_rows, coo_cols, coo_data = [], [], []
                for dof, series in result_dict.items():
                    coo_rows.append(time_idx)
                    coo_cols.append(np.full(self.n, free_dof_row[dof], dtype=np.int32))
                    coo_data.append(np.asarray(series, dtype=float).reshape(-1))
                return sp.coo_matrix(
                    (np.concatenate(coo_data),
                     (np.concatenate(coo_rows), np.concatenate(coo_cols))),
                    shape=(self.n, M)).tocsc()

            disp_m = pack_result_matrix(disp)
            velc_m = pack_result_matrix(velc)
            accl_m = pack_result_matrix(accl)
            enf_accl_s = sp.csc_matrix(enf_accl)
            enf_velc_s = sp.csc_matrix(enf_velc)
            enf_disp_s = sp.csc_matrix(enf_disp)

            dT = self.T1.dot(enf_disp_s.T) + self.T2.dot(disp_m.T)
            vT = self.T1.dot(enf_velc_s.T) + self.T2.dot(velc_m.T)
            aT = self.T1.dot(enf_accl_s.T) + self.T2.dot(accl_m.T)

            ZdT = sp.hstack([dT.T, enf_disp_s]).tocsc()
            ZvT = sp.hstack([vT.T, enf_velc_s]).tocsc()
            ZaT = sp.hstack([aT.T, enf_accl_s]).tocsc()

            # save requested results to
            # solution to be written in
            # *.out-file
            self.base_disp = {}
            self.base_accel = {}
            node_DOFs = NODE_DOF_NAMES
            for bound in self.boundaries:
                for node in self.boundaries[bound].nodeset:
                    m = 0
                    for nfs in range(6):
                        if self.mesh.nodes[node].NFS[nfs] == 1:
                            self.base_disp[node_DOFs[nfs]] = as1d(ZdT[:, self.index11[M + m]].toarray())
                            self.base_accel[node_DOFs[nfs]] = as1d(ZaT[:, self.index11[M + m]].toarray())
                            m += 1
                    break
                break
            for node in self.displacement:
                for dof in list(self.displacement[node]):
                    gdof = self.displacement[node][dof]
                    if gdof not in index11_pos:
                        continue
                    col = index11_pos[gdof]
                    series = as1d(ZdT[:, col].toarray())
                    if dof in self.base_disp:
                        series = series - self.base_disp[dof]
                    self.displacement[node][dof] = series
            for node in self.velocity:
                for dof in list(self.velocity[node]):
                    gdof = self.velocity[node][dof]
                    if gdof in index11_pos:
                        self.velocity[node][dof] = as1d(ZvT[:, index11_pos[gdof]].toarray())
            for node in self.acceleration:
                for dof in list(self.acceleration[node]):
                    gdof = self.acceleration[node][dof]
                    if gdof in index11_pos:
                        self.acceleration[node][dof] = as1d(ZaT[:, index11_pos[gdof]].toarray())
            # include base motion acceleration in results
            self.acceleration[0] = {}
            for dof in self.base_accel:
                self.acceleration[0][dof] = self.base_accel[dof]

            u_by_gdof = {}
            gdof_to_name = {}
            for eid in set(self._requestedElements('stress')) | set(self._requestedElements('strain')):
                elm = self.mesh.elements.get(eid)
                if elm is None:
                    continue
                for node_obj in elm.nodes:
                    for dof_name, gdof in self._nodeDofGdofs(node_obj.number).items():
                        gdof_to_name[gdof] = dof_name
            for gdof in res_dofs['displacement']:
                if gdof not in index11_pos:
                    continue
                series = as1d(ZdT[:, index11_pos[gdof]].toarray())
                dof_name = gdof_to_name.get(gdof)
                if dof_name in self.base_disp:
                    series = series - self.base_disp[dof_name]
                u_by_gdof[gdof] = series
            self._recoverElementHistories(u_by_gdof, self.n, complex_u=False)


        else:
            # modal dynamics with dynamic load
            # applied somewhere other than base
            F_1 = self.F[self.index11[:M]]
            row = []
            col = []
            data = []
            for r in range(M):
                for c in range(self.n):
                    if F_1[r][0] != 0.:
                        row.append(r)
                        col.append(c)
                        data.append(F_1[r][0]*self.force[c])
            F_1 = sp.coo_matrix((np.array(data),(np.array(row),np.array(col))),shape=(M,self.n))
            F_1 = F_1.tocsc()

            init_disp, init_velc = self.buildInitialState(M)

            q0 = evecs_s.T.dot(self.M_11).dot(init_disp)
            dq_dt0 = evecs_s.T.dot(self.M_11).dot(init_velc)
            Q = evecs_s.T.dot(F_1)

            ksi = []
            d = []
            KH = []
            FH = []
            for i in range(self.nModes):
                ksi.append(self.dampRatio[i])
                d.append(2.*ksi[i]*self.omega[i])
                KH.append(self.omega[i]**2 + a0 + a1*2.*ksi[i]*self.omega[i])
                FH.append(0.)

            q = []
            dq_dt = []
            d2q_dt2 = []
            if self.hasBaseMotion:
                for i in range(self.nModes):
                    q.append([])
                    q[i].append(0.)
                    dq_dt.append([])
                    dq_dt[i].append(0.)
                    d2q_dt2.append([])
                    d2q_dt2[i].append(0.)
            else:
                for i in range(self.nModes):
                    q.append([])
                    q[i].append(q0[i][0])
                    dq_dt.append([])
                    dq_dt[i].append(dq_dt0[i][0])
                    d2q_dt2.append([])
                    d2q_dt2[i].append(0.)

            for j in range(1,self.n):
                for i in range(self.nModes):
                    V1 = a1*q[i][j-1] + a4*dq_dt[i][j-1] + a5*d2q_dt2[i][j-1]
                    V2 = a0*q[i][j-1] + a2*dq_dt[i][j-1] + a3*d2q_dt2[i][j-1]

                    CV = d[i]*V1
                    FH[i] = Q[i,j] + V2 + CV

                    q[i].append(FH[i]/KH[i])
                    d2q_dt2[i].append(a0*(q[i][j]-q[i][j-1])-a2*dq_dt[i][j-1]-a3*d2q_dt2[i][j-1])
                    dq_dt[i].append(dq_dt[i][j-1]+a6*d2q_dt2[i][j-1]+a7*d2q_dt2[i][j])


            # save the requested results
            node_maps = self._collectUserNodeMaps()
            self.displacement = {}
            self.velocity = {}
            self.acceleration = {}
            self._recordPlotTargets()
            q_arr = np.asarray(q)
            qd_arr = np.asarray(dq_dt)
            qdd_arr = np.asarray(d2q_dt2)

            def modal_series(gdof, modal_hist):
                if gdof >= len(self.eigenvectors):
                    return np.zeros(self.n)
                return as1d(self.eigenvectors[gdof].dot(modal_hist))

            for node, dofs in node_maps['displacement'].items():
                self.displacement[node] = {}
                for dof, gdof in dofs.items():
                    self.displacement[node][dof] = modal_series(gdof, q_arr)
            for node, dofs in node_maps['velocity'].items():
                self.velocity[node] = {}
                for dof, gdof in dofs.items():
                    self.velocity[node][dof] = modal_series(gdof, qd_arr)
            for node, dofs in node_maps['acceleration'].items():
                self.acceleration[node] = {}
                for dof, gdof in dofs.items():
                    self.acceleration[node][dof] = modal_series(gdof, qdd_arr)

            u_by_gdof = {}
            for gdof in self._extraDispGdofsForElements():
                u_by_gdof[gdof] = modal_series(gdof, q_arr)
            # User-requested displacement nodes are also available
            for node, dofs in self.displacement.items():
                for dof, series in dofs.items():
                    gdof = node_maps['displacement'][node][dof]
                    u_by_gdof[gdof] = series
            self._recoverElementHistories(u_by_gdof, self.n, complex_u=False)

        # delete some matrices so the *.out-file
        # doesn't become unneccesarily big
        if hasattr(self,'T1'):
            del self.T1
        if hasattr(self,'T2'):
            del self.T2
        if hasattr(self,'m_ww'):
            del self.m_ww
        if hasattr(self,'m_w2'):
            del self.m_w2
        if hasattr(self,'k_ww'):
            del self.k_ww


    def exportToCSV(self,filename):
        '''
    Writes requested results to *.csv-file.
    '''
        text_nodes = {res: set() for res in HISTORY_NODE_RESULTS}
        text_elements = {res: set() for res in HISTORY_ELEMENT_RESULTS}
        has_text = False
        for result in HISTORY_NODE_RESULTS:
            if result in self.results and 'text' in self.results[result]:
                ns = self.results[result]['text']
                if ns in self.nodesets:
                    text_nodes[result] = set(self.nodesets[ns])
                    has_text = True
        for result in HISTORY_ELEMENT_RESULTS:
            if result in self.results and 'text' in self.results[result]:
                es = self.results[result]['text']
                if es in self.elementsets:
                    text_elements[result] = set(self.elementsets[es])
                    has_text = True
        write_node0 = getattr(self, 'hasBaseMotion', False) and 0 in getattr(self, 'acceleration', {})

        if not has_text:
            return

        columns = []  # (header, array)
        for result in HISTORY_NODE_RESULTS:
            store = getattr(self, result, {})
            for node in store:
                if node in text_nodes[result] or (result == 'acceleration' and node == 0 and write_node0):
                    for dof in store[node]:
                        columns.append(('%s_node_%s_%s' % (result, node, dof),
                                        as1d(store[node][dof])))
        for result in HISTORY_ELEMENT_RESULTS:
            store = getattr(self, result, {})
            for eid in store:
                if eid in text_elements[result]:
                    for key in store[eid]:
                        columns.append(('%s_elem_%s_%s' % (result, eid, key),
                                        as1d(store[eid][key])))

        if not columns:
            return
        if os.path.exists(filename+'.csv'):
            print('\n\tOverwriting '+filename+'.csv')
        with open(filename+'.csv', 'w') as fobj:
            fobj.write('time')
            for header, _series in columns:
                fobj.write(','+header)
            fobj.write('\n')
            for n in range(self.n):
                fobj.write(str(self.t[n]))
                for _header, series in columns:
                    val = series[n] if n < len(series) else 0.0
                    fobj.write(','+str(val))
                fobj.write('\n')





def _biasedInteriorFrequencies(f1, f2, n_interior, bias):
    '''
    n_interior sample frequencies strictly between f1 and f2.
    Nastran FREQ3 / CalculiX / Abaqus cluster map: p>1 packs toward
    the interval ends (the bounding eigenfrequencies). p=1 is uniform.
    f^k = 1/2 (f1+f2) + 1/2 (f2-f1) |y|^(1/p) sign(y)
    y = -1 + 2 (k-1)/(n-1),  k = 1..n  (endpoints included in n = n_interior+2)
    '''
    if n_interior <= 0 or f2 <= f1:
        return []
    n = n_interior + 2
    p = float(bias)
    out = []
    for k in range(2, n):
        y = -1.0 + 2.0 * (k - 1) / float(n - 1)
        ay = abs(y) ** (1.0 / p)
        s = 1.0 if y >= 0.0 else -1.0
        out.append(0.5 * (f1 + f2) + 0.5 * (f2 - f1) * ay * s)
    return out


def _anchorsForFrequencyGrid(fmin, fmax, eigenfrequencies):
    fmin = float(fmin)
    fmax = float(fmax)
    if fmax < fmin:
        fmin, fmax = fmax, fmin
    span = max(abs(fmax), abs(fmin), 1.0)
    tol = 1e-12 * span
    anchors = [fmin]
    eigs = []
    for f in sorted(float(x) for x in (eigenfrequencies or [])):
        if fmin + tol < f < fmax - tol:
            if f - anchors[-1] > tol:
                anchors.append(f)
                eigs.append(f)
    if fmax - anchors[-1] > tol:
        anchors.append(fmax)
    else:
        anchors[-1] = fmax
    return fmin, fmax, anchors, eigs, tol


def _intervalInteriorCounts(n_intervals, extras, widths):
    '''Spread extras across intervals by width (largest-remainder).'''
    counts = [0] * n_intervals
    if n_intervals <= 0 or extras <= 0:
        return counts
    total_w = float(sum(max(w, 0.0) for w in widths))
    if total_w <= 0.0:
        base = extras // n_intervals
        rem = extras % n_intervals
        counts = [base] * n_intervals
        for i in range(rem):
            counts[i] += 1
        return counts
    raw = [extras * max(w, 0.0) / total_w for w in widths]
    counts = [int(x) for x in raw]
    rem = extras - sum(counts)
    order = sorted(
        range(n_intervals),
        key=lambda i: (raw[i] - counts[i], widths[i]),
        reverse=True)
    for i in order[:rem]:
        counts[i] += 1
    return counts


def biasedFrequencyGrid(fmin, fmax, n_points, bias, eigenfrequencies):
    '''
    SteadyState frequency samples (Hz).

    Always includes fmin, fmax and every eigenfrequency in (fmin, fmax).
    Requested n_points is a total; raised to (m + 2) if needed.

    Extra points are placed in every inter-modal interval using the Nastran
    FREQ3 cluster map, in log-frequency when fmin > 0 (the FRF plots are
    log-x). bias>1 packs samples toward the eigenfrequencies; bias=1 is
    equally spaced in log(f) (or in Hz if fmin<=0). Wider (log) gaps get
    more of the extra points so the curve between resonances stays smooth.
    '''
    n_req = int(n_points)
    if n_req < 2:
        n_req = 20
    p = float(bias)
    if p < 1.0:
        p = 3.0

    fmin, fmax, anchors, eigs, tol = _anchorsForFrequencyGrid(
        fmin, fmax, eigenfrequencies)
    n_min = len(anchors)
    n_total = max(n_req, n_min)
    n_intervals = len(anchors) - 1
    extras = n_total - n_min

    use_log = anchors[0] > 0.0
    if use_log:
        coords = [np.log(a) for a in anchors]
    else:
        coords = list(anchors)
    widths = [coords[i + 1] - coords[i] for i in range(n_intervals)]
    counts = _intervalInteriorCounts(n_intervals, extras, widths)

    freqs = []
    for i in range(n_intervals):
        freqs.append(anchors[i])
        interiors = _biasedInteriorFrequencies(coords[i], coords[i + 1], counts[i], p)
        if use_log:
            interiors = [float(np.exp(u)) for u in interiors]
        freqs.extend(interiors)
    freqs.append(anchors[-1])
    return np.asarray(freqs, dtype=float), n_req, n_min, p


class SteadyState(HistoryResultMixin, Eigenmodes):
    '''
Frequency-domain modal FRF (steady harmonic response).
Reuses Eigenmodes / *.mod; does not re-solve the eigenproblem.
Supports Force / ForceConcentrated / Torque amplitudes, or
harmonic base Acceleration via m_w2 from the modes package.
'''
    def __init__(self, name, mesh):
        super(SteadyState, self).__init__(name, mesh)
        self.type = 'SteadyState'
        self.hasBaseMotion = False
        self.modesFromModFile = False
        self.frequency_sweep = None  # dict fmin, fmax, n, bias


    def calcEigenvalues(self):
        raise RuntimeError(
            'SteadyState does not compute eigenmodes. '
            'Run an Eigenmodes solution in the same *.sol first, '
            'or set EIGENSOL to an Eigenmodes *.sol that produced a *.mod file.')


    def applyModesPackage(self, pkg, n_modes=None):
        if n_modes is None and 'modeshapes' in self.results:
            n_modes = self.results['modeshapes']
        return applyModPackage(self, pkg, n_modes=n_modes)


    def assembleLoadVector(self):
        '''Assemble spatial force or base-acceleration amplitude (no time table).'''
        self.F = np.zeros((self.mesh.nDOFs + len(self.MPCs), 1))
        for j in self.loads:
            if self.loads[j].type == 'Acceleration':
                self.hasBaseMotion = True
                self.loads[j].calcDegreeOfFreedomForces(
                    self.mesh.nDOFs, self.mesh.NFMT, self.mesh.nodes)
            elif self.loads[j].type in ('Force', 'ForceConcentrated', 'ForceDynamic'):
                self.loads[j].calcDegreeOfFreedomForces(
                    self.mesh.nDOFs, self.mesh.NFMT, self.mesh.nodes)
            elif self.loads[j].type == 'Torque':
                self.loads[j].calcDegreeOfFreedomForces(
                    self.mesh.nDOFs, self.mesh.NFMT, self.mesh.nodes)
            else:
                print('\n\tUNKNOWN LOAD TYPE FOR STEADYSTATE:', self.loads[j].type)
                continue
            for k in range(self.mesh.nDOFs):
                self.F[k] += self.loads[j].F[k]


    def _modalDampingRatios(self):
        '''Build per-mode damping ratios from DAMPINGS (Viscous or Frequency).'''
        self.dampRatio = [0.0] * self.nModes
        if not self.dampings:
            print('\n\tWARNING: SteadyState has no DAMPINGS; using zeta=0 for all modes.')
            return
        for damp in self.dampings:
            if len(self.dampings) > 1:
                print('\n\tWARNING!!!\n\tMore than one damping specified for solution.')
                print('\tWill use damping:', self.dampings[damp].name)
            self.dampRatio = []
            if self.dampings[damp].type == 'Viscous':
                self.dampRatio = [self.dampings[damp].dampRatio for _ in range(self.nModes)]
            else:
                for mode in range(self.nModes):
                    for freq in range(len(self.dampings[damp].table.frequency)):
                        if self.eigenfrequencies[mode] < self.dampings[damp].table.frequency[freq]:
                            self.dampRatio.append(self.dampings[damp].table.dampRatio[freq - 1])
                            break
                        if freq == len(self.dampings[damp].table.frequency) - 1:
                            self.dampRatio.append(self.dampings[damp].table.dampRatio[freq])
            break


    def _resultDofMaps(self):
        '''Build requested node/DOF maps for displacement, velocity, acceleration.'''
        return self._collectUserNodeMaps()


    def calcFRF(self):
        '''
        Frequency-domain modal FRF sweep.
        q_i(w) = Q_i / (w_i^2 - w^2 + 2 i zeta_i w_i w)
        '''
        if not self.frequency_sweep:
            raise RuntimeError('SteadyState requires FREQUENCY, fmin, fmax [, n, bias]')

        L = self.mesh.nDOFs + len(self.MPCs)
        M = L - len(self.fixedDOFs)
        N = len(self.fixedDOFs)
        self.nModes = len(self.X[0])
        self.omega = np.sqrt(np.asarray(self.eigenvalues, dtype=float))
        self._modalDampingRatios()

        fmin = float(self.frequency_sweep['fmin'])
        fmax = float(self.frequency_sweep['fmax'])
        n_req = int(self.frequency_sweep.get('n', 20))
        bias = float(self.frequency_sweep.get('bias', 3.0))
        if fmax < fmin:
            raise RuntimeError('Invalid FREQUENCY range: fmin=%s fmax=%s' % (fmin, fmax))
        self.f, n_req, n_min, bias = biasedFrequencyGrid(
            fmin, fmax, n_req, bias, getattr(self, 'eigenfrequencies', []))
        self.n = len(self.f)
        self.frequency_sweep['n'] = n_req
        self.frequency_sweep['bias'] = bias
        eigs_all = getattr(self, 'eigenfrequencies', []) or []
        m_eigs = sum(1 for fv in eigs_all if fmin < float(fv) < fmax)
        print('\tFrequency sweep: %.6g – %.6g Hz, %d points (requested %d, bias=%.4g)' %
              (fmin, fmax, self.n, n_req, bias))
        print('\tEigenfrequencies in range: %d (minimum %d sample points)' %
              (m_eigs, n_min))
        w = 2.0 * np.pi * self.f

        X = np.asarray(self.X, dtype=float)
        evecs_s = sp.csc_matrix(X)

        # Modal force amplitude Q (nModes,)
        if self.hasBaseMotion:
            if getattr(self, 'm_w2', None) is None:
                raise RuntimeError('Base-motion SteadyState needs m_w2 from *.mod')
            A_2 = np.asarray(self.F[self.index11]).reshape(-1)
            A_enf = np.zeros(N, dtype=float)
            for r in range(M, L):
                A_enf[r - M] = A_2[r]
            PhiT_mw2 = evecs_s.T.dot(self.m_w2)
            if sp.issparse(PhiT_mw2):
                PhiT_mw2 = PhiT_mw2.toarray()
            else:
                PhiT_mw2 = np.asarray(PhiT_mw2)
            Q = -PhiT_mw2.dot(A_enf)  # (nModes,)
            self._A_enf = A_enf
        else:
            F_1 = np.asarray(self.F[self.index11[:M]]).reshape(-1)
            Q = np.asarray(evecs_s.T.dot(F_1)).reshape(-1)
            self._A_enf = None

        zeta = np.asarray(self.dampRatio, dtype=float)
        wi = self.omega
        # denom[i,k] for mode i, freq k
        # wi^2 - w^2 + 2i zeta wi w
        w2 = w ** 2
        denom = (wi[:, None] ** 2) - w2[None, :] + 1j * (2.0 * zeta[:, None] * wi[:, None] * w[None, :])
        # Avoid divide-by-zero at exactly wi==0 and w==0
        denom = np.where(np.abs(denom) < 1e-30, 1e-30 + 0j, denom)
        q = Q[:, None] / denom  # (nModes, nFreq)

        # Relative free-DOF response U_rel = X @ q  -> (nFree, nFreq)
        U_rel = X.dot(q)
        V_rel = 1j * w[None, :] * U_rel
        A_rel = -(w[None, :] ** 2) * U_rel

        if self.hasBaseMotion and N > 0 and hasattr(self, 'T1') and self.T1 is not None:
            # Absolute free DOFs: u = T1 u_enf + T2 u_rel, a = T1 A_enf + T2 a_rel
            # Harmonic: A_enf = -w^2 U_enf => U_enf = -A_enf / w^2 (w=0 -> 0)
            U_enf = np.zeros((N, self.n), dtype=complex)
            for k in range(self.n):
                if abs(w[k]) > 1e-12:
                    U_enf[:, k] = -self._A_enf / (w[k] ** 2)
            T1 = self.T1
            T2 = self.T2
            if sp.issparse(T1):
                U_abs = T1.dot(U_enf) + T2.dot(U_rel)
                A_abs = T1.dot(np.tile(self._A_enf.reshape(-1, 1), (1, self.n))) + T2.dot(A_rel)
            else:
                U_abs = np.asarray(T1).dot(U_enf) + np.asarray(T2).dot(U_rel)
                A_abs = np.asarray(T1).dot(np.tile(self._A_enf.reshape(-1, 1), (1, self.n))) + np.asarray(T2).dot(A_rel)
            V_abs = 1j * w[None, :] * U_abs
            # Relative displacement for reporting (like ModalDynamic)
            U_report = U_rel
            V_report = V_rel
            A_report = A_abs
        else:
            U_report = U_rel
            V_report = V_rel
            A_report = A_rel

        # Map free-DOF rows
        free_dofs = self.index11[:M]
        free_row = {dof: i for i, dof in enumerate(free_dofs)}

        maps = self._resultDofMaps()
        self.displacement = {}
        self.velocity = {}
        self.acceleration = {}
        self._recordPlotTargets()

        self._storeComplexNodeMap(self.displacement, maps['displacement'], U_report, free_row)
        self._storeComplexNodeMap(self.velocity, maps['velocity'], V_report, free_row)
        self._storeComplexNodeMap(self.acceleration, maps['acceleration'], A_report, free_row)

        # Base accel reference channel (node 0) for base-motion FRF
        if self.hasBaseMotion and self._A_enf is not None:
            self.acceleration[0] = {}
            for bound in self.boundaries:
                for node in self.boundaries[bound].nodeset:
                    m = 0
                    for nfs in range(6):
                        if self.mesh.nodes[node].NFS[nfs] == 1:
                            if m < N:
                                amp = float(self._A_enf[m])
                                c = np.full(self.n, amp, dtype=complex)
                                self.acceleration[0][NODE_DOF_NAMES[nfs]] = complexParts(c)
                            m += 1
                    break
                break

        u_by_gdof = {}
        for gdof in self._extraDispGdofsForElements():
            if gdof in free_row:
                u_by_gdof[gdof] = np.asarray(U_report[free_row[gdof], :]).reshape(-1)
        self._recoverElementHistories(u_by_gdof, self.n, complex_u=True)


    def writeResults(self, filename):
        '''Append a short SteadyState FRF summary to *.res.'''
        try:
            fobj = open(filename + '.res', 'a')
        except OSError:
            print('WARNING: problem writing to solution file...')
            return
        fobj.write('\n\t\tSteadyState FRF: %s\n' % self.name)
        fobj.write('\t\tModes used: %d\n' % getattr(self, 'nModes', 0))
        if self.frequency_sweep:
            fobj.write('\t\tFrequency: %.6g – %.6g Hz, %d points, bias=%.4g\n' % (
                self.frequency_sweep['fmin'], self.frequency_sweep['fmax'],
                getattr(self, 'n', 0), self.frequency_sweep.get('bias', 3.0)))
        fobj.write('\t\tBase motion: %s\n\n' % ('yes' if self.hasBaseMotion else 'no'))
        fobj.close()


    def exportToCSV(self, filename):
        '''Write FRF REAL/IMAG/MAGN/PHASE columns vs frequency to *.csv.'''
        text_nodes = {res: set() for res in HISTORY_NODE_RESULTS}
        text_elements = {res: set() for res in HISTORY_ELEMENT_RESULTS}
        has_text = False
        for result in HISTORY_NODE_RESULTS:
            if result in self.results and 'text' in self.results[result]:
                ns = self.results[result]['text']
                if ns in self.nodesets:
                    text_nodes[result] = set(self.nodesets[ns])
                    has_text = True
        for result in HISTORY_ELEMENT_RESULTS:
            if result in self.results and 'text' in self.results[result]:
                es = self.results[result]['text']
                if es in self.elementsets:
                    text_elements[result] = set(self.elementsets[es])
                    has_text = True
        write_node0 = getattr(self, 'hasBaseMotion', False) and 0 in getattr(self, 'acceleration', {})
        if not has_text:
            return

        part_keys = ('REAL', 'IMAG', 'MAGN', 'PHASE')
        columns = []
        for result in HISTORY_NODE_RESULTS:
            store = getattr(self, result, {})
            for node in store:
                if node in text_nodes[result] or (result == 'acceleration' and node == 0 and write_node0):
                    for dof in store[node]:
                        data = store[node][dof]
                        for part in part_keys:
                            if part in data:
                                columns.append(('%s_node_%s_%s_%s' % (result, node, dof, part),
                                                as1d(data[part])))
        for result in HISTORY_ELEMENT_RESULTS:
            store = getattr(self, result, {})
            for eid in store:
                if eid in text_elements[result]:
                    for key in store[eid]:
                        data = store[eid][key]
                        for part in part_keys:
                            if part in data:
                                columns.append(('%s_elem_%s_%s_%s' % (result, eid, key, part),
                                                as1d(data[part])))

        if not columns:
            return
        if os.path.exists(filename + '.csv'):
            print('\n\tOverwriting ' + filename + '.csv')
        with open(filename + '.csv', 'w') as fobj:
            fobj.write('freq')
            for header, _series in columns:
                fobj.write(',' + header)
            fobj.write('\n')
            for n in range(self.n):
                fobj.write(str(self.f[n]))
                for _header, series in columns:
                    val = series[n] if n < len(series) else 0.0
                    fobj.write(',' + str(val))
                fobj.write('\n')


def _fmt_nodes(nodes):
    if not nodes:
        return '(none)'
    text = ', '.join(str(n) for n in nodes)
    if len(text) > 240:
        return text[:240] + ', ...'
    return text


def _write_sweep_table(fobj, sol):
    '''Harmonic-1 response at the requested nodes, last shaker level.'''
    freqs = getattr(sol, 'f', None)
    if freqs is None or len(freqs) == 0:
        return
    disp = getattr(sol, 'displacement', {}) or {}
    acc = getattr(sol, 'acceleration', {}) or {}
    nodes = [n for n in disp if n != 0]
    if not nodes:
        return
    base_acc = acc.get(0) or {}
    base_mag = None
    base_name = None
    for name, parts in base_acc.items():
        mag = parts.get('MAGN') if isinstance(parts, dict) else None
        if mag is not None and len(mag):
            base_mag = float(mag[0])
            base_name = name
            break
    fobj.write('\n\t\tSine sweep, harmonic 1, last level\n')
    fobj.write('\t\t|u| is motion relative to the fixture. |a| is absolute acceleration,\n')
    fobj.write('\t\tthe signal a tip accelerometer would measure. Transmissibility is |a|/|a_base|.\n')
    if base_mag is not None:
        fobj.write('\t\tBase acceleration %s = %.6g (constant).\n' % (base_name, base_mag))
    for node in sorted(nodes):
        fobj.write('\t\tNode %s\n' % node)
        fobj.write('\t\t  freq_Hz      |u_rel|      |a_abs|   phase_a_deg  transmissibility\n')
        dofs = sorted(set(list(disp.get(node, {}).keys()) + list(acc.get(node, {}).keys())))
        if base_name in dofs:
            dofs = [base_name]
        for dof in dofs:
            u_parts = disp.get(node, {}).get(dof) or {}
            a_parts = acc.get(node, {}).get(dof) or {}
            u_mag = u_parts.get('MAGN')
            a_mag = a_parts.get('MAGN')
            a_ph = a_parts.get('PHASE')
            if a_mag is None and u_mag is None:
                continue
            fobj.write('\t\t  component %s\n' % dof)
            n = len(freqs)
            for i in range(n):
                um = float(u_mag[i]) if u_mag is not None and i < len(u_mag) else 0.0
                am = float(a_mag[i]) if a_mag is not None and i < len(a_mag) else 0.0
                ph = float(a_ph[i]) if a_ph is not None and i < len(a_ph) else 0.0
                tr = am / base_mag if base_mag else 0.0
                fobj.write('\t\t  %10.4f  %12.5e  %12.5e  %8.2f  %12.5e\n' % (
                    float(freqs[i]), um, am, ph, tr))


class JointHarmonic(Static):
    '''
    Craig-Bampton model of a bolted assembly with unilateral contact,
    solved by harmonic balance under base acceleration.
    '''
    def __init__(self, name, mesh):
        super(JointHarmonic, self).__init__(name, mesh)
        self.type = 'JointHarmonic'
        self.joint_spec = {}
        self.hasBaseMotion = True
        self.frequency_sweep = None


    def run(self):
        from jointsolve import solve_joint
        solve_joint(self)


    def writeResults(self, filename):
        try:
            fobj = open(filename + '.res', 'a')
        except OSError:
            print('WARNING: problem writing to solution file...')
            return
        fobj.write('\n\t\tJointHarmonic: %s\n' % self.name)
        chk = getattr(self, 'newmark_check', None)
        if chk:
            fobj.write('\t\tNewmark check at %.6g Hz, level %g, rel_err %.4e, hbm residual %.3e\n' % (
                chk['frequency'], chk['level'], chk['relative_error'], chk['hbm_residual']))
        if getattr(self, 'f', None) is not None and len(self.f):
            fobj.write('\t\tFrequencies: %d from %.6g to %.6g Hz\n' % (
                len(self.f), float(self.f[0]), float(self.f[-1])))
        note = getattr(self, 'joint_sweep_note', None)
        if note:
            fobj.write('\t\tWARNING: %s\n' % note)
        open_hz = getattr(self, 'joint_open_frequencies', None)
        if open_hz:
            fobj.write('\t\tBolted assembly, gaps open: %s Hz\n' % ', '.join(
                '%.1f' % f for f in open_hz[:6]))
        closed_hz = getattr(self, 'joint_closed_frequencies', None)
        if closed_hz:
            fobj.write('\t\tBolted assembly, every contact pair closed: %s Hz\n' % ', '.join(
                '%.1f' % f for f in closed_hz[:6]))
        if open_hz:
            fobj.write('\t\tThe damping ratio acts on the modes of the bolted assembly with the gaps open.\n')
        levels = getattr(self, 'joint_levels', [])
        fobj.write('\t\tLevels: %s\n' % levels)
        fobj.write('\t\tViewer curves are harmonic 1 at every level.\n')
        if getattr(self, 'peak_frequency', None) is not None:
            fobj.write('\t\tDisplayed shape taken at %.6g Hz\n' % self.peak_frequency)
        groups = getattr(self, 'level_cycles', None) or []
        if groups:
            for group in groups:
                cycles = group.get('cycles') or []
                text = ', '.join('%.6g Hz' % cyc['frequency'] for cyc in cycles) if cycles else '(none)'
                fobj.write('\t\tFrequency cycles, %s: %s\n' % (levelLabel(group.get('level')), text))
        else:
            cycles = getattr(self, 'resonance_cycles', None) or []
            if not cycles and getattr(self, 'resonance_cycle', None):
                cycles = [self.resonance_cycle]
            if cycles:
                fobj.write('\t\tFrequency cycles: %s\n' % ', '.join(
                    '%.6g Hz' % cyc['frequency'] for cyc in cycles))
        report = getattr(self, 'joint_report', None) or {}
        for se in report.get('superelements') or []:
            fobj.write('\n\t\tSuperelement %s   (elementset %s)\n' % (se['id'], se['elementset']))
            fobj.write('\t\t  elements %d, nodes %d, free boundary DOFs %d, interior DOFs %d\n' % (
                se['n_elements'], se['n_nodes'], se['n_free_boundary_dofs'], se['n_interior_dofs']))
            if se.get('damping') is not None:
                fobj.write('\t\t  damping ratio %g\n' % float(se['damping']))
            fobj.write('\t\t  boundary nodeset %s, requested nodes: %s\n' % (
                se['boundary_nodeset'], _fmt_nodes(se['requested_boundary'])))
            fobj.write('\t\t  requested boundary nodes that are clamped: %s\n' % (
                _fmt_nodes(se.get('fixed_boundary_requested'))))
            fobj.write('\t\t  fixed base nodes added to this boundary and clamped: %s\n' % (
                _fmt_nodes(se['fixed_boundary_added'])))
            fobj.write('\t\t  free boundary nodes kept in the residual model: %s\n' % (
                _fmt_nodes(se['free_boundary_nodes'])))
            fobj.write('\t\t  fixed-interface modes (boundary clamped):\n')
            if not se['modes']:
                fobj.write('\t\t    (none)\n')
            for mode in se['modes']:
                fobj.write('\t\t    mode %3d   %12.4f Hz    peak node %s  %s\n' % (
                    mode['index'], mode['hz'], mode['node'], mode['component']))
        bolts = report.get('bolts') or []
        contacts = report.get('contacts') or []
        fobj.write('\n\t\tConstraints (bolt ties)\n')
        if not bolts:
            fobj.write('\t\t  (none)\n')
        for i, bolt in enumerate(bolts):
            fobj.write('\t\t  %d  node %s tied to node %s   shared %s   distance %.4g   preload %.6g\n' % (
                i + 1, bolt['slave'], bolt['master'],
                ' '.join(bolt['shared']) if bolt['shared'] else '(none)',
                bolt['distance'], bolt['preload']))
        fobj.write('\t\t  total bolt preload %.6g\n' % float(report.get('total_preload') or 0.0))
        fobj.write('\t\t  The preload is not a force on the tied nodes: those two forces\n')
        fobj.write('\t\t  would cancel. It is an initial interference in the contact pairs,\n')
        fobj.write('\t\t  so the ties carry the bolt tension and the gaps carry the compression.\n')
        fobj.write('\n\t\tContact elements (gap)\n')
        if not contacts:
            fobj.write('\t\t  (none)\n')
        for i, pair in enumerate(contacts):
            nrm = pair['normal']
            fobj.write('\t\t  %d  slave %s  master %s  penalty %.6g  geometric gap %.4e  preload gap %.4e  preload force %.6g  normal %.3f %.3f %.3f\n' % (
                i + 1, pair['slave'], pair['master'], pair['penalty'],
                pair.get('geometric_gap0', pair['gap0']), pair['gap0'],
                pair.get('preload_force', 0.0), nrm[0], nrm[1], nrm[2]))
        _write_sweep_table(fobj, self)
        fobj.write('\n')
        fobj.close()


    def exportToCSV(self, filename):
        '''All levels and harmonics of the requested text nodes.'''
        sweeps = getattr(self, 'joint_sweeps', None)
        if not sweeps:
            return
        nodes = set()
        if 'displacement' in self.results and isinstance(self.results['displacement'], dict):
            ns = self.results['displacement'].get('text')
            if ns in self.nodesets:
                nodes.update(self.nodesets[ns])
        if not nodes and getattr(self, 'displacement', None):
            nodes.update(k for k in self.displacement if k != 0)
        path = filename + '_' + self.name + '_joint.csv'
        if os.path.exists(path):
            print('\n\tOverwriting ' + path)
        H = int(getattr(self, 'H', 1))
        with open(path, 'w') as fobj:
            fobj.write('level,freq_hz,harmonic,node,ux_cos,ux_sin,uy_cos,uy_sin,uz_cos,uz_sin,'
                       'ax_cos,ax_sin,ay_cos,ay_sin,az_cos,az_sin\n')
            from jointsolve import _y_to_global, _gdof
            for sweep in sweeps:
                level = sweep['level']
                for pt in sweep['points']:
                    w = 2.0 * np.pi * pt['f']
                    fields = [('0', pt['c0'], np.zeros_like(pt['c0']))]
                    for k in range(H):
                        fields.append((str(k + 1), pt['cos'][k], pt['sin'][k]))
                    globals_c = {}
                    globals_s = {}
                    for harm, yc, ys in fields:
                        globals_c[harm] = _y_to_global(self, yc)
                        globals_s[harm] = _y_to_global(self, ys)
                    for node in sorted(nodes):
                        for harm, _yc, _ys in fields:
                            k_harm = int(harm)
                            row = [str(level), str(pt['f']), harm, str(node)]
                            comps_u = []
                            comps_a = []
                            for comp in range(3):
                                gdof = _gdof(self.mesh, node, comp)
                                if gdof is None:
                                    uc = us = 0.0
                                else:
                                    uc = float(globals_c[harm][gdof])
                                    us = float(globals_s[harm][gdof])
                                comps_u.extend([uc, us])
                                factor = -((k_harm * w) ** 2) if k_harm else 0.0
                                comps_a.extend([factor * uc, factor * us])
                            for val in comps_u + comps_a:
                                row.append('%.8e' % val)
                            fobj.write(','.join(row) + '\n')
        print('\tWrote ' + path)


