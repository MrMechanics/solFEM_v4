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

from math import sqrt
from timeit import time
from scipy.sparse.linalg import ArpackNoConvergence
from scipy.linalg import eigh
from scipy.integrate import odeint
try:
	# SciPy >= 1.11 renamed cumtrapz -> cumulative_trapezoid.
	from scipy.integrate import cumulative_trapezoid as cumtrapz
except ImportError:
	from scipy.integrate import cumtrapz
from scipy.fft import fft, ifft




class Solution(object):
	'''
Base class for Finite Element solver. Takes
input in the form of vectors and matrices,
and generates results as requested.
'''
	def __init__(self,name,mesh):
		self.name = name
		self.mesh = mesh

	def _set_ref_in_collection(self, ref, collection):
		"""True if *ref* is an explicit set name/id in *collection* (not a result DOF)."""
		return ref in (collection or {})

	def _elements_for_result(self, result_name):
		"""
		Elements to post-process for a result block.

		``STRESS, plot, 4`` means DOF/component 4, not element set 4. Only use
		``elementsets[ref]`` when *ref* is a defined set name/id.
		"""
		spec = self.results.get(result_name) or {}
		for key in ('plot', 'text'):
			if key in spec and self._set_ref_in_collection(spec[key], self.elementsets):
				return list(self.elementsets[spec[key]])
		return list(self.mesh.elements.keys())

	def _nodes_for_result(self, result_name):
		"""Nodes to post-process; same DOF vs set distinction as elements."""
		spec = self.results.get(result_name) or {}
		for key in ('plot', 'text'):
			if key in spec and self._set_ref_in_collection(spec[key], self.nodesets):
				return list(self.nodesets[spec[key]])
		return list(self.mesh.nodes.keys())

	def _elements_plot_set(self, result_name):
		"""Element ids kept for plotting (all mesh elements if plot value is a DOF)."""
		spec = self.results.get(result_name) or {}
		if 'plot' not in spec:
			return set()
		ref = spec['plot']
		if self._set_ref_in_collection(ref, self.elementsets):
			return set(self.elementsets[ref])
		return set(self.mesh.elements.keys())

	def _nodes_plot_set(self, result_name):
		if 'plot' not in (self.results.get(result_name) or {}):
			return set()
		ref = self.results[result_name]['plot']
		if self._set_ref_in_collection(ref, self.nodesets):
			return set(self.nodesets[ref])
		return set(self.mesh.nodes.keys())

	def _result_component(self, result_name):
		"""1-based component index for plotting (legacy plot-only int included)."""
		spec = self.results.get(result_name) or {}
		if 'result DOF' in spec:
			return spec['result DOF']
		plot = spec.get('plot')
		if isinstance(plot, int) and not self._set_ref_in_collection(plot, self.nodesets):
			return plot
		return None

	def _nodes_for_result_key(self, result_name, key):
		spec = self.results.get(result_name) or {}
		if key not in spec:
			return []
		ref = spec[key]
		if self._set_ref_in_collection(ref, self.nodesets):
			return list(self.nodesets[ref])
		if isinstance(ref, int) and ref in self.nodesets:
			return list(self.nodesets[ref])
		return list(self.mesh.nodes.keys())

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

		from matrix_partition import partition_constrained_system

		if hasattr(self, 'K_mpc'):
			n_dof = self.mesh.nDOFs + len(self.MPCs)
			K_src = self.K_mpc
		else:
			n_dof = self.mesh.nDOFs
			K_src = self.mesh.K

		need_blocks = self.type in (
			'Static', 'StaticPlastic', 'Eigenmodes', 'ModalDynamic')
		mass_diag = None
		if self.mesh.needMassMatrix:
			if hasattr(self, 'K_mpc'):
				mass_diag = np.append(
					np.asarray(self.mesh.M, dtype=np.float64).ravel(),
					np.zeros(len(self.MPCs), dtype=np.float64))
			else:
				mass_diag = self.mesh.M

		part = partition_constrained_system(
			K_src, mass_diag, n_dof, self.fixedDOFs, need_blocks)

		self.index11 = part.index11
		self.free_dofs = part.free_dofs
		self.fixed_dof_indices = part.fixed_dofs
		self.K_11 = part.K_11
		self.K_12 = part.K_12
		self.K_22 = part.K_22
		if part.M_11 is not None:
			self.M_11 = part.M_11
			self.M_12 = part.M_12
			self.M_22 = part.M_22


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
		MPC_count = 0
		for constr in self.constraints:
			cobj = self.constraints[constr]
			cobj.setupNodePairs(self.mesh)
			if getattr(cobj, 'type', '') == 'TouchLock':
				from constraints import report_touchlock_after_pairing
				method = str(getattr(cobj, 'method', 'lagrange')).strip().lower()
				report_touchlock_after_pairing(cobj, self.mesh)
				if method == 'penalty':
					from constraints import apply_touchlock_penalty_to_stiffness
					apply_touchlock_penalty_to_stiffness(self.mesh, cobj)
					continue
			cobj.lagrangeMultipliers(self.mesh)
			for MPC in cobj.lagrange:
				self.MPCs[MPC_count] = cobj.lagrange[MPC]
				MPC_count += 1

		if len(self.MPCs) != 0:
			from parallel_assembly import build_k_mpc_matrix
			self.K_mpc = build_k_mpc_matrix(self.mesh, self.MPCs)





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
		self.F = np.zeros(self.mesh.nDOFs + len(self.MPCs))
		for j in self.loads:
			if self.loads[j].type == 'Gravity':
				self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT,self.mesh.elements)
			elif self.loads[j].type == 'ForceDistributed':
				self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT,self.mesh.elements,self.fixedDOFs,self.MPCs)
			elif self.loads[j].type == 'Torque':
				self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT,self.mesh.nodes)
			else:
				self.loads[j].calcDegreeOfFreedomForces(self.mesh.nDOFs,self.mesh.NFMT)
			for k in range(self.mesh.nDOFs):
				self.F[k] += float(np.asarray(self.loads[j].F[k]).reshape(-1)[0])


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

		F_1 = []
		for DOF in range(self.mesh.nDOFs+len(self.MPCs)):
			if DOF not in self.fixedDOFs:
				F_1.append(float(self.F[DOF]))
		F_1 = np.array(F_1)

		if self.K_12 is not None and len(u_2) > 0:
			rhs = F_1 - self.K_12.dot(u_2)
		else:
			rhs = F_1
		from linear_solve import sparse_direct_solve
		u_1, backend = sparse_direct_solve(self.K_11, rhs)
		if backend == 'pypardiso':
			print('\tLinear solve: Intel MKL PARDISO (pypardiso)')
		else:
			print('\tLinear solve: SciPy SuperLU (fallback)')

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
		self.F = np.asarray(self.mesh.K.dot(self.u), dtype=float).reshape(-1)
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
						self.mesh.nodes[node].solutions[self.name]['nodeforce'][nfs] = float(
							self.F[self.mesh.NFMT[node] + m])
						m += 1
				self.mesh.nodes[node].solutions[self.name]['nodeforce'][6] = \
							sqrt(self.mesh.nodes[node].solutions[self.name]['nodeforce'][0]**2 + \
								 self.mesh.nodes[node].solutions[self.name]['nodeforce'][1]**2 + \
								 self.mesh.nodes[node].solutions[self.name]['nodeforce'][2]**2)
				self.reactionForces[node] = self.mesh.nodes[node].solutions[self.name]['nodeforce']
			elif 'nodeforce' in self.results:
				if node in self._nodes_for_result('nodeforce'):
						self.mesh.nodes[node].solutions[self.name]['nodeforce'] = [0., 0., 0., 0., 0., 0., 0.]
						m = 0
						for nfs in range(6):
							if self.mesh.nodes[node].NFS[nfs] == 1:
								self.mesh.nodes[node].solutions[self.name]['nodeforce'][nfs] = float(self.F[self.mesh.NFMT[node]+m])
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
			for element in self._elements_for_result('elementforce'):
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
			from parallel_assembly import parallel_element_stress_strain
			parallel_element_stress_strain(self)


	def writeResults(self,filename):
		'''
	Writes results summary to file in ascii format
	and deletes all results not to be saved in binary 
	format; binary results are stored in ``*.out`` (msgpack) for the viewer.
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
					for node in self._nodes_for_result('displacement'):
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
					for node in self._nodes_for_result('nodeforce'):
						nodeRes = ['  %04d' % (node)]
						nodeRes.append(' %6.3E' % (self.mesh.nodes[node].solutions[self.name]['nodeforce'][6]))
						for xyz in range(6):
							nodeRes.append(' %6.3E' % (self.mesh.nodes[node].solutions[self.name]['nodeforce'][xyz]))
						fobj.write(template2.format(*nodeRes)+'\n')
						if ('plot' in self.results['nodeforce']) and \
							(node in self._nodes_plot_set('nodeforce')):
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
					for element in self._elements_for_result('elementforce'):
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
							(element in self._elements_plot_set('elementforce')):
							pass
						else:
							if 'elementforce' in self.mesh.elements[element].solutions[self.name]:
								del self.mesh.elements[element].solutions[self.name]['elementforce']
					fobj.write(line41+'\n')

				elif res == 'strain' and ('text' in self.results['strain']):
					header = (' ELEMENT', '  VONMISES', '  MAXPRIN.', '  MAXSHEAR', '  MINPRIN.')
					fobj.write('\n\n\t\tELEMENT STRAINS:\n')
					fobj.write(line11+'\n')
					fobj.write(template1.format(*header)+'\n')
					fobj.write(line12+'\n')
					for element in self._elements_for_result('strain'):
						if self.mesh.elements[element].type in ['BEAM2N2D', 'BEAM2N']:
							elmRes = ['  %04d' % (element)]
							elmRes.append('    N/A     ')
							elmRes.append('    N/A     ')
							elmRes.append('    N/A     ')
							elmRes.append('    N/A     ')
							fobj.write(template1.format(*elmRes)+'\n')
						else:
							elmRes = ['  %04d' % (element)]
							VonMises = 0.0
							for node in range(len(self.mesh.elements[element].solutions[self.name]['strain']['nodal'])):
								if self.mesh.elements[element].solutions[self.name]['strain']['nodal'][node+1]['VonMises'] > VonMises:
									VonMises = self.mesh.elements[element].solutions[self.name]['strain']['nodal'][node+1]['VonMises']
							MaxPrincipal = self.mesh.elements[element].solutions[self.name]['strain']['nodal'][1]['MaxPrinc']
							for node in range(len(self.mesh.elements[element].solutions[self.name]['strain']['nodal'])):
								if self.mesh.elements[element].solutions[self.name]['strain']['nodal'][node+1]['MaxPrinc'] > MaxPrincipal:
									MaxPrincipal = self.mesh.elements[element].solutions[self.name]['strain']['nodal'][node+1]['MaxPrinc']
							MinPrincipal = self.mesh.elements[element].solutions[self.name]['strain']['nodal'][1]['MinPrinc']
							for node in range(len(self.mesh.elements[element].solutions[self.name]['strain']['nodal'])):
								if self.mesh.elements[element].solutions[self.name]['strain']['nodal'][node+1]['MinPrinc'] < MinPrincipal:
									MinPrincipal = self.mesh.elements[element].solutions[self.name]['strain']['nodal'][node+1]['MinPrinc']
							MaxShear = self.mesh.elements[element].solutions[self.name]['strain']['nodal'][1]['MaxShear']
							for node in range(len(self.mesh.elements[element].solutions[self.name]['strain']['nodal'])):
								if self.mesh.elements[element].solutions[self.name]['strain']['nodal'][node+1]['MaxShear'] > MaxShear:
									MaxShear = self.mesh.elements[element].solutions[self.name]['strain']['nodal'][node+1]['MaxShear']
							elmRes.append(' %6.3E' % (VonMises))
							elmRes.append(' %6.3E' % (MaxPrincipal))
							elmRes.append(' %6.3E' % (MaxShear))
							elmRes.append(' %6.3E' % (MinPrincipal))
							fobj.write(template1.format(*elmRes)+'\n')
						if ('plot' in self.results['strain']) and \
							(element in self._elements_plot_set('strain')):
							pass
						else:
							if 'strain' in self.mesh.elements[element].solutions[self.name]:
								del self.mesh.elements[element].solutions[self.name]['strain']
					fobj.write(line12+'\n')

				elif res == 'stress' and ('text' in self.results['stress']):
					header = (' ELEMENT', '  VONMISES', '  MAXPRIN.', '  MAXSHEAR', '  MINPRIN.')
					fobj.write('\n\n\t\tELEMENT STRESSES:\n')
					fobj.write(line11+'\n')
					fobj.write(template1.format(*header)+'\n')
					fobj.write(line12+'\n')
					for element in self._elements_for_result('stress'):
						if self.mesh.elements[element].type in ['BEAM2N2D', 'BEAM2N']:
							elmRes = ['  %04d' % (element)]
							elmRes.append('    N/A     ')
							elmRes.append('    N/A     ')
							elmRes.append('    N/A     ')
							elmRes.append('    N/A     ')
							fobj.write(template1.format(*elmRes)+'\n')
						else:
							elmRes = ['  %04d' % (element)]
							VonMises = 0.0
							for node in range(len(self.mesh.elements[element].solutions[self.name]['stress']['nodal'])):
								if self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['VonMises'] > VonMises:
									VonMises = self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['VonMises']
							MaxPrincipal = self.mesh.elements[element].solutions[self.name]['stress']['nodal'][1]['MaxPrinc']
							for node in range(len(self.mesh.elements[element].solutions[self.name]['stress']['nodal'])):
								if self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['MaxPrinc'] > MaxPrincipal:
									MaxPrincipal = self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['MaxPrinc']
							MinPrincipal = self.mesh.elements[element].solutions[self.name]['stress']['nodal'][1]['MinPrinc']
							for node in range(len(self.mesh.elements[element].solutions[self.name]['stress']['nodal'])):
								if self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['MinPrinc'] < MinPrincipal:
									MinPrincipal = self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['MinPrinc']
							MaxShear = self.mesh.elements[element].solutions[self.name]['stress']['nodal'][1]['MaxShear']
							for node in range(len(self.mesh.elements[element].solutions[self.name]['stress']['nodal'])):
								if self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['MaxShear'] > MaxShear:
									MaxShear = self.mesh.elements[element].solutions[self.name]['stress']['nodal'][node+1]['MaxShear']
							elmRes.append(' %6.3E' % (VonMises))
							elmRes.append(' %6.3E' % (MaxPrincipal))
							elmRes.append(' %6.3E' % (MaxShear))
							elmRes.append(' %6.3E' % (MinPrincipal))
							fobj.write(template1.format(*elmRes)+'\n')
						if ('plot' in self.results['stress']) and \
							(element in self._elements_plot_set('stress')):
							pass
						else:
							if 'stress' in self.mesh.elements[element].solutions[self.name]:
								del self.mesh.elements[element].solutions[self.name]['stress']
					fobj.write(line12+'\n')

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
			from eigen_solve import solve_generalized_eigenpairs
			self.eigenvalues, self.eigenvectors, _eigen_backend = (
				solve_generalized_eigenpairs(
					self.K_11, self.M_11, self.results['modeshapes'],
					sigma=0, which='LM', tol=1.0e-5, maxiter=10000))
		except ArpackNoConvergence as ee:
			eigs = ee.eigenvalues
			svecs = ee.eigenvectors
			output('only %d eigenvalues converged!' % len(eigs))

		self.eigenfrequencies = []
		for i in range(len(self.eigenvalues)):
			if self.eigenvalues[i] <= 0.:
				print('\tfound negative eigenvalues!!!')
				self.eigenfrequencies.append(
					sqrt(abs(self.eigenvalues[i])) / (2.0 * 3.14159))
			else:
				self.eigenfrequencies.append(
					sqrt(self.eigenvalues[i]) / (2.0 * 3.14159))

		self.X = self.eigenvectors.copy()
		for DOF in range(self.mesh.nDOFs):
			if DOF not in self.fixedDOFs:
				pass
			else:
				self.eigenvectors = np.insert(self.eigenvectors,DOF,0.,axis=0)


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
					elif dof == 4:
						T = v.dot(e[4])
						excitation_vectors[DOF][dof] += T[dof][0]
					elif dof == 5:
						T = v.dot(e[5])
						excitation_vectors[DOF][dof] += T[dof][0]
					else:
						pass
				else:
					pass
		excitation_vectors = excitation_vectors[self.index11]
		excitation_vectors = excitation_vectors[:nDOFs-len(self.fixedDOFs)]
		
		# Calculate the modal effective masses
		self.modalMass = {}
		if hasattr(self,'modesRemoved'):
			for mode in range(nModes-self.modesRemoved):
				self.modalMass[mode+1] = [0., 0., 0., 0., 0., 0.]
				for dof in range(6):
					self.modalMass[mode+1][dof] = (self.X[:,mode] @ self.M_11 @ excitation_vectors[:,dof])**2
		else:
			for mode in range(nModes):
				self.modalMass[mode+1] = [0., 0., 0., 0., 0., 0.]
				for dof in range(6):
					self.modalMass[mode+1][dof] = (self.X[:,mode] @ self.M_11 @ excitation_vectors[:,dof])**2
			

	def calcStrainEnergyDensity(self):
		'''
	Calculate element strain energy density
	as requested in input file.
	'''
		pass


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
			fobj.write('\n\t\t   INERTIA TENSOR (ABOUT ORIGIN):')
			fobj.write('\n\t\t [ %.4E, %.4E, %.4E ]' % (self.mesh.inertiaOrigin[0][0], \
														  self.mesh.inertiaOrigin[0][1], \
														  self.mesh.inertiaOrigin[0][2]))
			fobj.write('\n\t\t [ %.4E, %.4E, %.4E ]' % (self.mesh.inertiaOrigin[1][0], \
														  self.mesh.inertiaOrigin[1][1], \
														  self.mesh.inertiaOrigin[1][2]))
			fobj.write('\n\t\t [ %.4E, %.4E, %.4E ]' % (self.mesh.inertiaOrigin[2][0], \
														  self.mesh.inertiaOrigin[2][1], \
														  self.mesh.inertiaOrigin[2][2]))
			fobj.write('\n\n\t\t   INERTIA TENSOR (ABOUT CENTER OF MASS):')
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
					if hasattr(self,'modesRemoved'):
						for j in range(self.results[i]-self.modesRemoved):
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
					else:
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
			self.storeNodalEigenmodesForExport()

		else:
			print('WARNING: problem writing to solution file...')


	def storeNodalEigenmodesForExport(self):
		"""
		Store normalized translational mode shapes on each node for ``*.out`` export
		and eigenmode animation in the viewer (legacy viewFEM normalization).
		"""
		if not hasattr(self, 'eigenvectors') or not hasattr(self, 'eigenfrequencies'):
			return
		NFMT = self.mesh.NFMT
		NFAT = self.mesh.NFAT
		n_modes = len(self.eigenfrequencies)
		if n_modes < 1:
			return

		scale_per_mode = []
		for mode in range(n_modes):
			vmax = 0.0
			for dof in range(self.mesh.nDOFs):
				v = abs(float(self.eigenvectors[dof, mode]))
				if v > vmax:
					vmax = v
			scale_per_mode.append(vmax if vmax > 1e-30 else 1.0)

		for node_key in self.mesh.nodes:
			node = self.mesh.nodes[node_key]
			nid = node.number
			modes_out = []
			for mode in range(n_modes):
				ux = uy = uz = 0.0
				dof_idx = 0
				for nfs in range(6):
					if NFAT[nid][nfs] == 1:
						val = float(self.eigenvectors[NFMT[nid] + dof_idx, mode])
						val /= scale_per_mode[mode]
						if nfs == 0:
							ux = val
						elif nfs == 1:
							uy = val
						elif nfs == 2:
							uz = val
						dof_idx += 1
				nfs = getattr(node, 'NFS', None)
				if nfs and len(nfs) >= 3:
					if nfs[0] != 1:
						ux = 0.0
					if nfs[1] != 1:
						uy = 0.0
					if nfs[2] != 1:
						uz = 0.0
				mag = sqrt(ux * ux + uy * uy + uz * uz)
				modes_out.append([ux, uy, uz, 0.0, 0.0, 0.0, mag])
			if self.name not in node.solutions:
				node.solutions[self.name] = {}
			node.solutions[self.name]['eigenmodes'] = {'modes': modes_out}



class ModalDynamic(Eigenmodes):
	'''
Modal dynamics solver. Calculates eigenvalues
and eigenvectors for use in a transient dynamic
analysis. Takes dynamic forces with fixed nodes
boundary condition, or applies acceleration to
fixed nodes boundary condition.

Results can be requested for displacement (comes
as relative displacement if accelerated base),
velocity, acceleration and a fourier transform
of the acceleration.
'''
	def __init__(self,name,mesh):
		super(ModalDynamic,self).__init__(name,mesh)
		self.type = 'ModalDynamic'
		self.hasBaseMotion = False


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
		self.F = np.zeros((self.mesh.nDOFs+len(self.MPCs), 1))
		for j in self.loads:
			if self.loads[j].type in ['Acceleration', 'ForceDynamic']:
				self.loads[j].calcDegreeOfFreedomForces(
					self.mesh.nDOFs, self.mesh.NFMT)
			else:
				print('\n\tUNKNOWN LOAD TYPE FOR MODAL DYNAMICS:', self.loads[j].type)
			for k in range(self.mesh.nDOFs):
				self.F[k] += self.loads[j].F[k]

			if self.loads[j].table.time[0] == 0.:
				time_t = self.loads[j].table.time[-1]
				n = len(self.loads[j].table.time)
				dt = time_t/n
				if self.hasBaseMotion:
					self.accel = self.loads[j].table.accel
				else:
					self.force = self.loads[j].table.force
				if hasattr(self, 'time'):
					print('\n\tERROR!!!')
					print('\tCan only use one force/acceleration table in one analysis.')
					self.loadError = True
				else:
					self.t = self.loads[j].table.time
					self.time = time_t
					self.n = n
					self.dt = dt
			else:
				print('\n\tERROR!!!')
				print('\n\tAcceleration/Force input table must start at time t = 0.')


	def ensure_modal_basis(self, deck_name, modes_cache, modes_source=None, save_path=None):
		from modal_basis import ensure_modal_basis
		return ensure_modal_basis(
			self, deck_name, modes_cache, modes_source=modes_source,
			save_path=save_path)

	def calcEigenvalues(self):
		from modal_basis import build_modal_basis_from_solution
		basis = build_modal_basis_from_solution(self, self.name)
		basis.apply_to_solution(self)

	def calcDisplacements(self):
		from modal_basis import run_modal_transient
		run_modal_transient(self)


	def exportToCSV(self,filename):
		'''
	Writes requested results to *.csv-file.
	'''
		# write results to *.csv file if
		# user requested results in text
		text_nodes = []
		text_result = []
		has_time = False
		has_frf = False
		for result in self.results:
			if result in ['displacement', 'velocity', 'acceleration', 'frf_accel']:
				if 'text' in self.results[result]:
					text_result.append(result)
					for node in self._nodes_for_result_key(result, 'text'):
						text_nodes.append(node)

		if len(text_nodes) != 0:
			write_to_csv = {}
			for node in self.displacement:
				if node in text_nodes and 'displacement' in text_result:
					if has_time == False:
						has_time = True
					if 'displacement' not in write_to_csv:
						write_to_csv['displacement'] = {}
					if node not in write_to_csv['displacement']:
						write_to_csv['displacement'][node] = {}
					for dof in self.displacement[node]:
						write_to_csv['displacement'][node][dof] = self.displacement[node][dof]
			for node in self.velocity:
				if node in text_nodes and 'velocity' in text_result:
					if has_time == False:
						has_time = True
					if 'velocity' not in write_to_csv:
						write_to_csv['velocity'] = {}
					if node not in write_to_csv['velocity']:
						write_to_csv['velocity'][node] = {}
					for dof in self.velocity[node]:
						write_to_csv['velocity'][node][dof] = self.velocity[node][dof]
			for node in self.acceleration:
				if node in text_nodes and 'acceleration' in text_result:
					if has_time == False:
						has_time = True
					if 'acceleration' not in write_to_csv:
						write_to_csv['acceleration'] = {}
					if node not in write_to_csv['acceleration']:
						write_to_csv['acceleration'][node] = {}
					for dof in self.acceleration[node]:
						write_to_csv['acceleration'][node][dof] = self.acceleration[node][dof]
				if 0 in self.acceleration:
					write_to_csv['acceleration'][0] = {}
					for dof in self.acceleration[0]:
						write_to_csv['acceleration'][0][dof] = self.acceleration[0][dof]
			for node in self.frf_accel:
				if node in text_nodes and 'frf_accel' in text_result:
					if has_frf == False:
						has_frf = True
					if 'frf_accel' not in write_to_csv:
						write_to_csv['frf_accel'] = {}
					if node not in write_to_csv['frf_accel']:
						write_to_csv['frf_accel'][node] = {}
					for dof in self.frf_accel[node]:
						write_to_csv['frf_accel'][node][dof] = self.frf_accel[node][dof]

			if os.path.exists(filename+'.csv'):
				print('\n\tOverwriting '+filename+'.csv')
			fobj = open(filename+'.csv', 'w')
			if has_time:
				fobj.write('time')
			if has_frf:
				if has_time:
					fobj.write(',freq')
				else:
					fobj.write('freq')
			for res in write_to_csv:
				if res in text_result:
					for node in write_to_csv[res]:
						if node in text_nodes or node == 0:
							for dof in write_to_csv[res][node]:
								fobj.write(','+res+'_node_'+str(node)+'_'+dof)
			fobj.write('\n')
			n_f = 0
			if hasattr(self,'f'):
				n_f = len(self.f)
			for n in range(self.n):
				if has_time:
						fobj.write(str(self.t[n]))
				if has_frf:
					if has_time:
						if n < n_f:
							fobj.write(','+str(self.f[n]))
						else:
							fobj.write(',---')
					else:
						if n < n_f:
							fobj.write(str(self.f[n]))
						else:
							fobj.write('---')
				for res in write_to_csv:
					for node in write_to_csv[res]:
						for dof in write_to_csv[res][node]:
							if res in ['displacement', 'velocity', 'acceleration']:
								fobj.write(','+str(write_to_csv[res][node][dof][n]))
							else:
								if n < n_f:
									fobj.write(','+str(write_to_csv[res][node][dof]['MAGN'][n]))
								else:
									fobj.write(',---')
				fobj.write('\n')
			fobj.close()






