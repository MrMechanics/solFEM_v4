#
#
#	modesio.py
#  -----------
#
#	Pickle-based *.mod package for Eigenmodes → ModalDynamic handoff.
#	Stores mass-normalized modes, K/M partitions, and base-motion
#	transforms so ModalDynamic can skip the eigen solve.
#

import os
import pickle

import numpy as np
import scipy.sparse as sp


MOD_VERSION = 1


def buildFingerprint(solution):
	'''Mesh / BC fingerprint used to refuse mismatched *.mod loads.'''
	return {
		'nDOFs': solution.mesh.nDOFs,
		'nNodes': len(solution.mesh.nodes),
		'nElements': len(solution.mesh.elements),
		'fixedDOFs': tuple(sorted(solution.fixedDOFs.keys())),
		'boundary_names': tuple(sorted(solution.boundaries.keys())),
		'constraint_names': tuple(sorted(solution.constraints.keys())),
		'nMPCs': len(getattr(solution, 'MPCs', {})),
	}


def fingerprintsMatch(a, b):
	if a is None or b is None:
		return False
	keys = ('nDOFs', 'nNodes', 'nElements', 'fixedDOFs',
			'boundary_names', 'constraint_names', 'nMPCs')
	for key in keys:
		if a.get(key) != b.get(key):
			return False
	return True


def computeBaseMotionTransforms(solution):
	'''
	Build T1, T2, m_w2 from partitioned K/M for base-acceleration ModalDynamic.
	Uses free-base partitions already on the Eigenmodes (or ModalDynamic) solution.
	'''
	N = len(solution.fixedDOFs)

	if N == 0:
		solution.T1 = None
		solution.T2 = None
		solution.m_w2 = None
		solution.m_ww = None
		solution.k_ww = None
		return

	if not hasattr(solution, 'K_12') or not hasattr(solution, 'M_12'):
		solution.T1 = None
		solution.T2 = None
		solution.m_w2 = None
		return

	M = solution.K_11.shape[0]
	from pardisolu import solve_multi_rhs
	solution.T1 = solve_multi_rhs(solution.K_11, -solution.K_12)
	T2 = sp.diags(np.ones(M), 0).tocsc()
	solution.T2 = T2

	if N > 1:
		TT_1 = sp.diags(np.ones(N), 0).tocsc()
	else:
		TT_1 = sp.diags(np.array([1.]), 0).tocsc()
	TT_0 = sp.csc_matrix((N, M))
	TT = sp.vstack([sp.hstack([TT_1, TT_0]), sp.hstack([solution.T1, solution.T2])])

	M_q = sp.vstack([sp.hstack([solution.M_22, solution.M_12.T]),
					 sp.hstack([solution.M_12, solution.M_11])])
	m_q = TT.T.dot(M_q.dot(TT))
	m_w2 = m_q[range(N)][:, range(N, m_q.shape[0])]
	solution.m_w2 = m_w2.T
	solution.m_ww = m_q[range(N, m_q.shape[0])][:, range(N, m_q.shape[0])]

	K_q = sp.vstack([sp.hstack([solution.K_22, solution.K_12.T]),
					 sp.hstack([solution.K_12, solution.K_11])])
	k_q = TT.T.dot(K_q.dot(TT))
	solution.k_ww = k_q[range(N, m_q.shape[0])][:, range(N, m_q.shape[0])]


def _sparse_or_none(mat):
	if mat is None:
		return None
	if sp.issparse(mat):
		return mat.tocsc()
	return mat


def buildModPackage(solution, source_sol_name):
	'''Assemble the dict written to a *.mod pickle.'''
	if getattr(solution, 'needBaseMotion', True) and getattr(solution, 'T1', None) is None:
		computeBaseMotionTransforms(solution)
	n_modes = len(solution.eigenvalues)
	pkg = {
		'version': MOD_VERSION,
		'source_sol': source_sol_name,
		'eigen_solution_name': solution.name,
		'n_modes': n_modes,
		'eigenvalues': np.asarray(solution.eigenvalues).copy(),
		'eigenfrequencies': list(solution.eigenfrequencies),
		'X': np.asarray(solution.X).copy(),
		'eigenvectors': np.asarray(solution.eigenvectors).copy(),
		'index11': list(solution.index11),
		'fixedDOFs': dict(solution.fixedDOFs),
		'nDOFs': solution.mesh.nDOFs,
		'nMPCs': len(solution.MPCs),
		'K_11': _sparse_or_none(getattr(solution, 'K_11', None)),
		'K_12': _sparse_or_none(getattr(solution, 'K_12', None)),
		'K_22': _sparse_or_none(getattr(solution, 'K_22', None)),
		'M_11': _sparse_or_none(getattr(solution, 'M_11', None)),
		'M_12': _sparse_or_none(getattr(solution, 'M_12', None)),
		'M_22': _sparse_or_none(getattr(solution, 'M_22', None)),
		'T1': _sparse_or_none(getattr(solution, 'T1', None)),
		'T2': _sparse_or_none(getattr(solution, 'T2', None)),
		'm_w2': _sparse_or_none(getattr(solution, 'm_w2', None)),
		'fingerprint': buildFingerprint(solution),
	}
	return pkg


def writeModFile(solution, basename):
	'''
	Write <basename>.mod next to the run (same stem as *.out / *.res).
	basename is FEModel.name (no extension).
	'''
	path = basename + '.mod'
	if os.path.exists(path):
		print('\tOverwriting modes file ' + path)
	pkg = buildModPackage(solution, basename)
	with open(path, 'wb') as f:
		pickle.dump(pkg, f, protocol=pickle.HIGHEST_PROTOCOL)
	print('\tWrote modes package: ' + path + ' (%d modes)' % pkg['n_modes'])
	return pkg


def modPathFromEigensol(eigensol_path):
	'''Resolve sibling *.mod path from an EIGENSOL *.sol path.'''
	stem, ext = os.path.splitext(eigensol_path)
	if ext.lower() != '.sol':
		# allow passing a stem or accidental .mod
		if ext.lower() == '.mod':
			return eigensol_path
		stem = eigensol_path
	return stem + '.mod'


def loadModFile(path):
	'''Load and lightly validate a *.mod pickle.'''
	if not os.path.exists(path):
		raise FileNotFoundError(path)
	with open(path, 'rb') as f:
		pkg = pickle.load(f)
	if not isinstance(pkg, dict) or 'version' not in pkg:
		raise ValueError('Invalid *.mod file (not a modes package): ' + path)
	if pkg.get('version') != MOD_VERSION:
		raise ValueError('Unsupported *.mod version %s in %s (expected %d)' %
						 (pkg.get('version'), path, MOD_VERSION))
	for key in ('eigenvalues', 'eigenfrequencies', 'X', 'eigenvectors',
				'fingerprint', 'n_modes', 'M_11'):
		if key not in pkg:
			raise ValueError('*.mod file missing required key %r: %s' % (key, path))
	return pkg


def truncatePackage(pkg, n_modes):
	'''Return a shallow-copied package truncated to the first n_modes.'''
	if n_modes > pkg['n_modes']:
		raise ValueError(
			'Requested MODESHAPES=%d exceeds modes stored in *.mod (%d)' %
			(n_modes, pkg['n_modes']))
	if n_modes == pkg['n_modes']:
		return pkg
	out = dict(pkg)
	out['n_modes'] = n_modes
	out['eigenvalues'] = np.asarray(pkg['eigenvalues'])[:n_modes].copy()
	out['eigenfrequencies'] = list(pkg['eigenfrequencies'][:n_modes])
	out['X'] = np.asarray(pkg['X'])[:, :n_modes].copy()
	out['eigenvectors'] = np.asarray(pkg['eigenvectors'])[:, :n_modes].copy()
	return out


def applyModPackage(solution, pkg, n_modes=None):
	'''
	Attach modes / partitions / transforms from a *.mod package onto a
	ModalDynamic (or Eigenmodes) solution instance. Validates fingerprint
	against the current solution after BC application.
	'''
	if n_modes is None:
		n_modes = pkg['n_modes']
	pkg = truncatePackage(pkg, n_modes)

	fp = buildFingerprint(solution)
	if not fingerprintsMatch(fp, pkg.get('fingerprint')):
		raise ValueError(
			'*.mod fingerprint does not match this ModalDynamic mesh/boundaries.\n'
			'\t*.mod fixed DOFs / mesh from Eigenmodes solution %r\n'
			'\tcurrent solution: %r' %
			(pkg.get('eigen_solution_name'), solution.name))

	solution.eigenvalues = np.asarray(pkg['eigenvalues']).copy()
	solution.eigenfrequencies = list(pkg['eigenfrequencies'])
	solution.X = np.asarray(pkg['X']).copy()
	solution.eigenvectors = np.asarray(pkg['eigenvectors']).copy()
	solution.nModes = pkg['n_modes']

	# Prefer partitions from package (needed for ICs / base motion consistency)
	for attr in ('K_11', 'K_12', 'K_22', 'M_11', 'M_12', 'M_22', 'T1', 'T2', 'm_w2'):
		if attr in pkg and pkg[attr] is not None:
			setattr(solution, attr, pkg[attr])

	# Rebuild only for enforced support motion. A Gravity load uses Phi^T F
	# and must not pay for one static solution per fixed DOF.
	if (getattr(solution, 'hasBaseMotion', False)
			and getattr(solution, 'm_w2', None) is None
			and len(solution.fixedDOFs) > 0):
		computeBaseMotionTransforms(solution)

	solution.modesFromModFile = True
	return solution


def packageFromSolution(solution):
	'''Build an in-memory package from a live Eigenmodes solution (same-sol reuse).'''
	return buildModPackage(solution, getattr(solution, '_source_sol_name', solution.name))
