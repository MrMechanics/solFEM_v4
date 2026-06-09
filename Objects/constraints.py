#
#
#	constraints.py
#  ---------------
#
#	This file holds the constraint objects. They take input about 
#	constraints from the FEModel objects and sets up lagrange
#	multipliers on the appropriate degrees of freedom.
#


import numpy as np

from nodes import node_xyz


def touchlock_min_gap_points(points_a, points_b):
	"""Minimum distance between two lists of (x, y, z) points."""
	if not points_a or not points_b:
		return float('inf')
	a = np.asarray(points_a, dtype=np.float64)
	b = np.asarray(points_b, dtype=np.float64)
	d2 = np.sum((a[:, None, :] - b[None, :, :]) ** 2, axis=2)
	return float(np.sqrt(np.min(d2)))


def _touchlock_within_tolerance(distance, tolerance):
	"""True if *distance* is within *tolerance* (includes a tiny margin for float error)."""
	tol = float(tolerance)
	if tol <= 0.0:
		return False
	d = float(distance)
	eps = max(1e-9, 1e-12 * max(abs(tol), 1.0))
	return d <= tol + eps


def touchlock_count_pairs_at_tolerance(points_a, points_b, tolerance):
	"""Count one-to-one TouchLock pairs (same rules as :meth:`TouchLock.setupNodePairs`)."""
	pairs, _min_d, _max_d = _touchlock_pair_points(
		list(range(len(points_a))),
		list(range(len(points_a), len(points_a) + len(points_b))),
		points_a,
		points_b,
		float(tolerance),
	)
	return len(pairs)


def _touchlock_candidate_pairs(ids_a, ids_b, coords, tolerance):
	"""
	All node pairs within *tolerance*, as ``(distance, id_a, id_b)``.

	Uses ``cKDTree.query_ball_point`` when SciPy is available.
	"""
	tol = float(tolerance)
	candidates = []

	try:
		from scipy.spatial import cKDTree
		ids_b_list = [int(ib) for ib in ids_b]
		pts_b = np.array([coords[ib] for ib in ids_b_list], dtype=np.float64)
		tree_b = cKDTree(pts_b)
		for ia in ids_a:
			ia = int(ia)
			pa = coords[ia]
			for j in tree_b.query_ball_point(pa, tol):
				ib = ids_b_list[int(j)]
				d = float(np.linalg.norm(pa - coords[ib]))
				if _touchlock_within_tolerance(d, tol):
					candidates.append((d, ia, ib))
		return candidates
	except ImportError:
		pass

	for ia in ids_a:
		ia = int(ia)
		pa = coords[ia]
		for ib in ids_b:
			ib = int(ib)
			d = float(np.linalg.norm(pa - coords[ib]))
			if _touchlock_within_tolerance(d, tol):
				candidates.append((d, ia, ib))
	return candidates


def _touchlock_pair_points(ids_a, ids_b, points_a, points_b, tolerance):
	"""
	One-to-one pairing between two node clouds within *tolerance*.

	Collects all candidate pairs closer than *tolerance*, sorts by distance,
	and greedily accepts pairs so each node on A and B is used at most once
	(closest pairs first).

	Returns ``(pairs_dict, min_gap, max_gap)`` where *pairs_dict* maps
	``0..n-1`` -> ``[id_a, id_b]``.
	"""
	if not ids_a or not ids_b:
		return {}, float('inf'), 0.0

	tol = float(tolerance)
	if tol <= 0.0:
		return {}, float('inf'), 0.0

	coords = {}
	for nid, pt in zip(ids_a, points_a):
		coords[int(nid)] = np.asarray(pt, dtype=np.float64)
	for nid, pt in zip(ids_b, points_b):
		coords[int(nid)] = np.asarray(pt, dtype=np.float64)

	all_d = []
	for ia in ids_a:
		pa = coords[int(ia)]
		for ib in ids_b:
			all_d.append(float(np.linalg.norm(pa - coords[int(ib)])))
	min_gap = min(all_d) if all_d else float('inf')
	max_gap = max(all_d) if all_d else 0.0

	candidates = _touchlock_candidate_pairs(ids_a, ids_b, coords, tol)
	candidates.sort(key=lambda item: item[0])

	used_a = set()
	used_b = set()
	pairs = {}
	idx = 0
	for d, ia, ib in candidates:
		if ia in used_a or ib in used_b:
			continue
		pairs[idx] = [int(ia), int(ib)]
		used_a.add(ia)
		used_b.add(ib)
		idx += 1

	return pairs, min_gap, max_gap


def _touchlock_expand_nodesets(mesh, nodeset1, nodeset2, tolerance):
	"""
	Expand contact nodesets to include all exterior mesh nodes within *tolerance*
	of the opposite side. The solver mesh now only contains element-referenced
	nodes, so every node here has stiffness; expanding gives more constraint ties
	and reduces the risk of rigid-body motion at the interface.
	"""
	seed_a = {int(n) for n in nodeset1}
	seed_b = {int(n) for n in nodeset2}
	if not seed_a or not seed_b:
		return sorted(seed_a), sorted(seed_b)

	# Collect all boundary (surface) nodes from the mesh via TET faces
	try:
		from gmsh_mesher import boundary_triangles_from_mesh
		boundary = set()
		for a, b, c in boundary_triangles_from_mesh(mesh):
			boundary.update((int(a), int(b), int(c)))
	except Exception:
		# Fallback: just use all mesh nodes as candidates
		boundary = set(mesh.nodes.keys())

	def coords_for(nids):
		return {int(n): np.asarray(node_xyz(mesh.nodes[int(n)]), dtype=np.float64)
				for n in nids if int(n) in mesh.nodes}

	ca = coords_for(seed_a)
	cb = coords_for(seed_b)
	tol = float(tolerance)

	try:
		from scipy.spatial import cKDTree
		tree_b = cKDTree(np.array(list(cb.values())))
		tree_a = cKDTree(np.array(list(ca.values())))

		expanded_a = set(seed_a)
		for nid in boundary:
			if nid in expanded_a:
				continue
			node = mesh.nodes.get(int(nid))
			if node is None:
				continue
			pt = np.asarray(node_xyz(node), dtype=np.float64)
			d, _ = tree_b.query(pt, k=1, distance_upper_bound=tol)
			if np.isfinite(d) and d <= tol:
				expanded_a.add(int(nid))

		expanded_b = set(seed_b)
		for nid in boundary:
			if nid in expanded_b:
				continue
			node = mesh.nodes.get(int(nid))
			if node is None:
				continue
			pt = np.asarray(node_xyz(node), dtype=np.float64)
			d, _ = tree_a.query(pt, k=1, distance_upper_bound=tol)
			if np.isfinite(d) and d <= tol:
				expanded_b.add(int(nid))
		return sorted(expanded_a), sorted(expanded_b)
	except ImportError:
		pass

	expanded_a = set(seed_a)
	expanded_b = set(seed_b)
	for nid in boundary:
		node = mesh.nodes.get(int(nid))
		if node is None:
			continue
		pt = np.asarray(node_xyz(node), dtype=np.float64)
		if nid not in expanded_a:
			for pb in cb.values():
				if float(np.linalg.norm(pt - pb)) <= tol:
					expanded_a.add(int(nid))
					break
		if nid not in expanded_b:
			for pa in ca.values():
				if float(np.linalg.norm(pt - pa)) <= tol:
					expanded_b.add(int(nid))
					break
	return sorted(expanded_a), sorted(expanded_b)


def touchlock_build_node_pairs(mesh, nodeset1, nodeset2, tolerance):
	"""Build TouchLock node pairs on a meshed model (solver global node ids)."""
	ids_a, ids_b = _touchlock_expand_nodesets(
		mesh, nodeset1, nodeset2, tolerance)
	points_a = [node_xyz(mesh.nodes[n]) for n in ids_a]
	points_b = [node_xyz(mesh.nodes[n]) for n in ids_b]
	pairs, min_gap, max_gap = _touchlock_pair_points(
		ids_a, ids_b, points_a, points_b, tolerance)
	return pairs, min_gap, max_gap


def apply_touchlock_penalty_to_stiffness(mesh, constraint, penalty_scale=1e6):
	"""
	Tie paired nodes with stiff penalty springs on ``mesh.K`` (no Lagrange DOFs).

	Avoids the indefinite saddle-point system that often makes ``spsolve`` fail
	on large TouchLock models with non-matching interface meshes.
	"""
	import scipy.sparse as sp

	if not getattr(constraint, 'nodePairs', None):
		return
	K = mesh.K
	if K is None:
		return
	if not sp.issparse(K):
		K = sp.csr_matrix(K)
	diag = np.abs(K.diagonal())
	pos = diag[diag > 1e-30]
	ref = float(np.median(pos)) if len(pos) else 1.0
	kpen = float(penalty_scale) * ref

	rows, cols, data = [], [], []
	for _idx, pair in constraint.nodePairs.items():
		n1, n2 = int(pair[0]), int(pair[1])
		for dof in range(6):
			if constraint.NFS[dof] != 1:
				continue
			if mesh.nodes[n1].NFS[dof] != 1 or mesh.nodes[n2].NFS[dof] != 1:
				continue
			i = int(mesh.NFMT[n1] + dof)
			j = int(mesh.NFMT[n2] + dof)
			if i == j:
				continue
			rows.extend([i, i, j, j])
			cols.extend([i, j, i, j])
			data.extend([kpen, -kpen, -kpen, kpen])
	if not rows:
		return
	P = sp.coo_matrix(
		(data, (rows, cols)), shape=(mesh.nDOFs, mesh.nDOFs)).tocsr()
	mesh.K = K + P
	print(
		'\t  TouchLock penalty ties added (scale %.3g × median K diagonal).'
		% penalty_scale)


def report_touchlock_after_pairing(constraint, mesh):
	"""
	Print diagnostics and raise if a TouchLock constraint cannot tie the parts.
	"""
	n_pairs = len(getattr(constraint, 'nodePairs', {}) or {})
	min_gap = float(getattr(constraint, 'min_interface_gap', float('inf')))
	tol = float(getattr(constraint, 'tolerance', 0.0))
	n_a = len(getattr(constraint, 'nodeset1', []) or [])
	n_b = len(getattr(constraint, 'nodeset2', []) or [])

	print(
		'\n\tTouchLock "%s": %d node pair(s), tolerance %g, '
		'closest approach %g (%d + %d contact seed nodes on faces)'
		% (constraint.name, n_pairs, tol, min_gap, n_a, n_b))
	geom = constraint.geometry if isinstance(constraint.geometry, dict) else {}
	if geom.get('expand_nodesets') and getattr(constraint, '_expanded_nodeset1', None) is not None:
		print(
			'\t  (expanded to %d + %d exterior nodes within tolerance)'
			% (len(constraint._expanded_nodeset1), len(constraint._expanded_nodeset2))
		)

	if n_pairs == 0:
		raise RuntimeError(
			'TouchLock "%s": no node pairs within tolerance %g. '
			'The closest distance between the two contact nodesets is %g. '
			'Increase the pairing tolerance or reposition the parts so the '
			'contact faces meet (median gap on this model is often much '
			'larger than the minimum).'
			% (constraint.name, tol, min_gap))

	if min_gap > tol * 0.999:
		print(
			'\n\tWARNING: TouchLock tolerance is barely above the minimum gap '
			'(%g). Very few nodes may pair; consider a larger tolerance or '
			'finer contact meshing.\n' % min_gap)

	if n_pairs < min(n_a, n_b) // 2:
		print(
			'\n\tWARNING: TouchLock paired only %d of roughly %d contact nodes. '
			'The connection may be too weak and the stiffness matrix can become '
			'singular. Increase tolerance, improve face alignment, or refine '
			'the mesh at the interface.\n'
			% (n_pairs, min(n_a, n_b)))


class Constraint(object):
	'''
Base class for constraints.
'''
	def __init__(self,name,nodeset1,nodeset2,DOFs):
		self.name = name
		self.nodeset1 = nodeset1
		self.nodeset2 = nodeset2
		self.NFS = [0,0,0,0,0,0]
		for dof in range(6):
			if dof+1 in DOFs:
				self.NFS[dof] = 1


	def lagrangeMultipliers(self,mesh):
		'''
	Set up a dictionary with lagrange multiplier
	pairs to be added to the global stiffness matrix.
	NFMT = node freedom map table
	'''
		self.lagrange = {}
		lagrange_count = 0
		compatibility_warning = False
		for nodes in range(len(self.nodePairs)):
			compatibility = False
			if mesh.nodes[self.nodePairs[nodes][0]].NFS == mesh.nodes[self.nodePairs[nodes][1]].NFS:
				compatibility = True
			if compatibility == False and compatibility_warning == False:
				print('\n\tWARNING!!! \n\tNodes', self.nodePairs[nodes][0], 'and', self.nodePairs[nodes][1],
					  'do not have the same number of degrees of freedom.')
				print('\tUser may have to put fixed boundary conditions on free DOFs manually.\n')
				compatibility_warning = True
			for dof in range(6):
				if mesh.nodes[self.nodePairs[nodes][1]].NFS[dof] == 1 and self.NFS[dof] == 1:
					self.lagrange[lagrange_count] = [mesh.NFMT[self.nodePairs[nodes][0]]+dof, \
													 mesh.NFMT[self.nodePairs[nodes][1]]+dof]
					lagrange_count += 1





class TouchLock(Constraint):
	'''
Class for locking one set of nodes to another.

	Nodes on side A and B are paired one-to-one: among all pairs closer
	than *tolerance*, the shortest distances are accepted first so each
	node is tied to at most one partner. This avoids duplicate ties on
	one node and the old all-pairs-in-a-ball search.

``geometry`` links the constraint to assembly faces for display and
remeshing, e.g. ``{'side_a': {...}, 'side_b': {...}}``.
``glyph_points`` holds world-space (x,y,z) samples for the viewer.
'''
	def __init__(self, name, nodeset1, nodeset2, DOFs, tolerance, geometry=None, method='lagrange'):
		super(TouchLock, self).__init__(
			name,
			list(nodeset1) if nodeset1 else [],
			list(nodeset2) if nodeset2 else [],
			DOFs,
		)
		self.tolerance = float(tolerance)
		self.geometry = dict(geometry) if geometry else {}
		self.type = 'TouchLock'
		m = str(method or 'lagrange').strip().lower()
		if m not in ('lagrange', 'penalty'):
			m = 'lagrange'
		self.method = m
		self.glyph_points = []
		self.min_interface_gap = float('inf')
		self.nodePairs = {}


	def setupNodePairs(self, mesh):
		'''One-to-one pairing within tolerance for Lagrange multipliers.'''
		geom = self.geometry if isinstance(self.geometry, dict) else {}
		# Keep TouchLock constrained to the user-selected interface by default.
		# Expanding to nearby exterior nodes can unintentionally "grab" adjacent
		# faces on assemblies where several surfaces are within tolerance.
		use_expansion = bool(geom.get('expand_nodesets', False))
		if use_expansion:
			self._expanded_nodeset1, self._expanded_nodeset2 = _touchlock_expand_nodesets(
				mesh, self.nodeset1, self.nodeset2, self.tolerance)
		else:
			self._expanded_nodeset1 = sorted({int(n) for n in self.nodeset1})
			self._expanded_nodeset2 = sorted({int(n) for n in self.nodeset2})
		points_a = [node_xyz(mesh.nodes[n]) for n in self._expanded_nodeset1]
		points_b = [node_xyz(mesh.nodes[n]) for n in self._expanded_nodeset2]
		self.nodePairs, self.min_interface_gap, _max_gap = _touchlock_pair_points(
			self._expanded_nodeset1,
			self._expanded_nodeset2,
			points_a,
			points_b,
			self.tolerance,
		)





class NodeLock(Constraint):
	'''
Class for locking a set of nodes to
one specified node.
'''
	def __init__(self,name,nodeset1,nodeset2,DOFs):
		super(NodeLock,self).__init__(name,nodeset1,nodeset2,DOFs)


	def setupNodePairs(self,mesh):
		'''
	Set up a dictionary with all nodepairs that will
	be used to set up the lagrange multipliers.
	'''
		self.nodePairs = {}
		pair = 0
		for node1 in self.nodeset1:
			for node2 in self.nodeset2:
				self.nodePairs[pair] = [node1, node2]
				pair += 1





