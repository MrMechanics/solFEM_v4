# -*- coding: utf-8 -*-
"""OpenGL display of FEM constraint glyphs (touchLock surface markers)."""

import numpy as np

from OpenGL.GL import *

# Orange markers on locked face pairs
TOUCHLOCK_COLOR = (1.0, 0.55, 0.12)


def transform_point_column_major(m, local_pt):
	"""Apply 4x4 column-major (OpenGL) transform to a 3D point."""
	x, y, z = float(local_pt[0]), float(local_pt[1]), float(local_pt[2])
	return np.array([
		m[0] * x + m[4] * y + m[8] * z + m[12],
		m[1] * x + m[5] * y + m[9] * z + m[13],
		m[2] * x + m[6] * y + m[10] * z + m[14],
	], dtype=np.float64)


def display_sample_points_on_face(face, max_points=84):
	"""
	Sample points spread over the CAD face tessellation (``face.g_mesh``).

	Uses triangle centroids when available so markers cover the face interior,
	not only edge/iso-curve polyline nodes (common on cylindrical surfaces).
	"""
	pts = []
	gm = getattr(face, 'g_mesh', None) or {}
	nodes = gm.get('nodes') or {}
	elements = gm.get('elements') or {}

	if elements and nodes:
		for elm in elements.values():
			try:
				p0 = np.array(nodes[elm[0]][:3], dtype=np.float64)
				p1 = np.array(nodes[elm[1]][:3], dtype=np.float64)
				p2 = np.array(nodes[elm[2]][:3], dtype=np.float64)
				pts.append((p0 + p1 + p2) / 3.0)
			except (KeyError, TypeError, IndexError):
				continue
	if not pts and nodes:
		for p in nodes.values():
			pts.append(np.array(p[:3], dtype=np.float64))
	if len(pts) > max_points:
		idx = np.linspace(0, len(pts) - 1, max_points, dtype=int)
		pts = [pts[i] for i in idx]
	return pts


def sample_points_on_face_surface(part, face, max_points=28):
	"""
	Sample up to ``max_points`` positions on a face (part-local coordinates).

	Uses meshed surface nodes when available, otherwise CAD tessellation nodes.
	"""
	pts = []
	fm = getattr(face, 'mesh', None) or {}
	mesh_nodes = fm.get('nodes') or {}
	if mesh_nodes and part.mesh:
		for nt in mesh_nodes:
			if nt in part.mesh.nodes:
				c = part.mesh.nodes[nt].coord
				pts.append(np.array([float(c[0]), float(c[1]), float(c[2])], dtype=np.float64))
			elif nt in mesh_nodes:
				p = mesh_nodes[nt]
				pts.append(np.array([float(p[0]), float(p[1]), float(p[2])], dtype=np.float64))
	if not pts:
		gm = getattr(face, 'g_mesh', None) or {}
		for p in (gm.get('nodes') or {}).values():
			pts.append(np.array(p[:3], dtype=np.float64))
	if len(pts) > max_points:
		idx = np.linspace(0, len(pts) - 1, max_points, dtype=int)
		pts = [pts[i] for i in idx]
	return pts


def world_glyph_points_for_touchlock(model, constraint):
	"""Rebuild scattered world-space marker points for a TouchLock constraint."""
	geom = getattr(constraint, 'geometry', {}) or {}
	glyph = []
	for side_key in ('side_a', 'side_b'):
		side = geom.get(side_key) or {}
		iid = side.get('instance_id')
		fid = side.get('face_id')
		pname = side.get('part_name')
		if iid is None or fid is None or not pname:
			continue
		inst = next((i for i in model.part_instances if i.id == iid), None)
		part = model.parts.get(pname)
		if inst is None or part is None:
			continue
		face = part.faces.get(int(fid))
		if face is None:
			continue
		for local in display_sample_points_on_face(face):
			glyph.append(transform_point_column_major(inst.transform.m, local))
	return glyph


def collect_touchlock_glyph_points(model):
	pts = []
	for c in getattr(model, 'constraints', {}).values():
		if getattr(c, 'type', '') != 'TouchLock':
			continue
		glyph = world_glyph_points_for_touchlock(model, c)
		c.glyph_points = glyph
		for p in glyph:
			pts.append(np.asarray(p, dtype=np.float64).ravel()[:3])
	return pts


def build_constraint_display_list(model, point_size=7.0):
	"""Compile an OpenGL display list of orange points for all TouchLock constraints."""
	pts = collect_touchlock_glyph_points(model)
	if not pts:
		return None

	dl = glGenLists(1)
	glNewList(dl, GL_COMPILE)
	glDisable(GL_LIGHTING)
	glColor3f(TOUCHLOCK_COLOR[0], TOUCHLOCK_COLOR[1], TOUCHLOCK_COLOR[2])
	glPointSize(float(point_size))
	glBegin(GL_POINTS)
	for p in pts:
		glVertex3f(float(p[0]), float(p[1]), float(p[2]))
	glEnd()
	glEndList()
	return dl
