# -*- coding: utf-8 -*-
"""OpenGL display of displacement boundary glyphs (direction cones)."""

import math
import numpy as np

from OpenGL.GL import *
from OpenGL.GLU import *

# RGB for displacement BC cones (blue)
BC_CONE_COLOR = (0.25, 0.55, 0.95)


def dof_direction_vector(dof):
	'''Unit vector for translational DOF 1=x, 2=y, 3=z.'''
	if dof == 1:
		return np.array([1.0, 0.0, 0.0], dtype=np.float64)
	if dof == 2:
		return np.array([0.0, 1.0, 0.0], dtype=np.float64)
	if dof == 3:
		return np.array([0.0, 0.0, 1.0], dtype=np.float64)
	return np.array([0.0, 0.0, 1.0], dtype=np.float64)


def _rotation_matrix_z_to_vector(direction):
	'''Return 4x4 column-major matrix (OpenGL) rotating +Z onto direction.'''
	d = np.asarray(direction, dtype=np.float64)
	n = np.linalg.norm(d)
	if n < 1e-16:
		return np.eye(4, dtype=np.float32)
	d = d / n
	z = np.array([0.0, 0.0, 1.0])
	if np.linalg.norm(np.cross(z, d)) < 1e-8:
		if np.dot(z, d) > 0:
			return np.eye(4, dtype=np.float32)
		# 180 deg about X
		return np.array([
			[1, 0, 0, 0],
			[0, -1, 0, 0],
			[0, 0, -1, 0],
			[0, 0, 0, 1],
		], dtype=np.float32)

	axis = np.cross(z, d)
	axis = axis / np.linalg.norm(axis)
	angle = math.acos(float(np.clip(np.dot(z, d), -1.0, 1.0)))
	c = math.cos(angle)
	s = math.sin(angle)
	t = 1.0 - c
	x, y, zc = axis
	m = np.array([
		[t * x * x + c, t * x * y - s * zc, t * x * zc + s * y, 0],
		[t * x * y + s * zc, t * y * y + c, t * y * zc - s * x, 0],
		[t * x * zc - s * y, t * y * zc + s * x, t * zc * zc + c, 0],
		[0, 0, 0, 1],
	], dtype=np.float32)
	return m


def _face_centroid(face):
	if getattr(face, 'centroid_np', None) is not None:
		c = np.asarray(face.centroid_np, dtype=np.float64).ravel()
		if c.size >= 3:
			return c[:3]
	gm = getattr(face, 'g_mesh', None) or {}
	nodes = gm.get('nodes') or {}
	if nodes:
		pts = np.array([nodes[k] for k in nodes], dtype=np.float64)
		return np.mean(pts, axis=0)
	return np.zeros(3, dtype=np.float64)


def _boundary_face_list(geometry):
	'''Normalize displacement BC geometry to a list of face records.'''
	if not geometry:
		return []
	if geometry.get('entity') == 'faces':
		return list(geometry.get('faces') or [])
	if geometry.get('face_id') is not None:
		return [geometry]
	return []


def displacement_glyphs_for_boundary(boundary, part, length_scale):
	'''
	Yield (origin, direction, length) for each locked translational DOF on a face BC.
	'''
	for fgeom in _boundary_face_list(boundary.geometry):
		if fgeom.get('part_name') != part.name:
			continue
		fid = fgeom.get('face_id')
		face = part.faces.get(fid)
		if face is None:
			continue
		origin = _face_centroid(face)
		length = max(float(length_scale), 1e-6) / 3.0
		for dof in boundary.DOFs:
			if dof not in (1, 2, 3):
				continue
			yield origin, dof_direction_vector(dof), length


def _draw_cone(origin, direction, length, base_radius):
	'''Cone tip at application point; base extends outward along -direction.'''
	glPushMatrix()
	glTranslatef(float(origin[0]), float(origin[1]), float(origin[2]))
	m = _rotation_matrix_z_to_vector(direction)
	glMultMatrixf(m.T.flatten())
	glTranslatef(0.0, 0.0, -float(length))
	quad = gluNewQuadric()
	gluQuadricNormals(quad, GLU_SMOOTH)
	gluCylinder(quad, base_radius, 0.0, length, 18, 4)
	gluDisk(quad, 0.0, base_radius, 18, 1)
	gluDeleteQuadric(quad)
	glPopMatrix()


def build_boundary_display_list(part, boundaries, length_scale=None):
	'''
	Compile an OpenGL display list of displacement cones for ``part``.
	``boundaries`` is an iterable of :class:`Displacement` with face geometry on this part.
	'''
	if length_scale is None:
		length_scale = max(getattr(part, 'view_radius', 1.0) * 0.12, 0.5)
	base_radius = length_scale * 0.22

	dl = glGenLists(1)
	glNewList(dl, GL_COMPILE)
	glDisable(GL_CULL_FACE)
	glDisable(GL_LIGHTING)
	glColor3f(BC_CONE_COLOR[0], BC_CONE_COLOR[1], BC_CONE_COLOR[2])
	for boundary in boundaries:
		for origin, direction, length in displacement_glyphs_for_boundary(
				boundary, part, length_scale):
			_draw_cone(origin, direction, length, base_radius)
	glEndList()
	return dl
