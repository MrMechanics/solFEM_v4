# -*- coding: utf-8 -*-
"""OpenGL glyphs for applied loads (red direction arrows)."""

import math
import numpy as np

from OpenGL.GL import *
from OpenGL.GLU import *

from constraint_display import display_sample_points_on_face, transform_point_column_major
from mesh_geometry import _face_descriptor

LOAD_ARROW_COLOR = (0.95, 0.2, 0.15)
_PUSH_DOT_EPS = 1e-6
_SHAFT_RADIUS_SCALE = 2.0 / 3.0


def _rotation_matrix_z_to_vector(direction):
	d = np.asarray(direction, dtype=np.float64)
	n = np.linalg.norm(d)
	if n < 1e-16:
		return np.eye(4, dtype=np.float32)
	d = d / n
	z = np.array([0.0, 0.0, 1.0])
	if np.linalg.norm(np.cross(z, d)) < 1e-8:
		if np.dot(z, d) > 0:
			return np.eye(4, dtype=np.float32)
		return np.array([
			[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, 1],
		], dtype=np.float32)
	axis = np.cross(z, d)
	axis = axis / np.linalg.norm(axis)
	angle = math.acos(float(np.clip(np.dot(z, d), -1.0, 1.0)))
	c, s = math.cos(angle), math.sin(angle)
	t = 1.0 - c
	x, y, zc = axis
	return np.array([
		[t * x * x + c, t * x * y - s * zc, t * x * zc + s * y, 0],
		[t * x * y + s * zc, t * y * y + c, t * y * zc - s * x, 0],
		[t * x * zc - s * y, t * y * zc + s * x, t * zc * zc + c, 0],
		[0, 0, 0, 1],
	], dtype=np.float32)


def _unit_direction(geometry):
	g = geometry or {}
	d = np.array(g.get('direction', [0.0, 0.0, -1.0]), dtype=np.float64)
	n = np.linalg.norm(d)
	if n < 1e-16:
		return np.array([0.0, 0.0, -1.0], dtype=np.float64)
	return d / n


def _part_solid_centroid(part):
	'''Reference point inside the part (mesh or geometry bounds).'''
	if part.mesh and part.mesh.nodes:
		pts = np.array([n.coord[:3] for n in part.mesh.nodes.values()], dtype=np.float64)
		return np.mean(pts, axis=0)
	if getattr(part, 'x_min', None) is not None:
		return np.array([
			0.5 * (part.x_min + part.x_max),
			0.5 * (part.y_min + part.y_max),
			0.5 * (part.z_min + part.z_max),
		], dtype=np.float64)
	if part.lines:
		pts = []
		for line in part.lines.values():
			for p in line.points:
				pts.append([p.x(), p.y(), p.z()])
		return np.mean(pts, axis=0)
	return np.zeros(3, dtype=np.float64)


def _orient_normal_outward(part, at_point, normal):
	'''Flip normal so it points from solid toward exterior free space.'''
	n = np.asarray(normal, dtype=np.float64)
	ln = np.linalg.norm(n)
	if ln < 1e-16:
		return None
	n = n / ln
	pos = np.asarray(at_point, dtype=np.float64).ravel()[:3]
	hint = pos - _part_solid_centroid(part)
	hln = np.linalg.norm(hint)
	if hln > 1e-12 and float(np.dot(n, hint)) < 0.0:
		n = -n
	return n


def _face_outward_normal(face, part, at_point):
	'''Unit normal pointing out of the solid at a surface location.'''
	pos = np.asarray(at_point, dtype=np.float64).ravel()[:3]
	nv = getattr(face, 'normal_v', None)
	if nv is not None:
		raw = np.array([nv.x(), nv.y(), nv.z()], dtype=np.float64)
	else:
		_, raw, _ = _face_descriptor(face)
		raw = np.asarray(raw, dtype=np.float64)
	return _orient_normal_outward(part, pos, raw)


def _edge_outward_normal(part, edge, at_point):
	'''Average outward normal of faces bounding an edge at a sample point.'''
	eid = int(getattr(edge, 'number', -1))
	pos = np.asarray(at_point, dtype=np.float64).ravel()[:3]
	normals = []
	for face in part.faces.values():
		if eid in face.edges:
			n = _face_outward_normal(face, part, pos)
			if n is not None:
				normals.append(n)
	if not normals:
		return None
	n = np.mean(normals, axis=0)
	ln = np.linalg.norm(n)
	if ln < 1e-16:
		return None
	return _orient_normal_outward(part, pos, n / ln)


def _point_outward_normal(part, point):
	'''Outward normal from the exterior face nearest the load point.'''
	pt = np.asarray(point, dtype=np.float64).ravel()[:3]
	best_d, best_n = float('inf'), None
	for face in part.faces.values():
		for sample in display_sample_points_on_face(face, max_points=48):
			d = float(np.linalg.norm(sample - pt))
			if d < best_d:
				best_d, best_n = d, _face_outward_normal(face, part, pt)
	return best_n


def _arrow_draw_origin(application, direction, length, outward_normal):
	'''
	Place arrow entirely outside the solid (along exterior normal n_out).

	Pull (force along +n_out): tail on surface, arrow points away from body.
	Push (force along -n_out): tip on surface, arrow points into body from outside.
	'''
	app = np.asarray(application, dtype=np.float64)
	d = np.asarray(direction, dtype=np.float64)
	ln = np.linalg.norm(d)
	if ln < 1e-16:
		return app
	d = d / ln
	if outward_normal is None:
		return app
	n = np.asarray(outward_normal, dtype=np.float64)
	nln = np.linalg.norm(n)
	if nln < 1e-16:
		return app
	n = n / nln
	dot = float(np.dot(d, n))
	if dot > _PUSH_DOT_EPS:
		# Pulling: tail at application, shaft extends outward.
		return app
	if dot < -_PUSH_DOT_EPS:
		# Pushing: tip at application, base outside along -force.
		return app - d * float(length)
	return app


def sample_points_on_line(line, max_points=20):
	pts = []
	for p in line.points:
		pts.append(np.array([p.x(), p.y(), p.z()], dtype=np.float64))
	if len(pts) < 2:
		return pts
	if len(pts) > max_points:
		idx = np.linspace(0, len(pts) - 1, max_points, dtype=int)
		pts = [pts[i] for i in idx]
	return pts


def sample_points_on_edge(edge, max_points=20):
	pts = []
	for line in edge.lines.values():
		pts.extend(sample_points_on_line(line, max_points=999))
	if len(pts) > max_points:
		idx = np.linspace(0, len(pts) - 1, max_points, dtype=int)
		pts = [pts[i] for i in idx]
	return pts


def _draw_arrow(origin, direction, length, shaft_radius, head_frac=0.35):
	'''Shaft + cone tip along direction from origin (solid red, both sides).'''
	d = np.asarray(direction, dtype=np.float64)
	n = np.linalg.norm(d)
	if n < 1e-16:
		return
	d = d / n
	head_len = length * head_frac
	shaft_len = max(length - head_len, length * 0.1)
	r = float(shaft_radius) * _SHAFT_RADIUS_SCALE
	head_base = r * 1.8
	glPushMatrix()
	glTranslatef(float(origin[0]), float(origin[1]), float(origin[2]))
	glMultMatrixf(_rotation_matrix_z_to_vector(d).T.flatten())
	quad = gluNewQuadric()
	gluQuadricNormals(quad, GLU_SMOOTH)
	gluQuadricOrientation(quad, GLU_OUTSIDE)
	glColor3f(LOAD_ARROW_COLOR[0], LOAD_ARROW_COLOR[1], LOAD_ARROW_COLOR[2])
	# Tail cap + shaft
	gluDisk(quad, 0.0, r, 12, 1)
	gluCylinder(quad, r, r, shaft_len, 12, 2)
	# Head cap at shaft end + cone
	glTranslatef(0.0, 0.0, float(shaft_len))
	gluDisk(quad, 0.0, r, 12, 1)
	gluCylinder(quad, head_base, 0.0, head_len, 12, 4)
	gluDeleteQuadric(quad)
	glPopMatrix()


def arrow_glyphs_for_load(load, part, length_scale=None):
	'''
	Yield (origin, direction, length, shaft_radius) in part-local coordinates.
	'''
	if length_scale is None:
		length_scale = max(getattr(part, 'view_radius', 1.0) * 0.1, 0.4)
	g = getattr(load, 'geometry', {}) or {}
	kind = g.get('kind')
	direction = _unit_direction(g)

	if kind == 'uniform':
		small_len = max(length_scale * 0.55, 0.15)
		rad = length_scale * 0.06
		for f in g.get('faces') or []:
			if f.get('part_name') != part.name:
				continue
			face = part.faces.get(int(f.get('face_id', -1)))
			if face is None:
				continue
			for app_pt in display_sample_points_on_face(face, max_points=36):
				fn = _face_outward_normal(face, part, app_pt)
				origin = _arrow_draw_origin(app_pt, direction, small_len, fn)
				yield origin, direction, small_len, rad
		for e in g.get('edges') or []:
			if e.get('part_name') != part.name:
				continue
			edge = part.edges.get(int(e.get('edge_id', -1)))
			if edge is None:
				continue
			for app_pt in sample_points_on_edge(edge, max_points=24):
				en = _edge_outward_normal(part, edge, app_pt)
				origin = _arrow_draw_origin(app_pt, direction, small_len, en)
				yield origin, direction, small_len, rad * 0.9

	elif kind == 'point':
		app_pt = np.array(g.get('local_point', [0, 0, 0]), dtype=np.float64)
		small_len = max(length_scale * 0.7, 0.2)
		rad = length_scale * 0.08
		pn = _point_outward_normal(part, app_pt)
		origin = _arrow_draw_origin(app_pt, direction, small_len, pn)
		yield origin, direction, small_len, rad

	elif kind == 'gravity':
		origin = _part_solid_centroid(part)
		big_len = max(length_scale * 1.4, 0.5)
		rad = length_scale * 0.14
		yield origin, direction, big_len, rad


def build_load_display_list(part, loads, length_scale=None):
	if length_scale is None:
		length_scale = max(getattr(part, 'view_radius', 1.0) * 0.1, 0.4)
	dl = glGenLists(1)
	glNewList(dl, GL_COMPILE)
	glDisable(GL_CULL_FACE)
	glDisable(GL_LIGHTING)
	glColor3f(LOAD_ARROW_COLOR[0], LOAD_ARROW_COLOR[1], LOAD_ARROW_COLOR[2])
	for load in loads:
		for origin, direction, length, rad in arrow_glyphs_for_load(
				load, part, length_scale):
			_draw_arrow(origin, direction, length, rad)
	glEndList()
	return dl


def world_arrow_glyphs_for_load(model, load, part, instance):
	'''World-space arrow tuples for one load on an instance.'''
	g = getattr(load, 'geometry', {}) or {}
	length_scale = max(getattr(part, 'view_radius', 1.0) * 0.1, 0.4)
	m = instance.transform.m if instance is not None else None
	out = []
	for origin, direction, length, rad in arrow_glyphs_for_load(load, part, length_scale):
		if m is not None:
			origin = transform_point_column_major(m, origin)
			direction = transform_point_column_major(m, direction) - transform_point_column_major(m, np.zeros(3))
			n = np.linalg.norm(direction)
			if n > 1e-16:
				direction = direction / n
		out.append((origin, direction, length, rad))
	return out
