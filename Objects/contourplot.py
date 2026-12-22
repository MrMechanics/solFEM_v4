#! /usr/bin/env python3
#
# Shared contour-plot helpers: rainbow colormap, 1D textures,
# and OpenGL emission of scalar-mapped vertices.
#

from OpenGL.GL import *
import numpy as np


RAINBOW_COLORS = [
    (0.0, 0.0, 1.0),
    (0.0, 0.333, 1.0),
    (0.0, 0.666, 1.0),
    (0.0, 1.0, 1.0),
    (0.0, 1.0, 0.666),
    (0.0, 1.0, 0.333),
    (0.0, 1.0, 0.0),
    (0.333, 1.0, 0.0),
    (0.666, 1.0, 0.0),
    (1.0, 1.0, 0.0),
    (1.0, 0.666, 0.0),
    (1.0, 0.333, 0.0),
    (1.0, 0.0, 0.0),
]

# Continuum face triangulation used for displacement / geometry-style plots
FACE_TRIS = {
    'TRI3N': [[0, 1, 2]],
    'SHELL3N': [[0, 1, 2]],
    'SHELL4N': [[0, 1, 3], [1, 2, 3]],
    'SHELL6N': [[0, 3, 5], [3, 1, 4], [4, 2, 5], [5, 3, 4]],
    'SHELL8N': [[0, 4, 7], [4, 1, 5], [4, 5, 7], [7, 5, 6], [5, 2, 6], [7, 6, 3]],
    'TRI6N': [[0, 3, 5], [3, 1, 4], [4, 2, 5], [5, 3, 4]],
    'QUAD4N': [[0, 1, 3], [1, 2, 3]],
    'QUAD8N': [[0, 1, 7], [1, 2, 3], [3, 4, 5], [5, 6, 7], [1, 3, 7], [5, 7, 3]],
    'TET4N': [[0, 1, 3], [1, 2, 3], [2, 0, 3], [0, 2, 1]],
    'TET10N': [[0, 4, 7], [7, 4, 8], [8, 4, 1], [7, 8, 3], [1, 5, 8], [8, 5, 9], [9, 3, 8], [5, 2, 9],
               [2, 6, 9], [9, 6, 7], [6, 0, 7], [9, 7, 3], [5, 6, 2], [4, 0, 6], [6, 5, 4], [4, 5, 1]],
    'HEX8N': [[2, 1, 0], [0, 3, 2], [3, 7, 2], [2, 7, 6], [7, 3, 0], [0, 4, 7], [5, 6, 7], [7, 4, 5],
              [1, 2, 6], [1, 6, 5], [1, 4, 0], [5, 4, 1]],
    'HEX20N': [[0, 8, 12], [8, 1, 13], [13, 5, 16], [16, 4, 12], [8, 13, 12], [12, 13, 16],
               [2, 10, 14], [10, 3, 15], [15, 7, 18], [18, 6, 14], [15, 14, 10], [18, 14, 15],
               [1, 9, 13], [9, 2, 14], [14, 6, 17], [17, 5, 13], [13, 9, 14], [13, 14, 17],
               [3, 11, 15], [15, 19, 7], [19, 12, 4], [12, 11, 0], [12, 15, 11], [12, 19, 15],
               [9, 1, 8], [2, 9, 10], [3, 10, 11], [0, 11, 8], [9, 8, 10], [10, 8, 11],
               [5, 17, 16], [17, 6, 18], [18, 7, 19], [19, 4, 16], [16, 17, 18], [18, 19, 16]],
}

# Stress/strain face tables (legacy layout, including mid-face indices for QUAD8/HEX20)
FACE_TRIS_STRESS = {
    'TRI3N': [[0, 1, 2]],
    'SHELL3N': [[0, 1, 2]],
    'SHELL4N': [[0, 1, 3], [1, 2, 3]],
    'SHELL6N': [[0, 3, 5], [3, 1, 4], [4, 2, 5], [5, 3, 4]],
    'SHELL8N': [[0, 4, 7], [4, 1, 5], [4, 5, 7], [7, 5, 6], [5, 2, 6], [7, 6, 3]],
    'TRI6N': [[0, 3, 5], [3, 1, 4], [4, 2, 5], [5, 3, 4]],
    'QUAD4N': [[0, 1, 3], [1, 2, 3]],
    'QUAD8N': [[0, 1, 8], [1, 2, 8], [2, 3, 8], [3, 4, 8], [4, 5, 8], [5, 6, 8], [6, 7, 8], [7, 0, 8]],
    'TET4N': [[0, 1, 3], [1, 2, 3], [2, 0, 3], [0, 2, 1]],
    'TET10N': [[0, 4, 7], [7, 4, 8], [8, 4, 1], [7, 8, 3], [1, 5, 8], [8, 5, 9], [9, 3, 8], [5, 2, 9],
               [2, 6, 9], [9, 6, 7], [6, 0, 7], [9, 7, 3], [5, 6, 2], [4, 0, 6], [6, 5, 4], [4, 5, 1]],
    'HEX8N': [[2, 1, 0], [0, 3, 2], [3, 7, 2], [2, 7, 6], [7, 3, 0], [0, 4, 7], [5, 6, 7], [7, 4, 5],
              [1, 2, 6], [1, 6, 5], [1, 4, 0], [5, 4, 1]],
    'HEX20N': [[0, 8, 22], [8, 1, 22], [1, 13, 22], [13, 5, 22], [5, 16, 22], [16, 4, 22], [4, 12, 22], [12, 0, 22],
               [1, 9, 23], [9, 2, 23], [2, 14, 23], [14, 6, 23], [6, 17, 23], [17, 5, 23], [5, 13, 23], [13, 1, 23],
               [2, 10, 24], [10, 3, 24], [3, 15, 24], [15, 7, 24], [7, 18, 24], [18, 6, 24], [6, 14, 24], [14, 2, 24],
               [3, 11, 25], [11, 0, 25], [0, 12, 25], [12, 4, 25], [4, 19, 25], [19, 7, 25], [7, 15, 25], [15, 3, 25],
               [0, 11, 20], [11, 3, 20], [3, 10, 20], [10, 2, 20], [2, 9, 20], [9, 1, 20], [1, 8, 20], [8, 0, 20],
               [4, 16, 21], [16, 5, 21], [5, 17, 21], [17, 6, 21], [6, 18, 21], [18, 7, 21], [7, 19, 21], [19, 4, 21]],
}

EDGE_LINES = {
    'ROD2N2D': [[0, 1]],
    'ROD2N': [[0, 1]],
    'BEAM2N2D': [[0, 1]],
    'BEAM2N': [[0, 1]],
    'TRI3N': [[0, 1], [1, 2], [2, 0]],
    'SHELL3N': [[0, 1], [1, 2], [2, 0]],
    'SHELL4N': [[0, 1], [1, 2], [2, 3], [0, 3]],
    'SHELL6N': [[0, 3], [3, 1], [1, 4], [4, 2], [2, 5], [5, 0]],
    'SHELL8N': [[0, 4], [4, 1], [1, 5], [5, 2], [2, 6], [6, 3], [3, 7], [7, 0]],
    'TRI6N': [[0, 3], [3, 1], [1, 4], [4, 2], [2, 5], [5, 0]],
    'QUAD4N': [[0, 1], [1, 2], [2, 3], [0, 3]],
    'QUAD8N': [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 0]],
    'TET4N': [[0, 1], [1, 2], [0, 2], [0, 3], [1, 3], [2, 3]],
    'TET10N': [[0, 4], [1, 4], [1, 5], [2, 5], [0, 6], [2, 6], [0, 7], [3, 7], [1, 8], [3, 8], [2, 9], [3, 9]],
    'HEX8N': [[0, 1], [1, 2], [2, 3], [0, 3], [0, 4], [1, 5], [2, 6], [3, 7], [4, 5], [5, 6], [6, 7], [4, 7]],
    'HEX20N': [[0, 8], [8, 1], [1, 9], [9, 2], [2, 10], [10, 3], [3, 11], [11, 0],
               [0, 12], [12, 4], [1, 13], [13, 5], [2, 14], [14, 6], [3, 15], [15, 7],
               [4, 16], [16, 5], [5, 17], [17, 6], [6, 18], [18, 7], [7, 19], [19, 4]],
}

BEAM_ROD_TYPES = ('ROD2N2D', 'ROD2N', 'BEAM2N2D', 'BEAM2N')

# Element edge lines in the 3D viewer.
MESH_EDGE_LINE_WIDTH = 1.5
MESH_EDGE_ALPHA = 0.8


def normalizeScalar(value, vmin, vmax):
    '''Map scalar into [0, 1] for 1D colormap texture coordinate.'''
    span = vmax - vmin
    if abs(span) < 1e-30:
        return 0.5
    t = (value - vmin) / span
    if t < 0.0:
        return 0.0
    if t > 1.0:
        return 1.0
    return t


def flatNormal(p0, p1, p2):
    '''
    Unit face normal for triangle p0-p1-p2 (CCW winding).
    Each point is (x, y, z). Degenerate triangles return (0, 0, 1).
    '''
    ux = p1[0] - p0[0]
    uy = p1[1] - p0[1]
    uz = p1[2] - p0[2]
    vx = p2[0] - p0[0]
    vy = p2[1] - p0[1]
    vz = p2[2] - p0[2]
    nx = uy * vz - uz * vy
    ny = uz * vx - ux * vz
    nz = ux * vy - uy * vx
    nlen = (nx * nx + ny * ny + nz * nz) ** 0.5
    if nlen < 1e-30:
        return (0.0, 0.0, 1.0)
    return (nx / nlen, ny / nlen, nz / nlen)


def emitFlatNormal(p0, p1, p2):
    '''Bake a flat (per-face) normal into the current GL primitive.'''
    nx, ny, nz = flatNormal(p0, p1, p2)
    glNormal3f(nx, ny, nz)


def emitContourVertex(x, y, z, value, vmin, vmax, alpha=1.0):
    '''Emit a vertex coloured by scalar via 1D texture coordinate.'''
    glTexCoord1f(normalizeScalar(value, vmin, vmax))
    glColor4f(1.0, 1.0, 1.0, float(alpha))
    glVertex3f(x, y, z)


def deformedPosition(node, solution, scale_factor):
    d = node.solutions[solution]['displacement']
    return (
        node.coord[0][0] + scale_factor * d[0],
        node.coord[1][0] + scale_factor * d[1],
        node.coord[2][0] + scale_factor * d[2],
    )


def displacementScalar(node, solution, subresult):
    d = node.solutions[solution]['displacement']
    if subresult == 'magnitude':
        return d[6]
    if subresult == 'x-dir':
        return d[0]
    if subresult == 'y-dir':
        return d[1]
    if subresult == 'z-dir':
        return d[2]
    return d[6]


def elementNodalFieldScalar(element, solution, field, subresult, local_index):
    '''field is 'stress' or 'strain'; local_index is 0-based corner index.'''
    if solution not in element.solutions:
        return None
    if field not in element.solutions[solution]:
        return None
    nodal = element.solutions[solution][field]['nodal']
    key = local_index + 1
    if key not in nodal:
        return None
    from resultfields import resolveSubresult
    return resolveSubresult(nodal[key], subresult)


def averageFieldScalar(node, solution, avg_key, subresult):
    if solution not in node.solutions:
        return None
    if avg_key not in node.solutions[solution]:
        return None
    from resultfields import resolveSubresult
    return resolveSubresult(node.solutions[solution][avg_key], subresult)


def buildColormapImage(n_colors=13, samples_per_band=32, discrete=False):
    '''
    Build RGB uint8 image for a 1D texture.
    Continuous: smooth blend between legend colours.
    Discrete: flat bands (nearest filtering also used at bind time).
    '''
    colors = RAINBOW_COLORS
    n = len(colors)
    if discrete:
        width = n
        img = np.zeros((width, 3), dtype=np.uint8)
        for i, (r, g, b) in enumerate(colors):
            img[i, 0] = int(round(r * 255))
            img[i, 1] = int(round(g * 255))
            img[i, 2] = int(round(b * 255))
        return img
    width = max(2, (n - 1) * samples_per_band + 1)
    img = np.zeros((width, 3), dtype=np.uint8)
    for i in range(width):
        t = float(i) / float(width - 1)
        x = t * (n - 1)
        i0 = int(np.floor(x))
        i1 = min(i0 + 1, n - 1)
        f = x - i0
        r = colors[i0][0] * (1 - f) + colors[i1][0] * f
        g = colors[i0][1] * (1 - f) + colors[i1][1] * f
        b = colors[i0][2] * (1 - f) + colors[i1][2] * f
        img[i, 0] = int(round(r * 255))
        img[i, 1] = int(round(g * 255))
        img[i, 2] = int(round(b * 255))
    return img


class ColormapTextures(object):
    '''Lazy-created continuous / discrete 1D OpenGL textures.'''

    def __init__(self):
        self.continuous_id = None
        self.discrete_id = None

    def ensureCreated(self):
        if self.continuous_id is not None:
            return
        self.continuous_id = self.upload(buildColormapImage(discrete=False), discrete=False)
        self.discrete_id = self.upload(buildColormapImage(discrete=True), discrete=True)

    def upload(self, image, discrete):
        tex_id = glGenTextures(1)
        glBindTexture(GL_TEXTURE_1D, tex_id)
        glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE)
        if discrete:
            glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_MIN_FILTER, GL_NEAREST)
            glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_MAG_FILTER, GL_NEAREST)
        else:
            glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_MIN_FILTER, GL_LINEAR)
            glTexParameteri(GL_TEXTURE_1D, GL_TEXTURE_MAG_FILTER, GL_LINEAR)
        glTexImage1D(GL_TEXTURE_1D, 0, GL_RGB, image.shape[0], 0, GL_RGB, GL_UNSIGNED_BYTE, image)
        glBindTexture(GL_TEXTURE_1D, 0)
        return tex_id

    def bind(self, discrete=False):
        self.ensureCreated()
        tex_id = self.discrete_id if discrete else self.continuous_id
        glEnable(GL_TEXTURE_1D)
        glBindTexture(GL_TEXTURE_1D, tex_id)
        glTexEnvi(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_MODULATE)

    def unbind(self):
        glBindTexture(GL_TEXTURE_1D, 0)
        glDisable(GL_TEXTURE_1D)


def faceIsExternal(element, face, allexternal):
    if not allexternal:
        return True
    try:
        return set([element.nodes[face[0]].number,
                    element.nodes[face[1]].number,
                    element.nodes[face[2]].number]).issubset(allexternal)
    except (IndexError, KeyError, AttributeError):
        return False


def edgeIsExternal(element, edge, allexternal):
    if not allexternal:
        return True
    try:
        return set([element.nodes[edge[0]].number,
                    element.nodes[edge[1]].number]).issubset(allexternal)
    except (IndexError, KeyError, AttributeError):
        return False


def drawDisplacementContourFaces(elements, nodes, allexternal, solution, subresult,
                                 scale_factor, vmin, vmax):
    '''Solid / shell element faces coloured by nodal displacement.'''
    for j in elements:
        etype = elements[j].type
        if etype in BEAM_ROD_TYPES:
            continue
        facenodes = FACE_TRIS.get(etype, [])
        for face in facenodes:
            if not faceIsExternal(elements[j], face, allexternal):
                continue
            corners = []
            for corner in face:
                node = elements[j].nodes[corner]
                x, y, z = deformedPosition(node, solution, scale_factor)
                s = displacementScalar(node, solution, subresult)
                corners.append((x, y, z, s))
            glBegin(GL_TRIANGLES)
            emitFlatNormal(corners[0][:3], corners[1][:3], corners[2][:3])
            for x, y, z, s in corners:
                emitContourVertex(x, y, z, s, vmin, vmax)
            glEnd()


def drawDisplacementContourEdges(elements, nodes, allexternal, solution, subresult,
                                 scale_factor, vmin, vmax):
    '''Wire edges for continuum + beam/rod centreline, coloured by displacement.'''
    glLineWidth(MESH_EDGE_LINE_WIDTH)
    for j in elements:
        etype = elements[j].type
        nodelines = EDGE_LINES.get(etype, [])
        for edge in nodelines:
            if etype not in BEAM_ROD_TYPES and not edgeIsExternal(elements[j], edge, allexternal):
                continue
            glBegin(GL_LINES)
            for corner in edge:
                node = elements[j].nodes[corner]
                x, y, z = deformedPosition(node, solution, scale_factor)
                s = displacementScalar(node, solution, subresult)
                emitContourVertex(x, y, z, s, vmin, vmax, MESH_EDGE_ALPHA)
            glEnd()


def drawElementFieldContourFaces(elements, nodes, allexternal, solution, field, subresult,
                                 scale_factor, vmin, vmax, averaged=False):
    '''
    Stress/strain faces.
    averaged=False: per-element nodal field values (unaveraged / quilt-like).
    averaged=True: global avg_stress / avg_strain on mesh nodes.
    '''
    avg_key = 'avg_stress' if field == 'stress' else 'avg_strain'
    # Use geometry face tables (real element nodes only)
    face_table = FACE_TRIS
    for j in elements:
        etype = elements[j].type
        if etype in BEAM_ROD_TYPES:
            continue
        facenodes = face_table.get(etype, [])
        for face in facenodes:
            if not faceIsExternal(elements[j], face, allexternal):
                continue
            # Skip faces that reference missing local nodes (e.g. mid-face indices)
            try:
                corners = []
                for corner in face:
                    if averaged:
                        node = elements[j].nodes[corner]
                        s = averageFieldScalar(node, solution, avg_key, subresult)
                        if s is None:
                            raise KeyError
                        x, y, z = deformedPosition(node, solution, scale_factor)
                        corners.append((x, y, z, s))
                    else:
                        node = elements[j].nodes[corner]
                        s = elementNodalFieldScalar(elements[j], solution, field, subresult, corner)
                        if s is None:
                            raise KeyError
                        x, y, z = deformedPosition(node, solution, scale_factor)
                        corners.append((x, y, z, s))
            except (IndexError, KeyError, AttributeError):
                continue
            glBegin(GL_TRIANGLES)
            emitFlatNormal(corners[0][:3], corners[1][:3], corners[2][:3])
            for x, y, z, s in corners:
                emitContourVertex(x, y, z, s, vmin, vmax)
            glEnd()


def modeDeformedCoord(nodes, mesh, node_number, eigenvector, move, is3D):
    '''Nodal XYZ after applying mode shape * move (peak-scaled eigenvector).'''
    base = mesh.NFMT[node_number]
    x = nodes[node_number].coord[0][0] + move * eigenvector[base]
    y = nodes[node_number].coord[1][0] + move * eigenvector[base + 1]
    if is3D:
        z = nodes[node_number].coord[2][0] + move * eigenvector[base + 2]
    else:
        z = 0.0
    return (x, y, z)


def modeShapeMagnitude(mesh, node_number, eigenvector_mn, is3D):
    '''Translational magnitude of a mass-normalized eigenvector at a node.'''
    base = mesh.NFMT[node_number]
    ux = eigenvector_mn[base]
    uy = eigenvector_mn[base + 1]
    if is3D:
        uz = eigenvector_mn[base + 2]
        return (ux * ux + uy * uy + uz * uz) ** 0.5
    return (ux * ux + uy * uy) ** 0.5


def buildModeShapeNodalScalars(nodes, mesh, eigenvector_mn, is3D):
    '''Map node number → mass-normalized translational magnitude.'''
    scalars = {}
    for i in nodes:
        scalars[i] = modeShapeMagnitude(mesh, i, eigenvector_mn, is3D)
    return scalars


def drawModeContourFaces(elements, nodes, allexternal, mesh, eigenvector, move, is3D,
                         nodal_scalars, vmin, vmax):
    '''Shell/solid faces coloured by nodal scalars, deformed by mode * move.'''
    for j in elements:
        etype = elements[j].type
        if etype in BEAM_ROD_TYPES:
            continue
        facenodes = FACE_TRIS.get(etype, [])
        for face in facenodes:
            if not faceIsExternal(elements[j], face, allexternal):
                continue
            corners = []
            for corner in face:
                nd = elements[j].nodes[corner]
                x, y, z = modeDeformedCoord(nodes, mesh, nd.number, eigenvector, move, is3D)
                s = nodal_scalars.get(nd.number, 0.0)
                corners.append((x, y, z, s))
            glBegin(GL_TRIANGLES)
            emitFlatNormal(corners[0][:3], corners[1][:3], corners[2][:3])
            for x, y, z, s in corners:
                emitContourVertex(x, y, z, s, vmin, vmax)
            glEnd()


def drawModeContourEdges(elements, nodes, allexternal, mesh, eigenvector, move, is3D,
                         nodal_scalars, vmin, vmax):
    '''Wire edges coloured by nodal scalars (continuum + beam centreline).'''
    glLineWidth(MESH_EDGE_LINE_WIDTH)
    for j in elements:
        etype = elements[j].type
        nodelines = EDGE_LINES.get(etype, [])
        for edge in nodelines:
            if etype not in BEAM_ROD_TYPES and not edgeIsExternal(elements[j], edge, allexternal):
                continue
            glBegin(GL_LINES)
            for corner in edge:
                nd = elements[j].nodes[corner]
                x, y, z = modeDeformedCoord(nodes, mesh, nd.number, eigenvector, move, is3D)
                s = nodal_scalars.get(nd.number, 0.0)
                emitContourVertex(x, y, z, s, vmin, vmax, MESH_EDGE_ALPHA)
            glEnd()


def drawModeSolidGreenFaces(elements, nodes, allexternal, mesh, eigenvector, move, is3D):
    '''Shell/solid faces in solid green, deformed by mode * move.'''
    for j in elements:
        etype = elements[j].type
        if etype in BEAM_ROD_TYPES:
            continue
        facenodes = FACE_TRIS.get(etype, [])
        for face in facenodes:
            if not faceIsExternal(elements[j], face, allexternal):
                continue
            pts = []
            for corner in face:
                nd = elements[j].nodes[corner]
                pts.append(modeDeformedCoord(nodes, mesh, nd.number, eigenvector, move, is3D))
            glBegin(GL_TRIANGLES)
            glColor3f(0.0, 0.7, 0.0)
            emitFlatNormal(pts[0], pts[1], pts[2])
            glVertex3f(pts[0][0], pts[0][1], pts[0][2])
            glVertex3f(pts[1][0], pts[1][1], pts[1][2])
            glVertex3f(pts[2][0], pts[2][1], pts[2][2])
            glEnd()


def drawModeWireframe(elements, nodes, allexternal, mesh, eigenvector, move, is3D):
    '''Dark silhouette edges on a deformed mode shape (no colormap).'''
    glLineWidth(MESH_EDGE_LINE_WIDTH)
    for j in elements:
        etype = elements[j].type
        if etype in ('MASS1N2D', 'MASS1N'):
            glPointSize(20.0)
            glBegin(GL_POINTS)
            glColor3f(0.8, 0.6, 0.2)
            nd = elements[j].nodes[0]
            x, y, z = modeDeformedCoord(nodes, mesh, nd.number, eigenvector, move, is3D)
            glVertex3f(x, y, z)
            glEnd()
            continue
        nodelines = EDGE_LINES.get(etype, [])
        for edge in nodelines:
            if etype not in BEAM_ROD_TYPES and not edgeIsExternal(elements[j], edge, allexternal):
                continue
            glBegin(GL_LINES)
            glColor4f(0.05, 0.1, 0.05, MESH_EDGE_ALPHA)
            for corner in edge:
                nd = elements[j].nodes[corner]
                x, y, z = modeDeformedCoord(nodes, mesh, nd.number, eigenvector, move, is3D)
                glVertex3f(x, y, z)
            glEnd()
