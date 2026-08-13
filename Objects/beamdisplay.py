#! /usr/bin/env python3
#
# Beam/rod cross-section extrusion helpers for shaded display lists.
#

from OpenGL.GL import *
import numpy as np

from quaternion import rotatePointAboutAxis
from contourplot import (
    emitContourVertex, displacementScalar, BEAM_ROD_TYPES,
    averageFieldScalar, emitFlatNormal,
)
from beamstress import beamEndForces, fieldScalarAtPoint

__all__ = [
    'BEAM_ROD_TYPES',
    'offsetPoint', 'rotateAboutOrigin', 'buildBeamExtrusion',
    'materializeBeamGeometry',
    'drawBeamLinesFlat', 'drawBeamFacesFlat', 'drawBeamFacesContour',
    'drawBeamFacesRGB', 'drawBeamLinesAttributed',
    'nodeCoord',
    'drawModelBeamCrossSections', 'drawDisplacementBeamCrossSections',
    'drawElementForceBeamCrossSection', 'drawModeshapeBeamCrossSections',
    'drawModeShapeBeamCrossSections',
    'drawFieldBeamCrossSections',
]


def offsetPoint(p, y_vec, z_vec, y, z):
    return [p[0] + y * y_vec[0] + z * z_vec[0],
            p[1] + y * y_vec[1] + z * z_vec[1],
            p[2] + y * y_vec[2] + z * z_vec[2]]


def rotateAboutOrigin(point, origin, rotation):
    point = rotatePointAboutAxis(point, origin, [origin[0] + 1, origin[1], origin[2]], rotation[0])
    point = rotatePointAboutAxis(point, origin, [origin[0], origin[1] + 1, origin[2]], rotation[1])
    point = rotatePointAboutAxis(point, origin, [origin[0], origin[1], origin[2] + 1], rotation[2])
    return point


def taggedPoint(xyz, end):
    return (xyz, end)


def localYZ(xyz, origin, y_vec, z_vec):
    r0 = xyz[0] - origin[0]
    r1 = xyz[1] - origin[1]
    r2 = xyz[2] - origin[2]
    y = r0 * y_vec[0] + r1 * y_vec[1] + r2 * y_vec[2]
    z = r0 * z_vec[0] + r1 * z_vec[1] + r2 * z_vec[2]
    return y, z


def buildBeamExtrusion(p1, p2, y_vec, z_vec, section):
    '''Return (lines, faces) of tagged verts (xyz_list, end) with end in (1, 2).'''
    stype = section['Type']
    lines, faces = [], []
    o = offsetPoint

    if stype == 'Rectangle':
        w = section['width, w'] / 2.
        h = section['height, h'] / 2.
        iw = section['inner width, iw'] / 2.
        ih = section['inner height, ih'] / 2.
        v_11 = taggedPoint(o(p1, y_vec, z_vec, -h, -w), 1)
        v_12 = taggedPoint(o(p1, y_vec, z_vec, -h,  w), 1)
        v_13 = taggedPoint(o(p1, y_vec, z_vec,  h,  w), 1)
        v_14 = taggedPoint(o(p1, y_vec, z_vec,  h, -w), 1)
        v_21 = taggedPoint(o(p2, y_vec, z_vec, -h, -w), 2)
        v_22 = taggedPoint(o(p2, y_vec, z_vec, -h,  w), 2)
        v_23 = taggedPoint(o(p2, y_vec, z_vec,  h,  w), 2)
        v_24 = taggedPoint(o(p2, y_vec, z_vec,  h, -w), 2)
        if iw != 0. or ih != 0.:
            v_15 = taggedPoint(o(p1, y_vec, z_vec, -ih, -iw), 1)
            v_16 = taggedPoint(o(p1, y_vec, z_vec, -ih,  iw), 1)
            v_17 = taggedPoint(o(p1, y_vec, z_vec,  ih,  iw), 1)
            v_18 = taggedPoint(o(p1, y_vec, z_vec,  ih, -iw), 1)
            v_25 = taggedPoint(o(p2, y_vec, z_vec, -ih, -iw), 2)
            v_26 = taggedPoint(o(p2, y_vec, z_vec, -ih,  iw), 2)
            v_27 = taggedPoint(o(p2, y_vec, z_vec,  ih,  iw), 2)
            v_28 = taggedPoint(o(p2, y_vec, z_vec,  ih, -iw), 2)
        lines = [[v_11, v_12], [v_12, v_13], [v_13, v_14], [v_14, v_11],
                 [v_21, v_22], [v_22, v_23], [v_23, v_24], [v_24, v_21],
                 [v_11, v_21], [v_12, v_22], [v_13, v_23], [v_14, v_24]]
        faces = [[v_13, v_12, v_22], [v_22, v_23, v_13],
                 [v_14, v_13, v_23], [v_23, v_24, v_14],
                 [v_11, v_14, v_24], [v_24, v_21, v_11],
                 [v_12, v_11, v_21], [v_21, v_22, v_12]]
        if iw == 0. or ih == 0.:
            faces += [[v_11, v_12, v_13], [v_13, v_14, v_11],
                      [v_21, v_24, v_23], [v_23, v_22, v_21]]
        else:
            lines += [[v_15, v_16], [v_16, v_17], [v_17, v_18], [v_18, v_15],
                      [v_25, v_26], [v_26, v_27], [v_27, v_28], [v_28, v_25],
                      [v_15, v_25], [v_16, v_26], [v_17, v_27], [v_18, v_28]]
            faces += [[v_15, v_11, v_12], [v_12, v_16, v_15],
                      [v_16, v_12, v_13], [v_13, v_17, v_16],
                      [v_17, v_13, v_14], [v_14, v_18, v_17],
                      [v_18, v_14, v_11], [v_11, v_15, v_18],
                      [v_26, v_22, v_21], [v_21, v_25, v_26],
                      [v_22, v_26, v_23], [v_26, v_27, v_23],
                      [v_23, v_27, v_24], [v_27, v_28, v_24],
                      [v_24, v_28, v_21], [v_25, v_21, v_28],
                      [v_17, v_27, v_16], [v_27, v_26, v_16],
                      [v_18, v_28, v_17], [v_28, v_27, v_17],
                      [v_15, v_25, v_18], [v_25, v_28, v_18],
                      [v_25, v_15, v_26], [v_15, v_16, v_26]]

    elif stype == 'Circle':
        r = section['radius, r']
        ir = section['inner radius, ir']
        vertices1, vertices2 = [], []
        pnts = 24
        for v in range(pnts):
            d = pnts / (v + 1)
            vc = np.cos(2 * np.pi / d)
            vs = np.sin(2 * np.pi / d)
            vertices1.append(taggedPoint(o(p1, y_vec, z_vec, vs * r, vc * r), 1))
            vertices2.append(taggedPoint(o(p2, y_vec, z_vec, vs * r, vc * r), 2))
        if ir != 0.:
            ivertices1, ivertices2 = [], []
            for v in range(pnts):
                d = pnts / (v + 1)
                vc = np.cos(2 * np.pi / d)
                vs = np.sin(2 * np.pi / d)
                ivertices1.append(taggedPoint(o(p1, y_vec, z_vec, vs * ir, vc * ir), 1))
                ivertices2.append(taggedPoint(o(p2, y_vec, z_vec, vs * ir, vc * ir), 2))
        for v in range(pnts):
            lines.append([vertices1[v - 1], vertices1[v]])
            lines.append([vertices2[v - 1], vertices2[v]])
        lines.append([vertices1[0], vertices2[0]])
        if ir != 0.:
            for v in range(pnts):
                lines.append([ivertices1[v - 1], ivertices1[v]])
                lines.append([ivertices2[v - 1], ivertices2[v]])
            lines.append([ivertices1[0], ivertices2[0]])
            for v in range(pnts - 1):
                faces.append([ivertices1[v], vertices1[v], vertices1[v + 1]])
                faces.append([vertices1[v + 1], ivertices1[v + 1], ivertices1[v]])
                faces.append([ivertices2[v], vertices2[v + 1], vertices2[v]])
                faces.append([vertices2[v + 1], ivertices2[v], ivertices2[v + 1]])
                faces.append([vertices1[v], vertices2[v], vertices2[v + 1]])
                faces.append([vertices2[v + 1], vertices1[v + 1], vertices1[v]])
                faces.append([ivertices1[v], ivertices1[v + 1], ivertices2[v]])
                faces.append([ivertices1[v + 1], ivertices2[v + 1], ivertices2[v]])
            faces.append([ivertices1[-1], vertices1[-1], vertices1[0]])
            faces.append([vertices1[0], ivertices1[0], ivertices1[-1]])
            faces.append([ivertices2[-1], vertices2[0], vertices2[-1]])
            faces.append([vertices2[0], ivertices2[-1], ivertices2[0]])
            faces.append([vertices1[-1], vertices2[-1], vertices2[0]])
            faces.append([vertices2[0], vertices1[0], vertices1[-1]])
            faces.append([ivertices1[-1], ivertices1[0], ivertices2[-1]])
            faces.append([ivertices1[0], ivertices2[0], ivertices2[-1]])
        else:
            vertices1.append(taggedPoint([p1[0], p1[1], p1[2]], 1))
            vertices2.append(taggedPoint([p2[0], p2[1], p2[2]], 2))
            for v in range(pnts):
                faces.append([vertices1[-1], vertices1[v], vertices1[v + 1]])
                faces.append([vertices2[-1], vertices2[v + 1], vertices2[v]])
                faces.append([vertices1[v], vertices2[v], vertices2[v + 1]])
                faces.append([vertices2[v + 1], vertices1[v + 1], vertices1[v]])
            faces.append([vertices1[-1], vertices1[-2], vertices1[0]])
            faces.append([vertices2[-1], vertices2[0], vertices2[-2]])
            faces.append([vertices1[-2], vertices2[-2], vertices2[0]])
            faces.append([vertices2[0], vertices1[0], vertices1[-2]])

    elif stype == 'L-Beam':
        bw = section['bottom width, bw']
        bt = section['bottom thickness, bt']
        st = section['side thickness, st']
        h = section['height, h']
        A1 = st * (h - bt)
        A2 = bt * bw
        A = A1 + A2
        yC1 = (h / 2.) + bt
        yC2 = bt / 2.
        zC1 = st / 2.
        zC2 = bw / 2.
        if A != 0.:
            yC = (A1 * yC1 + A2 * yC2) / A
            zC = (A1 * zC1 + A2 * zC2) / A
        else:
            yC = 0.
            zC = 0.
        v_11 = taggedPoint(o(p1, y_vec, z_vec, -yC, -zC), 1)
        v_12 = taggedPoint(o(p1, y_vec, z_vec, -yC, bw - zC), 1)
        v_13 = taggedPoint(o(p1, y_vec, z_vec, -(yC - bt), bw - zC), 1)
        v_14 = taggedPoint(o(p1, y_vec, z_vec, -(yC - bt), -(zC - st)), 1)
        v_15 = taggedPoint(o(p1, y_vec, z_vec, h - yC, -(zC - st)), 1)
        v_16 = taggedPoint(o(p1, y_vec, z_vec, h - yC, -zC), 1)
        v_21 = taggedPoint(o(p2, y_vec, z_vec, -yC, -zC), 2)
        v_22 = taggedPoint(o(p2, y_vec, z_vec, -yC, bw - zC), 2)
        v_23 = taggedPoint(o(p2, y_vec, z_vec, -(yC - bt), bw - zC), 2)
        v_24 = taggedPoint(o(p2, y_vec, z_vec, -(yC - bt), -(zC - st)), 2)
        v_25 = taggedPoint(o(p2, y_vec, z_vec, h - yC, -(zC - st)), 2)
        v_26 = taggedPoint(o(p2, y_vec, z_vec, h - yC, -zC), 2)
        lines = [[v_11, v_12], [v_12, v_13], [v_13, v_14], [v_14, v_15], [v_15, v_16], [v_16, v_11],
                 [v_21, v_22], [v_22, v_23], [v_23, v_24], [v_24, v_25], [v_25, v_26], [v_26, v_21],
                 [v_11, v_21], [v_12, v_22], [v_13, v_23], [v_14, v_24], [v_15, v_25], [v_16, v_26]]
        faces = [[v_11, v_12, v_13], [v_13, v_14, v_11],
                 [v_11, v_14, v_16], [v_16, v_14, v_15],
                 [v_23, v_22, v_21], [v_21, v_24, v_23],
                 [v_24, v_21, v_26], [v_24, v_26, v_25],
                 [v_11, v_21, v_12], [v_12, v_21, v_22],
                 [v_11, v_16, v_26], [v_26, v_21, v_11],
                 [v_16, v_15, v_26], [v_26, v_15, v_25],
                 [v_13, v_12, v_22], [v_22, v_23, v_13],
                 [v_14, v_13, v_24], [v_24, v_13, v_23],
                 [v_14, v_24, v_25], [v_25, v_15, v_14]]

    elif stype == 'I-Beam':
        tw = section['top width, tw'] / 2.
        tt = section['top thickness, tt']
        mt = section['middle thickness, mt'] / 2.
        bw = section['bottom width, bw'] / 2.
        bt = section['bottom thickness, bt']
        h = section['height, h'] / 2.
        v_11 = taggedPoint(o(p1, y_vec, z_vec, -h, -bw), 1)
        v_12 = taggedPoint(o(p1, y_vec, z_vec, -h,  bw), 1)
        v_13 = taggedPoint(o(p1, y_vec, z_vec, -(h - bt),  bw), 1)
        v_14 = taggedPoint(o(p1, y_vec, z_vec, -(h - bt),  mt), 1)
        v_15 = taggedPoint(o(p1, y_vec, z_vec, -(h - bt), -mt), 1)
        v_16 = taggedPoint(o(p1, y_vec, z_vec, -(h - bt), -bw), 1)
        v_17 = taggedPoint(o(p1, y_vec, z_vec,  (h - tt), -tw), 1)
        v_18 = taggedPoint(o(p1, y_vec, z_vec,  (h - tt), -mt), 1)
        v_19 = taggedPoint(o(p1, y_vec, z_vec,  (h - tt),  mt), 1)
        v_110 = taggedPoint(o(p1, y_vec, z_vec, (h - tt),  tw), 1)
        v_111 = taggedPoint(o(p1, y_vec, z_vec,  h,  tw), 1)
        v_112 = taggedPoint(o(p1, y_vec, z_vec,  h, -tw), 1)
        v_21 = taggedPoint(o(p2, y_vec, z_vec, -h, -bw), 2)
        v_22 = taggedPoint(o(p2, y_vec, z_vec, -h,  bw), 2)
        v_23 = taggedPoint(o(p2, y_vec, z_vec, -(h - bt),  bw), 2)
        v_24 = taggedPoint(o(p2, y_vec, z_vec, -(h - bt),  mt), 2)
        v_25 = taggedPoint(o(p2, y_vec, z_vec, -(h - bt), -mt), 2)
        v_26 = taggedPoint(o(p2, y_vec, z_vec, -(h - bt), -bw), 2)
        v_27 = taggedPoint(o(p2, y_vec, z_vec,  (h - tt), -tw), 2)
        v_28 = taggedPoint(o(p2, y_vec, z_vec,  (h - tt), -mt), 2)
        v_29 = taggedPoint(o(p2, y_vec, z_vec,  (h - tt),  mt), 2)
        v_210 = taggedPoint(o(p2, y_vec, z_vec, (h - tt),  tw), 2)
        v_211 = taggedPoint(o(p2, y_vec, z_vec,  h,  tw), 2)
        v_212 = taggedPoint(o(p2, y_vec, z_vec,  h, -tw), 2)
        lines = [[v_11, v_12], [v_12, v_13], [v_13, v_14], [v_14, v_19],
                 [v_19, v_110], [v_110, v_111], [v_111, v_112], [v_112, v_17],
                 [v_17, v_18], [v_18, v_15], [v_15, v_16], [v_16, v_11],
                 [v_21, v_22], [v_22, v_23], [v_23, v_24], [v_24, v_29],
                 [v_29, v_210], [v_210, v_211], [v_211, v_212], [v_212, v_27],
                 [v_27, v_28], [v_28, v_25], [v_25, v_26], [v_26, v_21],
                 [v_11, v_21], [v_12, v_22], [v_13, v_23], [v_14, v_24],
                 [v_15, v_25], [v_16, v_26], [v_17, v_27], [v_18, v_28],
                 [v_19, v_29], [v_110, v_210], [v_111, v_211], [v_112, v_212]]
        faces = [[v_11, v_12, v_13], [v_13, v_16, v_11],
                 [v_15, v_14, v_19], [v_19, v_18, v_15],
                 [v_112, v_17, v_110], [v_110, v_111, v_112],
                 [v_23, v_22, v_21], [v_21, v_26, v_23],
                 [v_29, v_24, v_25], [v_25, v_28, v_29],
                 [v_210, v_27, v_212], [v_212, v_211, v_210],
                 [v_19, v_14, v_24], [v_24, v_29, v_19],
                 [v_15, v_18, v_28], [v_28, v_25, v_15],
                 [v_13, v_12, v_22], [v_22, v_23, v_13],
                 [v_11, v_16, v_26], [v_26, v_21, v_11],
                 [v_111, v_110, v_210], [v_210, v_211, v_111],
                 [v_17, v_112, v_212], [v_212, v_27, v_17],
                 [v_11, v_21, v_12], [v_21, v_22, v_12],
                 [v_112, v_111, v_212], [v_212, v_111, v_211],
                 [v_14, v_13, v_24], [v_24, v_13, v_23],
                 [v_16, v_15, v_26], [v_26, v_15, v_25],
                 [v_18, v_17, v_27], [v_27, v_28, v_18],
                 [v_110, v_19, v_29], [v_29, v_210, v_110]]

    elif stype == 'C-Beam':
        tw = section['top width, tw']
        tt = section['top thickness, tt']
        mt = section['middle thickness, mt']
        bw = section['bottom width, bw']
        bt = section['bottom thickness, bt']
        h = section['height, h']
        A1 = tt * tw
        A2 = mt * (h - tt - bt)
        A3 = bt * bw
        A = A1 + A2 + A3
        zC1 = tw / 2.
        zC2 = mt / 2.
        zC3 = bw / 2.
        yC1 = h - (tt / 2.)
        yC2 = (h - tt) / 2.
        yC3 = bt / 2.
        if A != 0.:
            zC = (A1 * zC1 + A2 * zC2 + A3 * zC3) / A
            yC = (A1 * yC1 + A2 * yC2 + A3 * yC3) / A
        else:
            zC = 0.
            yC = 0.
        v_11 = taggedPoint(o(p1, y_vec, z_vec, -yC, -zC), 1)
        v_12 = taggedPoint(o(p1, y_vec, z_vec, -yC, bw - zC), 1)
        v_13 = taggedPoint(o(p1, y_vec, z_vec, -(yC - bt), bw - zC), 1)
        v_14 = taggedPoint(o(p1, y_vec, z_vec, -(yC - bt), -(zC - mt)), 1)
        v_15 = taggedPoint(o(p1, y_vec, z_vec, h - yC - tt, -(zC - mt)), 1)
        v_16 = taggedPoint(o(p1, y_vec, z_vec, h - yC - tt, tw - zC), 1)
        v_17 = taggedPoint(o(p1, y_vec, z_vec, h - yC, tw - zC), 1)
        v_18 = taggedPoint(o(p1, y_vec, z_vec, h - yC, -zC), 1)
        v_21 = taggedPoint(o(p2, y_vec, z_vec, -yC, -zC), 2)
        v_22 = taggedPoint(o(p2, y_vec, z_vec, -yC, bw - zC), 2)
        v_23 = taggedPoint(o(p2, y_vec, z_vec, -(yC - bt), bw - zC), 2)
        v_24 = taggedPoint(o(p2, y_vec, z_vec, -(yC - bt), -(zC - mt)), 2)
        v_25 = taggedPoint(o(p2, y_vec, z_vec, h - yC - tt, -(zC - mt)), 2)
        v_26 = taggedPoint(o(p2, y_vec, z_vec, h - yC - tt, tw - zC), 2)
        v_27 = taggedPoint(o(p2, y_vec, z_vec, h - yC, tw - zC), 2)
        v_28 = taggedPoint(o(p2, y_vec, z_vec, h - yC, -zC), 2)
        lines = [[v_11, v_12], [v_12, v_13], [v_13, v_14], [v_14, v_15],
                 [v_15, v_16], [v_16, v_17], [v_17, v_18], [v_18, v_11],
                 [v_21, v_22], [v_22, v_23], [v_23, v_24], [v_24, v_25],
                 [v_25, v_26], [v_26, v_27], [v_27, v_28], [v_28, v_21],
                 [v_11, v_21], [v_12, v_22], [v_13, v_23], [v_14, v_24],
                 [v_15, v_25], [v_16, v_26], [v_17, v_27], [v_18, v_28]]
        faces = [[v_11, v_12, v_13], [v_13, v_14, v_11],
                 [v_11, v_14, v_18], [v_18, v_14, v_15],
                 [v_15, v_16, v_17], [v_17, v_18, v_15],
                 [v_23, v_22, v_21], [v_21, v_24, v_23],
                 [v_24, v_21, v_28], [v_24, v_28, v_25],
                 [v_26, v_25, v_27], [v_28, v_27, v_25],
                 [v_11, v_21, v_12], [v_12, v_21, v_22],
                 [v_11, v_18, v_28], [v_28, v_21, v_11],
                 [v_18, v_17, v_28], [v_28, v_17, v_27],
                 [v_16, v_26, v_27], [v_27, v_17, v_16],
                 [v_16, v_15, v_25], [v_25, v_26, v_16],
                 [v_14, v_24, v_25], [v_25, v_15, v_14],
                 [v_13, v_24, v_14], [v_24, v_13, v_23],
                 [v_13, v_12, v_22], [v_22, v_23, v_13]]

    elif stype == 'T-Beam':
        tw = section['top width, tw']
        tt = section['top thickness, tt']
        mt = section['middle thickness, mt']
        h = section['height, h']
        A1 = mt * (h - tt)
        A2 = tt * tw
        A = A1 + A2
        yC1 = h - (tt / 2.)
        yC2 = (h - tt) / 2.
        if A != 0.:
            yC = (A1 * yC1 + A2 * yC2) / A
        else:
            yC = 0.
        tw = tw / 2.
        mt = mt / 2.
        v_11 = taggedPoint(o(p1, y_vec, z_vec, -yC, -mt), 1)
        v_12 = taggedPoint(o(p1, y_vec, z_vec, -yC,  mt), 1)
        v_17 = taggedPoint(o(p1, y_vec, z_vec, h - yC - tt, -tw), 1)
        v_18 = taggedPoint(o(p1, y_vec, z_vec, h - yC - tt, -mt), 1)
        v_19 = taggedPoint(o(p1, y_vec, z_vec, h - yC - tt,  mt), 1)
        v_110 = taggedPoint(o(p1, y_vec, z_vec, h - yC - tt, tw), 1)
        v_111 = taggedPoint(o(p1, y_vec, z_vec, h - yC,  tw), 1)
        v_112 = taggedPoint(o(p1, y_vec, z_vec, h - yC, -tw), 1)
        v_21 = taggedPoint(o(p2, y_vec, z_vec, -yC, -mt), 2)
        v_22 = taggedPoint(o(p2, y_vec, z_vec, -yC,  mt), 2)
        v_27 = taggedPoint(o(p2, y_vec, z_vec, h - yC - tt, -tw), 2)
        v_28 = taggedPoint(o(p2, y_vec, z_vec, h - yC - tt, -mt), 2)
        v_29 = taggedPoint(o(p2, y_vec, z_vec, h - yC - tt,  mt), 2)
        v_210 = taggedPoint(o(p2, y_vec, z_vec, h - yC - tt, tw), 2)
        v_211 = taggedPoint(o(p2, y_vec, z_vec, h - yC,  tw), 2)
        v_212 = taggedPoint(o(p2, y_vec, z_vec, h - yC, -tw), 2)
        lines = [[v_11, v_12], [v_12, v_19], [v_19, v_110], [v_110, v_111],
                 [v_111, v_112], [v_112, v_17], [v_17, v_18], [v_18, v_11],
                 [v_21, v_22], [v_22, v_29], [v_29, v_210], [v_210, v_211],
                 [v_211, v_212], [v_212, v_27], [v_27, v_28], [v_28, v_21],
                 [v_11, v_21], [v_12, v_22], [v_17, v_27], [v_18, v_28],
                 [v_19, v_29], [v_110, v_210], [v_111, v_211], [v_112, v_212]]
        faces = [[v_11, v_12, v_19], [v_19, v_18, v_11],
                 [v_112, v_17, v_110], [v_110, v_111, v_112],
                 [v_29, v_22, v_21], [v_21, v_28, v_29],
                 [v_210, v_27, v_212], [v_212, v_211, v_210],
                 [v_19, v_12, v_22], [v_22, v_29, v_19],
                 [v_11, v_18, v_28], [v_28, v_21, v_11],
                 [v_111, v_110, v_210], [v_210, v_211, v_111],
                 [v_17, v_112, v_212], [v_212, v_27, v_17],
                 [v_11, v_21, v_12], [v_21, v_22, v_12],
                 [v_112, v_111, v_212], [v_212, v_111, v_211],
                 [v_18, v_17, v_27], [v_27, v_28, v_18],
                 [v_110, v_19, v_29], [v_29, v_210, v_110]]

    return lines, faces


def materializeBeamGeometry(lines_t, faces_t, p1, p2, rot1=None, rot2=None, attr1=None, attr2=None):
    use_attr = attr1 is not None or attr2 is not None

    def mat_vert(v):
        xyz, end = v
        origin = p1 if end == 1 else p2
        rot = rot1 if end == 1 else rot2
        if rot is not None:
            xyz = rotateAboutOrigin(xyz, origin, rot)
        if use_attr:
            return [xyz, attr1 if end == 1 else attr2]
        return xyz

    lines = [[mat_vert(a), mat_vert(b)] for a, b in lines_t]
    faces = [[mat_vert(a), mat_vert(b), mat_vert(c)] for a, b, c in faces_t]
    return lines, faces


def drawBeamLinesFlat(lines, rgb=(0.05, 0.1, 0.05), width=2.0):
    glLineWidth(width)
    glColor3f(rgb[0], rgb[1], rgb[2])
    for line in lines:
        glBegin(GL_LINES)
        glVertex3f(line[0][0], line[0][1], line[0][2])
        glVertex3f(line[1][0], line[1][1], line[1][2])
        glEnd()


def drawBeamFacesFlat(faces, rgb=(0.2, 0.4, 0.2)):
    glColor3f(rgb[0], rgb[1], rgb[2])
    for face in faces:
        p0, p1, p2 = face[0], face[1], face[2]
        glBegin(GL_TRIANGLES)
        emitFlatNormal(p0, p1, p2)
        glVertex3f(p0[0], p0[1], p0[2])
        glVertex3f(p1[0], p1[1], p1[2])
        glVertex3f(p2[0], p2[1], p2[2])
        glEnd()


def drawBeamFacesContour(faces, vmin, vmax):
    for face in faces:
        p0 = face[0][0]
        p1 = face[1][0]
        p2 = face[2][0]
        glBegin(GL_TRIANGLES)
        emitFlatNormal(p0, p1, p2)
        emitContourVertex(p0[0], p0[1], p0[2], face[0][1], vmin, vmax)
        emitContourVertex(p1[0], p1[1], p1[2], face[1][1], vmin, vmax)
        emitContourVertex(p2[0], p2[1], p2[2], face[2][1], vmin, vmax)
        glEnd()


def drawBeamFacesRGB(faces):
    for face in faces:
        p0 = face[0][0]
        p1 = face[1][0]
        p2 = face[2][0]
        glBegin(GL_TRIANGLES)
        emitFlatNormal(p0, p1, p2)
        glColor3f(face[0][1][0], face[0][1][1], face[0][1][2])
        glVertex3f(p0[0], p0[1], p0[2])
        glColor3f(face[1][1][0], face[1][1][1], face[1][1][2])
        glVertex3f(p1[0], p1[1], p1[2])
        glColor3f(face[2][1][0], face[2][1][1], face[2][1][2])
        glVertex3f(p2[0], p2[1], p2[2])
        glEnd()


def drawBeamLinesAttributed(lines, width=2.0, line_rgb=(0.05, 0.1, 0.05), disable_texture=False):
    glLineWidth(width)
    if disable_texture:
        glDisable(GL_TEXTURE_1D)
    glColor3f(line_rgb[0], line_rgb[1], line_rgb[2])
    for line in lines:
        glBegin(GL_LINES)
        glVertex3f(line[0][0][0], line[0][0][1], line[0][0][2])
        glVertex3f(line[1][0][0], line[1][0][1], line[1][0][2])
        glEnd()
    if disable_texture:
        glEnable(GL_TEXTURE_1D)


def nodeCoord(node):
    return [node.coord[0][0], node.coord[1][0], node.coord[2][0]]


def dispCoordRot(node, solution, scale_factor):
    d = node.solutions[solution]['displacement']
    coord = [node.coord[0][0] + scale_factor * d[0],
             node.coord[1][0] + scale_factor * d[1],
             node.coord[2][0] + scale_factor * d[2]]
    rot = [scale_factor * d[3], scale_factor * d[4], scale_factor * d[5]]
    return coord, rot


def drawModelBeamCrossSections(elements, nodes, sections):
    for j in elements:
        el = elements[j]
        if el.type not in BEAM_ROD_TYPES or el.section is None:
            continue
        if 'Cross section' not in sections[el.section] or not hasattr(el, 'orientation'):
            continue
        p1 = nodeCoord(nodes[el.nodes[0].number])
        p2 = nodeCoord(nodes[el.nodes[1].number])
        y_vec = el.orientation['y-vec']
        z_vec = el.orientation['z-vec']
        lines_t, faces_t = buildBeamExtrusion(p1, p2, y_vec, z_vec, sections[el.section]['Cross section'])
        if not lines_t and not faces_t:
            continue
        lines, faces = materializeBeamGeometry(lines_t, faces_t, p1, p2)
        drawBeamLinesFlat(lines, rgb=(0.05, 0.1, 0.05), width=2.0)
        drawBeamFacesFlat(faces, rgb=(0.2, 0.4, 0.2))


def drawDisplacementBeamCrossSections(elements, nodes, solution, subresult, scale_factor, vmin, vmax):
    for j in elements:
        el = elements[j]
        if el.type not in BEAM_ROD_TYPES:
            continue
        if not hasattr(el, 'crossSection') or not hasattr(el, 'orientation'):
            continue
        p1, rot1 = dispCoordRot(nodes[el.nodes[0].number], solution, scale_factor)
        p2, rot2 = dispCoordRot(nodes[el.nodes[1].number], solution, scale_factor)
        attr1 = displacementScalar(el.nodes[0], solution, subresult)
        attr2 = displacementScalar(el.nodes[1], solution, subresult)
        y_vec = el.orientation['y-vec']
        z_vec = el.orientation['z-vec']
        lines_t, faces_t = buildBeamExtrusion(p1, p2, y_vec, z_vec, el.crossSection)
        if not lines_t and not faces_t:
            continue
        lines, faces = materializeBeamGeometry(lines_t, faces_t, p1, p2, rot1, rot2, attr1, attr2)
        drawBeamLinesAttributed(lines, width=2.0, line_rgb=(0.05, 0.1, 0.05), disable_texture=True)
        drawBeamFacesContour(faces, vmin, vmax)


def drawElementForceBeamCrossSection(element, nodes, solution, scale_factor, node1_color, node2_color):
    if not hasattr(element, 'crossSection') or not hasattr(element, 'orientation'):
        return
    p1, rot1 = dispCoordRot(nodes[element.nodes[0].number], solution, scale_factor)
    p2, rot2 = dispCoordRot(nodes[element.nodes[1].number], solution, scale_factor)
    y_vec = element.orientation['y-vec']
    z_vec = element.orientation['z-vec']
    lines_t, faces_t = buildBeamExtrusion(p1, p2, y_vec, z_vec, element.crossSection)
    if not lines_t and not faces_t:
        return
    lines, faces = materializeBeamGeometry(lines_t, faces_t, p1, p2, rot1, rot2, node1_color, node2_color)
    drawBeamLinesAttributed(lines, width=2.0, line_rgb=(0.05, 0.1, 0.05), disable_texture=False)
    drawBeamFacesRGB(faces)


def _modeBeamEndState(el, nodes, mesh, eigenvector, move, is3D):
    '''Return (p1, p2, rot1, rot2) for a beam/rod under a mode shape frame.'''
    n0 = el.nodes[0].number
    n1 = el.nodes[1].number
    if el.type in ('BEAM2N2D', 'BEAM2N'):
        p1 = [nodes[n0].coord[0][0] + move * eigenvector[mesh.NFMT[n0]],
              nodes[n0].coord[1][0] + move * eigenvector[mesh.NFMT[n0] + 1], 0.]
        p2 = [nodes[n1].coord[0][0] + move * eigenvector[mesh.NFMT[n1]],
              nodes[n1].coord[1][0] + move * eigenvector[mesh.NFMT[n1] + 1], 0.]
        if is3D:
            p1[2] = nodes[n0].coord[2][0] + move * eigenvector[mesh.NFMT[n0] + 2]
            p2[2] = nodes[n1].coord[2][0] + move * eigenvector[mesh.NFMT[n1] + 2]
            rot1 = [move * eigenvector[mesh.NFMT[n0] + 3],
                    move * eigenvector[mesh.NFMT[n0] + 4],
                    move * eigenvector[mesh.NFMT[n0] + 5]]
            rot2 = [move * eigenvector[mesh.NFMT[n1] + 3],
                    move * eigenvector[mesh.NFMT[n1] + 4],
                    move * eigenvector[mesh.NFMT[n1] + 5]]
        else:
            rot1 = [0., 0., move * eigenvector[mesh.NFMT[n0] + 2]]
            rot2 = [0., 0., move * eigenvector[mesh.NFMT[n1] + 2]]
    else:
        p1 = [nodes[n0].coord[0][0] + move * eigenvector[mesh.NFMT[n0]],
              nodes[n0].coord[1][0] + move * eigenvector[mesh.NFMT[n0] + 1], 0.]
        p2 = [nodes[n1].coord[0][0] + move * eigenvector[mesh.NFMT[n1]],
              nodes[n1].coord[1][0] + move * eigenvector[mesh.NFMT[n1] + 1], 0.]
        if is3D:
            p1[2] = nodes[n0].coord[2][0] + move * eigenvector[mesh.NFMT[n0] + 2]
            p2[2] = nodes[n1].coord[2][0] + move * eigenvector[mesh.NFMT[n1] + 2]
        rot1 = [0., 0., 0.]
        rot2 = [0., 0., 0.]
    return p1, p2, rot1, rot2


def drawModeshapeBeamCrossSections(elements, nodes, mesh, eigenvector, move, is3D):
    '''Legacy solid-green beam mode shapes (kept for compatibility).'''
    for j in elements:
        el = elements[j]
        if el.type not in BEAM_ROD_TYPES:
            continue
        if not hasattr(el, 'crossSection') or not hasattr(el, 'orientation'):
            continue
        p1, p2, rot1, rot2 = _modeBeamEndState(el, nodes, mesh, eigenvector, move, is3D)
        y_vec = el.orientation['y-vec']
        z_vec = el.orientation['z-vec']
        lines_t, faces_t = buildBeamExtrusion(p1, p2, y_vec, z_vec, el.crossSection)
        if not lines_t and not faces_t:
            continue
        lines, faces = materializeBeamGeometry(lines_t, faces_t, p1, p2, rot1, rot2)
        drawBeamLinesFlat(lines, rgb=(0.0, 0.2, 0.0), width=2.0)
        drawBeamFacesFlat(faces, rgb=(0.0, 0.7, 0.0))


def drawModeShapeBeamCrossSections(elements, nodes, mesh, eigenvector, move, is3D,
                                   nodal_scalars, vmin, vmax):
    '''Beam/rod solid sections contoured by nodal mode/SED scalars.'''
    for j in elements:
        el = elements[j]
        if el.type not in BEAM_ROD_TYPES:
            continue
        if not hasattr(el, 'crossSection') or not hasattr(el, 'orientation'):
            continue
        n0 = el.nodes[0].number
        n1 = el.nodes[1].number
        p1, p2, rot1, rot2 = _modeBeamEndState(el, nodes, mesh, eigenvector, move, is3D)
        attr1 = nodal_scalars.get(n0, 0.0)
        attr2 = nodal_scalars.get(n1, 0.0)
        y_vec = el.orientation['y-vec']
        z_vec = el.orientation['z-vec']
        lines_t, faces_t = buildBeamExtrusion(p1, p2, y_vec, z_vec, el.crossSection)
        if not lines_t and not faces_t:
            continue
        lines, faces = materializeBeamGeometry(lines_t, faces_t, p1, p2, rot1, rot2, attr1, attr2)
        drawBeamLinesAttributed(lines, width=2.0, line_rgb=(0.05, 0.1, 0.05), disable_texture=True)
        drawBeamFacesContour(faces, vmin, vmax)


def drawFieldBeamCrossSections(elements, nodes, solution, field, subresult,
                               scale_factor, vmin, vmax, averaged=False):
    '''
    Contour beam/rod solid cross-sections by stress or strain.
    Unaveraged: recover scalars at each surface point from section forces.
    Averaged: use nodal avg_stress / avg_strain as end scalars (like displacement).
    '''
    avg_key = 'avg_stress' if field == 'stress' else 'avg_strain'
    for j in elements:
        el = elements[j]
        if el.type not in ('BEAM2N', 'BEAM2N2D'):
            continue
        if solution not in el.solutions or field not in el.solutions[solution]:
            continue
        if not hasattr(el, 'crossSection') or not hasattr(el, 'orientation'):
            continue

        p1, rot1 = dispCoordRot(nodes[el.nodes[0].number], solution, scale_factor)
        p2, rot2 = dispCoordRot(nodes[el.nodes[1].number], solution, scale_factor)
        y_vec = el.orientation['y-vec']
        z_vec = el.orientation['z-vec']
        lines_t, faces_t = buildBeamExtrusion(p1, p2, y_vec, z_vec, el.crossSection)
        if not faces_t:
            continue

        if averaged:
            s1 = averageFieldScalar(el.nodes[0], solution, avg_key, subresult)
            s2 = averageFieldScalar(el.nodes[1], solution, avg_key, subresult)
            if s1 is None or s2 is None:
                continue
            lines, faces = materializeBeamGeometry(
                lines_t, faces_t, p1, p2, rot1, rot2, s1, s2)
            drawBeamLinesAttributed(lines, width=2.0, line_rgb=(0.05, 0.1, 0.05),
                                    disable_texture=True)
            drawBeamFacesContour(faces, vmin, vmax)
            continue

        props = el.solutions[solution].get('beam_section_props')
        ef = el.solutions[solution].get('elementforce')
        if props is None or ef is None:
            # Fallback: constant per-end nodal field values
            try:
                s1 = el.solutions[solution][field]['nodal'][1][subresult]
                s2 = el.solutions[solution][field]['nodal'][2][subresult]
            except (KeyError, TypeError):
                continue
            lines, faces = materializeBeamGeometry(
                lines_t, faces_t, p1, p2, rot1, rot2, s1, s2)
            drawBeamLinesAttributed(lines, width=2.0, line_rgb=(0.05, 0.1, 0.05),
                                    disable_texture=True)
            drawBeamFacesContour(faces, vmin, vmax)
            continue

        is2d = el.type == 'BEAM2N2D'
        f1 = beamEndForces(ef, 1, is2d=is2d)
        f2 = beamEndForces(ef, 2, is2d=is2d)
        cross = el.crossSection

        faces = []
        for tri in faces_t:
            out = []
            for v in tri:
                xyz, end = v
                origin = p1 if end == 1 else p2
                rot = rot1 if end == 1 else rot2
                y, z = localYZ(xyz, origin, y_vec, z_vec)
                forces = f1 if end == 1 else f2
                s = fieldScalarAtPoint(y, z, forces, props, cross, field, subresult)
                if rot is not None:
                    xyz = rotateAboutOrigin(xyz, origin, rot)
                out.append([xyz, s])
            faces.append(out)

        lines = []
        for ln in lines_t:
            out = []
            for v in ln:
                xyz, end = v
                origin = p1 if end == 1 else p2
                rot = rot1 if end == 1 else rot2
                if rot is not None:
                    xyz = rotateAboutOrigin(xyz, origin, rot)
                out.append([xyz, 0.0])
            lines.append(out)

        drawBeamLinesAttributed(lines, width=2.0, line_rgb=(0.05, 0.1, 0.05),
                                disable_texture=True)
        drawBeamFacesContour(faces, vmin, vmax)
