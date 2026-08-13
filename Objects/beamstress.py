#! /usr/bin/env python3
#
# Beam / rod section stress recovery from element forces.
# Includes axial, bending, transverse shear, approximate torsion
# shear, and derived invariants (VonMises, principals, max shear).
#

from math import sqrt
import numpy as np

from resultfields import BEAM_STRESS_SUBRESULTS

__all__ = [
    'beamEndForces', 'sectionPropsFromElement', 'sampleSectionPoints',
    'stressAtSectionPoint', 'strainAtSectionPoint', 'fieldScalarAtPoint',
    'beamEndFieldResult', 'computeBeamStressStrain',
]


def beamEndForces(elementforce, end, is2d=False):
    '''
    Return (N, Vy, Vz, Tx, My, Mz) at beam end 1 or 2.
    elementforce layout matches BEAM2N / BEAM2N2D.calcForces.
    '''
    ef = elementforce
    N = float(ef[0])
    if is2d:
        if end == 1:
            return N, float(ef[1]), 0.0, 0.0, 0.0, float(ef[5])
        return N, float(ef[6]), 0.0, 0.0, 0.0, float(ef[10])
    if end == 1:
        return N, float(ef[1]), float(ef[2]), float(ef[3]), float(ef[4]), float(ef[5])
    return N, float(ef[6]), float(ef[7]), float(ef[8]), float(ef[9]), float(ef[10])


def sectionPropsFromElement(element):
    '''Snapshot of section stiffness props for solve-time and later plotting.'''
    sect = element.section
    E = float(sect.material.elastMod)
    nu = float(sect.material.poisson)
    G = E / (2.0 * (1.0 + nu)) if abs(1.0 + nu) > 1e-30 else 0.0
    A = float(getattr(sect, 'area', 0.0) or 0.0)
    Iyy = float(getattr(sect, 'Iyy', 0.0) or 0.0)
    Izz = float(getattr(sect, 'Izz', 0.0) or 0.0)
    Jxx = float(getattr(sect, 'Jxx', Iyy + Izz) or (Iyy + Izz))
    return {'A': A, 'Iyy': Iyy, 'Izz': Izz, 'Jxx': Jxx, 'E': E, 'G': G, 'nu': nu}


def equivalentRectHalfSizes(A, Iyy, Izz):
    if A <= 0.0:
        return 0.0, 0.0
    h = sqrt(max(12.0 * Izz / A, 0.0))
    b = sqrt(max(12.0 * Iyy / A, 0.0)) if Iyy > 0.0 else h
    return 0.5 * h, 0.5 * b


def sampleSectionPoints(cross_section, A=0.0, Iyy=0.0, Izz=0.0):
    '''
    Representative (y, z) points for extreme-fiber / shear sampling.
    y along beam y-vec, z along beam z-vec (same as beamdisplay.offsetPoint).
    '''
    pts = [(0.0, 0.0)]
    if not cross_section:
        hy, hz = equivalentRectHalfSizes(A, Iyy, Izz)
        for y in (-hy, 0.0, hy):
            for z in (-hz, 0.0, hz):
                pts.append((y, z))
        return list(set(pts))

    stype = cross_section.get('Type', '')
    if stype == 'Rectangle':
        w = cross_section['width, w'] / 2.0
        h = cross_section['height, h'] / 2.0
        iw = cross_section.get('inner width, iw', 0.0) / 2.0
        ih = cross_section.get('inner height, ih', 0.0) / 2.0
        for y in (-h, 0.0, h):
            for z in (-w, 0.0, w):
                pts.append((y, z))
        if iw > 0.0 and ih > 0.0:
            for y in (-ih, ih):
                for z in (-iw, iw):
                    pts.append((y, z))
    elif stype == 'Circle':
        r = cross_section['radius, r']
        ir = cross_section.get('inner radius, ir', 0.0)
        for k in range(8):
            ang = 2.0 * np.pi * k / 8.0
            pts.append((r * np.sin(ang), r * np.cos(ang)))
        if ir > 0.0:
            for k in range(8):
                ang = 2.0 * np.pi * k / 8.0
                pts.append((ir * np.sin(ang), ir * np.cos(ang)))
    elif stype == 'I-Beam':
        tw = cross_section['top width, tw'] / 2.0
        tt = cross_section['top thickness, tt']
        mt = cross_section['middle thickness, mt'] / 2.0
        bw = cross_section['bottom width, bw'] / 2.0
        bt = cross_section['bottom thickness, bt']
        h = cross_section['height, h'] / 2.0
        pts += [
            (-h, -bw), (-h, 0.0), (-h, bw),
            (-(h - bt), -bw), (-(h - bt), 0.0), (-(h - bt), bw),
            (0.0, -mt), (0.0, mt),
            ((h - tt), -tw), ((h - tt), 0.0), ((h - tt), tw),
            (h, -tw), (h, 0.0), (h, tw),
        ]
    elif stype == 'C-Beam':
        tw = cross_section['top width, tw']
        tt = cross_section['top thickness, tt']
        mt = cross_section['middle thickness, mt']
        bw = cross_section['bottom width, bw']
        bt = cross_section['bottom thickness, bt']
        h = cross_section['height, h']
        pts += [
            (0.0, 0.0), (h, 0.0), (0.0, bw), (h, tw),
            (bt, mt), (h - tt, mt),
        ]
    elif stype == 'T-Beam':
        tw = cross_section['top width, tw'] / 2.0
        tt = cross_section['top thickness, tt']
        mt = cross_section['middle thickness, mt'] / 2.0
        h = cross_section['height, h']
        pts += [
            (0.0, -mt), (0.0, mt),
            (h - tt, -tw), (h - tt, 0.0), (h - tt, tw),
            (h, -tw), (h, 0.0), (h, tw),
            (0.0, 0.0),
        ]
    elif stype == 'L-Beam':
        bw = cross_section['bottom width, bw']
        bt = cross_section['bottom thickness, bt']
        st = cross_section['side thickness, st']
        h = cross_section['height, h']
        pts += [
            (0.0, 0.0), (0.0, bw), (bt, bw), (bt, st),
            (h, st), (h, 0.0),
        ]
    else:
        hy, hz = equivalentRectHalfSizes(A, Iyy, Izz)
        for y in (-hy, 0.0, hy):
            for z in (-hz, 0.0, hz):
                pts.append((y, z))

    uniq = []
    seen = set()
    for y, z in pts:
        key = (round(y, 9), round(z, 9))
        if key not in seen:
            seen.add(key)
            uniq.append((float(y), float(z)))
    return uniq


def transverseShear(y, z, Vy, Vz, props, cross_section):
    '''Approximate τ_xy (from Vy) and τ_xz (from Vz).'''
    A = props['A']
    Iyy = props['Iyy']
    Izz = props['Izz']
    if A <= 0.0:
        return 0.0, 0.0

    stype = cross_section.get('Type') if cross_section else None

    if stype == 'Rectangle':
        w = cross_section['width, w']
        h = cross_section['height, h']
        tau_xy = 0.0
        tau_xz = 0.0
        if h > 0.0 and abs(Vy) > 0.0:
            tau_xy = 1.5 * (Vy / A) * (1.0 - (2.0 * y / h) ** 2)
        if w > 0.0 and abs(Vz) > 0.0:
            tau_xz = 1.5 * (Vz / A) * (1.0 - (2.0 * z / w) ** 2)
        return tau_xy, tau_xz

    if stype == 'Circle':
        r = cross_section['radius, r']
        ir = cross_section.get('inner radius, ir', 0.0)
        tau_xy = 0.0
        tau_xz = 0.0
        if r > 0.0:
            rho2 = y * y + z * z
            if ir <= 0.0:
                fac = (4.0 / 3.0) * (1.0 - rho2 / (r * r)) if r > 0.0 else 0.0
                fac = max(fac, 0.0)
                tau_xy = fac * (Vy / A)
                tau_xz = fac * (Vz / A)
            else:
                tau_xy = Vy / A
                tau_xz = Vz / A
        return tau_xy, tau_xz

    if stype == 'I-Beam':
        mt = cross_section['middle thickness, mt']
        h = cross_section['height, h']
        bt = cross_section['bottom thickness, bt']
        tt = cross_section['top thickness, tt']
        h_web = max(h - bt - tt, 1e-30)
        tau_xy = Vy / (mt * h_web) if abs(Vy) > 0.0 else 0.0
        tw = 0.5 * (cross_section['top width, tw'] + cross_section['bottom width, bw'])
        tau_xz = Vz / (tw * h) if (tw * h) > 0.0 and abs(Vz) > 0.0 else 0.0
        return tau_xy, tau_xz

    if stype in ('T-Beam', 'C-Beam', 'L-Beam'):
        return (Vy / A if abs(Vy) > 0.0 else 0.0,
                Vz / A if abs(Vz) > 0.0 else 0.0)

    hy, hz = equivalentRectHalfSizes(A, Iyy, Izz)
    h = 2.0 * hy
    w = 2.0 * hz
    tau_xy = 0.0
    tau_xz = 0.0
    if h > 0.0 and abs(Vy) > 0.0:
        tau_xy = 1.5 * (Vy / A) * (1.0 - (y / hy) ** 2) if hy > 0.0 else 1.5 * (Vy / A)
    if w > 0.0 and abs(Vz) > 0.0:
        tau_xz = 1.5 * (Vz / A) * (1.0 - (z / hz) ** 2) if hz > 0.0 else 1.5 * (Vz / A)
    return tau_xy, tau_xz


def torsionShear(y, z, Tx, props, cross_section):
    '''Approximate St. Venant torsion shear components (τ_y, τ_z).'''
    if abs(Tx) < 1e-30:
        return 0.0, 0.0
    J = props['Jxx']
    stype = cross_section.get('Type') if cross_section else None
    if stype == 'Circle':
        r = cross_section['radius, r']
        ir = cross_section.get('inner radius, ir', 0.0)
        J = 0.5 * np.pi * (r ** 4 - ir ** 4)
    if abs(J) < 1e-30:
        return 0.0, 0.0
    tau_ty = -Tx * z / J
    tau_tz = Tx * y / J
    return tau_ty, tau_tz


def stressAtSectionPoint(y, z, forces, props, cross_section=None):
    '''
    forces = (N, Vy, Vz, Tx, My, Mz)
    Returns stress contributions and VonMises at local section point (y, z).
    '''
    N, Vy, Vz, Tx, My, Mz = forces
    A = props['A']
    Iyy = props['Iyy']
    Izz = props['Izz']

    axial = (N / A) if A > 0.0 else 0.0
    bend_my = (My * z / Iyy) if Iyy > 0.0 else 0.0
    bend_mz = (-Mz * y / Izz) if Izz > 0.0 else 0.0
    sigma_x = axial + bend_my + bend_mz

    tau_xy_s, tau_xz_s = transverseShear(y, z, Vy, Vz, props, cross_section)
    tau_xy_t, tau_xz_t = torsionShear(y, z, Tx, props, cross_section)
    torsion = sqrt(tau_xy_t * tau_xy_t + tau_xz_t * tau_xz_t)
    tau_xy = tau_xy_s + tau_xy_t
    tau_xz = tau_xz_s + tau_xz_t

    von = sqrt(sigma_x * sigma_x + 3.0 * (tau_xy * tau_xy + tau_xz * tau_xz))

    return {
        'sigma_x': sigma_x,
        'tau_xy': tau_xy,
        'tau_xz': tau_xz,
        'VonMises': von,
        'Axial': axial,
        'Bend-My': bend_my,
        'Bend-Mz': bend_mz,
        'Shear-Vy': tau_xy_s,
        'Shear-Vz': tau_xz_s,
        'Torsion-Mx': torsion,
    }


def strainAtSectionPoint(y, z, forces, props, cross_section=None):
    '''Engineering strain contributions from elastic recovery of stress contributions.'''
    s = stressAtSectionPoint(y, z, forces, props, cross_section)
    E = props['E']
    G = props['G']
    if abs(E) < 1e-30 or abs(G) < 1e-30:
        return {k: 0.0 for k in BEAM_STRESS_SUBRESULTS}

    axial = s['Axial'] / E
    bend_my = s['Bend-My'] / E
    bend_mz = s['Bend-Mz'] / E
    shear_vy = s['Shear-Vy'] / G
    shear_vz = s['Shear-Vz'] / G
    torsion = s['Torsion-Mx'] / G
    eps_x = axial + bend_my + bend_mz
    gxy = shear_vy  # torsion shear direction mixed; use total for von
    gxz = shear_vz
    # Include torsion in equivalent strain via total engineering shears
    gxy_t = s['tau_xy'] / G
    gxz_t = s['tau_xz'] / G
    von = sqrt(eps_x * eps_x + 3.0 * ((0.5 * gxy_t) ** 2 + (0.5 * gxz_t) ** 2))

    return {
        'eps_x': eps_x,
        'gamma_xy': gxy_t,
        'gamma_xz': gxz_t,
        'VonMises': von,
        'Axial': axial,
        'Bend-My': bend_my,
        'Bend-Mz': bend_mz,
        'Shear-Vy': shear_vy,
        'Shear-Vz': shear_vz,
        'Torsion-Mx': torsion,
    }


def fieldScalarAtPoint(y, z, forces, props, cross_section, field, subresult):
    if field == 'strain':
        d = strainAtSectionPoint(y, z, forces, props, cross_section)
    else:
        d = stressAtSectionPoint(y, z, forces, props, cross_section)
    return d.get(subresult, d.get('VonMises', 0.0))


def beamEndFieldResult(forces, props, cross_section, field='stress'):
    '''
    Extreme values over section sample points for one beam end.
    VonMises: maximum value. Other keys: largest absolute value (sign preserved).
    '''
    pts = sampleSectionPoints(cross_section, props['A'], props['Iyy'], props['Izz'])
    result = {k: 0.0 for k in BEAM_STRESS_SUBRESULTS}
    for y, z in pts:
        if field == 'strain':
            d = strainAtSectionPoint(y, z, forces, props, cross_section)
        else:
            d = stressAtSectionPoint(y, z, forces, props, cross_section)
        if d['VonMises'] > result['VonMises']:
            result['VonMises'] = d['VonMises']
        for k in BEAM_STRESS_SUBRESULTS:
            if k == 'VonMises':
                continue
            if abs(d.get(k, 0.0)) > abs(result[k]):
                result[k] = d[k]
    return result


def computeBeamStressStrain(element, u, calc_strain, calc_stress, sol, is2d=False):
    '''
    Compute and store beam stress/strain nodal results from section forces.
    Always refreshes elementforce first.
    '''
    element.calcForces(u, sol)
    props = sectionPropsFromElement(element)
    element.solutions[sol]['beam_section_props'] = props
    cross = getattr(element, 'crossSection', None)
    ef = element.solutions[sol]['elementforce']

    f1 = beamEndForces(ef, 1, is2d=is2d)
    f2 = beamEndForces(ef, 2, is2d=is2d)

    if calc_stress:
        element.solutions[sol]['stress'] = {'nodal': {
            1: beamEndFieldResult(f1, props, cross, field='stress'),
            2: beamEndFieldResult(f2, props, cross, field='stress'),
        }}
    if calc_strain:
        element.solutions[sol]['strain'] = {'nodal': {
            1: beamEndFieldResult(f1, props, cross, field='strain'),
            2: beamEndFieldResult(f2, props, cross, field='strain'),
        }}
