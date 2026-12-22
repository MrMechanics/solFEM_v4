#! /usr/bin/env python3
#
# Shared stress/strain plot field names and continuum tensor enrichment.
#

from math import sqrt
import numpy as np

# Continuum 3D (HEX/TET) plot subresults
CONTINUUM_3D_STRESS_SUBRESULTS = [
    'VonMises', 'Tresca',
    'S_xx', 'S_yy', 'S_zz', 'S_xy', 'S_xz', 'S_yz',
    'MaxPrincipal', 'MinPrincipal',
]
CONTINUUM_3D_STRAIN_SUBRESULTS = list(CONTINUUM_3D_STRESS_SUBRESULTS)

# Continuum 2D (TRI/QUAD) — no out-of-plane shear / normal components
CONTINUUM_2D_STRESS_SUBRESULTS = [
    'VonMises', 'Tresca',
    'S_xx', 'S_yy', 'S_xy',
    'MaxPrincipal', 'MinPrincipal',
]
CONTINUUM_2D_STRAIN_SUBRESULTS = list(CONTINUUM_2D_STRESS_SUBRESULTS)

# Back-compat aliases (3D full set)
CONTINUUM_STRESS_SUBRESULTS = list(CONTINUUM_3D_STRESS_SUBRESULTS)
CONTINUUM_STRAIN_SUBRESULTS = list(CONTINUUM_3D_STRAIN_SUBRESULTS)

# Beam plot subresults (stress and strain use the same names)
BEAM_STRESS_SUBRESULTS = [
    'VonMises', 'Axial', 'Bend-My', 'Bend-Mz',
    'Shear-Vy', 'Shear-Vz', 'Torsion-Mx',
]
BEAM_STRAIN_SUBRESULTS = list(BEAM_STRESS_SUBRESULTS)

BEAM_TYPES = ('BEAM2N', 'BEAM2N2D')
CONTINUUM_2D_TYPES = ('TRI3N', 'TRI6N', 'QUAD4N', 'QUAD8N')
CONTINUUM_3D_TYPES = ('TET4N', 'TET10N', 'HEX8N', 'HEX20N')
CONTINUUM_TYPES = CONTINUUM_2D_TYPES + CONTINUUM_3D_TYPES
SHELL_TYPES = ('SHELL3N', 'SHELL4N', 'SHELL6N', 'SHELL8N')

# History / FRF result caps (ModalDynamic, SteadyState)
HISTORY_NODE_CAP = 25
HISTORY_ELEMENT_CAP = 15
HISTORY_NODE_RESULTS = ('displacement', 'velocity', 'acceleration')
HISTORY_ELEMENT_RESULTS = ('stress', 'strain')

NODE_DOF_NAMES = ['X', 'Y', 'Z', 'RX', 'RY', 'RZ']
NODE_DOF_TREE_LABELS = {
    'X': 'x', 'Y': 'y', 'Z': 'z', 'RX': 'rx', 'RY': 'ry', 'RZ': 'rz',
}
HISTORY_RESULT_TREE_LABELS = {
    'displacement': 'Displacement',
    'velocity': 'Velocity',
    'acceleration': 'Acceleration',
    'stress': 'Stress',
    'strain': 'Strain',
}
FRF_PART_TREE = (
    ('Re', 'REAL'),
    ('Im', 'IMAG'),
    ('Magn', 'MAGN'),
    ('Phase', 'PHASE'),
)
INVARIANT_FIELD_KEYS = {
    'VonMises', 'Tresca', 'MaxPrincipal', 'MinPrincipal',
    'MaxPrinc', 'MinPrinc', 'MaxShear',
}
STRAIN_TREE_LABELS = {
    'S_xx': 'e_xx', 'S_yy': 'e_yy', 'S_zz': 'e_zz',
    'S_xy': 'e_xy', 'S_xz': 'e_xz', 'S_yz': 'e_yz',
}

# Flat shell: top-fiber stress + section resultants
SHELL_STRESS_SUBRESULTS = [
    'VonMises', 'Tresca',
    'S_xx', 'S_yy', 'S_xy',
    'M_xx', 'M_yy', 'M_xy',
    'N_xx', 'N_yy', 'N_xy',
    'Q_x', 'Q_y',
    'MaxPrincipal', 'MinPrincipal',
]
SHELL_STRAIN_SUBRESULTS = [
    'VonMises', 'Tresca',
    'S_xx', 'S_yy', 'S_xy',
    'kappa_x', 'kappa_y', 'kappa_xy',
    'gamma_x', 'gamma_y',
    'MaxPrincipal', 'MinPrincipal',
]

# Short labels for .res table headers (fit in 12-char columns)
TEXT_HEADER_LABELS = {
    'VonMises': '  VONMISES',
    'Tresca': '   TRESCA',
    'S_xx': '    S_XX',
    'S_yy': '    S_YY',
    'S_zz': '    S_ZZ',
    'S_xy': '    S_XY',
    'S_xz': '    S_XZ',
    'S_yz': '    S_YZ',
    'MaxPrincipal': '  MAXPRIN.',
    'MinPrincipal': '  MINPRIN.',
    'Axial': '   AXIAL',
    'Bend-My': '  BEND-MY',
    'Bend-Mz': '  BEND-MZ',
    'Shear-Vy': ' SHEAR-VY',
    'Shear-Vz': ' SHEAR-VZ',
    'Torsion-Mx': 'TORSION-MX',
    'M_xx': '    M_XX',
    'M_yy': '    M_YY',
    'M_xy': '    M_XY',
    'Q_x': '     Q_X',
    'Q_y': '     Q_Y',
    'kappa_x': '  KAPPA_X',
    'kappa_y': '  KAPPA_Y',
    'kappa_xy': ' KAPPA_XY',
    'gamma_x': '  GAMMA_X',
    'gamma_y': '  GAMMA_Y',
    'N_xx': '    N_XX',
    'N_yy': '    N_YY',
    'N_xy': '    N_XY',
}

# Keys that are not plottable scalars for averaging
NON_SCALAR_KEYS = {
    'stress_tensor', 'strain_tensor', 'Principal', 'elm_count',
    'sigma_x', 'tau_xy', 'tau_xz', 'eps_x', 'gamma_xy', 'gamma_xz',
    # Legacy duplicates kept for old pickles / text writers — do not average twice
    'MaxPrinc', 'MinPrinc', 'MaxShear',
}

# Old pickle / text-writer aliases
SUBRESULT_ALIASES = {
    'MaxPrinc': 'MaxPrincipal',
    'MinPrinc': 'MinPrincipal',
    'MaxShear': 'Tresca',  # MaxShear was Tresca/2; prefer Tresca going forward
}


def resolveSubresult(entry, subresult):
    '''Look up a plot scalar, honouring legacy aliases.'''
    if subresult in entry:
        return entry[subresult]
    alt = SUBRESULT_ALIASES.get(subresult)
    if alt is not None and alt in entry:
        val = entry[alt]
        # Legacy MaxShear requests against new Tresca storage
        if subresult == 'MaxShear' and alt == 'Tresca':
            return 0.5 * val
        return val
    # New name requested but only legacy stored
    for legacy, modern in (('MaxPrinc', 'MaxPrincipal'),
                           ('MinPrinc', 'MinPrincipal')):
        if subresult == modern and legacy in entry:
            return entry[legacy]
    if subresult == 'Tresca':
        if 'MaxShear' in entry:
            return 2.0 * entry['MaxShear']
        if 'MaxPrinc' in entry and 'MinPrinc' in entry:
            return entry['MaxPrinc'] - entry['MinPrinc']
        if 'MaxPrincipal' in entry and 'MinPrincipal' in entry:
            return entry['MaxPrincipal'] - entry['MinPrincipal']
    return None


def scalarKeys(entry):
    '''Averageable / plottable scalar keys present on a field entry.'''
    keys = []
    for k, v in entry.items():
        if k in NON_SCALAR_KEYS:
            continue
        if isinstance(v, (bool,)):
            continue
        if isinstance(v, (int, float, np.floating)):
            keys.append(k)
    return keys


def fieldKeysForElementType(elm_type, field='stress'):
    '''Ordered plot/text column keys for an element type.'''
    if elm_type in BEAM_TYPES:
        return list(BEAM_STRESS_SUBRESULTS if field == 'stress' else BEAM_STRAIN_SUBRESULTS)
    if elm_type in SHELL_TYPES:
        return list(SHELL_STRESS_SUBRESULTS if field == 'stress' else SHELL_STRAIN_SUBRESULTS)
    if elm_type in CONTINUUM_2D_TYPES:
        return list(CONTINUUM_2D_STRESS_SUBRESULTS if field == 'stress'
                    else CONTINUUM_2D_STRAIN_SUBRESULTS)
    if elm_type in CONTINUUM_3D_TYPES:
        return list(CONTINUUM_3D_STRESS_SUBRESULTS if field == 'stress'
                    else CONTINUUM_3D_STRAIN_SUBRESULTS)
    # Rods / unknown — VonMises only if present
    return ['VonMises', 'MaxPrincipal', 'MinPrincipal']


def extremeNodalFieldValues(nodal_dict, keys):
    '''
    Reduce element nodal field entries to one value per key.
    VonMises/Tresca/Torsion-Mx: max. MinPrincipal: min. Others: max |value| (sign kept).
    '''
    extremes = {k: None for k in keys}
    for entry in nodal_dict.values():
        for k in keys:
            v = resolveSubresult(entry, k)
            if v is None:
                continue
            if extremes[k] is None:
                extremes[k] = v
                continue
            if k in ('MinPrincipal', 'MinPrinc'):
                if v < extremes[k]:
                    extremes[k] = v
            elif k in ('VonMises', 'Tresca', 'Torsion-Mx'):
                if v > extremes[k]:
                    extremes[k] = v
            else:
                if abs(v) > abs(extremes[k]):
                    extremes[k] = v
    for k in keys:
        if extremes[k] is None:
            extremes[k] = 0.0
    return extremes


def finalizeContinuumStress(entry):
    '''
    Fill continuum stress plot fields from Voigt stress_tensor.
    3D order in this codebase (from B-matrix): [xx, yy, zz, xy, yz, xz]
    2D order: [xx, yy, xy] — only in-plane components are stored.
    '''
    t = np.asarray(entry['stress_tensor'], dtype=float).reshape(-1)
    if t.size == 3:
        sxx, syy, sxy = float(t[0]), float(t[1]), float(t[2])
        von = sqrt(sxx ** 2 - sxx * syy + syy ** 2 + 3.0 * sxy ** 2)
        mid = 0.5 * (sxx + syy)
        rad = sqrt(((sxx - syy) * 0.5) ** 2 + sxy ** 2)
        max_p = mid + rad
        min_p = mid - rad
        tresca = max_p - min_p
        entry['VonMises'] = von
        entry['Tresca'] = tresca
        entry['S_xx'] = sxx
        entry['S_yy'] = syy
        entry['S_xy'] = sxy
        entry['MaxPrincipal'] = max_p
        entry['MinPrincipal'] = min_p
        entry['MaxPrinc'] = max_p
        entry['MinPrinc'] = min_p
        entry['MaxShear'] = 0.5 * tresca
        for k in ('S_zz', 'S_xz', 'S_yz'):
            entry.pop(k, None)
        return entry

    sxx = float(t[0]); syy = float(t[1]); szz = float(t[2])
    sxy = float(t[3]); syz = float(t[4]); sxz = float(t[5])
    von = sqrt(((sxx - syy) ** 2 + (syy - szz) ** 2 + (sxx - szz) ** 2
                + 6.0 * (sxy ** 2 + syz ** 2 + sxz ** 2)) / 2.0)
    principals = np.linalg.eigvalsh([
        [sxx, sxy, sxz],
        [sxy, syy, syz],
        [sxz, syz, szz],
    ])
    max_p = float(np.max(principals))
    min_p = float(np.min(principals))
    entry['Principal'] = principals
    tresca = max_p - min_p
    entry['VonMises'] = von
    entry['Tresca'] = tresca
    entry['S_xx'] = sxx
    entry['S_yy'] = syy
    entry['S_zz'] = szz
    entry['S_xy'] = sxy
    entry['S_xz'] = sxz
    entry['S_yz'] = syz
    entry['MaxPrincipal'] = max_p
    entry['MinPrincipal'] = min_p
    entry['MaxPrinc'] = max_p
    entry['MinPrinc'] = min_p
    entry['MaxShear'] = 0.5 * tresca
    return entry


def finalizeContinuumStrain(entry):
    '''Fill continuum strain plot fields from Voigt strain_tensor (same layout).'''
    t = np.asarray(entry['strain_tensor'], dtype=float).reshape(-1)
    if t.size == 3:
        exx, eyy, exy = float(t[0]), float(t[1]), float(t[2])
        von = sqrt(exx ** 2 - exx * eyy + eyy ** 2 + 3.0 * exy ** 2)
        mid = 0.5 * (exx + eyy)
        rad = sqrt(((exx - eyy) * 0.5) ** 2 + exy ** 2)
        max_p = mid + rad
        min_p = mid - rad
        tresca = max_p - min_p
        entry['VonMises'] = von
        entry['Tresca'] = tresca
        entry['S_xx'] = exx
        entry['S_yy'] = eyy
        entry['S_xy'] = exy
        entry['MaxPrincipal'] = max_p
        entry['MinPrincipal'] = min_p
        entry['MaxPrinc'] = max_p
        entry['MinPrinc'] = min_p
        entry['MaxShear'] = 0.5 * tresca
        for k in ('S_zz', 'S_xz', 'S_yz'):
            entry.pop(k, None)
        return entry

    exx = float(t[0]); eyy = float(t[1]); ezz = float(t[2])
    exy = float(t[3]); eyz = float(t[4]); exz = float(t[5])
    von = sqrt(((exx - eyy) ** 2 + (eyy - ezz) ** 2 + (exx - ezz) ** 2
                + 6.0 * (exy ** 2 + eyz ** 2 + exz ** 2)) / 2.0)
    principals = np.linalg.eigvalsh([
        [exx, exy, exz],
        [exy, eyy, eyz],
        [exz, eyz, ezz],
    ])
    max_p = float(np.max(principals))
    min_p = float(np.min(principals))
    entry['Principal'] = principals
    tresca = max_p - min_p
    entry['VonMises'] = von
    entry['Tresca'] = tresca
    entry['S_xx'] = exx
    entry['S_yy'] = eyy
    entry['S_zz'] = ezz
    entry['S_xy'] = exy
    entry['S_xz'] = exz
    entry['S_yz'] = eyz
    entry['MaxPrincipal'] = max_p
    entry['MinPrincipal'] = min_p
    entry['MaxPrinc'] = max_p
    entry['MinPrinc'] = min_p
    entry['MaxShear'] = 0.5 * tresca
    return entry


def enrichElementFieldResults(element, solname):
    '''Post-process continuum stress/strain entries after calcStrain.'''
    if solname not in element.solutions:
        return
    sol = element.solutions[solname]
    for field, finalize in (('stress', finalizeContinuumStress),
                            ('strain', finalizeContinuumStrain)):
        if field not in sol:
            continue
        data = sol[field]
        tensor_key = 'stress_tensor' if field == 'stress' else 'strain_tensor'
        for bucket in ('nodal', 'int_points'):
            if bucket not in data:
                continue
            for _k, entry in data[bucket].items():
                if tensor_key in entry:
                    finalize(entry)


def mergeUnique(dst, src):
    for k in src:
        if k not in dst:
            dst.append(k)
    return dst


def stressSubresultsForElements(elements):
    has_2d = has_3d = has_b = has_p = False
    for el in elements.values():
        t = getattr(el, 'type', None)
        if t in BEAM_TYPES:
            has_b = True
        elif t in SHELL_TYPES:
            has_p = True
        elif t in CONTINUUM_2D_TYPES:
            has_2d = True
        elif t in CONTINUUM_3D_TYPES:
            has_3d = True
    keys = []
    if has_3d:
        mergeUnique(keys, CONTINUUM_3D_STRESS_SUBRESULTS)
    if has_2d:
        mergeUnique(keys, CONTINUUM_2D_STRESS_SUBRESULTS)
    if has_p:
        mergeUnique(keys, SHELL_STRESS_SUBRESULTS)
    if has_b:
        mergeUnique(keys, BEAM_STRESS_SUBRESULTS)
    return keys if keys else list(CONTINUUM_3D_STRESS_SUBRESULTS)


def strainSubresultsForElements(elements):
    has_2d = has_3d = has_b = has_p = False
    for el in elements.values():
        t = getattr(el, 'type', None)
        if t in BEAM_TYPES:
            has_b = True
        elif t in SHELL_TYPES:
            has_p = True
        elif t in CONTINUUM_2D_TYPES:
            has_2d = True
        elif t in CONTINUUM_3D_TYPES:
            has_3d = True
    keys = []
    if has_3d:
        mergeUnique(keys, CONTINUUM_3D_STRAIN_SUBRESULTS)
    if has_2d:
        mergeUnique(keys, CONTINUUM_2D_STRAIN_SUBRESULTS)
    if has_p:
        mergeUnique(keys, SHELL_STRAIN_SUBRESULTS)
    if has_b:
        mergeUnique(keys, BEAM_STRAIN_SUBRESULTS)
    return keys if keys else list(CONTINUUM_3D_STRAIN_SUBRESULTS)


def as1d(a):
    '''Flatten a result series to a 1-D numpy array.'''
    return np.asarray(a).reshape(-1)


def complexParts(c):
    '''Split a complex series into REAL / IMAG / MAGN / PHASE (degrees).'''
    c = np.asarray(c).reshape(-1)
    return {
        'REAL': np.real(c).astype(float),
        'IMAG': np.imag(c).astype(float),
        'MAGN': np.abs(c).astype(float),
        'PHASE': np.angle(c, deg=True).astype(float),
    }


def levelLabel(level):
    '''Tree and legend name for a JointHarmonic load multiplier.'''
    if level is None:
        return 'Level'
    try:
        value = float(level)
    except (TypeError, ValueError):
        return 'Level %s' % level
    if abs(value - round(value)) < 1e-6 * max(1.0, abs(value)):
        return 'Level %d' % int(round(value))
    return 'Level %g' % value


def animationGroups(sol):
    '''
    [(level label, [cycles...])] for the results tree.

    New results keep one group per requested level. Older files stored
    only the last level; those cycles still carry a level number.
    '''
    grouped = getattr(sol, 'level_cycles', None) or []
    if grouped:
        return [(levelLabel(group.get('level')), list(group.get('cycles') or []))
                for group in grouped]
    cycles = list(getattr(sol, 'resonance_cycles', None) or [])
    if not cycles and getattr(sol, 'resonance_cycle', None):
        cycles = [sol.resonance_cycle]
    if not cycles:
        cycles = list(getattr(getattr(sol, 'mesh', None), 'resonance_cycles', None) or [])
    order = []
    buckets = {}
    for cycle in cycles:
        label = levelLabel(cycle.get('level'))
        if label not in buckets:
            order.append(label)
            buckets[label] = []
        buckets[label].append(cycle)
    return [(label, buckets[label]) for label in order]


def jointPlotSeries(sol):
    '''One frequency-response record per load level, for the FRF plot.'''
    stored = getattr(sol, 'level_results', None) or []
    usable = []
    for entry in stored:
        freqs = entry.get('f')
        if freqs is not None and len(freqs) > 0:
            usable.append(entry)
    if usable:
        return usable
    levels = list(getattr(sol, 'joint_levels', None) or [])
    level = levels[-1] if levels else None
    return [{
        'level': level,
        'f': getattr(sol, 'f', None),
        'displacement': getattr(sol, 'displacement', {}) or {},
        'velocity': getattr(sol, 'velocity', {}) or {},
        'acceleration': getattr(sol, 'acceleration', {}) or {},
        'stress': getattr(sol, 'stress', {}) or {},
        'strain': getattr(sol, 'strain', {}) or {},
    }]


def strainTreeKey(key):
    '''Map stress-style continuum keys to e_xx ... for strain trees/CSV.'''
    return STRAIN_TREE_LABELS.get(key, key)


def historyFieldKeys(elm_type, field='stress', include_invariants=True):
    '''Component keys stored for a history/FRF element result.'''
    keys = list(fieldKeysForElementType(elm_type, field))
    if not include_invariants:
        keys = [k for k in keys if k not in INVARIANT_FIELD_KEYS]
    return keys
