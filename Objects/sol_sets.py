# -*- coding: utf-8 -*-
"""
Named and numeric nodeset / elementset references in ``*.sol`` files.

Set definitions use the token immediately after ``SET_NODES`` or
``SET_ELEMENTS`` as the set id (integer or name). Loads, boundaries,
constraints, and ``MESHES`` lines reference that id.

RESULTS lines use ``plot`` / ``text`` with a nodeset or elementset name
(e.g. ``all_nodes``, ``all_elements``) and an optional trailing component
index (``result DOF``).
"""


ALL_NODES_SET_NAME = 'all_nodes'
ALL_ELEMENTS_SET_NAME = 'all_elements'

NODE_RESULT_KEYS = frozenset({
    'displacement', 'nodeforce', 'acceleration', 'velocity', 'frf_accel',
    'srs_accel',
})
ELEM_RESULT_KEYS = frozenset({
    'stress', 'strain', 'elementforce',
})


def parse_set_id(token):
    """
    Parse a set identifier from a ``*.sol`` line.

    Returns ``int`` if *token* is all digits, otherwise the stripped string.
    """
    token = str(token).strip()
    if not token:
        raise ValueError('empty set id')
    if token.lstrip('-').isdigit():
        return int(token)
    return token


def parse_result_spec_from_line(line):
    """
    Parse ``plot`` / ``text`` clauses from a RESULTS sub-line.

    Returns a spec dict (``plot``, ``text``, optional ``result DOF``) or
    ``None`` if neither clause is present.
    """
    spec = {}
    if 'plot' in line:
        idx = line.index('plot') + 1
        spec['plot'] = parse_set_id(line[idx])
        idx += 1
        if idx < len(line):
            tok = str(line[idx]).strip()
            if tok.lstrip('-').isdigit():
                spec['result DOF'] = int(tok)
    if 'text' in line:
        idx = line.index('text') + 1
        spec['text'] = parse_set_id(line[idx])
        idx += 1
        if idx < len(line):
            tok = str(line[idx]).strip()
            if tok.lstrip('-').isdigit() and 'result DOF' not in spec:
                spec['result DOF'] = int(tok)
    return spec or None


def normalize_solution_result_spec(key, spec):
    """
    Upgrade legacy specs that stored only a numeric ``plot`` (component index)
    to named sets plus ``result DOF``.
    """
    if not isinstance(spec, dict) or 'plot' not in spec:
        return spec
    plot = spec['plot']
    if isinstance(plot, str):
        return spec
    if 'result DOF' in spec or 'text' in spec:
        return spec
    if key in NODE_RESULT_KEYS:
        out = dict(spec)
        out['plot'] = ALL_NODES_SET_NAME
        out['result DOF'] = int(plot)
        return out
    if key in ELEM_RESULT_KEYS:
        out = dict(spec)
        out['plot'] = ALL_ELEMENTS_SET_NAME
        out['result DOF'] = int(plot)
        return out
    return spec


def resolve_nodeset(nodesets, ref):
    """
    Resolve *ref* (int, str, or numeric string) to a list of node ids.

    Raises ``KeyError`` if the set is unknown.
    """
    if ref in nodesets:
        return list(nodesets[ref])
    if isinstance(ref, str):
        try:
            ik = int(ref)
            if ik in nodesets:
                return list(nodesets[ik])
        except ValueError:
            pass
    raise KeyError('Unknown nodeset: %r' % (ref,))


def resolve_elementset(elementsets, ref):
    """Resolve *ref* to a list of element ids. Raises ``KeyError`` if unknown."""
    if ref in elementsets:
        return list(elementsets[ref])
    if isinstance(ref, str):
        try:
            ik = int(ref)
            if ik in elementsets:
                return list(elementsets[ik])
        except ValueError:
            pass
    raise KeyError('Unknown elementset: %r' % (ref,))


def expand_id_ranges(tokens):
    """
    Expand comma-separated id tokens (``1``, ``3 - 7``) to a sorted unique list.
    """
    out = []
    for n in tokens:
        n = str(n).strip()
        if not n:
            continue
        if '-' not in n:
            out.append(int(n))
        else:
            r_n = n.split('-')
            lo, hi = int(r_n[0]), int(r_n[1])
            for n_i in range(lo, hi):
                out.append(n_i)
            out.append(hi)
    return sorted(set(out))
