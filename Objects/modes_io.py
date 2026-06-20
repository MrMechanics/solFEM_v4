# -*- coding: utf-8 -*-
"""Save and load modal bases to ``*.modes`` (NumPy NPZ) files."""

from __future__ import annotations

import json
import os

import numpy as np

from modal_basis import ModalBasis

MODES_FORMAT = 'solfem-modes'
MODES_VERSION = 1


def default_modes_path(deck_path, source_solution):
    """``deck.sol`` + ``eigen-1`` -> ``deck.eigen-1.modes``."""
    base, _ = os.path.splitext(deck_path)
    return base + '.' + str(source_solution) + '.modes'


def save_modes_file(path, basis: ModalBasis, deck_name=None):
    """Write *basis* to *path* (``.modes`` NPZ archive)."""
    meta = {
        'format': MODES_FORMAT,
        'version': MODES_VERSION,
        'source_solution': basis.source_solution,
        'bc_hash': basis.bc_hash,
        'deck_name': deck_name,
    }
    with open(path, 'wb') as f:
        np.savez_compressed(
            f,
            meta_json=np.array(json.dumps(meta)),
            free_dofs=basis.free_dofs,
            fixed_dofs=basis.fixed_dofs,
            index11=np.asarray(basis.index11, dtype=np.int64),
            phi=basis.phi,
            eigenvalues=basis.eigenvalues,
            eigenfrequencies=basis.eigenfrequencies,
            omega=basis.omega,
            m_modal=basis.m_modal,
            n_global_dof=np.array([basis.n_global_dof], dtype=np.int64),
        )
    print('\tSaved modal basis: %s (%d modes, %d free DOFs)'
          % (path, basis.n_modes, basis.n_free))


def load_modes_file(path):
    """Load :class:`ModalBasis` from a ``*.modes`` file."""
    if not os.path.isfile(path) and os.path.isfile(path + '.npz'):
        path = path + '.npz'
    if not os.path.isfile(path):
        raise FileNotFoundError('Modal basis file not found: %s' % path)
    data = np.load(path, allow_pickle=False)
    meta = json.loads(str(data['meta_json']))
    if meta.get('format') != MODES_FORMAT:
        raise ValueError('Unsupported modes file format: %s' % path)

    index11 = [int(x) for x in data['index11'].tolist()]
    n_global = int(data['n_global_dof'][0]) if 'n_global_dof' in data else 0

    return ModalBasis(
        source_solution=str(meta.get('source_solution', '')),
        free_dofs=np.asarray(data['free_dofs'], dtype=np.int64),
        fixed_dofs=np.asarray(data['fixed_dofs'], dtype=np.int64),
        index11=index11,
        phi=np.asarray(data['phi'], dtype=np.float64),
        eigenvalues=np.asarray(data['eigenvalues'], dtype=np.float64),
        eigenfrequencies=np.asarray(data['eigenfrequencies'], dtype=np.float64),
        omega=np.asarray(data['omega'], dtype=np.float64),
        m_modal=np.asarray(data['m_modal'], dtype=np.float64),
        bc_hash=str(meta.get('bc_hash', '')),
        n_global_dof=n_global,
    )


def resolve_modes_path(deck_path, modes_spec):
    """
    Resolve a MODES deck entry to a file path.

    *modes_spec* is either a solution name or ``['file', '/path/to/x.modes']``.
    """
    if isinstance(modes_spec, (list, tuple)) and len(modes_spec) >= 2:
        if str(modes_spec[0]).lower() == 'file':
            return os.path.normpath(str(modes_spec[1]))
    if isinstance(modes_spec, str):
        if modes_spec.lower().endswith('.modes'):
            return os.path.normpath(modes_spec)
        return default_modes_path(deck_path, modes_spec)
    raise ValueError('Invalid MODES specification: %r' % (modes_spec,))
