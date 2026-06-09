# -*- coding: utf-8 -*-
"""
Finite-element solver (v1) for solid static and eigenmode analysis.

Scope: ``TET4N`` / ``TET10N``, ``Static`` and ``Eigenmodes`` solutions, named or
numeric nodesets and elementsets, ``Displacement`` boundaries, ``Force`` /
``ForceConcentrated`` / ``Gravity`` loads, and ``TouchLock`` constraints.

Reuses assembly and solution kernels from :mod:`solver` and element classes
from ``Objects/``.
"""

from __future__ import annotations

import sys

sys.path.insert(1, '../Objects')

from sol_sets import resolve_elementset, resolve_nodeset
from solver import Solver

FE_ELEMENT_TYPES = frozenset({'TET4N', 'TET10N'})
FE_SOLUTION_TYPES = frozenset({'Static', 'Eigenmodes'})


class FESolverError(Exception):
    """Raised when the model or input deck is outside FE solver scope."""


def validate_fe_input(inputobj):
    """Check that *inputobj* is solvable by :class:`FESolver`."""
    if getattr(inputobj, 'input_error', False):
        raise FESolverError('Input file has parse errors.')

    supported = [
        name for name, sol in inputobj.solutions.items()
        if sol.get('type') in FE_SOLUTION_TYPES]
    if not supported:
        raise FESolverError(
            'No Static or Eigenmodes solution found. The FE solver (v1) '
            'supports Static and Eigenmodes analysis only.')

    unsupported_solutions = [
        name for name, sol in inputobj.solutions.items()
        if sol.get('type') not in FE_SOLUTION_TYPES]
    if unsupported_solutions:
        print(
            '\n\tFE solver (v1) will skip unsupported solution(s): %s'
            % ', '.join(unsupported_solutions))

    bad_elements = [
        eid for eid, ed in inputobj.elements.items()
        if ed.get('type') not in FE_ELEMENT_TYPES]
    if bad_elements:
        raise FESolverError(
            'Unsupported element type(s) for FE solver (v1). '
            'Only TET4N and TET10N are allowed; found %d other element(s), '
            'e.g. %s.' % (
                len(bad_elements),
                inputobj.elements[bad_elements[0]]['type']))

    if not inputobj.nodes:
        raise FESolverError('No nodes in model.')

    return supported


class FESolver(Solver):
    """
    Static / eigenmodes solid solver using named or numeric sets in ``*.sol``.

    Parameters
    ----------
    inputobj : SolFileData
        Parsed solver input from :class:`reader.SolFileData`.
    """

    def __init__(self, inputobj):
        validate_fe_input(inputobj)
        self._fe_static_only = True
        self._fe_skipped_solutions = []
        super().__init__(inputobj)
        if self._fe_skipped_solutions:
            print(
                '\n\tSkipped (not Static / Eigenmodes): %s'
                % ', '.join(self._fe_skipped_solutions))


def run_fe_solver(path):
    """Parse *path* and run :class:`FESolver`. Returns the solver instance."""
    from reader import SolFileData

    inputobj = SolFileData(path)
    if inputobj.input_error:
        raise FESolverError('Input file has parse errors.')
    types = sorted({
        sol.get('type') for sol in inputobj.solutions.values()
        if sol.get('type') in FE_SOLUTION_TYPES})
    label = ' / '.join(types) if types else 'Static'
    print('\n\n\tFE Solver v1 (TET4N / TET10N, %s)' % label)
    print('\t----------------------------------------\n')
    return FESolver(inputobj)
