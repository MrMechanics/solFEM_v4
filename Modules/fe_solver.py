# -*- coding: utf-8 -*-
"""
Finite-element solver entry point used by the viewFEM interfacer.

Runs the same kernels as the legacy CLI :class:`solver.Solver` for all
standard element and solution types defined in ``Objects/elements.py`` and
``Objects/solutions.py``.
"""

from __future__ import annotations

import sys

sys.path.insert(1, '../Objects')

from sol_sets import resolve_elementset, resolve_nodeset
from solver import Solver

# Element types that can be instantiated from a *.sol deck (excludes stubs).
FE_ELEMENT_TYPES = frozenset({
    'ROD2N2D', 'BEAM2N2D', 'TRI3N', 'TRI6N', 'QUAD4N', 'QUAD8N',
    'ROD2N', 'BEAM2N', 'TET4N', 'TET10N', 'HEX8N', 'HEX20N',
})

FE_SOLUTION_TYPES = frozenset({'Static', 'Eigenmodes', 'ModalDynamic'})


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
            'No supported analysis found. The solver supports Static, '
            'Eigenmodes, and ModalDynamic solutions.')

    unsupported_solutions = [
        name for name, sol in inputobj.solutions.items()
        if sol.get('type') not in FE_SOLUTION_TYPES]
    if unsupported_solutions:
        print(
            '\n\tSolver will skip unsupported solution type(s): %s'
            % ', '.join(unsupported_solutions))

    bad_elements = [
        eid for eid, ed in inputobj.elements.items()
        if ed.get('type') not in FE_ELEMENT_TYPES]
    if bad_elements:
        raise FESolverError(
            'Unsupported element type(s): found %d element(s) with type '
            'outside the supported set, e.g. %s.'
            % (len(bad_elements), inputobj.elements[bad_elements[0]]['type']))

    if not inputobj.nodes:
        raise FESolverError('No nodes in model.')

    return supported


class FESolver(Solver):
    """
    Full FE solver using named or numeric sets in ``*.sol``.

    Parameters
    ----------
    inputobj : SolFileData
        Parsed solver input from :class:`reader.SolFileData`.
    """

    def __init__(self, inputobj):
        validate_fe_input(inputobj)
        self._fe_skipped_solutions = []
        super().__init__(inputobj)
        if self._fe_skipped_solutions:
            print(
                '\n\tSkipped (unsupported type): %s'
                % ', '.join(self._fe_skipped_solutions))


def sol_file_includes_static(path):
    """True when *path* defines at least one Static solution."""
    from reader import SolFileData

    inputobj = SolFileData(path)
    if inputobj.input_error:
        return False
    return any(
        sol.get('type') == 'Static'
        for sol in inputobj.solutions.values())


def sol_file_needs_processor_prompt(path):
    """True when *path* includes Static, Eigenmodes, or ModalDynamic."""
    from reader import SolFileData

    inputobj = SolFileData(path)
    if inputobj.input_error:
        return False
    return any(
        sol.get('type') in ('Static', 'Eigenmodes', 'ModalDynamic')
        for sol in inputobj.solutions.values())


def run_fe_solver(path, num_threads=None):
    """Parse *path* and run :class:`FESolver`. Returns the solver instance."""
    from reader import SolFileData
    from linear_solve import configure_solver_threads, configured_solver_threads

    if num_threads is not None:
        configure_solver_threads(num_threads)
    elif configured_solver_threads() is None:
        configure_solver_threads()

    inputobj = SolFileData(path)
    if inputobj.input_error:
        raise FESolverError('Input file has parse errors.')
    types = sorted({
        sol.get('type') for sol in inputobj.solutions.values()
        if sol.get('type') in FE_SOLUTION_TYPES})
    label = ' / '.join(types) if types else 'FE'
    print('\n\n\tFE Solver (%s)' % label)
    print('\t----------------------------------------\n')
    return FESolver(inputobj)
