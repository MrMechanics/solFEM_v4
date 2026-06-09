# -*- coding: utf-8 -*-
"""Mirror stdout lines to a GUI callback (last N lines in the main window)."""

from __future__ import annotations

import sys


class TeeStdout:
    '''Write to the real stdout and emit complete lines to a callback.'''

    def __init__(self, original, on_line):
        self._original = original
        self._on_line = on_line
        self._pending = ''

    def write(self, s):
        if not s:
            return 0
        self._original.write(s)
        self._pending += s.replace('\r', '')
        while '\n' in self._pending:
            line, self._pending = self._pending.split('\n', 1)
            if self._on_line is not None:
                self._on_line(line)
        return len(s)

    def flush(self):
        self._original.flush()
        if self._pending:
            if self._on_line is not None:
                self._on_line(self._pending)
            self._pending = ''

    def __getattr__(self, name):
        return getattr(self._original, name)


def install_stdout_tee(on_line):
    '''Replace sys.stdout with a tee; returns the previous stdout.'''
    prev = sys.stdout
    sys.stdout = TeeStdout(prev, on_line)
    return prev
