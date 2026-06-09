# -*- coding: utf-8 -*-
"""Progress dialog for Gmsh volume meshing (5-line log + determinate bar)."""

from PyQt5 import QtWidgets, QtCore, QtGui


class GmshProgressDialog(QtWidgets.QDialog):
    '''
    Shows the last five Gmsh status lines and a 0–100 % progress bar.
    '''

    def __init__(self, parent=None):
        super(GmshProgressDialog, self).__init__(parent)
        self.setWindowTitle('Volume meshing')
        self.setWindowModality(QtCore.Qt.WindowModal)
        self.setMinimumWidth(480)
        self.setMaximumWidth(640)
        self.setWindowFlags(
            self.windowFlags() & ~QtCore.Qt.WindowContextHelpButtonHint
        )

        layout = QtWidgets.QVBoxLayout(self)
        layout.setSpacing(10)

        title = QtWidgets.QLabel('Gmsh is generating the volume mesh…')
        title.setWordWrap(True)
        layout.addWidget(title)

        self.log_view = QtWidgets.QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setLineWrapMode(QtWidgets.QPlainTextEdit.WidgetWidth)
        self.log_view.setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.log_view.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.log_view.setFrameShape(QtWidgets.QFrame.StyledPanel)
        fm = self.log_view.fontMetrics()
        line_h = fm.lineSpacing()
        self.log_view.setFixedHeight(int(line_h * 5 + 16))
        self.log_view.setMaximumBlockCount(5)
        layout.addWidget(self.log_view)

        self.progress = QtWidgets.QProgressBar()
        self.progress.setRange(0, 100)
        self.progress.setValue(0)
        self.progress.setTextVisible(True)
        self.progress.setFormat('%p%')
        self.progress.setFixedHeight(26)
        self.progress.setStyleSheet(
            'QProgressBar {'
            '  border: 1px solid #707070;'
            '  border-radius: 5px;'
            '  background: #ececec;'
            '  text-align: center;'
            '}'
            'QProgressBar::chunk {'
            '  background-color: #3d7ea6;'
            '  border-radius: 4px;'
            '}'
        )
        layout.addWidget(self.progress)

        self._lines = []

    def append_log(self, line):
        line = (line or '').strip()
        if not line:
            return
        self._lines.append(line)
        if len(self._lines) > 5:
            self._lines = self._lines[-5:]
        self.log_view.setPlainText('\n'.join(self._lines))
        cursor = self.log_view.textCursor()
        cursor.movePosition(QtGui.QTextCursor.End)
        self.log_view.setTextCursor(cursor)
        QtWidgets.QApplication.processEvents(QtCore.QEventLoop.AllEvents, 20)

    def set_progress(self, percent, status_line=None):
        percent = max(0, min(100, int(percent)))
        self.progress.setValue(percent)
        if status_line:
            self.append_log(status_line)
        QtWidgets.QApplication.processEvents(QtCore.QEventLoop.AllEvents, 20)


def make_gmsh_progress_callback(dialog):
    '''
    Build a ``progress_cb`` for :func:`mesh_part_with_gmsh`.

    Accepts keyword args: ``log_line``, ``percent``, ``status``.
    '''

    def progress_cb(log_line=None, percent=None, status=None):
        if log_line:
            dialog.append_log(log_line)
        elif status:
            dialog.append_log(status)
        if percent is not None:
            dialog.set_progress(percent)

    return progress_cb
