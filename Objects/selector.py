#
#
#	selector.py
#  --------------
#
#	This is the selector module. It defines the InputDialog
#	object used for taking input directly from the user.
#


import sys
from numpy import pi
from PyQt5 import QtGui, QtCore, QtWidgets




class InputDialog(QtWidgets.QDialog):
    '''
Class for making a dialog box taking text input
and choices (selection boxes) from user.
'''
    def __init__(self, allInput, title, newVariables):
        super(InputDialog, self).__init__()

        self.setWindowTitle(title)
        self.setWindowIcon(QtGui.QIcon('../Icons/icon_view_result.png'))

        self.inputs = allInput['inputs']
        self.current = allInput['current']
        self.choices = allInput['choices']
        self.inOrder = allInput['inOrder']
        self.checks = allInput.get('checks') or {}
        self.newVariables = newVariables

        # Initialize the labels
        self.labels = []
        for label in range(len(self.inOrder)):
            self.labels.append(QtWidgets.QLabel(self.inOrder[label]))
            self.labels[label].setAlignment(QtCore.Qt.AlignCenter)

        # Initialize the selection boxes
        self.select_boxes = {}
        for box in range(len(self.choices[0])):
            self.select_boxes[self.choices[0][box]] = QtWidgets.QComboBox()
            if isinstance(self.choices[1], list):
                self.select_boxes[self.choices[0][box]].addItems(self.choices[1])
                self.setBoxChoiceToCurrent(self.select_boxes[self.choices[0][box]], self.choices[1], self.current[self.choices[0][box]])
                self.select_boxes[self.choices[0][box]].currentIndexChanged[str].connect(self.boxChoiceChanged)
            else:
                if box == 0:
                    box1_list = []
                    for choice in self.choices[1]:
                        box1_list.append(choice)
                    self.select_boxes[self.choices[0][box]].addItems(box1_list)
                    self.setBoxChoiceToCurrent(self.select_boxes[self.choices[0][box]], box1_list, self.current[self.choices[0][box]])
                    self.select_boxes[self.choices[0][box]].currentIndexChanged[str].connect(self.boxChoiceChanged)
                if box == 1:
                    box2_list = []
                    for choice in self.choices[1][self.current[self.choices[0][0]]]:
                        box2_list.append(choice)
                    self.select_boxes[self.choices[0][box]].addItems(box2_list)
                    self.setBoxChoiceToCurrent(self.select_boxes[self.choices[0][box]], box2_list, self.current[self.choices[0][box]])
                    self.select_boxes[self.choices[0][box]].currentIndexChanged[str].connect(self.boxChoiceChanged)
                if box == 2:
                    box3_list = self.choices[1][self.current[self.choices[0][0]]][self.current[self.choices[0][1]]]
                    self.select_boxes[self.choices[0][box]].addItems(box3_list)
                    self.setBoxChoiceToCurrent(self.select_boxes[self.choices[0][box]], box3_list, self.current[self.choices[0][box]])
                    self.select_boxes[self.choices[0][box]].currentIndexChanged[str].connect(self.boxChoiceChanged)

        # Initialize the input textboxes
        self.line_edits = {}
        for line in self.inputs:
            self.line_edits[line] = QtWidgets.QLineEdit()
            maxlen = 80 if line in ('Frequency', 'Fmin', 'Fmax', 'N points', 'Bias', 'Boundary nodesets') else 40
            self.line_edits[line].setMaxLength(maxlen)
            self.line_edits[line].setPlaceholderText(self.inputs[line])
            # Prefill so edit dialogs show current values (create dialogs too)
            self.line_edits[line].setText(str(self.inputs[line]))

        # Optional checkboxes
        self.check_boxes = {}
        for name, checked in self.checks.items():
            box = QtWidgets.QCheckBox(name)
            box.setChecked(bool(checked))
            self.check_boxes[name] = box

        # Initialize the pushbuttons
        button_ok = QtWidgets.QPushButton('OK', self)
        button_ok.clicked.connect(self.returnInput)
        button_ok.clicked.connect(self.accept)

        button_cancel = QtWidgets.QPushButton('Cancel', self)
        button_cancel.clicked.connect(self.reject)

        # Put all the labels, selection boxes, textboxes
        # and buttons into the layout of the dialog box
        layout1 = QtWidgets.QVBoxLayout()
        layout2 = QtWidgets.QHBoxLayout()
        layout3 = QtWidgets.QVBoxLayout()
        layout4 = QtWidgets.QVBoxLayout()
        layout5 = QtWidgets.QHBoxLayout()

        layout1.setContentsMargins(20,20,20,20)
        layout1.setSpacing(20)

        for label in range(len(self.inOrder)):
            layout3.addWidget(self.labels[label])
            if self.inOrder[label] in allInput['inputs']:
                layout4.addWidget(self.line_edits[self.inOrder[label]])
            if self.inOrder[label] in allInput['choices'][0]:
                layout4.addWidget(self.select_boxes[self.inOrder[label]])
            if self.inOrder[label] in self.check_boxes:
                layout4.addWidget(self.check_boxes[self.inOrder[label]])

        layout2.addLayout(layout3)
        layout2.addLayout(layout4)

        layout5.addWidget(button_cancel)
        layout5.addWidget(button_ok)
        
        layout1.addLayout(layout2)
        layout1.addLayout(layout5)

        self.setLayout(layout1)
        self.center()


    def center(self):
        '''
    Center Window on the Current Screen,
    with Multi-Monitor support
    '''
        window_geometry = self.frameGeometry()
        mousepointer_position = QtWidgets.QApplication.desktop().cursor().pos()
        screen = QtWidgets.QApplication.desktop().screenNumber(mousepointer_position)
        centerPoint = QtWidgets.QApplication.desktop().screenGeometry(screen).center()
        window_geometry.moveCenter(centerPoint)
        return bool(not self.move(window_geometry.topLeft()))


    def boxChoiceChanged(self, selected):
        '''
    Updates self.current to be what was selected
    by the user in the combobox. Also updates any
    underlying comboboxes which now are linked to
    the new selection with the use of function
    self.setBoxChoiceToCurrent().
    '''
        if isinstance(self.choices[1], list):
            sender = self.sender()
            updated = False
            for name, box in self.select_boxes.items():
                if box is sender:
                    self.current[name] = str(selected)
                    updated = True
                    break
            if not updated and self.choices[0]:
                self.current[self.choices[0][0]] = str(selected)
        else:
            if str(selected) in self.choices[1]:
                self.current[self.choices[0][0]] = str(selected)
                box2_list = []
                for choice in self.choices[1][self.current[self.choices[0][0]]]:
                    box2_list.append(choice)
                self.select_boxes[self.choices[0][1]].clear()
                self.select_boxes[self.choices[0][1]].addItems(box2_list)
                self.setBoxChoiceToCurrent(self.select_boxes[self.choices[0][1]], box2_list, box2_list[0])
                self.select_boxes[self.choices[0][1]].currentIndexChanged[str].connect(self.boxChoiceChanged)
                if isinstance(self.choices[1][self.current[self.choices[0][0]]], list):
                    pass
                else:
                    box3_list = self.choices[1][self.current[self.choices[0][0]]][self.current[self.choices[0][1]]]
                    self.select_boxes[self.choices[0][2]].clear()
                    self.select_boxes[self.choices[0][2]].addItems(box3_list)
                    self.setBoxChoiceToCurrent(self.select_boxes[self.choices[0][2]], box3_list, box3_list[0])
                    self.select_boxes[self.choices[0][2]].currentIndexChanged[str].connect(self.boxChoiceChanged)
            elif str(selected) in self.choices[1][self.current[self.choices[0][0]]]:
                self.current[self.choices[0][1]] = str(selected)
                if isinstance(self.choices[1][self.current[self.choices[0][0]]], list):
                    pass
                else:
                    box3_list = self.choices[1][self.current[self.choices[0][0]]][self.current[self.choices[0][1]]]
                    self.select_boxes[self.choices[0][2]].clear()
                    self.select_boxes[self.choices[0][2]].addItems(box3_list)
                    self.setBoxChoiceToCurrent(self.select_boxes[self.choices[0][2]], box3_list, box3_list[0])
                    self.select_boxes[self.choices[0][2]].currentIndexChanged[str].connect(self.boxChoiceChanged)
            else:
                if isinstance(self.choices[1][self.current[self.choices[0][0]]], list):
                    pass
                else:
                    self.current[self.choices[0][2]] = str(selected)


    def setBoxChoiceToCurrent(self, combobox, choices, current):
        '''
    Updates the combobox to be on the current selection
    as specified by variable. This is used to initialize
    the combobox before the user has interacted with it,
    or when the combobox is cleared and a new list of
    items are added to it.
    '''
        init_index = 0
        for i in range(len(choices)):
            if choices[i] == current:
                break
            init_index += 1
        combobox.setCurrentIndex(init_index)


    def returnInput(self):
        '''
    Changes self.inputs to what the user has
    written in the QLineEdit widgets. Alternatively
    if user has not written anything, the placeholder
    text is used.
    '''
        check_input = {}
        for prop in self.inputs:
            check_input[prop] = True
            if str(self.line_edits[prop].text()) == '':
                check_input[prop] = False
        for prop in self.inputs:
            if check_input[prop] == True:
                self.inputs[prop] = str(self.line_edits[prop].text())
            else:
                self.inputs[prop] = str(self.line_edits[prop].placeholderText())
        for prop in self.inputs:
            self.newVariables[prop] = self.inputs[prop]
        for prop in self.current:
            if prop in self.select_boxes:
                self.current[prop] = str(self.select_boxes[prop].currentText())
            self.newVariables[prop] = self.current[prop]
        for prop in self.check_boxes:
            self.newVariables[prop] = bool(self.check_boxes[prop].isChecked())



class InputSolFile(QtWidgets.QDialog):
    '''
Class for making a dialog box letting user
set up the sol-file which will be used in
FE-solver.
'''
    def __init__(self,allInput, newVariables):
        super(InputSolFile, self).__init__()

        self.setWindowTitle('New sol-file')
        self.setWindowIcon(QtGui.QIcon('../Icons/icon_new_file.png'))

        self.inputs = allInput['inputs']
        self.current = allInput['current']
        self.choices = allInput['choices']
        self.newVariables = newVariables
        self.sol_types = allInput.get('types', {})
        self.frequency_defaults = allInput.get('frequency', {})

        self.boldFont=QtGui.QFont()
        self.boldFont.setBold(True)

        # Initialize the labels
        self.name_label = QtWidgets.QLabel('File name')
        self.name_label.setAlignment(QtCore.Qt.AlignCenter)
        self.name_line = QtWidgets.QLineEdit()
        self.name_line.setMaxLength(48)
        self.name_line.setPlaceholderText(self.inputs['Name'])

        self.solution_label = QtWidgets.QLabel('Solution')
        self.solution_label.setAlignment(QtCore.Qt.AlignCenter)
        self.blank_label = QtWidgets.QLabel('\t---\t---\t---')
        self.blank_label.setAlignment(QtCore.Qt.AlignCenter)

        # Initialize the combobox
        self.solution_box = QtWidgets.QComboBox()
        box_list = []
        for sol in self.choices[1]:
            box_list.append(sol)
        self.solution_box.addItems(box_list)
        self.setBoxChoiceToCurrent(self.solution_box, box_list, self.current['Solution'])
        self.solution_box.currentIndexChanged[str].connect(self.boxChoiceChanged)

        # Initialize the pushbuttons
        self.button_add = QtWidgets.QPushButton('Add...')
        self.button_add.clicked.connect(self.addSolution)

        self.button_ok = QtWidgets.QPushButton('OK', self)
        self.button_ok.clicked.connect(self.returnInput)
        self.button_ok.clicked.connect(self.accept)

        self.button_cancel = QtWidgets.QPushButton('Cancel', self)
        self.button_cancel.clicked.connect(self.reject)

        # Put all the labels, selection boxes, textboxes,
        # checkbox and buttons into the layout of the dialog box
        self.layout1 = QtWidgets.QVBoxLayout()
        self.layout2 = QtWidgets.QHBoxLayout()
        self.layout3 = QtWidgets.QHBoxLayout()
        self.layout4 = QtWidgets.QHBoxLayout()
        self.layout5 = QtWidgets.QVBoxLayout()
        self.layout6 = QtWidgets.QHBoxLayout()

        self.layout1.setContentsMargins(20,20,20,20)
        self.layout1.setSpacing(20)

        self.layout2.addWidget(self.name_label)
        self.layout2.addWidget(self.name_line)
        self.layout3.addWidget(self.solution_label)
        self.layout3.addWidget(self.solution_box)
        self.layout3.addWidget(self.button_add)
        self.layout4.addWidget(self.blank_label)
    
        self.sol_num = 0
        self.solution_layouts = {}

        self.layout6.addWidget(self.button_cancel)
        self.layout6.addWidget(self.button_ok)
        
        self.layout1.addLayout(self.layout2)
        self.layout1.addLayout(self.layout3)
        self.layout1.addLayout(self.layout4)
        self.layout1.addLayout(self.layout5)
        self.layout1.addLayout(self.layout6)

        self.setLayout(self.layout1)
        self.center()


    def center(self):
        '''
    Center Window on the Current Screen,
    with Multi-Monitor support
    '''
        window_geometry = self.frameGeometry()
        mousepointer_position = QtWidgets.QApplication.desktop().cursor().pos()
        screen = QtWidgets.QApplication.desktop().screenNumber(mousepointer_position)
        centerPoint = QtWidgets.QApplication.desktop().screenGeometry(screen).center()
        window_geometry.moveCenter(centerPoint)
        return bool(not self.move(window_geometry.topLeft()))


    def addSolution(self):
        '''
    Adds a new solution to the main widget,
    with combobox for the user to select which
    solution they want to add.
    '''
        self.solution_layouts[self.sol_num] = {'layout': QtWidgets.QVBoxLayout(),
                                               'sublayout1': QtWidgets.QHBoxLayout(),
                                               'sublayout2': QtWidgets.QHBoxLayout(),
                                               'sublayout3': QtWidgets.QHBoxLayout(),
                                               'sublayout4': QtWidgets.QHBoxLayout(),
                                               'sublayout5': QtWidgets.QHBoxLayout(),
                                               'sublayout6': QtWidgets.QHBoxLayout(),
                                               'sublayout7': QtWidgets.QHBoxLayout(),
                                               'sublayout8': QtWidgets.QHBoxLayout(),
                                               'sublayout9': QtWidgets.QHBoxLayout(),
                                               'sublayout10': QtWidgets.QHBoxLayout(),
                                               'sublayout11': QtWidgets.QHBoxLayout(),
                                               'sublayout12': QtWidgets.QHBoxLayout(),
                                               'sublayout13': QtWidgets.QHBoxLayout(),
                                               'sublayout14': QtWidgets.QHBoxLayout(),
                                               'sublayout15': QtWidgets.QHBoxLayout(),
                                               'solution_label': QtWidgets.QLabel(self.current['Solution'])}

        blank_label = QtWidgets.QLabel('\t---\t---\t---')
        blank_label.setAlignment(QtCore.Qt.AlignCenter)
        node_elem_set_label = QtWidgets.QLabel('Node-/Elementsets')
        node_elem_set_label.setAlignment(QtCore.Qt.AlignLeft)
        num_modeshapes_label = QtWidgets.QLabel('Number of Eigenmodes')
        num_modeshapes_label.setAlignment(QtCore.Qt.AlignLeft)
        plot_label = QtWidgets.QLabel('Plt')
        plot_label.setAlignment(QtCore.Qt.AlignRight)
        plot_label.setFixedWidth(20)
        text_label = QtWidgets.QLabel('Txt')
        text_label.setAlignment(QtCore.Qt.AlignRight)
        text_label.setFixedWidth(20)
        displacement_label = QtWidgets.QLabel('Displacement')
        displacement_label.setAlignment(QtCore.Qt.AlignLeft)
        displacement_label.setFixedWidth(100)
        velocity_label = QtWidgets.QLabel('Velocity')
        velocity_label.setAlignment(QtCore.Qt.AlignLeft)
        velocity_label.setFixedWidth(100)
        acceleration_label = QtWidgets.QLabel('Acceleration')
        acceleration_label.setAlignment(QtCore.Qt.AlignLeft)
        acceleration_label.setFixedWidth(100)
        nodeforce_label = QtWidgets.QLabel('Nodeforce')
        nodeforce_label.setAlignment(QtCore.Qt.AlignLeft)
        nodeforce_label.setFixedWidth(100)
        stress_label = QtWidgets.QLabel('Stress')
        stress_label.setAlignment(QtCore.Qt.AlignLeft)
        stress_label.setFixedWidth(100)
        strain_label = QtWidgets.QLabel('Strain')
        strain_label.setAlignment(QtCore.Qt.AlignLeft)
        strain_label.setFixedWidth(100)
        elementforce_label = QtWidgets.QLabel('Elementforce')
        elementforce_label.setAlignment(QtCore.Qt.AlignLeft)
        elementforce_label.setFixedWidth(100)
        modeshapes_label = QtWidgets.QLabel('Modeshapes')
        modeshapes_label.setAlignment(QtCore.Qt.AlignLeft)
        modeshapes_label.setFixedWidth(100)
        energydensity_label = QtWidgets.QLabel('Energy Density')
        energydensity_label.setAlignment(QtCore.Qt.AlignLeft)
        energydensity_label.setFixedWidth(100)
        dampratio_label = QtWidgets.QLabel('Damping Ratio\n(filename if by freq)')
        dampratio_label.setAlignment(QtCore.Qt.AlignLeft)
        dampratio_label.setFixedWidth(120)
        forcetable_label = QtWidgets.QLabel('Force/Acceleration\n(filename)')
        forcetable_label.setAlignment(QtCore.Qt.AlignLeft)
        forcetable_label.setFixedWidth(120)
        frequency_label = QtWidgets.QLabel('Frequency\n(fmin, fmax, n, bias)')
        frequency_label.setAlignment(QtCore.Qt.AlignLeft)
        frequency_label.setFixedWidth(120)

        self.solution_layouts[self.sol_num]['solution_label'].setAlignment(QtCore.Qt.AlignCenter)
        self.solution_layouts[self.sol_num]['solution_label'].setFont(self.boldFont)
        self.solution_layouts[self.sol_num]['solution_label'].setFixedWidth(100)
        self.solution_layouts[self.sol_num]['sublayout1'].addWidget(self.solution_layouts[self.sol_num]['solution_label'])
        if 'disp' not in self.choices[1][self.current['Solution']]:
            self.solution_layouts[self.sol_num]['sublayout1'].addWidget(num_modeshapes_label)
        else:
            self.solution_layouts[self.sol_num]['sublayout1'].addWidget(node_elem_set_label)
        self.solution_layouts[self.sol_num]['sublayout1'].addWidget(plot_label)
        self.solution_layouts[self.sol_num]['sublayout1'].addWidget(text_label)
        self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout1'])

        self.solution_layouts[self.sol_num]['Results'] = {}
        sol_results = self.choices[1][self.current['Solution']]
        dynamic_like = any(r in sol_results for r in ('velc', 'accl'))
        set_placeholder = '1' if dynamic_like else 'All'
        for result in sol_results:
            if result == 'frf':
                continue
            if result == 'disp':
                self.solution_layouts[self.sol_num]['Results']['disp'] = {}
                self.solution_layouts[self.sol_num]['Results']['disp']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['disp']['line_edit'].setMaxLength(12)
                self.solution_layouts[self.sol_num]['Results']['disp']['line_edit'].setPlaceholderText('1')
                self.solution_layouts[self.sol_num]['Results']['disp']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['disp']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['disp']['checkbox_plot'].setEnabled(not dynamic_like)
                self.solution_layouts[self.sol_num]['Results']['disp']['checkbox_text'] = QtWidgets.QCheckBox()
            elif result == 'velc':
                self.solution_layouts[self.sol_num]['Results']['velc'] = {}
                self.solution_layouts[self.sol_num]['Results']['velc']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['velc']['line_edit'].setMaxLength(12)
                self.solution_layouts[self.sol_num]['Results']['velc']['line_edit'].setPlaceholderText('1')
                self.solution_layouts[self.sol_num]['Results']['velc']['checkbox_plot'] = QtWidgets.QCheckBox()
#				self.solution_layouts[self.sol_num]['Results']['velc']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
#				self.solution_layouts[self.sol_num]['Results']['velc']['checkbox_plot'].setEnabled(False)
                self.solution_layouts[self.sol_num]['Results']['velc']['checkbox_text'] = QtWidgets.QCheckBox()
            elif result == 'accl':
                self.solution_layouts[self.sol_num]['Results']['accl'] = {}
                self.solution_layouts[self.sol_num]['Results']['accl']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['accl']['line_edit'].setMaxLength(12)
                self.solution_layouts[self.sol_num]['Results']['accl']['line_edit'].setPlaceholderText('1')
                self.solution_layouts[self.sol_num]['Results']['accl']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['accl']['checkbox_text'] = QtWidgets.QCheckBox()
            elif result == 'nodf':
                self.solution_layouts[self.sol_num]['Results']['nodf'] = {}
                self.solution_layouts[self.sol_num]['Results']['nodf']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['nodf']['line_edit'].setMaxLength(12)
                self.solution_layouts[self.sol_num]['Results']['nodf']['line_edit'].setPlaceholderText('All')
                self.solution_layouts[self.sol_num]['Results']['nodf']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['nodf']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['nodf']['checkbox_text'] = QtWidgets.QCheckBox()
            elif result == 'strs':
                self.solution_layouts[self.sol_num]['Results']['strs'] = {}
                self.solution_layouts[self.sol_num]['Results']['strs']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['strs']['line_edit'].setMaxLength(12)
                self.solution_layouts[self.sol_num]['Results']['strs']['line_edit'].setPlaceholderText(set_placeholder)
                self.solution_layouts[self.sol_num]['Results']['strs']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['strs']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['strs']['checkbox_text'] = QtWidgets.QCheckBox()
            elif result == 'strn':
                self.solution_layouts[self.sol_num]['Results']['strn'] = {}
                self.solution_layouts[self.sol_num]['Results']['strn']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['strn']['line_edit'].setMaxLength(12)
                self.solution_layouts[self.sol_num]['Results']['strn']['line_edit'].setPlaceholderText(set_placeholder)
                self.solution_layouts[self.sol_num]['Results']['strn']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['strn']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['strn']['checkbox_text'] = QtWidgets.QCheckBox()
            elif result == 'elmf':
                self.solution_layouts[self.sol_num]['Results']['elmf'] = {}
                self.solution_layouts[self.sol_num]['Results']['elmf']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['elmf']['line_edit'].setMaxLength(12)
                self.solution_layouts[self.sol_num]['Results']['elmf']['line_edit'].setPlaceholderText('All')
                self.solution_layouts[self.sol_num]['Results']['elmf']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['elmf']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['elmf']['checkbox_text'] = QtWidgets.QCheckBox()
            elif result == 'modes':
                self.solution_layouts[self.sol_num]['Results']['modes'] = {}
                self.solution_layouts[self.sol_num]['Results']['modes']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['modes']['line_edit'].setMaxLength(12)
                self.solution_layouts[self.sol_num]['Results']['modes']['line_edit'].setPlaceholderText('8')
                self.solution_layouts[self.sol_num]['Results']['modes']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['modes']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['modes']['checkbox_plot'].setEnabled(False)
                self.solution_layouts[self.sol_num]['Results']['modes']['checkbox_text'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['modes']['checkbox_text'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['modes']['checkbox_text'].setEnabled(False)
            elif result == 'sed':
                self.solution_layouts[self.sol_num]['Results']['sed'] = {}
                self.solution_layouts[self.sol_num]['Results']['sed']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['sed']['line_edit'].setMaxLength(12)
                self.solution_layouts[self.sol_num]['Results']['sed']['line_edit'].setPlaceholderText('All')
                self.solution_layouts[self.sol_num]['Results']['sed']['line_edit'].setEnabled(False)
                self.solution_layouts[self.sol_num]['Results']['sed']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['sed']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['sed']['checkbox_text'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['sed']['checkbox_text'].setCheckState(QtCore.Qt.Unchecked)
                self.solution_layouts[self.sol_num]['Results']['sed']['checkbox_text'].setEnabled(False)
            elif result == 'dampratio':
                self.solution_layouts[self.sol_num]['Results']['dampratio'] = {}
                self.solution_layouts[self.sol_num]['Results']['dampratio']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['dampratio']['line_edit'].setMaxLength(48)
                self.solution_layouts[self.sol_num]['Results']['dampratio']['line_edit'].setPlaceholderText('0.02')
                self.solution_layouts[self.sol_num]['Results']['dampratio']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['dampratio']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['dampratio']['checkbox_plot'].setEnabled(False)
                self.solution_layouts[self.sol_num]['Results']['dampratio']['checkbox_text'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['dampratio']['checkbox_text'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['dampratio']['checkbox_text'].setEnabled(False)
            else:
                self.solution_layouts[self.sol_num]['Results']['forcetable'] = {}
                self.solution_layouts[self.sol_num]['Results']['forcetable']['line_edit'] = QtWidgets.QLineEdit()
                self.solution_layouts[self.sol_num]['Results']['forcetable']['line_edit'].setMaxLength(48)
                self.solution_layouts[self.sol_num]['Results']['forcetable']['line_edit'].setPlaceholderText('filename.tab')
                self.solution_layouts[self.sol_num]['Results']['forcetable']['checkbox_plot'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['forcetable']['checkbox_plot'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['forcetable']['checkbox_plot'].setEnabled(False)
                self.solution_layouts[self.sol_num]['Results']['forcetable']['checkbox_text'] = QtWidgets.QCheckBox()
                self.solution_layouts[self.sol_num]['Results']['forcetable']['checkbox_text'].setCheckState(QtCore.Qt.Checked)
                self.solution_layouts[self.sol_num]['Results']['forcetable']['checkbox_text'].setEnabled(False)

        for result in self.solution_layouts[self.sol_num]['Results']:
            if result == 'disp':
                self.solution_layouts[self.sol_num]['sublayout2'].addWidget(displacement_label)
                self.solution_layouts[self.sol_num]['sublayout2'].addWidget(self.solution_layouts[self.sol_num]['Results']['disp']['line_edit'])
                self.solution_layouts[self.sol_num]['sublayout2'].addWidget(self.solution_layouts[self.sol_num]['Results']['disp']['checkbox_plot'])
                self.solution_layouts[self.sol_num]['sublayout2'].addWidget(self.solution_layouts[self.sol_num]['Results']['disp']['checkbox_text'])
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout2'])
            elif result == 'velc':
                self.solution_layouts[self.sol_num]['sublayout9'].addWidget(velocity_label)
                self.solution_layouts[self.sol_num]['sublayout9'].addWidget(self.solution_layouts[self.sol_num]['Results']['velc']['line_edit'])
                self.solution_layouts[self.sol_num]['sublayout9'].addWidget(self.solution_layouts[self.sol_num]['Results']['velc']['checkbox_plot'])
                self.solution_layouts[self.sol_num]['sublayout9'].addWidget(self.solution_layouts[self.sol_num]['Results']['velc']['checkbox_text'])
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout9'])
            elif result == 'accl':
                self.solution_layouts[self.sol_num]['sublayout10'].addWidget(acceleration_label)
                self.solution_layouts[self.sol_num]['sublayout10'].addWidget(self.solution_layouts[self.sol_num]['Results']['accl']['line_edit'])
                self.solution_layouts[self.sol_num]['sublayout10'].addWidget(self.solution_layouts[self.sol_num]['Results']['accl']['checkbox_plot'])
                self.solution_layouts[self.sol_num]['sublayout10'].addWidget(self.solution_layouts[self.sol_num]['Results']['accl']['checkbox_text'])
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout10'])
            elif result == 'nodf':
                self.solution_layouts[self.sol_num]['sublayout3'].addWidget(nodeforce_label)
                self.solution_layouts[self.sol_num]['sublayout3'].addWidget(self.solution_layouts[self.sol_num]['Results']['nodf']['line_edit'])
                self.solution_layouts[self.sol_num]['sublayout3'].addWidget(self.solution_layouts[self.sol_num]['Results']['nodf']['checkbox_plot'])
                self.solution_layouts[self.sol_num]['sublayout3'].addWidget(self.solution_layouts[self.sol_num]['Results']['nodf']['checkbox_text'])
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout3'])
            elif result == 'strs':
                self.solution_layouts[self.sol_num]['sublayout4'].addWidget(stress_label)
                self.solution_layouts[self.sol_num]['sublayout4'].addWidget(self.solution_layouts[self.sol_num]['Results']['strs']['line_edit'])
                self.solution_layouts[self.sol_num]['sublayout4'].addWidget(self.solution_layouts[self.sol_num]['Results']['strs']['checkbox_plot'])
                self.solution_layouts[self.sol_num]['sublayout4'].addWidget(self.solution_layouts[self.sol_num]['Results']['strs']['checkbox_text'])
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout4'])
            elif result == 'strn':
                self.solution_layouts[self.sol_num]['sublayout5'].addWidget(strain_label)
                self.solution_layouts[self.sol_num]['sublayout5'].addWidget(self.solution_layouts[self.sol_num]['Results']['strn']['line_edit'])
                self.solution_layouts[self.sol_num]['sublayout5'].addWidget(self.solution_layouts[self.sol_num]['Results']['strn']['checkbox_plot'])
                self.solution_layouts[self.sol_num]['sublayout5'].addWidget(self.solution_layouts[self.sol_num]['Results']['strn']['checkbox_text'])
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout5'])
            elif result == 'elmf':
                self.solution_layouts[self.sol_num]['sublayout6'].addWidget(elementforce_label)
                self.solution_layouts[self.sol_num]['sublayout6'].addWidget(self.solution_layouts[self.sol_num]['Results']['elmf']['line_edit'])
                self.solution_layouts[self.sol_num]['sublayout6'].addWidget(self.solution_layouts[self.sol_num]['Results']['elmf']['checkbox_plot'])
                self.solution_layouts[self.sol_num]['sublayout6'].addWidget(self.solution_layouts[self.sol_num]['Results']['elmf']['checkbox_text'])
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout6'])
            elif result == 'modes':
                self.solution_layouts[self.sol_num]['sublayout7'].addWidget(modeshapes_label)
                self.solution_layouts[self.sol_num]['sublayout7'].addWidget(self.solution_layouts[self.sol_num]['Results']['modes']['line_edit'])
                self.solution_layouts[self.sol_num]['sublayout7'].addWidget(self.solution_layouts[self.sol_num]['Results']['modes']['checkbox_plot'])
                self.solution_layouts[self.sol_num]['sublayout7'].addWidget(self.solution_layouts[self.sol_num]['Results']['modes']['checkbox_text'])		
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout7'])
            elif result == 'sed':
                self.solution_layouts[self.sol_num]['sublayout14'].addWidget(energydensity_label)
                self.solution_layouts[self.sol_num]['sublayout14'].addWidget(self.solution_layouts[self.sol_num]['Results']['sed']['line_edit'])
                self.solution_layouts[self.sol_num]['sublayout14'].addWidget(self.solution_layouts[self.sol_num]['Results']['sed']['checkbox_plot'])
                self.solution_layouts[self.sol_num]['sublayout14'].addWidget(self.solution_layouts[self.sol_num]['Results']['sed']['checkbox_text'])
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout14'])
            elif result == 'dampratio':
                self.solution_layouts[self.sol_num]['sublayout12'].addWidget(dampratio_label)
                self.solution_layouts[self.sol_num]['sublayout12'].addWidget(self.solution_layouts[self.sol_num]['Results']['dampratio']['line_edit'])
#				self.solution_layouts[self.sol_num]['sublayout12'].addWidget(self.solution_layouts[self.sol_num]['Results']['dampratio']['checkbox_plot'])
#				self.solution_layouts[self.sol_num]['sublayout12'].addWidget(self.solution_layouts[self.sol_num]['Results']['dampratio']['checkbox_text'])		
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout12'])
            else:
                self.solution_layouts[self.sol_num]['sublayout13'].addWidget(forcetable_label)
                self.solution_layouts[self.sol_num]['sublayout13'].addWidget(self.solution_layouts[self.sol_num]['Results']['forcetable']['line_edit'])
#				self.solution_layouts[self.sol_num]['sublayout13'].addWidget(self.solution_layouts[self.sol_num]['Results']['forcetable']['checkbox_plot'])
#				self.solution_layouts[self.sol_num]['sublayout13'].addWidget(self.solution_layouts[self.sol_num]['Results']['forcetable']['checkbox_text'])		
                self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout13'])

        sol_name = self.current['Solution']
        if self.sol_types.get(sol_name) == 'SteadyState':
            freq_default = self.frequency_defaults.get(sol_name, '0.0, 100.0, 20, 3')
            self.solution_layouts[self.sol_num]['Results']['frequency'] = {}
            self.solution_layouts[self.sol_num]['Results']['frequency']['line_edit'] = QtWidgets.QLineEdit()
            self.solution_layouts[self.sol_num]['Results']['frequency']['line_edit'].setMaxLength(80)
            self.solution_layouts[self.sol_num]['Results']['frequency']['line_edit'].setPlaceholderText(str(freq_default))
            self.solution_layouts[self.sol_num]['Results']['frequency']['line_edit'].setText(str(freq_default))
            self.solution_layouts[self.sol_num]['sublayout15'].addWidget(frequency_label)
            self.solution_layouts[self.sol_num]['sublayout15'].addWidget(
                self.solution_layouts[self.sol_num]['Results']['frequency']['line_edit'])
            self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout15'])

        self.solution_layouts[self.sol_num]['sublayout8'].addWidget(blank_label)
        self.solution_layouts[self.sol_num]['layout'].addLayout(self.solution_layouts[self.sol_num]['sublayout8'])

        self.layout5.addLayout(self.solution_layouts[self.sol_num]['layout'])
        self.sol_num += 1


    def setBoxChoiceToCurrent(self, combobox, choices, current):
        '''
    Updates the combobox to be on the current selection
    as specified by variable. This is used to initialize
    the combobox before the user has interacted with it.
    '''
        init_index = 0
        for i in range(len(choices)):
            if choices[i] == current:
                break
            init_index += 1
        combobox.setCurrentIndex(init_index)


    def boxChoiceChanged(self, selected):
        '''
    Updates self.current to be what was selected
    by the user in the combobox.
    '''
        self.current['Solution'] = str(selected)


    def returnInput(self):
        '''
    Changes self.newVariables to what the user has
    written in the QLineEdit widgets, and chosen in
    the QCombobox() widgets. Alternatively if user
    has not written anything, the placeholder
    text is used.
    '''
        check_input = True
        if str(self.name_line.text()) == '':
            check_input = False
        if check_input == True:
            self.newVariables['Name'] = str(self.name_line.text())
        else:
            self.newVariables['Name'] = str(self.name_line.placeholderText())
        self.newVariables['Solution'] = {}
        for solution in self.solution_layouts:
            self.newVariables['Solution'][str(self.solution_layouts[solution]['solution_label'].text())] = {}
            for subresult in self.solution_layouts[solution]['Results']:
                if str(self.solution_layouts[solution]['Results'][subresult]['line_edit'].text()) == '':
                    nodeset_elementset = str(self.solution_layouts[solution]['Results'][subresult]['line_edit'].placeholderText())
                else:
                    nodeset_elementset = str(self.solution_layouts[solution]['Results'][subresult]['line_edit'].text())
                if subresult not in ['dampratio', 'forcetable', 'frequency']:
                    self.newVariables['Solution'][str(self.solution_layouts[solution]['solution_label'].text())][subresult] = {}
                    if self.solution_layouts[solution]['Results'][subresult]['checkbox_plot'].checkState():
                        self.newVariables['Solution'][str(self.solution_layouts[solution]['solution_label'].text())][subresult]['plot'] = nodeset_elementset
                    if self.solution_layouts[solution]['Results'][subresult]['checkbox_text'].checkState():
                        self.newVariables['Solution'][str(self.solution_layouts[solution]['solution_label'].text())][subresult]['text'] = nodeset_elementset
                else:
                    self.newVariables['Solution'][str(self.solution_layouts[solution]['solution_label'].text())][subresult] = nodeset_elementset





class ModifyBeamSection(QtWidgets.QDialog):
    '''
Modify (beam) section as specified by user
with cross section parameters which are used
to calculate beam section area and area moment
of inertia.
'''
    def __init__(self, modified_section):
        super(ModifyBeamSection, self).__init__()
        self.setWindowTitle('Modify Beam Section')
        self.setWindowIcon(QtGui.QIcon('../Icons/icon_beam_section.png'))

        self.boldFont=QtGui.QFont()
        self.boldFont.setBold(True)		

        self.modified_section = modified_section
        
        self.section_types = {'I-Beam'	 : QtGui.QPixmap('../Icons/pix_xsect_I-beam.png'),
                              'L-Beam'	 : QtGui.QPixmap('../Icons/pix_xsect_L-beam.png'),
                              'T-Beam'	 : QtGui.QPixmap('../Icons/pix_xsect_T-beam.png'),
                              'C-Beam'   : QtGui.QPixmap('../Icons/pix_xsect_C-beam.png'),
                              'Rectangle': QtGui.QPixmap('../Icons/pix_xsect_rectangle.png'),
                              'Circle'	 : QtGui.QPixmap('../Icons/pix_xsect_circle.png')}

        # Initialize the selection boxes
        self.selection_box_sections = QtWidgets.QComboBox()
        self.selection_box_sections.addItems(sorted(self.modified_section.keys()))
#		self.selection_box_sections.currentIndexChanged[str].connect(self.boxChoiceChanged)
        self.selection_box_sections.setFixedWidth(120)
        
        self.selection_box_types = QtWidgets.QComboBox()
        self.selection_box_types.addItems(sorted(self.section_types.keys()))
        self.selection_box_types.currentIndexChanged[str].connect(self.boxChoiceChanged)
        self.selection_box_types.setFixedWidth(120)

        self.section_type = str(self.selection_box_types.currentText())

        # Initialize the labels
        self.labels = {'Select':	[QtWidgets.QLabel('Section name:        '),
                                     QtWidgets.QLabel('Section type:        ')],
                       'Rectangle': [QtWidgets.QLabel('inner width, iw:     '),
                                     QtWidgets.QLabel('inner height, ih:    '),
                                     QtWidgets.QLabel('width, w:            '),
                                     QtWidgets.QLabel('height, h:           '),
                                     QtWidgets.QLabel('      ---            '),
                                     QtWidgets.QLabel('      ---            ')],
                       'Circle':	[QtWidgets.QLabel('inner radius, ir:    '),
                                     QtWidgets.QLabel('radius, r:           '),
                                     QtWidgets.QLabel('      ---            '),
                                     QtWidgets.QLabel('      ---            '),
                                     QtWidgets.QLabel('      ---            '),
                                     QtWidgets.QLabel('      ---            ')],
                       'I-Beam':	[QtWidgets.QLabel('top width, tw:       '),
                                     QtWidgets.QLabel('top thickness, tt:   '),
                                     QtWidgets.QLabel('middle thickness, mt:'),
                                     QtWidgets.QLabel('bottom width, bw:    '),
                                     QtWidgets.QLabel('bottom thickness, bt:'),
                                     QtWidgets.QLabel('height, h:           ')],
                       'L-Beam':	[QtWidgets.QLabel('side thickness, st:  '),
                                     QtWidgets.QLabel('bottom width, bw:    '),
                                     QtWidgets.QLabel('bottom thickness, bt:'),
                                     QtWidgets.QLabel('height, h:           '),
                                     QtWidgets.QLabel('      ---            '),
                                     QtWidgets.QLabel('      ---            ')],
                       'T-Beam':	[QtWidgets.QLabel('middle thickness, mt:'),
                                     QtWidgets.QLabel('top width, tw:       '),
                                     QtWidgets.QLabel('top thickness, tt:   '),
                                     QtWidgets.QLabel('height, h:           '),
                                     QtWidgets.QLabel('      ---            '),
                                     QtWidgets.QLabel('      ---            ')],
                       'C-Beam':	[QtWidgets.QLabel('top width, tw:       '),
                                     QtWidgets.QLabel('top thickness, tt:   '),
                                     QtWidgets.QLabel('middle thickness, mt:'),
                                     QtWidgets.QLabel('bottom width, bw:    '),
                                     QtWidgets.QLabel('bottom thickness, bt:'),
                                     QtWidgets.QLabel('height, h:           ')],
                       'Properties':[QtWidgets.QLabel('Area:'), QtWidgets.QLabel('1.'),
                                     QtWidgets.QLabel('Izz:'),  QtWidgets.QLabel('1.'),
                                     QtWidgets.QLabel('Iyy:'),  QtWidgets.QLabel('1.')],
                       'Pixmap': 	 QtWidgets.QLabel('section_pixmap')}
        self.labels['Pixmap'].setPixmap(self.section_types[self.section_type])

        for label in range(3):
            self.labels['Properties'][2*label+1].setFont(self.boldFont)
        for label in self.labels:
            if label not in ['Properties','Pixmap','Select']:
                for i in range(len(self.labels[label])):
                    self.labels[label][i].setFixedWidth(120)
            if label == 'Select':
                for i in range(len(self.labels[label])):
                    self.labels[label][i].setFixedWidth(80)
        
        # Initialize the input textboxes
        self.line_edits = {'Rectangle': [QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit()],
                           'Circle':	[QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit()],
                           'I-Beam':	[QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit()],
                           'L-Beam':	[QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit()],
                           'T-Beam':	[QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit()],
                           'C-Beam':	[QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit(),
                                         QtWidgets.QLineEdit()]}
        for sect in self.line_edits:
            for line in range(len(self.line_edits[sect])):
                if sect in ['I-Beam', 'C-Beam']:
                    self.line_edits[sect][line].setMaxLength(20)
                    self.line_edits[sect][line].setPlaceholderText('1.')
                elif sect in ['T-Beam', 'L-Beam', 'Rectangle']:
                    if line <= 3:
                        self.line_edits[sect][line].setMaxLength(20)
                        self.line_edits[sect][line].setPlaceholderText('1.')
                    else:
                        self.line_edits[sect][line].setMaxLength(20)
                        self.line_edits[sect][line].setPlaceholderText(' --- ')
                        self.line_edits[sect][line].setEnabled(False)
                else:
                    if line <= 1:
                        self.line_edits[sect][line].setMaxLength(20)
                        self.line_edits[sect][line].setPlaceholderText('1.')
                    else:
                        self.line_edits[sect][line].setMaxLength(20)
                        self.line_edits[sect][line].setPlaceholderText(' --- ')
                        self.line_edits[sect][line].setEnabled(False)

        for sect in self.line_edits:
            for line in range(len(self.line_edits[sect])):
                self.line_edits[sect][line].textChanged[str].connect(self.lineEditChanged)

        # Initialize the pushbuttons
        button_ok = QtWidgets.QPushButton('OK', self)
        button_ok.clicked.connect(self.returnInput)
        button_ok.clicked.connect(self.accept)

        button_cancel = QtWidgets.QPushButton('Cancel', self)
        button_cancel.clicked.connect(self.reject)

        # Put all the labels, selection boxes, textboxes
        # and buttons into the layout of the dialog box
        layoutM = QtWidgets.QHBoxLayout()	# Main layout
        layout0 = QtWidgets.QHBoxLayout()	# Pixmap 
        layout1 = QtWidgets.QVBoxLayout()	# Main sublayout
        layout2 = QtWidgets.QVBoxLayout()	# Selection boxes
        layout21 = QtWidgets.QHBoxLayout()	# Label1 and selection box1 
        layout22 = QtWidgets.QHBoxLayout()	# Label2 and selection box2 
        self.layoutS = QtWidgets.QStackedLayout()			# To swap between the different section types
        self.stacked_widgets = {'Rectangle': QtWidgets.QWidget(),
                                'Circle':	 QtWidgets.QWidget(),
                                'I-Beam':	 QtWidgets.QWidget(),
                                'T-Beam':	 QtWidgets.QWidget(),
                                'L-Beam':	 QtWidgets.QWidget(),
                                'C-Beam':	 QtWidgets.QWidget()}
        layout3 = {'Rectangle': QtWidgets.QVBoxLayout(),	# Input labels and line edits
                   'Circle':	QtWidgets.QVBoxLayout(),
                   'I-Beam':	QtWidgets.QVBoxLayout(),
                   'L-Beam':	QtWidgets.QVBoxLayout(),
                   'C-Beam':	QtWidgets.QVBoxLayout(),
                   'T-Beam':	QtWidgets.QVBoxLayout()}
        layout31 = {'Rectangle':QtWidgets.QVBoxLayout(),	# 1st input
                    'Circle':	QtWidgets.QVBoxLayout(),
                    'I-Beam':	QtWidgets.QVBoxLayout(),
                    'L-Beam':	QtWidgets.QVBoxLayout(),
                    'C-Beam':	QtWidgets.QVBoxLayout(),
                    'T-Beam':	QtWidgets.QVBoxLayout()}
        layout32 = {'Rectangle':QtWidgets.QVBoxLayout(),	# 2nd input
                    'Circle':	QtWidgets.QVBoxLayout(),
                    'I-Beam':	QtWidgets.QVBoxLayout(),
                    'L-Beam':	QtWidgets.QVBoxLayout(),
                    'C-Beam':	QtWidgets.QVBoxLayout(),
                    'T-Beam':	QtWidgets.QVBoxLayout()}
        layout33 = {'Rectangle':QtWidgets.QVBoxLayout(),	# 3rd input
                    'Circle':	QtWidgets.QVBoxLayout(),
                    'I-Beam':	QtWidgets.QVBoxLayout(),
                    'L-Beam':	QtWidgets.QVBoxLayout(),
                    'C-Beam':	QtWidgets.QVBoxLayout(),
                    'T-Beam':	QtWidgets.QVBoxLayout()}
        layout34 = {'Rectangle':QtWidgets.QVBoxLayout(),	# 4th input
                    'Circle':	QtWidgets.QVBoxLayout(),
                    'I-Beam':	QtWidgets.QVBoxLayout(),
                    'L-Beam':	QtWidgets.QVBoxLayout(),
                    'C-Beam':	QtWidgets.QVBoxLayout(),
                    'T-Beam':	QtWidgets.QVBoxLayout()}
        layout35 = {'Rectangle':QtWidgets.QVBoxLayout(),	# 5th input
                    'Circle':	QtWidgets.QVBoxLayout(),
                    'I-Beam':	QtWidgets.QVBoxLayout(),
                    'L-Beam':	QtWidgets.QVBoxLayout(),
                    'C-Beam':	QtWidgets.QVBoxLayout(),
                    'T-Beam':	QtWidgets.QVBoxLayout()}
        layout36 = {'Rectangle':QtWidgets.QVBoxLayout(),	# 6th input
                    'Circle':	QtWidgets.QVBoxLayout(),
                    'I-Beam':	QtWidgets.QVBoxLayout(),
                    'L-Beam':	QtWidgets.QVBoxLayout(),
                    'C-Beam':	QtWidgets.QVBoxLayout(),
                    'T-Beam':	QtWidgets.QVBoxLayout()}
        layout4 = QtWidgets.QVBoxLayout()	# Output labels and buttons
        layout41 = QtWidgets.QHBoxLayout()	# 1st output
        layout42 = QtWidgets.QHBoxLayout()	# 2nd output
        layout43 = QtWidgets.QHBoxLayout()	# 3rd output
        layout44 = QtWidgets.QHBoxLayout()	# Buttons
        

        layoutM.setContentsMargins(20,20,20,20)
        layoutM.setSpacing(20)

        layout0.addWidget(self.labels['Pixmap'])

        layout21.addWidget(self.labels['Select'][0])
        layout21.addWidget(self.selection_box_sections)
        layout22.addWidget(self.labels['Select'][1])
        layout22.addWidget(self.selection_box_types)
        layout2.addLayout(layout21)
        layout2.addLayout(layout22)

        for sect_type in self.section_types:
            layout31[sect_type].addWidget(self.labels[sect_type][0])
            layout31[sect_type].addWidget(self.line_edits[sect_type][0])
            layout32[sect_type].addWidget(self.labels[sect_type][1])
            layout32[sect_type].addWidget(self.line_edits[sect_type][1])
            layout33[sect_type].addWidget(self.labels[sect_type][2])
            layout33[sect_type].addWidget(self.line_edits[sect_type][2])
            layout34[sect_type].addWidget(self.labels[sect_type][3])
            layout34[sect_type].addWidget(self.line_edits[sect_type][3])
            layout35[sect_type].addWidget(self.labels[sect_type][4])
            layout35[sect_type].addWidget(self.line_edits[sect_type][4])
            layout36[sect_type].addWidget(self.labels[sect_type][5])
            layout36[sect_type].addWidget(self.line_edits[sect_type][5])
            layout3[sect_type].addLayout(layout31[sect_type])
            layout3[sect_type].addLayout(layout32[sect_type])
            layout3[sect_type].addLayout(layout33[sect_type])
            layout3[sect_type].addLayout(layout34[sect_type])
            layout3[sect_type].addLayout(layout35[sect_type])
            layout3[sect_type].addLayout(layout36[sect_type])
        self.stacked_index = []
        for sect_type in self.section_types:
            self.stacked_widgets[sect_type].setLayout(layout3[sect_type])
            self.layoutS.addWidget(self.stacked_widgets[sect_type])
            self.stacked_index.append(sect_type)

        layout41.addWidget(self.labels['Properties'][0])
        layout41.addWidget(self.labels['Properties'][1])
        layout42.addWidget(self.labels['Properties'][2])
        layout42.addWidget(self.labels['Properties'][3])
        layout43.addWidget(self.labels['Properties'][4])
        layout43.addWidget(self.labels['Properties'][5])
        layout44.addWidget(button_cancel)
        layout44.addWidget(button_ok)
        layout4.addLayout(layout41)
        layout4.addLayout(layout42)
        layout4.addLayout(layout43)
        layout4.addLayout(layout44)
        
        layout1.addLayout(layout2)
        layout1.addLayout(self.layoutS)
        layout1.addLayout(layout4)
        
        layoutM.addLayout(layout1)
        layoutM.addLayout(layout0)

        self.setLayout(layoutM)
        self.center()


    def center(self):
        '''
    Center Window on the Current Screen,
    with Multi-Monitor support
    '''
        window_geometry = self.frameGeometry()
        mousepointer_position = QtWidgets.QApplication.desktop().cursor().pos()
        screen = QtWidgets.QApplication.desktop().screenNumber(mousepointer_position)
        centerPoint = QtWidgets.QApplication.desktop().screenGeometry(screen).center()
        window_geometry.moveCenter(centerPoint)
        return bool(not self.move(window_geometry.topLeft()))


    def boxChoiceChanged(self, index):
        '''
    Change the element depicted so it
    corresponds to the one selected.
    '''
        self.labels['Pixmap'].setPixmap(self.section_types[str(index)])
        self.section_type = str(index)
        self.layoutS.setCurrentIndex(self.stacked_index.index(self.section_type))
        self.updateProperties()

        
    def lineEditChanged(self, text):
        '''
    Calls updateProperties() function every
    time new input is entered into the form.
    '''
        self.updateProperties()


    def updateProperties(self):
        '''
    Update the properties (Area, Izz and Iyy)
    to show the correct values based on new input.
    '''
        if self.section_type == 'Rectangle':
            # parameters: iw, ih, w, h
            try:
                if str(self.line_edits['Rectangle'][0].text()) == '':
                    iw = float(self.line_edits['Rectangle'][0].placeholderText())
                else:
                    iw = float(self.line_edits['Rectangle'][0].text())
                if str(self.line_edits['Rectangle'][1].text()) == '':
                    ih = float(self.line_edits['Rectangle'][1].placeholderText())
                else:
                    ih = float(self.line_edits['Rectangle'][1].text())
                if str(self.line_edits['Rectangle'][2].text()) == '':
                    w = float(self.line_edits['Rectangle'][2].placeholderText())
                else:
                    w = float(self.line_edits['Rectangle'][2].text())
                if str(self.line_edits['Rectangle'][3].text()) == '':
                    h = float(self.line_edits['Rectangle'][3].placeholderText())
                else:
                    h = float(self.line_edits['Rectangle'][3].text())
            except ValueError:
                print('\n\tParameters must be float or int')
                self.labels['Properties'][1].setText(' N/A ')
                self.labels['Properties'][3].setText(' N/A ')
                self.labels['Properties'][5].setText(' N/A ')
            else:
                # Area
                self.labels['Properties'][1].setText(str( w*h-iw*ih ))
                # Izz
                self.labels['Properties'][3].setText(str( (w*(h**3)-iw*(ih**3))/12. ))
                # Iyy
                self.labels['Properties'][5].setText(str( ((w**3)*h-(iw**3)*ih)/12. ))

        elif self.section_type == 'Circle':
            # parameters: ir, r
            try:
                if str(self.line_edits['Circle'][0].text()) == '':
                    ir = float(self.line_edits['Circle'][0].placeholderText())
                else:
                    ir = float(self.line_edits['Circle'][0].text())
                if str(self.line_edits['Circle'][1].text()) == '':
                    r = float(self.line_edits['Circle'][1].placeholderText())
                else:
                    r = float(self.line_edits['Circle'][1].text())
            except ValueError:
                print('\n\tParameters must be float or int')
                self.labels['Properties'][1].setText(' N/A ')
                self.labels['Properties'][3].setText(' N/A ')
                self.labels['Properties'][5].setText(' N/A ')
            else:
                # Area
                self.labels['Properties'][1].setText(str( pi*r**2 - pi*ir**2 ))
                # Izz
                self.labels['Properties'][3].setText(str( ((r**4)-(ir**4))*(pi/4.) ))
                # Iyy
                self.labels['Properties'][5].setText(str( ((r**4)-(ir**4))*(pi/4.) ))

        elif self.section_type == 'I-Beam':
            # parameters: tw, tt, mt, bw, bt, h
            try:
                if str(self.line_edits['I-Beam'][0].text()) == '':
                    tw = float(self.line_edits['I-Beam'][0].placeholderText())
                else:
                    tw = float(self.line_edits['I-Beam'][0].text())
                if str(self.line_edits['I-Beam'][1].text()) == '':
                    tt = float(self.line_edits['I-Beam'][1].placeholderText())
                else:
                    tt = float(self.line_edits['I-Beam'][1].text())
                if str(self.line_edits['I-Beam'][2].text()) == '':
                    mt = float(self.line_edits['I-Beam'][2].placeholderText())
                else:
                    mt = float(self.line_edits['I-Beam'][2].text())
                if str(self.line_edits['I-Beam'][3].text()) == '':
                    bw = float(self.line_edits['I-Beam'][3].placeholderText())
                else:
                    bw = float(self.line_edits['I-Beam'][3].text())
                if str(self.line_edits['I-Beam'][4].text()) == '':
                    bt = float(self.line_edits['I-Beam'][4].placeholderText())
                else:
                    bt = float(self.line_edits['I-Beam'][4].text())
                if str(self.line_edits['I-Beam'][5].text()) == '':
                    h = float(self.line_edits['I-Beam'][5].placeholderText())
                else:
                    h = float(self.line_edits['I-Beam'][5].text())
            except ValueError:
                print('\n\tParameters must be float or int')
                self.labels['Properties'][1].setText(' N/A ')
                self.labels['Properties'][3].setText(' N/A ')
                self.labels['Properties'][5].setText(' N/A ')
            else:
                A1  = tt*tw
                A2  = mt*(h-tt-bt)
                A3  = bt*bw
                A   = A1+A2+A3
                yC1 = h-(tt/2.)
                yC2 = (h-tt)/2.
                yC3 = bt/2.
                if A != 0.:
                    yC = (A1*yC1+A2*yC2+A3*yC3)/A
                else:
                    yC = 0.
                d1  = yC1-yC
                d2  = yC2-yC
                d3  = yC-yC3
                Iz1 = (tw*(tt**3))/12
                Iz2 = (mt*((h-tt-bt)**3))/12
                Iz3 = (bw*(bt**3))/12
                Iy1 = (tt*(tw**3))/12
                Iy2 = ((h-tt-bt)*(mt**3))/12
                Iy3 = (bt*(bw**3))/12
                # Area
                self.labels['Properties'][1].setText(str( A ))
                # Izz
                self.labels['Properties'][3].setText(str( (Iz1 + A1*(d1**2)) + (Iz2 + A2*(d2**2)) + (Iz3 + A3*(d3**2)) ))
                # Iyy
                self.labels['Properties'][5].setText(str( Iy1 + Iy2 + Iy3 ))

        elif self.section_type == 'C-Beam':
            # parameters: tw, tt, mt, bw, bt, h
            try:
                if str(self.line_edits['C-Beam'][0].text()) == '':
                    tw = float(self.line_edits['C-Beam'][0].placeholderText())
                else:
                    tw = float(self.line_edits['C-Beam'][0].text())
                if str(self.line_edits['C-Beam'][1].text()) == '':
                    tt = float(self.line_edits['C-Beam'][1].placeholderText())
                else:
                    tt = float(self.line_edits['C-Beam'][1].text())
                if str(self.line_edits['C-Beam'][2].text()) == '':
                    mt = float(self.line_edits['C-Beam'][2].placeholderText())
                else:
                    mt = float(self.line_edits['C-Beam'][2].text())
                if str(self.line_edits['C-Beam'][3].text()) == '':
                    bw = float(self.line_edits['C-Beam'][3].placeholderText())
                else:
                    bw = float(self.line_edits['C-Beam'][3].text())
                if str(self.line_edits['C-Beam'][4].text()) == '':
                    bt = float(self.line_edits['C-Beam'][4].placeholderText())
                else:
                    bt = float(self.line_edits['C-Beam'][4].text())
                if str(self.line_edits['C-Beam'][5].text()) == '':
                    h = float(self.line_edits['C-Beam'][5].placeholderText())
                else:
                    h = float(self.line_edits['C-Beam'][5].text())
            except ValueError:
                print('\n\tParameters must be float or int')
                self.labels['Properties'][1].setText(' N/A ')
                self.labels['Properties'][3].setText(' N/A ')
                self.labels['Properties'][5].setText(' N/A ')
            else:
                A1  = tt*tw
                A2  = mt*(h-tt-bt)
                A3  = bt*bw
                A   = A1+A2+A3
                zC1 = tw/2.
                zC2 = mt/2.
                zC3 = bw/2.
                yC1 = h-(tt/2.)
                yC2 = (h-tt)/2.
                yC3 = bt/2.
                if A != 0.:
                    zC = (A1*zC1+A2*zC2+A3*zC3)/A
                    yC = (A1*yC1+A2*yC2+A3*yC3)/A
                else:
                    zC = 0.
                    yC = 0.
                dz1  = yC1-yC
                dz2  = yC2-yC
                dz3  = yC-yC3
                dy1  = zC1-zC
                dy2  = zC-zC2
                dy3  = zC3-zC
                Iz1 = (tw*(tt**3))/12
                Iz2 = (mt*((h-tt-bt)**3))/12
                Iz3 = (bw*(bt**3))/12
                Iy1 = (tt*(tw**3))/12
                Iy2 = ((h-tt-bt)*(mt**3))/12
                Iy3 = (bt*(bw**3))/12
                # Area
                self.labels['Properties'][1].setText(str( A ))
                # Izz
                self.labels['Properties'][3].setText(str( (Iz1 + A1*(dz1**2)) + (Iz2 + A2*(dz2**2)) + (Iz3 + A3*(dz3**2)) ))
                # Iyy
                self.labels['Properties'][5].setText(str( (Iy1 + A1*(dy1**2)) + (Iy2 + A2*(dy2**2)) + (Iy3 + A3*(dy3**2)) ))

        elif self.section_type == 'L-Beam':
            # parameters: st, bw, bt, h
            try:
                if str(self.line_edits['L-Beam'][0].text()) == '':
                    st = float(self.line_edits['L-Beam'][0].placeholderText())
                else:
                    st = float(self.line_edits['L-Beam'][0].text())
                if str(self.line_edits['L-Beam'][1].text()) == '':
                    bw = float(self.line_edits['L-Beam'][1].placeholderText())
                else:
                    bw = float(self.line_edits['L-Beam'][1].text())
                if str(self.line_edits['L-Beam'][2].text()) == '':
                    bt = float(self.line_edits['L-Beam'][2].placeholderText())
                else:
                    bt = float(self.line_edits['L-Beam'][2].text())
                if str(self.line_edits['L-Beam'][3].text()) == '':
                    h = float(self.line_edits['L-Beam'][3].placeholderText())
                else:
                    h = float(self.line_edits['L-Beam'][3].text())
            except ValueError:
                print('\n\tParameters must be float or int')
                self.labels['Properties'][1].setText(' N/A ')
                self.labels['Properties'][3].setText(' N/A ')
                self.labels['Properties'][5].setText(' N/A ')
            else:
                A1  = st*(h-bt)
                A2  = bt*bw
                A   = A1+A2
                yC1 = (h/2.)+bt
                yC2 = bt/2.
                zC1 = st/2.
                zC2 = bw/2.
                if A != 0.:
                    yC = (A1*yC1+A2*yC2)/A
                    zC = (A1*zC1+A2*zC2)/A
                else:
                    yC = 0.
                    zC = 0.
                dz1 = yC1-yC
                dz2 = yC-yC2
                dy1 = zC-zC1
                dy2 = zC2-zC
                Iz1 = (st*((h-bt)**3))/12
                Iz2 = (bw*(bt**3))/12
                Iy1 = ((h-bt)*(st**3))/12
                Iy2 = (bt*(bw**3))/12
                # Area
                self.labels['Properties'][1].setText(str( A ))
                # Izz
                self.labels['Properties'][3].setText(str( (Iz1 + A1*(dz1**2)) + (Iz2 + A2*(dz2**2)) ))
                # Iyy
                self.labels['Properties'][5].setText(str( (Iy1 + A1*(dy1**2)) + (Iy2 + A2*(dy2**2)) ))

        elif self.section_type == 'T-Beam':
            # parameters: mt, tw, tt, h
            try:
                if str(self.line_edits['T-Beam'][0].text()) == '':
                    mt = float(self.line_edits['T-Beam'][0].placeholderText())
                else:
                    mt = float(self.line_edits['T-Beam'][0].text())
                if str(self.line_edits['T-Beam'][1].text()) == '':
                    tw = float(self.line_edits['T-Beam'][1].placeholderText())
                else:
                    tw = float(self.line_edits['T-Beam'][1].text())
                if str(self.line_edits['T-Beam'][2].text()) == '':
                    tt = float(self.line_edits['T-Beam'][2].placeholderText())
                else:
                    tt = float(self.line_edits['T-Beam'][2].text())
                if str(self.line_edits['T-Beam'][3].text()) == '':
                    h = float(self.line_edits['T-Beam'][3].placeholderText())
                else:
                    h = float(self.line_edits['T-Beam'][3].text())
            except ValueError:
                print('\n\tParameters must be float or int')
                self.labels['Properties'][1].setText(' N/A ')
                self.labels['Properties'][3].setText(' N/A ')
                self.labels['Properties'][5].setText(' N/A ')
            else:
                A1  = mt*(h-tt)
                A2  = tt*tw
                A   = A1+A2
                yC1 = h-(tt/2.)
                yC2 = (h-tt)/2.
                if A != 0.:
                    yC = (A1*yC1+A2*yC2)/A
                else:
                    yC = 0.
                d1  = yC1-yC
                d2  = yC-yC2
                Iz1 = (tw*(tt**3))/12
                Iz2 = (mt*((h-tt)**3))/12
                Iy1 = (tt*(tw**3))/12
                Iy2 = ((h-tt)*(mt**3))/12
                # Area
                self.labels['Properties'][1].setText(str( A ))
                # Izz
                self.labels['Properties'][3].setText(str( (Iz1 + A1*(d1**2)) + (Iz2 + A2*(d2**2)) ))
                # Iyy
                self.labels['Properties'][5].setText(str( Iy1 + Iy2 ))

        else:
            pass

        
    def returnInput(self):
        '''
    Set the values of self.modify_section
    to be returned.
    '''
        section = str(self.selection_box_sections.currentText())
        self.modified_section[section]['Area (Rod or Beam)'] = float(self.labels['Properties'][1].text())
        self.modified_section[section]['Izz (Beam)'] = float(self.labels['Properties'][3].text())
        self.modified_section[section]['Iyy (Beam 3D)'] = float(self.labels['Properties'][5].text())
        self.modified_section[section]['Cross section'] = {'Type': self.section_type}
        for m in range(6):
            if str(self.labels[self.section_type][m].text()).strip() != '---':
                if str(self.line_edits[self.section_type][m].text()) == '':
                    self.modified_section[section]['Cross section'][str(self.labels[self.section_type][m].text()).strip().replace(':','')] = \
                                                                                float(self.line_edits[self.section_type][m].placeholderText())
                else:
                    self.modified_section[section]['Cross section'][str(self.labels[self.section_type][m].text()).strip().replace(':','')] = \
                                                                                float(self.line_edits[self.section_type][m].text())
        print('\n\tSection modified ('+section+'):')
        print('\t', self.modified_section[section])





class SolverProgressDialog(QtWidgets.QDialog):
    '''
Independent window showing live solver log output while a sol-file
runs in a separate OS process (QProcess). That keeps the GUI smooth:
no shared Python GIL with the solver.

The dialog is a normal top-level window (not always-on-top of the GUI).
'''
    def __init__(self, parent=None):
        # No parent → independent window that can sit behind the main GUI
        super(SolverProgressDialog, self).__init__(None)
        self.setWindowTitle('solFEM Solver')
        self.setWindowIcon(QtGui.QIcon('../Icons/icon_view_result.png'))
        self.setMinimumSize(640, 420)
        self.setModal(False)
        # Explicit top-level window; can be covered by the main GUI
        self.setWindowFlags(QtCore.Qt.Window)

        self._proc = None
        self._sol_path = ''
        self._log_buf = ''
        self._busy_step = 0
        self._user_stopped = False

        title = QtWidgets.QLabel('Running solver…')
        title.setAlignment(QtCore.Qt.AlignLeft)
        font = QtGui.QFont()
        font.setBold(True)
        title.setFont(font)
        self._title = title

        self.log = QtWidgets.QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setLineWrapMode(QtWidgets.QPlainTextEdit.NoWrap)
        self.log.setMaximumBlockCount(20000)
        mono = QtGui.QFont('Consolas', 10)
        if not mono.exactMatch():
            mono = QtGui.QFont('Courier New', 10)
        self.log.setFont(mono)

        # Light status animation (no QProgressBar — that can feel busy/laggy)
        self.status = QtWidgets.QLabel('Working')
        self.status.setAlignment(QtCore.Qt.AlignLeft)

        self._busy_timer = QtCore.QTimer(self)
        self._busy_timer.setInterval(500)
        self._busy_timer.timeout.connect(self._tickBusy)

        self.button_stop = QtWidgets.QPushButton('Stop solver', self)
        self.button_stop.setEnabled(False)
        self.button_stop.clicked.connect(self._stopSolver)

        self.button_close = QtWidgets.QPushButton('Close', self)
        self.button_close.setEnabled(False)
        self.button_close.clicked.connect(self.accept)

        layout = QtWidgets.QVBoxLayout()
        layout.setContentsMargins(16, 16, 16, 16)
        layout.setSpacing(10)
        layout.addWidget(self._title)
        layout.addWidget(self.log, 1)
        layout.addWidget(self.status)

        row = QtWidgets.QHBoxLayout()
        row.addStretch(1)
        row.addWidget(self.button_stop)
        row.addWidget(self.button_close)
        layout.addLayout(row)
        self.setLayout(layout)

    def isRunning(self):
        return self._proc is not None and self._proc.state() != QtCore.QProcess.NotRunning

    def appendLog(self, text):
        self.log.moveCursor(QtGui.QTextCursor.End)
        self.log.insertPlainText(text)
        self.log.moveCursor(QtGui.QTextCursor.End)

    def _tickBusy(self):
        self._busy_step = (self._busy_step + 1) % 4
        self.status.setText('Working' + ('.' * self._busy_step))

    def startSolver(self, sol_path, objects_dir=None, modules_dir=None, work_dir=None):
        '''
    Launch FEModel in a separate Python process and stream its stdout here.
    objects_dir / modules_dir default next to this package layout.
    '''
        import os
        import sys

        if self.isRunning():
            self.appendLog('\nA solver job is already running.\n')
            return

        self._sol_path = os.path.abspath(sol_path)
        if objects_dir is None:
            objects_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), '.'))
        if modules_dir is None:
            modules_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'Modules'))
        if work_dir is None:
            work_dir = os.getcwd()

        self._title.setText('Running solver…')
        self._busy_step = 0
        self._user_stopped = False
        self.status.setText('Working')
        self.button_stop.setEnabled(False)
        self.button_close.setEnabled(False)
        self.log.clear()
        self._log_buf = ''

        # Unbuffered (-u) so print() lines arrive live
        # Paths embedded as repr() for safe quoting on Windows
        runner = (
            "import sys\n"
            "sys.path.insert(1, %r)\n"
            "sys.path.insert(1, %r)\n"
            "from reader import InputData\n"
            "from solFEM import FEModel\n"
            "path = %r\n"
            "print('\\nReading solver file:\\n  %%s\\n' %% path)\n"
            "o = InputData(path)\n"
            "if o.input_error:\n"
            "    print('\\nSolver aborted because of input error(s).')\n"
            "    sys.exit(2)\n"
            "FEModel(o)\n"
            "print('\\nFinished. Results written to %%s.out' %% o.name)\n"
        ) % (objects_dir, modules_dir, self._sol_path)

        self.appendLog('Starting solver process…\n  %s\n\n' % self._sol_path)

        self._proc = QtCore.QProcess(self)
        self._proc.setWorkingDirectory(work_dir)
        self._proc.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        self._proc.readyReadStandardOutput.connect(self._onReadyRead)
        self._proc.finished.connect(self._onFinished)
        self._proc.errorOccurred.connect(self._onError)

        self._busy_timer.start()
        self._proc.start(sys.executable, ['-u', '-c', runner])
        if not self._proc.waitForStarted(5000):
            self._busy_timer.stop()
            self._title.setText('Solver failed')
            self.status.setText('Could not start solver process.')
            self.appendLog('\nERROR: could not start Python solver process.\n')
            self.button_stop.setEnabled(False)
            self.button_close.setEnabled(True)
            self._proc = None
            return
        self.button_stop.setEnabled(True)

    def _onReadyRead(self):
        if self._proc is None:
            return
        data = bytes(self._proc.readAllStandardOutput()).decode('utf-8', errors='replace')
        if not data:
            return
        self._log_buf += data
        while '\n' in self._log_buf:
            line, self._log_buf = self._log_buf.split('\n', 1)
            self.appendLog(line + '\n')

    def _onError(self, error):
        # Finished handler also runs; only note start failures early
        if error == QtCore.QProcess.FailedToStart:
            self._busy_timer.stop()
            self._title.setText('Solver failed')
            self.status.setText('Failed to start solver process.')
            self.button_stop.setEnabled(False)
            self.button_close.setEnabled(True)

    def _onFinished(self, exit_code, exit_status):
        self._busy_timer.stop()
        # Flush any partial line
        if self._log_buf:
            self.appendLog(self._log_buf)
            self._log_buf = ''

        self.button_stop.setEnabled(False)
        if self._user_stopped:
            self._title.setText('Solver stopped')
            self.status.setText('Stopped by user.')
            self.appendLog('\nSolver stopped. This run did not finish.\n')
            self.button_close.setEnabled(True)
            self._proc = None
            return

        ok = (exit_status == QtCore.QProcess.NormalExit and exit_code == 0)
        if ok:
            import os
            base = os.path.splitext(os.path.basename(self._sol_path))[0]
            msg = 'Finished. Results written to %s.out' % base
            self._title.setText('Solver finished')
            self.status.setText(msg)
            self.appendLog('\n' + msg + '\n')
        else:
            msg = 'Solver failed (exit code %s).' % exit_code
            self._title.setText('Solver failed')
            self.status.setText(msg)
            self.appendLog('\n' + msg + '\n')
        self.button_close.setEnabled(True)
        self._proc = None

    def _stopSolver(self):
        '''End the solver process and any children it spawned.'''
        if not self.isRunning():
            return
        answer = QtWidgets.QMessageBox.question(
            self,
            'Stop solver',
            'Stop the solver? This run will not finish.',
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.No)
        if answer != QtWidgets.QMessageBox.Yes:
            return
        self._user_stopped = True
        self.button_stop.setEnabled(False)
        self.status.setText('Stopping…')
        self.appendLog('\nStopping solver…\n')
        pid = int(self._proc.processId())
        self._proc.kill()
        # On Windows, kill() does not always take child processes with it.
        if sys.platform == 'win32' and pid > 0:
            QtCore.QProcess.startDetached(
                'taskkill', ['/F', '/T', '/PID', str(pid)])

    def closeEvent(self, event):
        if self.isRunning():
            # Separate process — allow closing the dialog without killing the job,
            # but warn; default: keep dialog until done so log is visible.
            event.ignore()
            self.status.setText('Solver still running — leave this window open for the log.')
            return
        event.accept()


class JointHarmonicDialog(QtWidgets.QDialog):
    '''
    Compact Joint Harmonic setup.

    Each connection joins two superelements. The left one is the contact
    slave: the normal points out of that part toward the right-hand part.
    Bolt preload, contact penalty and the pairing tolerance sit on each
    connection because the solver needs all three.
    '''

    def __init__(self, gui, title, values, mesh_name, sol_name, stored):
        super(JointHarmonicDialog, self).__init__(gui)
        self.gui = gui
        self.model = gui.model
        self.values = values
        self._blocks = []
        self._building = False

        self.setWindowTitle(title)
        self.setWindowIcon(QtGui.QIcon('../Icons/icon_view_result.png'))
        self.setMinimumWidth(900)

        stored = stored or {}
        joint = stored.get('Joint', {}) if stored else {}
        meshes = [name for name in self.model.meshes if name != 'tmpmesh']
        if mesh_name not in meshes and meshes:
            mesh_name = meshes[0]
        if stored:
            results = gui._solutionResultText(stored)
        else:
            results = 'disp, accl'
        fmin, fmax, npts, bias = gui._solutionFrequencyParts(
            stored, ['1.0', '500.0', '12', '1'])

        root = QtWidgets.QVBoxLayout()
        root.setContentsMargins(16, 16, 16, 16)
        root.setSpacing(10)

        header = QtWidgets.QGridLayout()
        header.setHorizontalSpacing(8)
        header.setVerticalSpacing(6)
        for col in (1, 3, 5, 7):
            header.setColumnStretch(col, 1)

        self.name_edit = self._edit(sol_name)
        self.mesh_box = QtWidgets.QComboBox()
        self.mesh_box.addItems(meshes)
        if mesh_name in meshes:
            self.mesh_box.setCurrentIndex(meshes.index(mesh_name))
        self.results_edit = self._edit(results)
        self.base_set = self._edit(str(joint.get('Base set', '1')))
        self.base_dof = self._edit(str(joint.get('Base dof', '2')))
        self.base_accel = self._edit(str(joint.get('Base accel', '1.0')))
        self.levels_edit = self._edit(str(joint.get('Levels', '1, 5')))
        self.modes_edit = self._edit(str(joint.get('Modes', '10')))
        self.harmonics_edit = self._edit(str(joint.get('Harmonics', '5')))
        self.fmin_edit = self._edit(fmin)
        self.fmax_edit = self._edit(fmax)
        self.npts_edit = self._edit(npts)
        self.bias_edit = self._edit(bias)

        fields = (
            (0, 0, 'Name', self.name_edit),
            (0, 2, 'Base Nodeset', self.base_set),
            (0, 4, 'Levels', self.levels_edit),
            (0, 6, 'Freq min', self.fmin_edit),
            (1, 0, 'Mesh', self.mesh_box),
            (1, 2, 'Base DOF', self.base_dof),
            (1, 4, 'Modes', self.modes_edit),
            (1, 6, 'Freq max', self.fmax_edit),
            (2, 0, 'Results', self.results_edit),
            (2, 2, 'Base Accel', self.base_accel),
            (2, 4, 'Harmonics', self.harmonics_edit),
            (2, 6, 'N points', self.npts_edit),
            (3, 6, 'Bias', self.bias_edit),
        )
        for row, col, label, widget in fields:
            header.addWidget(self._label(label), row, col)
            header.addWidget(widget, row, col + 1)
        self.base_dof.setToolTip('1, 2 or 3, for the global X, Y or Z direction.')
        self.base_accel.setToolTip('Fixture acceleration amplitude in that direction.')
        self.levels_edit.setToolTip('Multipliers on the base acceleration, separated by commas.')
        self.results_edit.setToolTip('disp, velc, accl, strs, strn')

        self.count_edit = self._edit('1')
        self.count_edit.setMaximumWidth(80)
        header.addWidget(self._label('Number of connections'), 4, 0, 1, 1)
        header.addWidget(self.count_edit, 4, 1)
        root.addLayout(header)

        self.scroll = QtWidgets.QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        screen = QtWidgets.QApplication.desktop().availableGeometry(self)
        self.scroll.setMaximumHeight(max(220, screen.height() - 480))
        host = QtWidgets.QWidget()
        self.conn_layout = QtWidgets.QVBoxLayout(host)
        self.conn_layout.setContentsMargins(0, 0, 0, 0)
        self.conn_layout.setSpacing(4)
        self.scroll.setWidget(host)
        root.addWidget(self.scroll)

        buttons = QtWidgets.QHBoxLayout()
        cancel = QtWidgets.QPushButton('Cancel', self)
        cancel.clicked.connect(self.reject)
        ok = QtWidgets.QPushButton('OK', self)
        ok.setDefault(True)
        ok.clicked.connect(self.accept)
        buttons.addStretch(1)
        buttons.addWidget(cancel)
        buttons.addWidget(ok)
        root.addLayout(buttons)
        self.setLayout(root)

        seed = self._initial_connections(joint, self.mesh_box.currentText())
        self._rebuild_connections(len(seed), seed=seed)
        self.mesh_box.currentTextChanged.connect(self._mesh_changed)
        self.count_edit.editingFinished.connect(self._count_edited)
        self._center()

    def _label(self, text):
        lab = QtWidgets.QLabel(text)
        lab.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        return lab

    def _edit(self, text):
        box = QtWidgets.QLineEdit()
        box.setText('' if text is None else str(text))
        box.setMaxLength(80)
        return box

    def _center(self):
        window_geometry = self.frameGeometry()
        mousepointer_position = QtWidgets.QApplication.desktop().cursor().pos()
        screen = QtWidgets.QApplication.desktop().screenNumber(mousepointer_position)
        centerPoint = QtWidgets.QApplication.desktop().screenGeometry(screen).center()
        window_geometry.moveCenter(centerPoint)
        self.move(window_geometry.topLeft())

    def _se_ids(self, mesh_name):
        mesh = self.model.meshes.get(mesh_name)
        ses = getattr(mesh, 'superelements', None) or {}
        return [str(sid) for sid in sorted(ses)]

    def _blank_connection(self):
        ids = self._se_ids(self.mesh_box.currentText())
        return {
            'se_a': ids[0] if ids else '',
            'se_b': ids[1] if len(ids) > 1 else (ids[0] if ids else ''),
            'bolt_a': '', 'bolt_b': '',
            'contact_a': '', 'contact_b': '',
            'preload': '0', 'penalty': '1e5', 'tolerance': '0.1',
        }

    def _initial_connections(self, joint, mesh_name):
        conns = joint.get('Connections')
        if isinstance(conns, list) and conns:
            rows = []
            for conn in conns:
                row = self._blank_connection()
                for key in row:
                    if key in conn and conn.get(key) is not None:
                        row[key] = str(conn.get(key))
                rows.append(row)
            return rows
        if joint.get('Bolt A') or joint.get('Bolt B') or joint.get('Contact A') or joint.get('Contact B'):
            row = self._blank_connection()
            row.update({
                'bolt_a': str(joint.get('Bolt A', '')),
                'bolt_b': str(joint.get('Bolt B', '')),
                'contact_a': str(joint.get('Contact A', '')),
                'contact_b': str(joint.get('Contact B', '')),
                'preload': str(joint.get('Preload', '0')),
                'penalty': str(joint.get('Penalty', '1e6')),
                'tolerance': str(joint.get('Tolerance', '1e-4')),
            })
            return [row]
        return [self._blank_connection()]

    def _fill_se_combo(self, box, selected):
        ids = self._se_ids(self.mesh_box.currentText())
        selected = '' if selected is None else str(selected)
        box.blockSignals(True)
        box.clear()
        for sid in ids:
            box.addItem('Superelement %s' % sid, sid)
        if selected in ids:
            box.setCurrentIndex(ids.index(selected))
        elif ids:
            box.setCurrentIndex(0)
        box.blockSignals(False)

    def _snapshot(self):
        rows = []
        for block in self._blocks:
            rows.append({
                'se_a': block['se_a'].currentData() or '',
                'se_b': block['se_b'].currentData() or '',
                'bolt_a': block['bolt_a'].text().strip(),
                'bolt_b': block['bolt_b'].text().strip(),
                'contact_a': block['contact_a'].text().strip(),
                'contact_b': block['contact_b'].text().strip(),
                'preload': block['preload'].text().strip(),
                'penalty': block['penalty'].text().strip(),
                'tolerance': block['tolerance'].text().strip(),
            })
        return rows

    def _clear_connections(self):
        while self.conn_layout.count():
            item = self.conn_layout.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.deleteLater()
        self._blocks = []

    def _add_block(self, row):
        wrap = QtWidgets.QWidget()
        grid = QtWidgets.QGridLayout(wrap)
        grid.setContentsMargins(0, 6, 0, 0)
        grid.setHorizontalSpacing(8)
        grid.setVerticalSpacing(6)
        for col in (1, 2, 4, 5, 7):
            grid.setColumnStretch(col, 1)

        sep = QtWidgets.QLabel('--- ~ --- ~ ---')
        sep.setAlignment(QtCore.Qt.AlignCenter)
        grid.addWidget(sep, 0, 0, 1, 8)

        se_a = QtWidgets.QComboBox()
        se_b = QtWidgets.QComboBox()
        self._fill_se_combo(se_a, row.get('se_a', ''))
        self._fill_se_combo(se_b, row.get('se_b', ''))
        if not row.get('se_b') and se_b.count() > 1 and se_a.currentData() == se_b.currentData():
            se_b.setCurrentIndex(1)
        se_a.setToolTip('Contact slave. The normal points out of this part, toward the other part.')
        se_b.setToolTip('Contact master. The normal points toward this part.')
        grid.addWidget(se_a, 1, 2, 1, 3)
        grid.addWidget(se_b, 1, 5, 1, 3)

        bolt_label = self._label('Bolt nodes\n(Nodeset)')
        bolt_label.setToolTip('Nodeset of bolt nodes on each superelement. Matching nodes are tied.')
        grid.addWidget(bolt_label, 2, 0, 1, 2)
        bolt_a = self._edit(row.get('bolt_a', ''))
        bolt_b = self._edit(row.get('bolt_b', ''))
        bolt_a.setPlaceholderText('nodeset')
        bolt_b.setPlaceholderText('nodeset')
        grid.addWidget(bolt_a, 2, 2, 1, 3)
        grid.addWidget(bolt_b, 2, 5, 1, 3)

        contact_label = self._label('Contact nodes\n(Nodeset)')
        contact_label.setToolTip('Nodeset of contact nodes on each superelement.')
        grid.addWidget(contact_label, 3, 0, 1, 2)
        contact_a = self._edit(row.get('contact_a', ''))
        contact_b = self._edit(row.get('contact_b', ''))
        contact_a.setPlaceholderText('nodeset')
        contact_b.setPlaceholderText('nodeset')
        grid.addWidget(contact_a, 3, 2, 1, 3)
        grid.addWidget(contact_b, 3, 5, 1, 3)

        pre_label = self._label('Preload')
        pre_label.setToolTip('Force in each bolt pair. It is shared by this connection\'s contact pairs as an initial interference.')
        pen_label = self._label('Penalty')
        pen_label.setToolTip('Contact stiffness. A closed pair pushes back with penalty times the penetration.')
        tol_label = self._label('Tolerance')
        tol_label.setToolTip('Maximum distance for pairing a bolt node or a contact node with the other part.')
        preload = self._edit(row.get('preload', '0'))
        penalty = self._edit(row.get('penalty', '1e5'))
        tolerance = self._edit(row.get('tolerance', '0.1'))
        grid.addWidget(pre_label, 4, 0)
        grid.addWidget(preload, 4, 1, 1, 2)
        grid.addWidget(pen_label, 4, 3)
        grid.addWidget(penalty, 4, 4, 1, 2)
        grid.addWidget(tol_label, 4, 6)
        grid.addWidget(tolerance, 4, 7)

        self.conn_layout.addWidget(wrap)
        self._blocks.append({
            'se_a': se_a, 'se_b': se_b,
            'bolt_a': bolt_a, 'bolt_b': bolt_b,
            'contact_a': contact_a, 'contact_b': contact_b,
            'preload': preload, 'penalty': penalty, 'tolerance': tolerance,
        })

    def _rebuild_connections(self, n, seed=None):
        saved = list(seed) if seed is not None else self._snapshot()
        while len(saved) < n:
            saved.append(self._blank_connection())
        saved = saved[:n]
        self._building = True
        self._clear_connections()
        for row in saved:
            self._add_block(row)
        self.count_edit.blockSignals(True)
        self.count_edit.setText(str(n))
        self.count_edit.blockSignals(False)
        self._building = False

    def _count_edited(self):
        if self._building:
            return
        text = self.count_edit.text().strip()
        if not text.isdigit():
            return
        n = int(text)
        if n < 1 or n > 20 or n == len(self._blocks):
            return
        self._rebuild_connections(n)

    def _mesh_changed(self, _name):
        if self._building:
            return
        ids = self._se_ids(self.mesh_box.currentText())
        for block in self._blocks:
            keep_a = block['se_a'].currentData()
            keep_b = block['se_b'].currentData()
            self._fill_se_combo(block['se_a'], keep_a)
            self._fill_se_combo(block['se_b'], keep_b)
            if (keep_b not in ids and block['se_b'].count() > 1
                    and block['se_a'].currentData() == block['se_b'].currentData()):
                block['se_b'].setCurrentIndex(1 if block['se_a'].currentIndex() == 0 else 0)

    def _nodes_on_superelement(self, mesh_name, se_id, nodeset):
        mesh = self.model.meshes.get(mesh_name)
        ses = getattr(mesh, 'superelements', None) or {}
        try:
            se = ses.get(int(se_id))
        except (TypeError, ValueError):
            se = None
        if se is None or mesh is None:
            return None, []
        attached = self.model._nodesAttachedToElementset(se.get('elementset'), mesh)
        stray = []
        for nid in self.model._nodesetIds(int(nodeset)):
            if nid not in attached:
                stray.append(nid)
        return se, stray

    def _collect(self):
        text = self.count_edit.text().strip()
        if not text.isdigit() or not (1 <= int(text) <= 20):
            return None, 'Number of connections must be a whole number from 1 to 20.'
        if int(text) != len(self._blocks):
            self._rebuild_connections(int(text))

        errors = []
        name = self.name_edit.text().strip()
        mesh_name = self.mesh_box.currentText()
        if not name:
            errors.append('The solution needs a name.')
        if mesh_name not in self.model.meshes:
            errors.append('Pick a mesh.')
        results = [part.strip() for part in self.results_edit.text().split(',') if part.strip()]
        allowed = ('disp', 'velc', 'accl', 'strs', 'strn')
        bad = [part for part in results if part not in allowed]
        if not results:
            errors.append('Results needs at least one of: disp, velc, accl, strs, strn.')
        elif bad:
            errors.append('These results are not used by a Joint Harmonic solution: %s.' % ', '.join(bad))

        base_set = self.base_set.text().strip()
        if not base_set.isdigit() or int(base_set) not in self.model.nodesets:
            errors.append('Base Nodeset must be an existing nodeset.')
        base_dof = self.base_dof.text().strip()
        if base_dof not in ('1', '2', '3'):
            errors.append('Base DOF must be 1, 2 or 3.')
        try:
            float(self.base_accel.text().strip())
        except ValueError:
            errors.append('Base Accel must be a number.')
        levels = [part.strip() for part in self.levels_edit.text().split(',') if part.strip()]
        if not levels:
            errors.append('Levels needs at least one multiplier.')
        else:
            for part in levels:
                try:
                    float(part)
                except ValueError:
                    errors.append('Levels must be numbers separated by commas.')
                    break
        for label, widget, kind in (
                ('Modes', self.modes_edit, 'int'),
                ('Harmonics', self.harmonics_edit, 'int'),
                ('N points', self.npts_edit, 'int'),
                ('Freq min', self.fmin_edit, 'float'),
                ('Freq max', self.fmax_edit, 'float'),
                ('Bias', self.bias_edit, 'float')):
            raw = widget.text().strip()
            try:
                value = int(raw) if kind == 'int' else float(raw)
            except ValueError:
                errors.append('%s must be a number.' % label)
                continue
            if label == 'Modes' and value < 0:
                errors.append('Modes must be zero or greater.')
            if label == 'Harmonics' and value < 1:
                errors.append('Harmonics must be 1 or greater.')
            if label == 'N points' and value < 2:
                errors.append('N points must be 2 or greater.')
        try:
            if float(self.fmax_edit.text()) <= float(self.fmin_edit.text()):
                errors.append('Freq max must be greater than Freq min.')
        except ValueError:
            pass

        ids = self._se_ids(mesh_name)
        if len(ids) < 2:
            errors.append('A Joint Harmonic solution must have superelements. This mesh needs at least two.')

        connections = self._snapshot()
        for index, conn in enumerate(connections, start=1):
            if conn['se_a'] not in ids or conn['se_b'] not in ids:
                errors.append('Connection %d needs two superelements on this mesh.' % index)
            elif conn['se_a'] == conn['se_b']:
                errors.append('Connection %d must join two different superelements.' % index)
            bolts = (conn['bolt_a'], conn['bolt_b'])
            contacts = (conn['contact_a'], conn['contact_b'])
            bolt_filled = [item for item in bolts if item]
            contact_filled = [item for item in contacts if item]
            if len(bolt_filled) == 1:
                errors.append('Connection %d needs a bolt nodeset on both superelements.' % index)
            if len(contact_filled) == 1:
                errors.append('Connection %d needs a contact nodeset on both superelements.' % index)
            if not bolt_filled and not contact_filled:
                errors.append('Connection %d needs bolt nodesets, contact nodesets, or both.' % index)
            try:
                preload = float(conn['preload']) if conn['preload'] else 0.0
            except ValueError:
                errors.append('Connection %d preload must be a number.' % index)
                preload = 0.0
            if preload < 0:
                errors.append('Connection %d preload must be zero or positive.' % index)
            if preload and not contact_filled:
                errors.append('Connection %d preload needs contact nodes. The clamp is an interference in those pairs.' % index)
            try:
                penalty = float(conn['penalty']) if conn['penalty'] else 0.0
            except ValueError:
                errors.append('Connection %d penalty must be a number.' % index)
                penalty = 0.0
            if contact_filled and penalty <= 0:
                errors.append('Connection %d penalty must be greater than zero.' % index)
            try:
                tolerance = float(conn['tolerance'])
            except ValueError:
                errors.append('Connection %d tolerance must be a number.' % index)
                tolerance = 0.0
            if tolerance <= 0:
                errors.append('Connection %d tolerance must be greater than zero.' % index)

            pairs = []
            if len(bolt_filled) == 2:
                pairs.append(('bolt', conn['se_a'], conn['bolt_a']))
                pairs.append(('bolt', conn['se_b'], conn['bolt_b']))
            if len(contact_filled) == 2:
                pairs.append(('contact', conn['se_a'], conn['contact_a']))
                pairs.append(('contact', conn['se_b'], conn['contact_b']))
            for kind, se_id, nodeset in pairs:
                if not str(nodeset).isdigit() or int(nodeset) not in self.model.nodesets:
                    errors.append('Connection %d %s nodeset %s does not exist.' % (index, kind, nodeset))
                    continue
                if not self.model._nodesetIds(int(nodeset)):
                    errors.append('Connection %d %s nodeset %s is empty.' % (index, kind, nodeset))
                    continue
                _se, stray = self._nodes_on_superelement(mesh_name, se_id, nodeset)
                if stray:
                    shown = ', '.join(str(n) for n in stray[:8])
                    if len(stray) > 8:
                        shown += ', ...'
                    errors.append(
                        'Connection %d: nodeset %s is not on superelement %s (%s).' % (
                            index, nodeset, se_id, shown))

        if errors:
            shown = errors[:8]
            if len(errors) > 8:
                shown.append('... and %d more.' % (len(errors) - 8))
            return None, '\n'.join(shown)

        return {
            'Type': 'JointHarmonic',
            'Name': name,
            'Mesh': mesh_name,
            'Results': ', '.join(results),
            'Base set': base_set,
            'Base dof': base_dof,
            'Base accel': self.base_accel.text().strip(),
            'Levels': ', '.join(levels),
            'Modes': self.modes_edit.text().strip(),
            'Harmonics': self.harmonics_edit.text().strip(),
            'Fmin': self.fmin_edit.text().strip(),
            'Fmax': self.fmax_edit.text().strip(),
            'N points': self.npts_edit.text().strip(),
            'Bias': self.bias_edit.text().strip(),
            'Connections': connections,
        }, None

    def accept(self):
        data, error = self._collect()
        if error:
            QtWidgets.QMessageBox.warning(self, 'Joint Harmonic Solution', error)
            return
        self.values.clear()
        self.values.update(data)
        super(JointHarmonicDialog, self).accept()





