#
#
#	mesh.py
#  ---------
#	Mesh object holding all nodes and elements 
#	used in finite element model, containing assembly
#	and type information. Also used to store results.
#	





class Mesh(object):
    '''
Class for mesh. Holds information on node coordinates
(also generalized coordinates for modal analysis),
element nodes, element type, and analysis results.
It is stored to binary file for easy access of results
to viewFEM.py.
'''
    def __init__(self,nodes,elements):
        self.nodes = nodes
        self.elements = elements
        # STEP parts (geometry + the node/element ids they contributed)
        self.parts = {}
        # Craig-Bampton parts for a JointHarmonic solution:
        # {id: {'id', 'elementset', 'boundaries': [nodeset, ...]}}
        self.superelements = {}
        # Model/GUI meshes: dict {name: {'Type', 'Boundaries', 'Loads', ...}}
        # Solver/result meshes: list of solution name strings
        self.solutions = []

    def solutionDefinitions(self):
        '''Return solution definition dict for model meshes; {} for result meshes.'''
        if isinstance(self.solutions, dict):
            return self.solutions
        return {}



