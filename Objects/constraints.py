#
#
#	constraints.py
#  ---------------
#
#	This file holds the constraint objects. They take input about 
#	constraints from the FEModel objects and sets up lagrange
#	multipliers on the appropriate degrees of freedom.
#


import numpy as np




class Constraint(object):
    '''
Base class for constraints.
'''
    def __init__(self,name,nodeset1,nodeset2,DOFs):
        self.name = name
        self.nodeset1 = nodeset1
        self.nodeset2 = nodeset2
        self.NFS = [0,0,0,0,0,0]
        for dof in range(6):
            if dof+1 in DOFs:
                self.NFS[dof] = 1


    def lagrangeMultipliers(self,mesh):
        '''
    Set up a dictionary with lagrange multiplier
    pairs to be added to the global stiffness matrix.
    NFMT = node freedom map table
    '''
        self.lagrange = {}
        lagrange_count = 0
        compatibility_warning = False
        for nodes in range(len(self.nodePairs)):
            compatibility = False
            if mesh.nodes[self.nodePairs[nodes][0]].NFS == mesh.nodes[self.nodePairs[nodes][1]].NFS:
                compatibility = True
            if compatibility == False and compatibility_warning == False:
                print('\n\tWARNING!!! \n\tNodes', self.nodePairs[nodes][0], 'and', self.nodePairs[nodes][1],
                      'do not have the same number of degrees of freedom.')
                print('\tUser may have to put fixed boundary conditions on free DOFs manually.\n')
                compatibility_warning = True
            for dof in range(6):
                if mesh.nodes[self.nodePairs[nodes][1]].NFS[dof] == 1 and self.NFS[dof] == 1:
                    self.lagrange[lagrange_count] = [mesh.NFMT[self.nodePairs[nodes][0]]+dof, \
                                                     mesh.NFMT[self.nodePairs[nodes][1]]+dof]
                    lagrange_count += 1





class TouchLock(Constraint):
    '''
Class for locking one set of nodes to another.
It searches through two nodesets and pairs
up those nodes that lie within the specified
tolerance distance of each other.
'''
    def __init__(self,name,nodeset1,nodeset2,DOFs,tolerance):
        super(TouchLock,self).__init__(name,nodeset1,nodeset2,DOFs)
        self.tolerance = tolerance
        self.type = 'TouchLock'


    def setupNodePairs(self,mesh):
        '''
        Pair each node with at most one partner. Among all pairs closer
        than the tolerance, the shortest distance is kept first, and both
        nodes are then unavailable for another tie.
        '''
        self.nodePairs = {}
        tol = float(self.tolerance)
        candidates = []
        for node1 in self.nodeset1:
            n1 = mesh.nodes[node1]
            x1 = n1.coord[0][0]
            y1 = n1.coord[1][0]
            z1 = n1.coord[2][0]
            for node2 in self.nodeset2:
                if node2 == node1:
                    continue
                n2 = mesh.nodes[node2]
                dx = x1 - n2.coord[0][0]
                dy = y1 - n2.coord[1][0]
                dz = z1 - n2.coord[2][0]
                dist = (dx * dx + dy * dy + dz * dz) ** 0.5
                if dist < tol:
                    candidates.append((dist, node1, node2))
        candidates.sort(key=lambda item: item[0])
        used = set()
        pair = 0
        for dist, node1, node2 in candidates:
            if node1 in used or node2 in used:
                continue
            self.nodePairs[pair] = [node1, node2]
            used.add(node1)
            used.add(node2)
            pair += 1
        print('\tTouchLock %s: %d one-to-one pairs within %g (%d candidates).' % (
            self.name, pair, tol, len(candidates)))





class NodeLock(Constraint):
    '''
Class for locking a set of nodes to
one specified node.
'''
    def __init__(self,name,nodeset1,nodeset2,DOFs):
        super(NodeLock,self).__init__(name,nodeset1,nodeset2,DOFs)


    def setupNodePairs(self,mesh):
        '''
    Set up a dictionary with all nodepairs that will
    be used to set up the lagrange multipliers.
    '''
        self.nodePairs = {}
        pair = 0
        for node1 in self.nodeset1:
            for node2 in self.nodeset2:
                self.nodePairs[pair] = [node1, node2]
                pair += 1






