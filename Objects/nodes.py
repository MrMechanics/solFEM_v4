#
#
#	nodes.py
#  ----------
#
#	The node object is used to hold coordinates and
#	information about what degrees of freedom to activate.
#	It is also used to store results when used in the
#	*.out-file read by viewFEM to plot results.
#	





def node_xyz(node):
    """
    Return (x, y, z) for a :class:`Node`.

    Coordinates may be stored flat ``[x, y, z]`` (GUI / Gmsh / ``.sol``) or
    nested ``[[x], [y], [z]]`` (legacy element kernels after solver normalize).
    """
    c = getattr(node, 'coord', None) or [0.0, 0.0, 0.0]
    if len(c) < 3:
        c = list(c) + [0.0] * (3 - len(c))
    if isinstance(c[0], (list, tuple)):
        return float(c[0][0]), float(c[1][0]), float(c[2][0])
    return float(c[0]), float(c[1]), float(c[2])


class Node(object):
    '''
Base class for all nodes. Stores coordinates,
information on active degrees of freedom and
results (displacement, acceleration...).
'''
    def __init__(self,n,x,y,z=0):
        self.number = n
        self.coord = [float(x),float(y),float(z)]
        self.NFS = [0,0,0,0,0,0]
        self.solutions = {}
        self.free = True


    def translate(self,x,y,z):
        '''
    Takes new coordinates for node
    object and applies them to
    self.coord.
    '''
        self.coord = [float(x),float(y),float(z)]






