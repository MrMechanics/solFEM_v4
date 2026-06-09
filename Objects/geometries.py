#
#	geometries.py
#  -------------
#
#	This is the geometry module. It provides objects
#	needed to describe and manipulate 3D-geometry
#	for graphics. Including points, vectors,
#	lines, rotations and transformations. It is a modified
#	version built on code that was not written by me. 
#   I don't remember where I found the original code many
#   many years ago.
#


from copy import deepcopy
import math
import numpy as np






class Point3D(object):
    def __init__(self,x=0.,y=0.,z=0.):
        self.coordinates = [x,y,z]
    def x(self):
        return self.coordinates[0]
    def y(self):
        return self.coordinates[1]
    def z(self):
        return self.coordinates[2]
    def __repr__(self):
        return "Point3D("+str(self.x())+","+str(self.y())+","+str(self.z())+")"
    def __str__(self):
        return "P("+str(self.x())+","+str(self.y())+","+str(self.z())+")"
    def get(self):
        return self.coordinates
    def returnCopy(self):
        return Point3D( self.x(), self.y(), self.z() )
    def asVector3D(self):
        return Vector3D( self.x(), self.y(), self.z() )
    def distance(self,other):
        return (other-self).length()
    def average(self,other):
        return Point3D( (self.x()+other.x())*0.5, (self.y()+other.y())*0.5, (self.z()+other.z())*0.5 )
    def __add__(self,other):
        return Point3D( self.x()+other.x(), self.y()+other.y(), self.z()+other.z() )
    def __sub__(self,other):
        if isinstance(other,Vector3D):
            return Point3D( self.x()-other.x(), self.y()-other.y(), self.z()-other.z() )
        return Vector3D( self.x()-other.x(), self.y()-other.y(), self.z()-other.z() )
    def __eq__(self,other):
        return self.x()==other.x() and self.y()==other.y() and self.z()==other.z()
    def __ne__(self,other):
        return not (self==other)





class Vector3D(object):
    def __init__(self,x=0.,y=0.,z=0.):
        self.coordinates = [x,y,z]
    def x(self):
        return self.coordinates[0]
    def y(self):
        return self.coordinates[1]
    def z(self):
        return self.coordinates[2]
    def __repr__(self):
        return "Vector3D("+str(self.x())+","+str(self.y())+","+str(self.z())+")"
    def __str__(self):
        return "V("+str(self.x())+","+str(self.y())+","+str(self.z())+")"
    def get(self):
        return self.coordinates
    def returnCopy(self):
        return Vector3D( self.x(), self.y(), self.z() )
    def asPoint3D(self):
        return Point3D( self.x(), self.y(), self.z() )
    def lengthSquared(self):
        return self.x()*self.x()+self.y()*self.y()+self.z()*self.z()
    def length(self):
        return math.sqrt( self.lengthSquared() )
    def normalized(self):
        l = self.length()
        if ( l > 0 ):
            return Vector3D( self.x()/l, self.y()/l, self.z()/l )
        return self.returnCopy()
    def __neg__(self):
        return Vector3D( -self.x(), -self.y(), -self.z() )
    def __add__(self,other):
        if isinstance(other,Point3D):
            return Point3D( self.x()+other.x(), self.y()+other.y(), self.z()+other.z() )
        return Vector3D( self.x()+other.x(), self.y()+other.y(), self.z()+other.z() )
    def __sub__(self,other):
        return Vector3D( self.x()-other.x(), self.y()-other.y(), self.z()-other.z() )
    def __mul__(self,other):
        if isinstance(other,Vector3D):
           # dot product
           return self.x()*other.x() + self.y()*other.y() + self.z()*other.z()
        # scalar product
        return Vector3D( self.x()*other, self.y()*other, self.z()*other )
    def __rmul__(self,other):
        return self*other
    def __div__(self,other):
        return Vector3D( self.x()/other, self.y()/other, self.z()/other )
    def __xor__(self,other):   # cross product
        return Vector3D(
            self.y()*other.z() - self.z()*other.y(),
            self.z()*other.x() - self.x()*other.z(),
            self.x()*other.y() - self.y()*other.x() )
    def __eq__(self,other):
        return self.x()==other.x() and self.y()==other.y() and self.z()==other.z()
    def __ne__(self,other):
        return not (self==other)
    def angle(self,other):
        if isinstance(other,Vector3D):
            v1_u = self.normalized()
            v2_u = other.normalized()
            angle = math.acos(v1_u*v2_u)
            if math.isnan(angle):
                if v1_u == v2_u:
                    return 0.0
                else:
                    return math.pi
            return angle





class Quaternion(object):
    '''
A quaternion object, with the option to add, subtract
and multiply with other quaternions.
'''
    def __init__(self, array = [0.0,0.0,0.0,0.0]):
        '''
    Initialize the quaternion object with the r, i, j and
    k values specified.
    '''
        self.r = array[0]
        self.i = array[1]
        self.j = array[2]
        self.k = array[3]
    def printQuat(self):
        '''
    Prints out the quaternion in standard format (and with
    angles?).
    '''
        print(str("%.3f" % self.r) + " " + \
              str("%.3f" % self.i) + "i " + \
              str("%.3f" % self.j) + "j " + \
              str("%.3f" % self.k) + "k")
    def add(self, quat):
        '''
    Add to another quaternion and return the result.
    '''
        return Quaternion([self.r + quat.r,
                           self.i + quat.i,
                           self.j + quat.j,
                           self.k + quat.k])
    def sub(self, quat):
        '''
    Subtract from another quaternion and return the result.
    '''
        return Quaternion([self.r - quat.r,
                           self.i - quat.i,
                           self.j - quat.j,
                           self.k - quat.k])
    def scale(self, scalar):
        '''
    Multiply quaternion with scalar and return the result.
    '''
        return Quaternion([self.r * scalar,
                           self.i * scalar,
                           self.j * scalar,
                           self.k * scalar])
    def multi(self, quat):
        '''
    Multiply with another quaternion and return the result.
    '''
        return Quaternion([self.r*quat.r - self.i*quat.i - self.j*quat.j - self.k*quat.k,
                           self.r*quat.i + self.i*quat.r + self.j*quat.k - self.k*quat.j,
                           self.r*quat.j - self.i*quat.k + self.j*quat.r + self.k*quat.i,
                           self.r*quat.k + self.i*quat.j - self.j*quat.i + self.k*quat.r])
    def conj(self):
        '''
    Gives the conjugate of the quaternion.
    '''
        return Quaternion([ self.r, -self.i, -self.j, -self.k])
    def inv(self):
        '''
    Invert quaternion.
    '''
        if (self.r == self.i == self.j == self.k == 0):
            print("Zero Quaternion has no inverse")
        else:
            scl = 1.0 / (self.r**2 + self.i**2 + self.j**2 + self.k**2)
            return Quaternion([ self.r * scl,
                               -self.i * scl,
                               -self.j * scl,
                               -self.k * scl])
    def norm(self):
        '''
    Gives the norm of the quaternion.
    '''
        return math.sqrt(self.r**2 + self.i**2 + self.j**2 + self.k**2)
    def unit(self):
        '''
    Gives the unit quaternion (versor).
    '''
        if (self.r == self.i == self.j == self.k == 0):
            print("Zero Quaternion has no versor")
        else:
            norm = self.norm()
            return Quaternion([self.r / norm,
                               self.i / norm,
                               self.j / norm,
                               self.k / norm])
    def recip(self):
        '''
    Gives the reciprocal of quaternion.
    '''
        if (self.r == self.i == self.j == self.k == 0):
            print("Zero Quaternion has no reciprocal")
        else:
            return self.conj().scale(1.0/(self.norm()**2))
    def vectorToQuat(self, v):
        '''
    Converts quaternion to a vector quaternion with the 
    same values as vector v.	
    '''
        self.r = 0.
        self.i = v.x()
        self.j = v.y()
        self.k = v.z()
    def axisAngleToQuat(self, rAx, rAng):
        '''
    Converts quaternion to a rotation quaternion with 
    axis rAx and angle rAng (in radians).
    '''
        rAx = rAx.normalized()
        theta = rAng/2.

        self.r = math.cos(theta)
        self.i = rAx.x()*math.sin(theta)
        self.j = rAx.y()*math.sin(theta)
        self.k = rAx.z()*math.sin(theta)
    def quatToAxisAngle(self):
        '''
    Gives the Axis and Angle of rotation quaternion.
    '''
        rAx = [self.i, self.j, self.k]
        rAng = math.arccos(self.r)*2
        return rAx, rAng
    def rotatePointAboutAxis(self,point,axis_p0,axis_p1,angle):
        '''
    First moves point, axis_p0 and axis_p1 together so that 
    axis0 is at the origin. Then creates the two quaternions 
    and rotates the point about the arbitrary axis defined
    by axis_p0 and axis_p1. Finally moves the point back so that 
    axis_p0 is at its original position again. 
    '''
        axis1_0 = axis_p1 - axis_p0
        point_0 = point - axis_p0
    
        qPnt0 = Quaternion()
        qPnt0.vectorToQuat(point_0)

        qRot = Quaternion()
        qRot.axisAngleToQuat(axis1_0.normalized(),angle)
        qPnt1 = qRot.multi(qPnt0.multi(qRot.conj()))

        return [qPnt1.i+axis_p0.x(), qPnt1.j+axis_p0.y(), qPnt1.k+axis_p0.z()]





class Line(object):
    def __init__(self,number):
        self.number = number
        self.type   = 'line'
        self.points = []
        self.seeds  = []
        self.length = 0.
    def newPoints(self,points):
        for p in points:
            self.points.append(Point3D(p[0],p[1],p[2]))
        self.length = (self.points[1].__sub__(self.points[0])).length()
    
    
    


class Arc(Line):
    def __init__(self,number):
        super(Arc,self).__init__(number)
        self.type   = 'arc'
        self.radius = None
        self.center = None
        self.axis   = None
    def setRadius(self,radius):
        self.radius = radius
    def setCenter(self,center):
        self.center = Point3D(center[0],center[1],center[2])
    def setAxis(self,x_vec,y_vec):
        self.axis = CoordSys3D(self.center,Vector3D(x_vec[0],x_vec[1],x_vec[2]),
                                           Vector3D(y_vec[0],y_vec[1],y_vec[2]))
    def newPoints(self,points):
        radi = self.radius
        orig = (self.center.x(),self.center.y(),self.center.z())
        xvec = (self.axis.x_vec.x(),self.axis.x_vec.y(),self.axis.x_vec.z())
        yvec = (self.axis.y_vec.x(),self.axis.y_vec.y(),self.axis.y_vec.z())
        pnts = 36
        pnt1 = points[0]
        pnt2 = points[1]
        if pnt1 == pnt2:
            self.length = 2*np.pi*radi
            for v in range(pnts):
                d = pnts/(v+1)
                vc = np.cos(2*np.pi/d)
                vs = np.sin(2*np.pi/d)
                self.points.append(Point3D(orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                                           orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                                           orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi))
            self.angle1 = 0
            self.angle2 = 2*np.pi
            self.d_angle = 2*np.pi
        else:
            # calculate angles
            pnt0 = (orig[0]+xvec[0]*radi, orig[1]+xvec[1]*radi, orig[2]+xvec[2]*radi)
            v0 = [pnt0[0]-orig[0],pnt0[1]-orig[1],pnt0[2]-orig[2]]
            v0 = v0 / np.linalg.norm(v0)
            v1 = [pnt1[0]-orig[0],pnt1[1]-orig[1],pnt1[2]-orig[2]]
            v1 = v1 / np.linalg.norm(v1)
            v2 = [pnt2[0]-orig[0],pnt2[1]-orig[1],pnt2[2]-orig[2]]
            v2 = v2 / np.linalg.norm(v2)
            dot_product1 = np.dot(v0,v1)
            dot_product1 = np.clip(dot_product1,-1,1)
            ang1 = np.arccos(dot_product1)
            dot_product2 = np.dot(v0,v2)
            dot_product2 = np.clip(dot_product2,-1,1)
            ang2 = np.arccos(dot_product2)
            
            # check if angles are larger than 180 degrees
            # THIS PART OF THE CODE IS SENSITIVE TO HOW MANY
            # DECIMALS ARE BEING USED IN THE INPUT
            # MEANING IT ASSUMES FOR EXAMPLE 0. == 1.e-13
            # SO THE INPUT IS ROUNDED UP BEFOREHAND
            v0_test = np.cross(v0,yvec)/np.linalg.norm(np.cross(v0,yvec))
            if not np.all(np.cross(v0,v1) == 0.):
                v1_test = np.cross(v0,v1)/np.linalg.norm(np.cross(v0,v1))
            else:
                v1_test = v0_test
            if not np.all(np.cross(v0,v2) == 0.):
                v2_test = np.cross(v0,v2)/np.linalg.norm(np.cross(v0,v2))
            else:
                v2_test = v0_test

            check1 = (np.round(v0_test,decimals=6) == np.round(v1_test,decimals=6))
            if not np.all(check1 == True):
                ang1 = 2*np.pi-ang1
                
            check2 = (np.round(v0_test,decimals=6) == np.round(v2_test,decimals=6))
            if not np.all(check2 == True):
                ang2 = 2*np.pi-ang2
                    
            d_ang = ang2-ang1
            if ang1 > ang2:
                d_ang = (2*np.pi-ang1)+ang2
            self.length = abs(d_ang)*radi
            self.angle1 = ang1
            self.angle2 = ang2
            self.d_angle = d_ang
            pnts = abs(math.floor((18/(np.pi))*d_ang))
            if pnts == 0:
                pnts = 2
            vc = np.cos(ang1)
            vs = np.sin(ang1)
            self.points.append(Point3D(orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                                       orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                                       orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi))
            for v in range(pnts):
                d = pnts/(v+1)
                vc = np.cos(ang1 + (d_ang)/d)
                vs = np.sin(ang1 + (d_ang)/d)
                if v == pnts-1:
                    vc = np.cos(ang2)
                    vs = np.sin(ang2)
                self.points.append(Point3D(orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                                           orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                                           orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi))





class Ellipse(Line):
    def __init__(self,number):
        super(Ellipse,self).__init__(number)
        self.type   = 'ellipse'
        self.major_radius = None
        self.minor_radius = None
        self.center = None
        self.axis   = None
    def setRadiuses(self,major_radius, minor_radius):
        self.major_radius = major_radius
        self.minor_radius = minor_radius
    def setCenter(self,center):
        self.center = Point3D(center[0],center[1],center[2])
    def setAxis(self,x_vec,y_vec):
        self.axis = CoordSys3D(self.center,Vector3D(x_vec[0],x_vec[1],x_vec[2]),
                                           Vector3D(y_vec[0],y_vec[1],y_vec[2]))
    def newPoints(self,points):
        rad1 = self.major_radius
        rad2 = self.minor_radius
        orig = (self.center.x(),self.center.y(),self.center.z())
        xvec = (self.axis.x_vec.x(),self.axis.x_vec.y(),self.axis.x_vec.z())
        yvec = (self.axis.y_vec.x(),self.axis.y_vec.y(),self.axis.y_vec.z())
        pnts = 36
        pnt1 = points[0]
        pnt2 = points[1]
        if pnt1 == pnt2:
            for v in range(pnts):
                d = pnts/(v+1)
                vc = np.cos(2*np.pi/d)
                vs = np.sin(2*np.pi/d)
                self.points.append(Point3D(orig[0]+vs*yvec[0]*rad1+vc*xvec[0]*rad2,
                                           orig[1]+vs*yvec[1]*rad1+vc*xvec[1]*rad2,
                                           orig[2]+vs*yvec[2]*rad1+vc*xvec[2]*rad2))
            self.points.append(self.points[0])
            self.angle1 = 0
            self.angle2 = 2*np.pi
            self.d_angle = 2*np.pi
        else:
            # calculate angles
            pnt0 = (orig[0]+xvec[0]*rad1, orig[1]+xvec[1]*rad1, orig[2]+xvec[2]*rad1)
            v0 = [pnt0[0]-orig[0],pnt0[1]-orig[1],pnt0[2]-orig[2]]
            v0 = v0 / np.linalg.norm(v0)
            v1 = [pnt1[0]-orig[0],pnt1[1]-orig[1],pnt1[2]-orig[2]]
            v1 = v1 / np.linalg.norm(v1)
            v2 = [pnt2[0]-orig[0],pnt2[1]-orig[1],pnt2[2]-orig[2]]
            v2 = v2 / np.linalg.norm(v2)
            dot_product1 = np.dot(v0,v1)
            dot_product1 = np.clip(dot_product1,-1,1)
            ang1 = np.arccos(dot_product1)
            dot_product2 = np.dot(v0,v2)
            dot_product2 = np.clip(dot_product2,-1,1)
            ang2 = np.arccos(dot_product2)

            # check if angles are larger than 180 degrees
            # THIS PART OF THE CODE IS SENSITIVE TO HOW MANY
            # DECIMALS ARE BEING USED IN THE INPUT
            # MEANING IT ASSUMES FOR EXAMPLE 0. == 1.e-13
            # SO THE INPUT IS ROUNDED UP BEFOREHAND
            v0_test = np.cross(v0,yvec)/np.linalg.norm(np.cross(v0,yvec))
            if not np.all(np.cross(v0,v1) == 0.):
                v1_test = np.cross(v0,v1)/np.linalg.norm(np.cross(v0,v1))
            else:
                v1_test = v0_test
            if not np.all(np.cross(v0,v2) == 0.):
                v2_test = np.cross(v0,v2)/np.linalg.norm(np.cross(v0,v2))
            else:
                v2_test = v0_test

            check1 = (np.round(v0_test,decimals=6) == np.round(v1_test,decimals=6))
            if not np.all(check1 == True):
                ang1 = 2*np.pi-ang1
                
            check2 = (np.round(v0_test,decimals=6) == np.round(v2_test,decimals=6))
            if not np.all(check2 == True):
                ang2 = 2*np.pi-ang2
                    
            d_ang = ang2-ang1
            if ang1 > ang2:
                d_ang = (2*np.pi-ang1)+ang2
            self.angle1 = ang1
            self.angle2 = ang2
            self.d_angle = d_ang
            pnts = abs(math.floor((18/(np.pi))*d_ang))
            if pnts == 0:
                pnts = 2
            vc = np.cos(ang1)
            vs = np.sin(ang1)
            self.points.append(Point3D(orig[0]+vs*yvec[0]*rad1+vc*xvec[0]*rad2,
                                       orig[1]+vs*yvec[1]*rad1+vc*xvec[1]*rad2,
                                       orig[2]+vs*yvec[2]*rad1+vc*xvec[2]*rad2))
            for v in range(pnts):
                d = pnts/(v+1)
                vc = np.cos(ang1 + (d_ang)/d)
                vs = np.sin(ang1 + (d_ang)/d)
                if v == pnts-1:
                    vc = np.cos(ang2)
                    vs = np.sin(ang2)
                self.points.append(Point3D(orig[0]+vs*yvec[0]*rad1+vc*xvec[0]*rad2,
                                           orig[1]+vs*yvec[1]*rad1+vc*xvec[1]*rad2,
                                           orig[2]+vs*yvec[2]*rad1+vc*xvec[2]*rad2))    
        self.length = 0.
        for p in range(len(self.points)-1):
            self.length += np.sqrt((self.points[p+1].x()-self.points[p].x())**2 + \
                                   (self.points[p+1].y()-self.points[p].y())**2 + \
                                   (self.points[p+1].z()-self.points[p].z())**2)
                
    
    
    


class Spline(Line):
    def __init__(self,number):
        super(Spline,self).__init__(number)
        self.type   = 'spline'
        self.points = []
    def newPoints(self,geom,cn):
        # Compute the actual knots from the multiplicities
        knot_values = [geom.b_spline_curve[cn]['knot_values'][x] for x in range(len(geom.b_spline_curve[cn]['knot_values']))]
        # double check first knot value
        if knot_values[0] > 1.:
            knot_values[0] = 0.
        knot_multiplicities = geom.b_spline_curve[cn]['knot_multiplicities']
        control_points = geom.b_spline_curve[cn]['control_points']
        control_points = [geom.cartesian_point[x] for x in control_points]
        degree = geom.b_spline_curve[cn]['degree']
        actual_knots = []
        for k, m in zip(knot_values, knot_multiplicities):
            actual_knots.extend([k] * m)
        # Evaluate curve at various points within knot range
        num_samples = 16
        us = [actual_knots[0] + i*(actual_knots[-1] - actual_knots[0])/(num_samples-1) for i in range(num_samples)]
        points = [self.evaluate_bspline(u, control_points, degree, actual_knots) for u in us]
        for p in points:
            self.points.append(Point3D(p[0],p[1],p[2]))
        self.points[-1] = Point3D(control_points[-1][0],control_points[-1][1],control_points[-1][2])
        self.length = 0.
        for p in range(len(self.points)-1):
            self.length += np.sqrt((self.points[p+1].x()-self.points[p].x())**2 + \
                                   (self.points[p+1].y()-self.points[p].y())**2 + \
                                   (self.points[p+1].z()-self.points[p].z())**2)
    def cox_de_boor(self, u, k, d, knots):
        # Cox-de Boor recursion formula
        if d == 0:
            return 1.0 if knots[k] <= u < knots[k+1] else 0.0
        else:
            term1 = (u - knots[k]) / (knots[k+d] - knots[k]) * self.cox_de_boor(u, k, d-1, knots) if knots[k+d] != knots[k] else 0
            term2 = (knots[k+d+1] - u) / (knots[k+d+1] - knots[k+1]) * self.cox_de_boor(u, k+1, d-1, knots) if knots[k+d+1] != knots[k+1] else 0
            return term1 + term2
    def evaluate_bspline(self, u, control_points, degree, knots):
        # Evaluate B-spline curve at parameter u
        n = len(control_points)
        point = [0, 0, 0]  # Assuming 3D control points
        for i in range(n):
            point[0] += control_points[i][0] * self.cox_de_boor(u, i, degree, knots)
            point[1] += control_points[i][1] * self.cox_de_boor(u, i, degree, knots)
            point[2] += control_points[i][2] * self.cox_de_boor(u, i, degree, knots)
        return point





class Edge(object):
    def __init__(self,number):
        self.number = number
        self.lines  = {}
        self.points = []
        self.seeds  = []
        self.stable_id = None
        self.geometry_id = int(number)
    def getEdgePoints(self):
        # first rearrange line directions to make sure
        # they all form a continous loop around the edge
        keys = list(self.lines.keys())
        if len(self.lines) != 1:
            for check in range(3):
                if np.linalg.norm(self.lines[keys[0]].points[0].x() - self.lines[keys[-1]].points[-1].x()) < 0.1 and \
                   np.linalg.norm(self.lines[keys[0]].points[0].y() - self.lines[keys[-1]].points[-1].y()) < 0.1 and \
                   np.linalg.norm(self.lines[keys[0]].points[0].z() - self.lines[keys[-1]].points[-1].z()) < 0.1:
                    break
                else:
                    if check == 0:
                        self.lines[keys[-1]].points = self.lines[keys[-1]].points[::-1]
                    elif check == 1:
                        self.lines[keys[0]].points = self.lines[keys[0]].points[::-1]
                    elif check == 2:
                        self.lines[keys[-1]].points = self.lines[keys[-1]].points[::-1]
            for l in range(len(self.lines)):
                if not np.linalg.norm(self.lines[keys[l-1]].points[-1] - self.lines[keys[l]].points[0]) < 0.1:
                    self.lines[keys[l]].points = self.lines[keys[l]].points[::-1]
        # insert more points if few to 
        # facilitate face mesh rendering 
        shortest_length = None
        for l in self.lines:
            if shortest_length == None:
                shortest_length = self.lines[l].length
            else:
                if shortest_length > self.lines[l].length:
                    shortest_length = self.lines[l].length
        shortest_length = shortest_length*0.25
            
        for l in self.lines:
            points = deepcopy(self.lines[l].points)
            if self.lines[l].type == 'line':
                inserts = int(self.lines[l].length/shortest_length)-1
                new_points = []
                new_points.append(points[0].coordinates)
                for i in range(inserts-1):
                    new_points.append([points[0].x()+(i+1)*(points[1].x()-points[0].x())/inserts,
                                       points[0].y()+(i+1)*(points[1].y()-points[0].y())/inserts,
                                       points[0].z()+(i+1)*(points[1].z()-points[0].z())/inserts])
                points = new_points
            elif self.lines[l].type == 'arc':
                inserts = int(self.lines[l].length/shortest_length)-1
                if inserts > len(self.lines[l].points) and inserts < 20:
                    new_points = []
                    radi = self.lines[l].radius
                    orig = (self.lines[l].center.x(),self.lines[l].center.y(),self.lines[l].center.z())
                    xvec = (self.lines[l].axis.x_vec.x(),self.lines[l].axis.x_vec.y(),self.lines[l].axis.x_vec.z())
                    yvec = (self.lines[l].axis.y_vec.x(),self.lines[l].axis.y_vec.y(),self.lines[l].axis.y_vec.z())
                    ang1 = self.lines[l].angle1
                    ang2 = self.lines[l].angle2
                    d_ang = self.lines[l].d_angle
                    for v in range(inserts-1):
                        d = inserts/(v+1)
                        vc = np.cos(ang1 + (d_ang)/d)
                        vs = np.sin(ang1 + (d_ang)/d)
                        if v == inserts-1:
                            vc = np.cos(ang2)
                            vs = np.sin(ang2)
                        if v != 0:
                            new_points.append([orig[0]+vs*yvec[0]*radi+vc*xvec[0]*radi,
                                               orig[1]+vs*yvec[1]*radi+vc*xvec[1]*radi,
                                               orig[2]+vs*yvec[2]*radi+vc*xvec[2]*radi])
                    # check if needs to be reversed
                    if np.linalg.norm(np.array(points[0].coordinates)-new_points[0]) > \
                       np.linalg.norm(np.array(points[0].coordinates)-new_points[-1]):
                        new_points.append(points[0].coordinates)
                        new_points = new_points[::-1]
                    else:
                        new_points = new_points[::-1]
                        new_points.append(points[0].coordinates)
                        new_points = new_points[::-1]
                    self.lines[l].points = []
                    for p in range(len(new_points)):
                        self.lines[l].points.append(Point3D(new_points[p][0],new_points[p][1],new_points[p][2]))
                    self.lines[l].points.append(points[-1])
                else:
                    new_points = [self.lines[l].points[x].coordinates for x in range(len(self.lines[l].points)-1)]
            else:
                new_points = [self.lines[l].points[x].coordinates for x in range(len(self.lines[l].points)-1)]
            # add the line points to the edge points
            for p in new_points:
                self.points.append(p)
        # convert to numpy array
        self.points = np.array(self.points)
        self.centroid_np = np.mean(self.points,axis=0)
        self.centroid = Point3D(self.centroid_np[0], self.centroid_np[1], self.centroid_np[2])
    def updateSeeds(self):
        self.seeds = []
        # first rearrange line directions to make sure
        # they all form a continous loop around the edge
        keys = list(self.lines.keys())
        if len(self.lines) != 1:
            for check in range(3):
                if np.linalg.norm(self.lines[keys[0]].seeds[0][0] - self.lines[keys[-1]].seeds[-1][0]) < 0.1 and \
                   np.linalg.norm(self.lines[keys[0]].seeds[0][1] - self.lines[keys[-1]].seeds[-1][1]) < 0.1 and \
                   np.linalg.norm(self.lines[keys[0]].seeds[0][2] - self.lines[keys[-1]].seeds[-1][2]) < 0.1:
                    break
                else:
                    if check == 0:
                        self.lines[keys[-1]].seeds = self.lines[keys[-1]].seeds[::-1]
                    elif check == 1:
                        self.lines[keys[0]].seeds = self.lines[keys[0]].seeds[::-1]
                    elif check == 2:
                        self.lines[keys[-1]].seeds = self.lines[keys[-1]].seeds[::-1]
            for l in range(len(self.lines)):
                if not np.linalg.norm(np.array(self.lines[keys[l-1]].seeds[-1]) - np.array(self.lines[keys[l]].seeds[0])) < 0.1:
                    self.lines[keys[l]].seeds = self.lines[keys[l]].seeds[::-1]

#            for l in range(len(self.lines)):
#                if not np.linalg.norm(self.lines[keys[l-1]].points[-1] - self.lines[keys[l]].points[0]) < 0.1:
#                    self.lines[keys[l]].points = self.lines[keys[l]].points[::-1]
        
        for l in self.lines:
            seeds = deepcopy(self.lines[l].seeds)
            # add the seeds to the edge seeds
            for s in seeds[:-1]:
                self.seeds.append(s)




class Face(object):
    def __init__(self,number,face_type):
        self.number = number
        self.edges  = {}
        self.points = []
        self.seeds  = []
        self.type   = face_type
        self.g_mesh = {}                # for geometry rendering
        self.mesh   = {'nodes':     {}, # for finite element
                       'elements':  {}}
        # Stable id: '{part_name}:F{number}' — see mesh_geometry.assign_stable_geometry_ids
        self.stable_id = None
        self.geometry_id = int(number)
        self.gmsh_surface_tag = None
        self.gmsh_physical_group = None
    def getFacePoints(self):
        for e in self.edges:
            for p in range(len(self.edges[e].points)):
                self.points.append(self.edges[e].points[p].tolist())
        self.points = np.array(self.points)
        self.centroid_np = np.mean(self.points,axis=0)
        self.centroid = Point3D(self.centroid_np[0],self.centroid_np[1], self.centroid_np[2])
    def surfaceNormal(self,geom):
        if self.type == 'plane':
            p1 = geom.cartesian_point[geom.axis2_placement_3D[geom.plane[geom.advanced_face[self.number][-2]]][0]]
            v1 = geom.direction[geom.axis2_placement_3D[geom.plane[geom.advanced_face[self.number][-2]]][1]]
            # check if reversed normal to plane
            if not geom.advanced_face[self.number][-1]:
                self.normal = [Point3D(p1[0], p1[1], p1[2]), Point3D(p1[0]-v1[0], p1[1]-v1[1], p1[2]-v1[2])]
                self.normal_v = self.normal[1] - self.normal[0]
            else:
                self.normal = [Point3D(p1[0], p1[1], p1[2]), Point3D(p1[0]+v1[0], p1[1]+v1[1], p1[2]+v1[2])]
                self.normal_v = self.normal[1] - self.normal[0]
            self.normal_v = self.normal_v.normalized()
        if self.type == 'cylindrical':
            p1 = geom.cartesian_point[geom.axis2_placement_3D[geom.cylindrical_surface[geom.advanced_face[self.number][-2]][0]][0]]
            v1 = geom.direction[geom.axis2_placement_3D[geom.cylindrical_surface[geom.advanced_face[self.number][-2]][0]][1]]
            self.radius = geom.cylindrical_surface[geom.advanced_face[self.number][-2]][1]
            # check if inwards or outwards
            self.normal = [Point3D(p1[0], p1[1], p1[2]), Point3D(p1[0]+v1[0], p1[1]+v1[1], p1[2]+v1[2])]
            self.normal_v = self.normal[1] - self.normal[0]
            self.normal_v = self.normal_v.normalized()
            self.inwards = True
            if not geom.advanced_face[self.number][-1]:
                self.inwards = False
        if self.type == 'toroidal':
            p1 = geom.cartesian_point[geom.axis2_placement_3D[geom.toroidal_surface[geom.advanced_face[self.number][-2]][0]][0]]
            v1 = geom.direction[geom.axis2_placement_3D[geom.toroidal_surface[geom.advanced_face[self.number][-2]][0]][1]]
            self.major_radius = geom.toroidal_surface[geom.advanced_face[self.number][-2]][1]
            self.minor_radius = geom.toroidal_surface[geom.advanced_face[self.number][-2]][2]
            # check if inwards or outwards
            self.normal = [Point3D(p1[0], p1[1], p1[2]), Point3D(p1[0]+v1[0], p1[1]+v1[1], p1[2]+v1[2])]
            self.normal_v = self.normal[1] - self.normal[0]
            self.normal_v = self.normal_v.normalized()
            self.inwards = True
            if not geom.advanced_face[self.number][-1]:
                self.inwards = False
        if self.type == 'conical':
            p1 = geom.cartesian_point[geom.axis2_placement_3D[geom.conical_surface[geom.advanced_face[self.number][-2]][0]][0]]
            v1 = geom.direction[geom.axis2_placement_3D[geom.conical_surface[geom.advanced_face[self.number][-2]][0]][1]]
            self.base_radius = geom.conical_surface[geom.advanced_face[self.number][-2]][1]
            self.semi_angle = geom.conical_surface[geom.advanced_face[self.number][-2]][2]
            # check if inwards or outwards
            self.normal = [Point3D(p1[0], p1[1], p1[2]), Point3D(p1[0]+v1[0], p1[1]+v1[1], p1[2]+v1[2])]
            self.normal_v = self.normal[1] - self.normal[0]
            self.normal_v = self.normal_v.normalized()
            self.inwards = True
            if not geom.advanced_face[self.number][-1]:
                self.inwards = False
        



class CoordSys3D(object):
    def __init__(self,origin,x_vec,y_vec):
        self.origin = Point3D(origin.x(),origin.y(),origin.z())
        self.x_vec = x_vec.normalized()
        self.y_vec = y_vec.normalized()
        self.z_vec = self.x_vec.__xor__(self.y_vec)
        self.z_vec = self.z_vec.normalized()
        self.y_vec = self.z_vec.__xor__(self.x_vec)
    def mapFrom(self,other,point):
        # Map point from coordinates in other csys to coordinates in this csys
        if isinstance(other,CoordSys3D) and isinstance(point,Point3D):
            MT = Matrix4x4.translation( other.origin.asVector3D() - self.origin.asVector3D() )
            MR_other = Matrix4x4()
            MR_other.m = [ other.x_vec.x(), other.y_vec.x(), other.z_vec.x(), 0.0, 
                           other.x_vec.y(), other.y_vec.y(), other.z_vec.y(), 0.0,
                           other.x_vec.z(), other.y_vec.z(), other.z_vec.z(), 0.0,
                                       0.0,             0.0,             0.0, 1.0 ]
            MR_self = Matrix4x4()
            MR_self.m = [ self.x_vec.x(), self.y_vec.x(), self.z_vec.x(), 0.0, 
                          self.x_vec.y(), self.y_vec.y(), self.z_vec.y(), 0.0,
                          self.x_vec.z(), self.y_vec.z(), self.z_vec.z(), 0.0,
                                     0.0,            0.0,            0.0, 1.0 ]
            MR = MR_other*MR_self
            newCoords = MR*MT*point
            return newCoords




    
    

class Matrix4x4(object):
    def __init__(self):
        self.setToIdentity()
    def __str__(self):
        return str(self.m[0:4]) + "\n" + str(self.m[4:8]) + "\n" + str(self.m[8:12]) + "\n" + str(self.m[12:16])
    def get(self):
        return self.m
    def returnCopy(self):
        M = Matrix4x4()
        M.m = list(self.m)  # copy the list
        return M
    def setToIdentity(self):
        self.m = [ 1.0, 0.0, 0.0, 0.0,
                   0.0, 1.0, 0.0, 0.0,
                   0.0, 0.0, 1.0, 0.0,
                   0.0, 0.0, 0.0, 1.0 ]

    @staticmethod
    def translation( vector3D ):
        M = Matrix4x4()
        M.m[ 0] = 1.0;   M.m[ 4] = 0.0;   M.m[ 8] = 0.0;   M.m[12] = vector3D.x();
        M.m[ 1] = 0.0;   M.m[ 5] = 1.0;   M.m[ 9] = 0.0;   M.m[13] = vector3D.y();
        M.m[ 2] = 0.0;   M.m[ 6] = 0.0;   M.m[10] = 1.0;   M.m[14] = vector3D.z();
        M.m[ 3] = 0.0;   M.m[ 7] = 0.0;   M.m[11] = 0.0;   M.m[15] = 1.0;
        return M

    @staticmethod
    def rotationAroundOrigin( angleInRadians, axisVector ):
        # Note: assumes axisVector is normalized
        c = math.cos( angleInRadians )
        s = math.sin( angleInRadians )
        one_minus_c = 1-c
        M = Matrix4x4()
        M.m[ 0] = c + one_minus_c * axisVector.x()*axisVector.x()
        M.m[ 5] = c + one_minus_c * axisVector.y()*axisVector.y()
        M.m[10] = c + one_minus_c * axisVector.z()*axisVector.z()
        M.m[ 1] = M.m[ 4] = one_minus_c * axisVector.x()*axisVector.y();
        M.m[ 2] = M.m[ 8] = one_minus_c * axisVector.x()*axisVector.z();
        M.m[ 6] = M.m[ 9] = one_minus_c * axisVector.y()*axisVector.z();
        xs = axisVector.x() * s
        ys = axisVector.y() * s
        zs = axisVector.z() * s
        M.m[ 1] += zs;  M.m[ 4] -= zs;
        M.m[ 2] -= ys;  M.m[ 8] += ys;
        M.m[ 6] += xs;  M.m[ 9] -= xs;

        M.m[12] = 0.0;
        M.m[13] = 0.0;
        M.m[14] = 0.0;
        M.m[ 3] = 0.0;   M.m[ 7] = 0.0;   M.m[11] = 0.0;   M.m[15] = 1.0;
        return M

    @staticmethod
    def rotation( angleInRadians, axisVector, originPoint ):
        v = originPoint.asVector3D()
        return Matrix4x4.translation(v) * Matrix4x4.rotationAroundOrigin(angleInRadians,axisVector) * Matrix4x4.translation(- v)

    @staticmethod
    def uniformScaleAroundOrigin(scaleFactor):
        M = Matrix4x4()
        M.m[ 0] = scaleFactor; M.m[ 4] = 0.0;         M.m[ 8] = 0.0;         M.m[12] = 0.0;
        M.m[ 1] = 0.0;         M.m[ 5] = scaleFactor; M.m[ 9] = 0.0;         M.m[13] = 0.0;
        M.m[ 2] = 0.0;         M.m[ 6] = 0.0;         M.m[10] = scaleFactor; M.m[14] = 0.0;
        M.m[ 3] = 0.0;         M.m[ 7] = 0.0;         M.m[11] = 0.0;         M.m[15] = 1.0;
        return M

    @staticmethod
    def uniformScale( scaleFactor, originPoint ):
        v = originPoint.asVector3D()
        return Matrix4x4.translation(v) * Matrix4x4.uniformScaleAroundOrigin(scaleFactor) * Matrix4x4.translation(- v)

    @staticmethod
    def lookAt( eyePoint, targetPoint, upVector, isInverted ):
        # step one: generate a rotation matrix

        z = (eyePoint-targetPoint).normalized()
        y = upVector
        x = y ^ z   # cross product
        y = z ^ x   # cross product

        # Cross product gives area of parallelogram, which is < 1 for
        # non-perpendicular unit-length vectors; so normalize x and y.
        x = x.normalized()
        y = y.normalized()

        M = Matrix4x4()

        if isInverted :
            # the rotation matrix
            M.m[ 0] = x.x();   M.m[ 4] = y.x();   M.m[ 8] = z.x();   M.m[12] = 0.0;
            M.m[ 1] = x.y();   M.m[ 5] = y.y();   M.m[ 9] = z.y();   M.m[13] = 0.0;
            M.m[ 2] = x.z();   M.m[ 6] = y.z();   M.m[10] = z.z();   M.m[14] = 0.0;
            M.m[ 3] = 0.0;     M.m[ 7] = 0.0;     M.m[11] = 0.0;     M.m[15] = 1.0;

            # step two: premultiply by a translation matrix
            return Matrix4x4.translation( eyePoint.asVector3D() ) * M
        else:
            # the rotation matrix
            M.m[ 0] = x.x();   M.m[ 4] = x.y();   M.m[ 8] = x.z();   M.m[12] = 0.0;
            M.m[ 1] = y.x();   M.m[ 5] = y.y();   M.m[ 9] = y.z();   M.m[13] = 0.0;
            M.m[ 2] = z.x();   M.m[ 6] = z.y();   M.m[10] = z.z();   M.m[14] = 0.0;
            M.m[ 3] = 0.0;     M.m[ 7] = 0.0;     M.m[11] = 0.0;     M.m[15] = 1.0;

            # step two: postmultiply by a translation matrix
            return M * Matrix4x4.translation( - eyePoint.asVector3D() )

    def __mul__(a,b):   # note: a is really self
        if isinstance(b,Matrix4x4):
            M = Matrix4x4()
            M.m[ 0] = a.m[ 0]*b.m[ 0] + a.m[ 4]*b.m[ 1] + a.m[ 8]*b.m[ 2] + a.m[12]*b.m[ 3];
            M.m[ 1] = a.m[ 1]*b.m[ 0] + a.m[ 5]*b.m[ 1] + a.m[ 9]*b.m[ 2] + a.m[13]*b.m[ 3];
            M.m[ 2] = a.m[ 2]*b.m[ 0] + a.m[ 6]*b.m[ 1] + a.m[10]*b.m[ 2] + a.m[14]*b.m[ 3];
            M.m[ 3] = a.m[ 3]*b.m[ 0] + a.m[ 7]*b.m[ 1] + a.m[11]*b.m[ 2] + a.m[15]*b.m[ 3];

            M.m[ 4] = a.m[ 0]*b.m[ 4] + a.m[ 4]*b.m[ 5] + a.m[ 8]*b.m[ 6] + a.m[12]*b.m[ 7];
            M.m[ 5] = a.m[ 1]*b.m[ 4] + a.m[ 5]*b.m[ 5] + a.m[ 9]*b.m[ 6] + a.m[13]*b.m[ 7];
            M.m[ 6] = a.m[ 2]*b.m[ 4] + a.m[ 6]*b.m[ 5] + a.m[10]*b.m[ 6] + a.m[14]*b.m[ 7];
            M.m[ 7] = a.m[ 3]*b.m[ 4] + a.m[ 7]*b.m[ 5] + a.m[11]*b.m[ 6] + a.m[15]*b.m[ 7];

            M.m[ 8] = a.m[ 0]*b.m[ 8] + a.m[ 4]*b.m[ 9] + a.m[ 8]*b.m[10] + a.m[12]*b.m[11];
            M.m[ 9] = a.m[ 1]*b.m[ 8] + a.m[ 5]*b.m[ 9] + a.m[ 9]*b.m[10] + a.m[13]*b.m[11];
            M.m[10] = a.m[ 2]*b.m[ 8] + a.m[ 6]*b.m[ 9] + a.m[10]*b.m[10] + a.m[14]*b.m[11];
            M.m[11] = a.m[ 3]*b.m[ 8] + a.m[ 7]*b.m[ 9] + a.m[11]*b.m[10] + a.m[15]*b.m[11];

            M.m[12] = a.m[ 0]*b.m[12] + a.m[ 4]*b.m[13] + a.m[ 8]*b.m[14] + a.m[12]*b.m[15];
            M.m[13] = a.m[ 1]*b.m[12] + a.m[ 5]*b.m[13] + a.m[ 9]*b.m[14] + a.m[13]*b.m[15];
            M.m[14] = a.m[ 2]*b.m[12] + a.m[ 6]*b.m[13] + a.m[10]*b.m[14] + a.m[14]*b.m[15];
            M.m[15] = a.m[ 3]*b.m[12] + a.m[ 7]*b.m[13] + a.m[11]*b.m[14] + a.m[15]*b.m[15];

            return M
        elif isinstance(b,Vector3D):
            # We treat the vector as if its (homogeneous) 4th component were zero.
            return Vector3D(
                a.m[ 0]*b.x() + a.m[ 4]*b.y() + a.m[ 8]*b.z(), # + a.m[12]*b.w(),
                a.m[ 1]*b.x() + a.m[ 5]*b.y() + a.m[ 9]*b.z(), # + a.m[13]*b.w(),
                a.m[ 2]*b.x() + a.m[ 6]*b.y() + a.m[10]*b.z()  # + a.m[14]*b.w(),
              # a.m[ 3]*b.x() + a.m[ 7]*b.y() + a.m[11]*b.z()    + a.m[15]*b.w()
                )
        elif isinstance(b,Point3D):
            # We treat the point as if its (homogeneous) 4th component were one.
            return Point3D(
                a.m[ 0]*b.x() + a.m[ 4]*b.y() + a.m[ 8]*b.z() + a.m[12],
                a.m[ 1]*b.x() + a.m[ 5]*b.y() + a.m[ 9]*b.z() + a.m[13],
                a.m[ 2]*b.x() + a.m[ 6]*b.y() + a.m[10]*b.z() + a.m[14]
                )







