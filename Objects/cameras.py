#
#	cameras.py
#  -----------
#
#	This is the cameras module. It defines the camera object
#	used for manipulating the view of the model. It was not
#	written by me. I don't remember where I found it many
#	many years ago.
#


from OpenGL.GL import *
from geometries import *
import math





class Camera:
    def __init__(self):
        self.FIELD_OF_VIEW_IN_DEGREES = 30.0
        self.ORBITING_SPEED_IN_DEGREES_PER_RADIUS_OF_VIEWPORT = 300.0

        # These are in world-space units.
        self.nearPlane = 1.0
        self.farPlane = 10000.0

        # During dollying (i.e. when the camera is translating into
        # the scene), if the camera gets too close to the target
        # point, we push the target point away.
        # The threshold distance at which such "pushing" of the
        # target point begins is this fraction of nearPlane.
        # To prevent the target point from ever being clipped,
        # this fraction should be chosen to be greater than 1.0.
        self.PUSH_THRESHOLD = 1.3

        # We give these some initial values just as a safeguard
        # against division by zero when computing their ratio.
        self.viewportWidthInPixels = 10
        self.viewportHeightInPixels = 10
        self.viewportRadiusInPixels = 5

        self.sceneRadius = 10

        # point of view, or center of camera; the ego-center; the eye-point
        self.position = Point3D()

        # point of interest; what the camera is looking at; the exo-center
        self.target = Point3D()

        # This is the up vector for the (local) camera space
        self.up = Vector3D()

        # This is the up vector for the (global) world space;
        # it is perpendicular to the horizontal (x,z)-plane
        self.ground = Vector3D(0,1,0)

        self.reset()

    def reset(self):
        tangent = math.tan( self.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        distanceFromTarget = self.sceneRadius / tangent
        self.position = Point3D(0,0,distanceFromTarget)
        self.target = Point3D(0,0,0)
        self.up = self.ground.returnCopy()

    def setViewportDimensions( self, widthInPixels, heightInPixels ):
        self.viewportWidthInPixels = widthInPixels
        self.viewportHeightInPixels = heightInPixels
        self.viewportRadiusInPixels = 0.5*widthInPixels if (widthInPixels < heightInPixels) else 0.5*heightInPixels

    def getViewportWidth(self):
        return self.viewportWidthInPixels
    def getViewportHeight(self):
        return self.viewportHeightInPixels
    def setSceneRadius(self,radius):
        self.sceneRadius = radius

    def transform(self):
        tangent = math.tan( self.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        viewportRadius = self.nearPlane * tangent
        if self.viewportWidthInPixels < self.viewportHeightInPixels:
            viewportWidth = 2.0*viewportRadius
            viewportHeight = viewportWidth * self.viewportHeightInPixels / float(self.viewportWidthInPixels)
        else:
            viewportHeight = 2.0*viewportRadius
            viewportWidth = viewportHeight * self.viewportWidthInPixels / float(self.viewportHeightInPixels)
        glFrustum(
            - 0.5 * viewportWidth,  0.5 * viewportWidth,    # left, right
            - 0.5 * viewportHeight, 0.5 * viewportHeight,   # bottom, top
            self.nearPlane, self.farPlane
            )

        M = Matrix4x4.lookAt(self.position, self.target, self.up, False)
        glMultMatrixf(M.get())

    def _trackball_vector(self, sx, sy):
        '''
        Map a screen point (Qt coords, origin top-left) to a unit direction in world
        space for virtual trackball / arcball rotation around ``target``.
        '''
        w = max(float(self.viewportWidthInPixels), 1.0)
        h = max(float(self.viewportHeightInPixels), 1.0)
        x = (2.0 * sx - w) / w
        y = -(2.0 * sy - h) / h
        d = math.hypot(x, y)
        if d > 1.0:
            x /= d
            y /= d
            z = 0.0
        else:
            z = math.sqrt(max(0.0, 1.0 - d * d))
        fwd = (self.target - self.position).normalized()
        right = (fwd ^ self.up).normalized()
        up_orth = (right ^ fwd).normalized()
        v = right * x + up_orth * y - fwd * z
        return v.normalized()

    def orbit_trackball(self, old_x_pixels, old_y_pixels, new_x_pixels, new_y_pixels):
        '''
        Orbit the camera around ``target`` using a screen-space trackball (arcball).
        Each small drag rotates from the previous ball position to the new one so the
        motion follows the pointer relative to the view center, similar to FreeCAD.
        '''
        v0 = self._trackball_vector(old_x_pixels, old_y_pixels)
        v1 = self._trackball_vector(new_x_pixels, new_y_pixels)
        axis = v0 ^ v1
        sin_th = axis.length()
        if sin_th < 1e-12:
            return
        axis = axis * (1.0 / sin_th)
        cos_th = max(-1.0, min(1.0, v0 * v1))
        # Sign matches “grab the model” / FreeCAD-style drag (invert if rotation felt mirrored).
        angle = -math.atan2(sin_th, cos_th)
        R = Matrix4x4.rotation(angle, axis, self.target)
        self.position = R * self.position
        self.up = R * self.up

    def orbit(self, old_x_pixels, old_y_pixels, new_x_pixels, new_y_pixels):
        '''
    Causes the camera to orbit around the target (trackball / arcball).
        '''
        self.orbit_trackball(old_x_pixels, old_y_pixels, new_x_pixels, new_y_pixels)

    def translateSceneRightAndUp( self, delta_x_pixels, delta_y_pixels ):
        '''
    This causes the scene to appear to translate right and up
    (i.e., what really happens is the camera is translated left and down).
    This is also called "panning" in some software packages.
    Passing in negative delta values causes the opposite motion.
    '''    
        direction = self.target - self.position
        distanceFromTarget = direction.length()
        if distanceFromTarget == 0.:
        	distanceFromTarget = 1.
        direction = direction.normalized()

        translationSpeedInUnitsPerRadius = distanceFromTarget * math.tan( self.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        pixelsPerUnit = self.viewportRadiusInPixels / translationSpeedInUnitsPerRadius

        right = direction ^ self.up

        translation = right*(- delta_x_pixels / pixelsPerUnit) + self.up*(- delta_y_pixels / pixelsPerUnit)

        self.position = self.position + translation
        self.target = self.target + translation

    def dollyCameraForward( self, delta_pixels, pushTarget ):
        '''
    This causes the camera to translate forward into the scene.
    This is also called "dollying" or "tracking" in some software packages.
    Passing in a negative delta causes the opposite motion.
    If ``pushTarget'' is True, the point of interest translates forward (or backward)
    *with* the camera, i.e. it's "pushed" along with the camera; otherwise it remains stationary.
    '''    
        direction = self.target - self.position
        distanceFromTarget = direction.length()
        if distanceFromTarget == 0.:
        	distanceFromTarget = 1.
        direction = direction.normalized()

        translationSpeedInUnitsPerRadius = distanceFromTarget * math.tan( self.FIELD_OF_VIEW_IN_DEGREES/2.0 / 180.0 * math.pi )
        pixelsPerUnit = self.viewportRadiusInPixels / translationSpeedInUnitsPerRadius

        dollyDistance = delta_pixels / pixelsPerUnit

        if not pushTarget:
            distanceFromTarget -= dollyDistance
            if distanceFromTarget < self.PUSH_THRESHOLD * self.nearPlane:
                distanceFromTarget = self.PUSH_THRESHOLD * self.nearPlane

        self.position += direction * dollyDistance
        self.target = self.position + direction * distanceFromTarget






