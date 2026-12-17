#!/usr/bin/env python
# coding: utf-8

# Uses the Princeton Spline Library to preform multivariate tensor spline interpolation of a known magnetic field
# 
# As the PSPLINE library is encoded in FORTRAN, its operation is efficient but difficult to run through a Python interpretor.
# 
# These class instances make use of the CZSPLINE interface and the ctypes library to create an indirect interface with PSPLINE
# 
# These programs have been specially arranged for use by the GammaRayImager library; some general applicability does exist.
# 
# For the GRI, the best spline interpolation to use are PCHIPS:
#     Piecewise
#     Cubic
#     Hermite
#     Interpolating
#     Polynomial
#     Splines
#     
# PCHIPS use a series of cubic functions to approximate a scalar function, subject to the conditions that
#     The spline and its derivitives are continous
#     The first derivitive does not change sign between knots
#     
# In each interpolation instance, different options are avaliable depending on the structure of the interpolates
# 
# ToDO:
#     1D and 2D interp interfaces
# 
# AUTHOR:
# 
# Roger Dorris
# rzd0046@auburn.edu
# 
# CREATED:
# 1/09/2025

# In[ ]:


import numpy as np
import ctypes


# In[ ]:


# Spline Interpolation Class

class pyzspline_interp3():
    """
    A class interface for running interpolations of scalar fields in 3-dimensions using the czspline - ezspline interface
    """
    
    def __init__(self, **kwargs):
        """
        Example kwargs:
        
        ID (str): Class ID / Name
        pre_lib_path (str): Location of czspline_test.so 
        lib_path (str): Location of libpspline.so
        boundary_types (list, str): List of BC types, ordered to match axes
        boundary_values (list, tuple, float): List of BC value tuples
        is_hermite (bool): Setting to determine if the spline is hermite
        known_axes (list, ndarray): List of the axis arrays on which the field is known. Three arrays should be present,
            of shape N, M, L
        known_field (ndarray): Array of shape N x M x L, with ordering consistent with a nested for loop over the axes
            See czspline_py_test for explanation
        
        Both known_axes and known_field must be flattened and made contiguous in memory to be correctly translated into
        C++ pointers
        
        """
        
        #---- Default Parameters ----#
        self.ID = None
        self.pre_lib_path = "./czspline_test.so"
        self.lib_path = "./libpspline.so"
        self.boundary_values = None
        self.is_hermite = False
        
        # Initiate Parameters
        for key, value in kwargs.items():
            if key == 'known_field':
                self.known_field = value.ravel()
            setattr(self, key, value)
            
        if self.ID != None:
            print(self.ID)
        
        # Load the shared library
        #self.pre_lib = ctypes.CDLL(self.pre_lib_path) # For some reason, this needs to be imported first to avoid a netCDF error when loading libpspline. Not sure why.
        self.lib = ctypes.CDLL(self.lib_path, mode=ctypes.RTLD_GLOBAL)

        # Define necessary ctypes types
        self.c_int_p = ctypes.POINTER(ctypes.c_int)
        self.c_double_p = ctypes.POINTER(ctypes.c_double)
        
        # Error Code
        self.ier = ctypes.c_int(0)
        
        # Prepare Boundary Conditions
        self.parse_boundary_conditions()
        
        # Declare the Axes
        self.parse_axes()
        
        # Initiate the Spline
        self.init_spline()
        
        print('Spline is Ready -- Please call clear_splines before closing class instance')
        
    def parse_boundary_conditions(self):
        """
        Parses boundary condition arguements within kwargs.
        
        boundary_types must be paired with boundary_values, if given
        
        Options are:
            not-a-knot : Forces the third derivative to be continuous at the boundaries smoothing interpolation at the edges
            periodic : Equates the spline and its derivitives at the boundaries
            fixed : Manually fixes the slope and second derivitive at the bounds to values given in boundary_values.
        """
        
        for i, boundary_type in enumerate(self.boundary_types):
            print(boundary_type + ' choosen')
            if boundary_type == 'not-a-knot':
                bcs = (ctypes.c_int * 2)(0, 0)
                bcval = (ctypes.c_double * 2)()
            elif boundary_type == 'periodic':
                bcs = (ctypes.c_int * 2)(-1, -1)
                bcval = (ctypes.c_double * 2)()
            elif boundary_type == 'fixed':
                bcs = (ctypes.c_int * 2)(1, 2)
                bcval = (ctypes.c_double * 2)(self.boundary_values[i][0], self.boundary_values[i][1])
            else:
                raise ValueError('!!!! Unknown Boundary Condition !!!!')

            setattr(self, f'bcs{i+1}', bcs)
            setattr(self, f'bcval{i+1}', bcval)

        print('Boundary Conditions Set')
        return
    
    def parse_axes(self):
        """
        Parses the supplied axes and returns the nessecary ctypes representations
        """
        for i, x in enumerate(self.known_axes):
            x = x.copy() #Ensures contiguous in memory
            nx = ctypes.byref(ctypes.c_int(len(x)))
            x_c = x.ctypes.data_as(self.c_double_p)
            setattr(self, f'n{i+1}', nx)
            setattr(self, f'x{i+1}_c', x_c)
        
        return
            
    def init_spline(self):
        """
        Initiates the spline, sets axes, and setups the interpolation.
        
        Assumes the 3D case, with hermite polynomials
        
        """
        
        self.lib.czspline_init3(self.n1, self.n2, self.n3, self.bcs1, self.bcs2, self.bcs3, ctypes.byref(self.ier))
        if self.ier.value != 0:
            raise Exception(f"Error initializing spline: error code {self.ier.value}")
        
        self.lib.czspline_set_axes3(self.n1, self.n2, self.n3, self.x1_c, self.x2_c, self.x3_c, self.bcval1, self.bcval2,
                                   self.bcval3, ctypes.byref(self.ier))
        
        if self.is_hermite:
            isHermite = ctypes.c_int(0)
            self.lib.czspline_set_ishermite3(ctypes.byref(isHermite), ctypes.byref(self.ier))
            if self.ier.value != 0:
                raise Exception(F"Error using hermite: error code {self.ier.value}")
        
        if self.ier.value != 0:
            raise Exception(f"Error setting axes: error code {self.ier.value}")
        
        self.lib.czspline_setup3(self.n1, self.n2, self.n3, self.known_field.ctypes.data_as(self.c_double_p), ctypes.byref(self.ier))
        if self.ier.value != 0:
            raise Exception(f"Error in setup: error code {self.ier.value}")
        
        return
    
    def run_interp(self, y1, y2, y3, method='cloud'):
        """
        Runs the desired spline interpolation method on the given axes / points
        
        Interpolation methods are
        
            point: Run interpolation at a single point, returning a single value
            cloud: Run interpolation at on an unstructured set of points. Returns values array
            array: Creates and runs interpolation over a meshgrid from arrays. Returns values as a flattened array.
        
        Args:
            method (str): Interpolation method. Choose from point, array, or cloud. Default is 'cloud'
        """
        def run_point_interp(y1, y2, y3):
            """
            Runs the point interpolation at coordinate y1, y2, y3
            
            Args:
                yN (float): The coordinates of the interpolation point
            
            Returns:
                g (ndarray): The scalar value of the interpolation
            """
            # Declare target axes
            y1_c = ctypes.byref(ctypes.c_double(y1))
            y2_c = ctypes.byref(ctypes.c_double(y2))
            y3_c = ctypes.byref(ctypes.c_double(y3))
            g = np.zeros(1, dtype=np.float64)
            
            # Run Interp
            self.lib.czspline_interp3(y1_c, y2_c, y3_c, ctypes.byref(ctypes.c_double(g[0])), ctypes.byref(self.ier))
            
            if self.ier.value != 0:
                raise Exception(f"Error in point interp: error code {self.ier.value}")
            
            return g
        
        def run_cloud_interp(y1, y2, y3):
            """
            Runs the cloud interpolation routine for an unstructured set of points.
            
            The point coordinates are defined as 
                Y[i] = y1[i], y2[i], y3[i]
                
            Raises:
                ValueError if y1, y2, y3 are not the same length
            
            Args:
                yN (ndarray): The coordinates of the interpolation points
            
            Returns:
                g (ndarray): The scalar values of the interpolation, in order of the points
            """
            
            if not len(y1) == len(y2) == len(y3):
                raise ValueError('!!!! Arrays are of Incommensurate  Length !!!!')
            
            # Declare target axes
            m = len(y1)
            m_c = ctypes.byref(ctypes.c_int(m))
            y1_c = y1.ctypes.data_as(self.c_double_p)
            y2_c = y2.ctypes.data_as(self.c_double_p)
            y3_c = y3.ctypes.data_as(self.c_double_p)
            
            g = np.zeros(m, dtype=np.float64)
            
            # Run Interp
            self.lib.czspline_interp3_cloud(m_c, y1_c, y2_c, y3_c, g.ctypes.data_as(self.c_double_p), ctypes.byref(self.ier))
            
            if self.ier.value != 0:
                raise Exception(f"Error in cloud interp: error code {self.ier.value}")
            
            return g
        
        def run_array_interp(y1, y2, y3):
            """
            Runs the array interpolation routine for a structured set of points.
            
            The interpolation results are flattened, and returned in an order consistent with preforming a nested for loop:
            
                for i in range(len(m1)):
                    for j in range(len(m2)):
                        for k in range(len(m3)):
                            g[ (m2 * m3) * i + (m3 * j) + k ] = G( y1[i], y2[j], y3[k] )
            
            Conversion to a meshgrid structure can be preformed by:
            
                Y3, Y2, Y1 = np.meshgrid(y3, y2, y1, indexing='ij')
                         G = g.reshape(m3, m2, m1)
            Args:
                yN (ndarray): The axes for interpolation
                g (ndarray): The flattened interpolation results
            
            """
            
            # Declare target axes
            m1, m2, m3 = len(y1), len(y2), len(y3)
            m1_c = ctypes.byref(ctypes.c_int(m1))
            m2_c = ctypes.byref(ctypes.c_int(m2))
            m3_c = ctypes.byref(ctypes.c_int(m3))
            y1_c = y1.ctypes.data_as(self.c_double_p)
            y2_c = y2.ctypes.data_as(self.c_double_p)
            y3_c = y3.ctypes.data_as(self.c_double_p)
            g = np.zeros(m3 * m2 * m1, dtype=np.float64)
            
            # Run Interp
            self.lib.czspline_interp3_array(m1_c, m2_c, m3_c, y1_c, y2_c, y3_c,
                                            g.ctypes.data_as(self.c_double_p), ctypes.byref(self.ier))
            
            if self.ier.value != 0:
                raise Exception(f"Error in array interp: error code {self.ier.value}")
            
            return g            
            
        if method == 'point':
            return run_point_interp(y1, y2, y3)
        if method == 'cloud':
            return run_cloud_interp(y1, y2, y3)
        if method == 'array':
            return run_array_interp(y1, y2, y3)
        else:
            raise ValueError('!!!! Unknown Method Selected: Please choose from point, cloud, or array !!!!')
        
        return
    
    def clear_splines(self):
        self.lib.czspline_free3(ctypes.byref(self.ier))
        if self.ier.value != 0:
            raise Exception(f"Error clearing splines: error code {self.ier.value}")
        print('Splines cleared -- Thank you!')
        return

