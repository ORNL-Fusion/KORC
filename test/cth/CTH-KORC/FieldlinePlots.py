#!/usr/bin/env python
# coding: utf-8

# FIELDLINES Interpreter
#     
# This contains the routines for loading a pre-computed, numerically defined magnetic field
# 
# All magnetic fields should have mgrid-style formatting
# 
# AUTHOR:
# 
# Roger Dorris
# rzd0046@auburn.edu
# 
# CREATED:
# 01/09/2025

# In[ ]:


import h5py
import numpy as np
import sys
import os
import matplotlib.pyplot as plt

# Get the absolute path of the package root
package_path = os.path.abspath(os.path.join(os.getcwd(), ".."))

# Add it to sys.path
if package_path not in sys.path:
    sys.path.insert(0, package_path)
    
from pyzspline import pyzspline_interp3


# In[ ]:


# Convert Field Grid
def norm_B_grid(B_X, R, B_PHI, denorm=True):
    """
    Normalizes the B_R, B_Z fields using the radial coordinate and toroidal field
    
        B_X_norm = R * B_X / B_PHI
        
    Also provides the option for undoing normalization
    """
    
    if denorm:
        return (B_X * B_PHI) / R
    elif not denorm:
        return (R * B_X) / B_PHI
    else:
        return
    return

# Convert into CTH Field Periods
def field_period_convert(PHI, n=None, num_periods=5, reduce=True):
    """
    Reduces the PHI toroidal coordinate to the field period coordinate, under the model
        
        phi_period = PHI - (2pi / num_periods) * n
    
    where n is 
        PHI // (2pi / num_periods)
    
    If reduce is set to False, the conversion is undone if n is provided
    
    Args:
        PHI (ndarray): The PHI toroidal coordinate
        n (None, ndarray): The field period number, optional
        num_periods (float): Number of field periods
        reduce (bool): Reduce to / expand from a field period
    
    Returns:
        PHI (ndarray): The adjusted PHI toroidal coordinate
        n (none, ndarray): The field period number, if reduce
    """
    
    period_arc = 2*np.pi / num_periods
    
    if reduce:
        n = PHI // period_arc
        return PHI - n*period_arc, n
    if not reduce:
        return PHI + n*period_arc, n
    return

# Load from File
def load_field(filepath, denorm=True):
    """
    Loads an mgrid-style magnetic field from a FIELDLINES output, and applies the 
    nessicary formatting corrections.
    
    Args:
        filepath (str): The file to load and its extension. Must be an h5 format
        denorm (bool, True): Undo FIELDLINES normalization routine
        
    Returns:
        field_dict:
            B_R, B_PHI, B_Z (ndarray): The resulting magnetic field grids
            known_axes (list, ndarray): An ordered list of the magnetic field axes
        
    """
    if not filepath.endswith('.h5'):
        raise ValueError('!!!! File must be HDF5 Format ---- Other formats not yet implimented')
    
    field_dict = {}
    with h5py.File(filepath, 'r') as f:
        for key in f.keys():
            field_dict[key]=f[key][:]
        
        #Load Axes
        raxis = f['raxis'][:]
        phiaxis = f['phiaxis'][:]
        zaxis = f['zaxis'][:]
        
        Z, PHI, R = np.meshgrid(zaxis, phiaxis, raxis, indexing='ij')
        
        # Load and Format Fields
        B_PHI = f['B_PHI'][:]
        B_R = norm_B_grid(B_X=f['B_R'][:], R=R, B_PHI=B_PHI, denorm=denorm)
        B_Z = norm_B_grid(B_X=f['B_Z'][:], R=R, B_PHI=B_PHI, denorm=denorm)
        
        # Update Field Dict
        field_dict['B_R'] = B_R
        field_dict['B_PHI'] = B_PHI
        field_dict['B_Z'] = B_Z
        field_dict['known_axes'] = [raxis, phiaxis, zaxis]
        
    return field_dict


# In[ ]:


# Interpolate Field Component
filepath = './fieldlines_22021641_1.62_0.vmec.h5'
field_dict = load_field(filepath=filepath, denorm=True)
pspline_params = {
    'boundary_types': ['not-a-knot', 'periodic', 'not-a-knot'],
    'is_hermite': True,
    'known_axes': field_dict['known_axes'],
    'known_field': field_dict['B_R']
}

# Points for interpolation
R_interp = field_dict['R_lines'][0]
PHI_interp = field_dict['PHI_lines'][0]
PHI_interp, _ = field_period_convert(PHI=PHI_interp, num_periods=5, reduce=True)
Z_interp = field_dict['Z_lines'][0]

interpolator = pyzspline_interp3(**pspline_params)
interp_val = interpolator.run_interp(y1=R_interp, y2=PHI_interp, y3=Z_interp, method='cloud')
interpolator.clear_splines()


# In[ ]:


# Plot Poincare Section
filepath = './fieldlines_22021641_1.62_0.vmec.h5'
field_dict = load_field(filepath=filepath, denorm=True)

# Slice fieldline trajectory arrays 
m = 5
d = int(m * field_dict['npoinc'])
phi = 180.0
d0 = int(np.floor(d * phi / 360))
R = [i for ii in field_dict['R_lines'][d0::d] for i in ii]
Z = [i for ii in field_dict['Z_lines'][d0::d] for i in ii]
B_mod = [i for ii in field_dict['B_lines'][d0::d] for i in ii]

# Plot Poincare Section
fig = plt.figure(1, figsize=[7, 6])
cs = plt.Circle((.75, 0), 0.29, fill=False) #Creates CTH Cross-Section
plt.axes().add_artist(cs) #Adds cross section to plot
plt.scatter(R, Z, s=2.0, c=B_mod, cmap='viridis')
plt.grid(True)
plt.xlim((0.45,1.05))
plt.ylim((-0.3, 0.3))
plt.clim(0.45, 0.85)
plt.colorbar(label='|B|')
plt.title('Poincare Section')
plt.xlabel('R')
plt.ylabel('Z')


# In[ ]:


# Plot Field Components
raxis = field_dict['raxis']
phiaxis = field_dict['phiaxis']
zaxis = field_dict['zaxis']
Z, PHI, R = np.meshgrid(zaxis, phiaxis, raxis, indexing='ij')
B_R = field_dict['B_R']
B_Z = field_dict['B_Z']
B_PHI = field_dict['B_PHI']

# Compute |B|
B_mod = np.sqrt(B_R**2 + B_Z**2 + B_PHI**2)

# Select phi slice
phi = np.deg2rad(180)
phi_fp, _ = field_period_convert(PHI=phi, num_periods=5, reduce=True)
phi_idx = np.abs(phiaxis - phi_fp).argmin()

# Extract slices (Nz, Nr)
B_mod_slice = B_mod[:, phi_idx, :]
B_R_slice = B_R[:, phi_idx, :]
B_PHI_slice = B_PHI[:, phi_idx, :]
B_Z_slice = B_Z[:, phi_idx, :]
R_slice = R[:, phi_idx, :]
Z_slice = Z[:, phi_idx, :]

# Mask values outside Vacuum Vessel
R_major = 0.75
a_minor = 0.10

a_slice = (Z_slice**2 + (R_slice - R_major)**2)**0.5 

mask = a_slice > a_minor
B_mod_slice = np.where(mask, np.nan, B_mod_slice)


# Plot Result
fig, ax = plt.subplots(figsize=[7, 6])

cf = ax.contourf(
    raxis,
    zaxis,
    B_mod_slice,
    levels=100
)

ax.set_xlabel('R')
ax.set_ylabel('Z')
ax.set_title('Magnetic Field Contours')
fig.colorbar(cf, ax=ax, label='|B|')
plt.show()


# In[ ]:


#Fieldline 3D Visualizer with Trim

#Plots fieldline, but also trims off the part of the fieldline outside the vacuum vessel (where fieldlines stops following)

def trim_fieldline(R, a, R_line, Z_line, PHI_line):
    """Trims fieldlines that escape the vacuum vessel from data"""
    
    r_line = R_line - R
    A = (r_line**2 + Z_line**2)**0.5
    mask = A <= a
    
    return R_line[mask], Z_line[mask], PHI_line[mask]

def cylind_to_cart(R, PHI, Z, vector=None):
    """Converts from cylindrical coordinates (R, Z, PHI) to cartesian coordinates.
    Will also convert a cylindrical vector into cartesian, if supplied."""
    X = R * np.cos(PHI)
    Y = R * np.sin(PHI)
    
    points = np.column_stack((X, Y, Z))
    
    if vector is None:
        return points
    
    U = vector[:, 0] * np.cos(PHI) - R * np.sin(PHI) * vector[:, 2]
    V = vector[:, 0] * np.sin(PHI) + R * np.cos(PHI) * vector[:, 2]
    W = vector[:, 1]
    
    cart_vector = np.column_stack((U, V, W))
    
    return points, cart_vector
        

plt.figure(figsize=(10,10))
ax = plt.axes(projection ='3d')
ax.set_xlim3d(-1.00, 1.00)
ax.set_ylim3d(-1.00, 1.00)
ax.set_zlim3d(-0.25,0.25)
ax.set_aspect('equal')
selected_fieldlines = range(0, 25, 5)
steps = -1
for i in selected_fieldlines:
    Z_line = field_dict['Z_lines'][:steps, i]
    R_line = field_dict['R_lines'][:steps, i]
    PHI_line = field_dict['PHI_lines'][:steps, i]
    
    R_line, Z_line, PHI_line = trim_fieldline(R = 0.75, a = 0.30, R_line=R_line, Z_line=Z_line, PHI_line=PHI_line)
    
    points = cylind_to_cart(R=R_line, Z=Z_line, PHI=PHI_line)
    ax.plot3D(points[:, 0], points[:, 1], points[:, 2], label=f'Fieldline {i}')
plt.legend()

ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
#ax.view_init(90, 0)


# In[ ]:


# Plot Fieldline Trajectory in PHI, THETA

plt.figure()

selected_fieldlines = range(0, 25, 5)
steps = -1

for i in selected_fieldlines:
    Z_line = field_dict['Z_lines'][:steps, i]
    R_line = field_dict['R_lines'][:steps, i]
    PHI_line = field_dict['PHI_lines'][:steps, i]
    
    R_line, Z_line, PHI_line = trim_fieldline(R = 0.75, a = 0.30, R_line=R_line, Z_line=Z_line, PHI_line=PHI_line)
    
    R = R_line - 0.75
    THETA_line = np.arctan2(Z_line, R)
    THETA_copy = THETA_line.copy()
    THETA_line += 2*np.pi * (THETA_copy <0)
    plt.plot(PHI_line, THETA_line, label=f'Fieldline {i}')
plt.legend()
plt.xlim(0, 20*np.pi)


#%%

create_input=1

if create_input==1:
    
    NR=np.shape(raxis)[0]
    NZ=np.shape(zaxis)[0]
    NPHI=np.shape(phiaxis)[0]
    
    FLAG2D=np.ones(np.shape(mask))
    FLAG2D[mask]=0
    FLAG3D=np.ones(np.shape(PHI))
    for j in range(0,NPHI):
        FLAG3D[:,j,:]=FLAG2D
        
    filename='CTH_22021641_1.62_0.vmec.h5'

    with h5py.File(filename, "w") as f:
        dset=f.create_dataset('NR',(1,),dtype='i')
        dset[0]=NR
        dset=f.create_dataset('NZ',(1,),dtype='i')
        dset[0]=NZ
        dset=f.create_dataset('NPHI',(1,),dtype='i')
        dset[0]=NPHI
        dset=f.create_dataset('R',(NR,),dtype='f')
        dset[:]=raxis
        dset=f.create_dataset('Z',(NZ,),dtype='f')
        dset[:]=zaxis
        dset=f.create_dataset('PHI',(NPHI,),dtype='f')
        dset[:]=phiaxis
        dset=f.create_dataset('FLAG',(NZ,NPHI,NR),dtype='i')
        dset[:,:]=np.transpose(FLAG3D[:,:,:])
        dset=f.create_dataset('BR',(NZ,NPHI,NR),dtype='f')
        dset[:,:]=B_R
        dset=f.create_dataset('BZ',(NZ,NPHI,NR),dtype='f')
        dset[:,:]=B_Z
        dset=f.create_dataset('BPHI',(NZ,NPHI,NR),dtype='f')
        dset[:,:]=B_PHI
        dset=f.create_dataset('Bo',(1,),dtype='f')
        dset[0]=B_PHI[64,0,64]
        dset=f.create_dataset('Ro',(1,),dtype='f')
        dset[0]=R_major
        dset=f.create_dataset('Zo',(1,),dtype='f')
        dset[0]=0 
        dset=f.create_dataset('Eo',(1,),dtype='f')
        dset[0]=0


