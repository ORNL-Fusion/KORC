#!/usr/bin/env python
# coding: utf-8

# In[ ]:


# Class Structure which inteprets the output files from KORC
# Derived from Matlab code originally written by Matt Beidler, ORNL

# AUTHOR

# Roger Dorris
# Auburn University
# rzd0046@auburn.edu
# Last updated: 02/28/2023 by R Dorris


# In[1]:


import matplotlib.pyplot as plt
import h5py
import numpy as np
import os

# In[2]:

class KORC: #Needs updating to be able to remove from output all snapshots that dont appear in all processor results
    """This class interprets the results in the KORC output folder, and returns the simulation variables and result data"""
    def __init__(self,path,visible,tsF):
        """Initiliazes the class using the path to the KORC output folder
        To Do:
        Modify to check if the path to the KORC folder is actually a path to a results file. If folder, then make results file.
        Otherwise load results file."""
        self.path=path #Path to KORC output folder
        self.visible=visible
        self.tsF=[0,tsF]
        self.params=self.loadSimulationParameters() #Parameters dictionary
        num_snapshots,data,time=self.loadData()
        self.num_snapshots=num_snapshots
        self.data=data #Data dictionary
        self.time=time
        
    def loadSimulationParameters(self):
        """Loads KORC simulation parameters in as a callable dictionary, including (if avaliable):
            -simulation parameters
            -avalanche parameters
            -simple equilibrium pdf
            -experimental distribution parameters
            -synthetic camera"""
        file_names=['simulation_parameters.h5','avalanche_parameters.h5','simple_equilibrium.h5',
                    'experimental_distribution_parameters.h5','synthetic_camera.h5'] #List of acceptable file names
        file_paths=[self.path+file_name for file_name in file_names if os.path.isfile(self.path+file_name)==True] #List of acceptable & avaliable files
        params={}
        for file_path in file_paths:
            with h5py.File(file_path, 'r') as f:
                groups=list(f.keys())
                for ii in groups:
                    subgroups=list(f[ii])
                    subparams={}
                    for jj in subgroups:
                        name=f[ii].name[1:]
                        subname=f[ii][jj].name
                        subparams[jj]=f[ii][jj][:]
                    params[ii]=subparams
        return params
    
    def loadData(self):
        """Loads KORC data in as a callable dictionary.
        Data output is in form (where applicable)
        [plasma species][measurement name][list of snapshot results][measurement components][per particle measurement]"""
        
        data={}
        cadence=self.params['simulation']['output_cadence'][0]
        num_snapshots=self.params['simulation']['num_snapshots'][0]+1
        snapshots=[]
        for impi in range(self.params['simulation']['nmpi'][0]):
            print('Checking Snapshots in file: '+str(impi+1)+' out of '+str(self.params['simulation']['nmpi'][0]))
            file_path=self.path+'file_'+str(impi)+'.h5'
            try:
                with h5py.File(file_path, 'r') as f:
                    if len(snapshots)==0:
                        snapshots=[int(i) for i in list(f.keys())]
                        snapshots.sort()
                        snapshots=[str(i) for i in snapshots]
                    else:
                        snaps=[i for i in list(f.keys())]
                        snapshots=[snap for snap in snapshots if snap in snaps]
            except Exception as e:
                print('Exception loading file_'+str(impi)+': '+str(e))
        time=[[] for i in range(num_snapshots+1)]
        for impi in range(self.params['simulation']['nmpi'][0]): #Iterates over processors
            print('Loading file: '+str(impi+1)+' out of '+str(self.params['simulation']['nmpi'][0]))
            file_path=self.path+'file_'+str(impi)+'.h5'
            try:
                with h5py.File(file_path, 'r') as f:
                    for snap in snapshots: #Iterates over each snapshot in processor results
                        for species in range(self.params['simulation']['num_species'][0]): #Iterates over the number of plasma species
                            spp='spp_'+str(species+1)
                            groups=list(f[snap][spp].keys())
                            for group in groups: #Iterates over the output data
                                subdata=f[snap][spp][group][()]
                                if spp not in list(data.keys()): #If species not already in data, adds nested species dict
                                    newdict={spp:{}}
                                    data.update(newdict)
                                if group not in list(data[spp]): #If measurement not already in data, adds group and data
                                    data[spp][group]=[[] for ii in range(num_snapshots+1)]
                                    data[spp][group].pop(int(int(snap)/cadence))
                                    data[spp][group].insert(int(int(snap)/cadence),subdata)
                                else:
                                    try:
                                        olddata=data[spp][group][int(int(snap)/cadence)]
                                        if len(olddata)!=0:
                                            newdata=[np.append(olddata[i],subdata[i]) for i in range(len(olddata))]
                                        else:
                                            newdata=subdata
                                        data[spp][group].pop(int(int(snap)/cadence))
                                        data[spp][group].insert(int(int(snap)/cadence),newdata)
                                    except:
                                        data[spp][group].pop(int(int(snap)/cadence))
                                        data[spp][group].insert(int(int(snap)/cadence),subdata)   
                        time.pop(int(int(snap)/cadence))
                        time.insert(int(int(snap)/cadence),f[snap]['time'][()][0])
            except Exception as e:
                print(e,impi,snap,spp,group)
                #num_snapshots=num_snapshots-1
        if len(snapshots)!=num_snapshots+1:
            snapshots=[int(int(snap)/cadence) for snap in snapshots]
            clear=[int(i) for i in range(num_snapshots+1) if i not in snapshots]
            clear.sort(reverse=True)
            [time.pop(i) for i in clear]
            for species in list(data.keys()):
                for group in list(data[species].keys()):
                    [data[species][group].pop(i) for i in clear]
        num_snapshots=len(snapshots)
        return num_snapshots,data,time              


# In[21]:


file_path='/home/21b/KORC/test/cth/CTH-KORC'
disk_distro=KORC(file_path,'False',20000)


# In[22]:


print(disk_distro.data['spp_1'].keys())
print(np.asarray(disk_distro.data['spp_1']['X']).shape)


# In[23]:


positions=np.asarray(disk_distro.data['spp_1']['X'])
time=np.asarray(disk_distro.time)


# In[24]:


#Full Orbit Plot using numpy techniques
plt.figure(1,figsize=(5,5))
ax = plt.axes(projection ='3d')
Rx=positions[:,0,0]
Ry=positions[:,1,0]
Rz=positions[:,2,0]
ax.plot3D(Rx,Ry,Rz)
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
ax.set_zlim(-0.3,0.3)
ax.set_title('Multi-Electron Orbits')
plt.figure(2,figsize=(5,5))
plt.plot(time,Rx,'b.',label='X-Position')
plt.plot(time,Ry,'r.',label='Y-Position')
plt.plot(time,Rz,'g.',label='Z-Position')
plt.legend()
plt.title('Positions VS Time')
plt.xlabel('Time (s)')
plt.ylabel('Position (m)')


# In[ ]:


#Banana Orbit Plot
plt.figure(1,figsize=[6,6])
plt.axes().set_aspect('equal')
X=[float(R[0][0]) for R in no_col.data['spp_1']['X'] if len(R)!=0]
Y=[float(R[1][0]) for R in no_col.data['spp_1']['X'] if len(R)!=0]
Z=[float(R[2][0]) for R in no_col.data['spp_1']['X'] if len(R)!=0]
R=[((X[i]**2)+(Y[i]**2))**0.5 for i in range(len(X))]
PHI=np.arctan2(Y,X)
t=no_col.time
plt.plot(R,Z)
plt.xlabel('R')
plt.ylabel('Z')
cs=plt.Circle((0.75, 0), 0.3, fill=False) #Creates CTH Cross-Section
plt.axes().add_artist(cs) #Adds cross section to plot
plt.xlim(0.45,1.05)
plt.ylim(-0.3,0.3)
plt.title('150 eV 85 Degree Pitch without Collisions')
#plt.savefig('150_85.jpg')

plt.figure(2)
N=100
plt.plot(X[:N],Y[:N],label='Path in X,Y Plane')
plt.plot(X[:N],Z[:N],label='Path in X,Z Plane')
plt.legend()