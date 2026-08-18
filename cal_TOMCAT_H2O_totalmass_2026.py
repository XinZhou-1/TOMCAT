#code to calculate and plot the H2O mass for TOMCAT mm files.
# Author: ZHOU Xin (x.zhou1@leeds.ac.uk); Time: 2026-08-18

import numpy as np
import xarray as xr
import glob

# Molecular weights
mmair = 28.8
mmh2o = 18.0

# Grid info
tnlon = 128
tnlat = 64
tnlev = 32
ndays = 12
nyrs = 3 + 3.0/12.0 # MPC782 has 3 months in 2025

# Create date axis
date = (np.arange(nyrs * ndays) + 0.5) / 12.0 + 2022.0

# Define file lists per run
ipath= "/nfs/a176/lecmc/" 
# control
control_fnames = glob.glob(ipath+"MPC781/MPC781_t042*mm.nc")
H2Oonly_fnames = glob.glob(ipath+'MPC782/MPC782_t042*mm.nc')
control_fnames.sort()
files_run1 = H2Oonly_fnames
files_run2 = control_fnames[-4:]

# Helper to compute H2O burden for a list of files
def compute_h2o_burden(file_list,ilev):
    burden_list = []
    Antarctic_burden_list = []
    Arctic_burden_list = []
    time_list = []
    for file in file_list:
        ds = xr.open_dataset(file)
        h2o = ds['H2O_mm']  # shape: [time: 12 niv: 32 lat: 64 lon: 128]
        mass = ds['sm_mm']  # same shape
        time = ds['time'].values # get all time values as np.datetime64
        print('start processing ' + file)
        # Compute burden per time step
        for t in range(h2o.sizes['time']):
            burden = (h2o[t,0:ilev,:,:] * mass[t,0:ilev,:,:]).sum().item()
            burden_list.append(burden)          
            time_list.append(time[t])
        ds.close()
    return np.array(burden_list), np.array(time_list,dtype='datetime64[ns]')

# Compute burden time series
ilev = 23 # 23: above 74 hPa 
h2oburden_run1,t641 = compute_h2o_burden(files_run1,ilev)
h2oburden_run2,t642 = compute_h2o_burden(files_run2,ilev)

# calculate the real burden in Tg unit
h2oburden_run1 = h2oburden_run1*mmh2o/mmair*1e-9
h2oburden_run2 = h2oburden_run2*mmh2o/mmair*1e-9
# make sure the data have the same shape
print(h2oburden_run1.shape, h2oburden_run2.shape)

diff1 = h2oburden_run1-h2oburden_run2

#save the H2O mass data
t64 = t641
vstring = "MPC78X"
np.savez_compressed("totmass_"+vstring+".npz",t64=t64,
                    totmasstg_RHunga=h2oburden_run1,
                    totmasstg_RCNTL = h2oburden_run2,
                    dmasstg_RHunga=diff1)

# Plotting
import matplotlib.pyplot as plt
plt.ion()
plt.figure(1,figsize=(10, 5))
plt.clf()
plt.plot(t64, h2oburden_run1, label='Hunga H2O run (MPC782)', linewidth=2)
plt.plot(t64, h2oburden_run2, label='CNTL run (MPC781)', linewidth=2)
plt.xlabel('Year')
plt.ylabel('Total H₂O Burden')
plt.title('Stratospheric H₂O Burden')
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.savefig('h2o_burden_comparison_'+vstring+str(ilev)+'.png')


# plot the difference
plt.figure(2,figsize=(10, 5))
plt.clf()
plt.plot(t64, diff1, label='Hunga excess H2O (MPC782 - MPC781)', linewidth=2)
plt.xlabel('Year')
plt.ylabel('Excess H₂O Burden')
plt.title('Excess Hunga H₂O Burden (MPC78X&792)')
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.savefig('h2o_burden_HungaExcess'+vstring+str(ilev)+'.png')
