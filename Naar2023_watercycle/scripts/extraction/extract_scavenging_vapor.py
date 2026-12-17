# Extraction for figure 13: zonal mean water vapor and water ice columns for the no-scavenging run (CTRL)
# and the scavenging runs.
#
# Input : <run>_vap.nc (one year, 4014 outputs, mtot and icetot in kg m-2), runs ref_wc (CTRL = no scavenging),
#         rscav10, rscav20, rscav20_h2o, rscav50, rscav100.
# Output: ../../data/scavenging_vapor_zonal.nc. The zonal mean is taken over the first 64 longitudes (the 65th
#         duplicates the first); the cell area depends on latitude only, and is stored for the global mean.
import numpy as np
from netCDF4 import Dataset

input_dir = '../../../donnees_spirit/scavenging/'     # spirit: /data/jnaar/july2022/scavenging_bierj_extrait_fig/
runs = ['ref_wc', 'rscav10', 'rscav20', 'rscav20_h2o', 'rscav50', 'rscav100']

mtot, icetot = [], []
for run in runs:
    d = Dataset(input_dir + run + '_vap.nc')
    mtot.append(d.variables['mtot'][:, :, :64].mean(axis=-1))
    icetot.append(d.variables['icetot'][:, :, :64].mean(axis=-1))
    ls, lat = d.variables['Ls'][:], d.variables['latitude'][:]
    area_band = d.variables['aire'][:, :64].sum(axis=1)
    d.close()

f = Dataset('../../data/scavenging_vapor_zonal.nc', 'w')
f.createDimension('run', len(runs)); f.createDimension('time', len(ls)); f.createDimension('latitude', len(lat))
f.createVariable('run', str, ('run',))[:] = np.array(runs, dtype=object)
for v, x, dims, units in (('Ls', ls, ('time',), 'deg'), ('latitude', lat, ('latitude',), 'degrees_north'),
                          ('area_band', area_band, ('latitude',), 'm2'),
                          ('mtot', np.array(mtot), ('run', 'time', 'latitude'), 'kg m-2'),
                          ('icetot', np.array(icetot), ('run', 'time', 'latitude'), 'kg m-2')):
    f.createVariable(v, 'f4', dims, zlib=True).units = units
    f.variables[v][:] = x
f.close()
