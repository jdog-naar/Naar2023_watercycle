# Extraction for figure 4 (to be run on the cluster, spirit): zonal mean of the saturation ratio
# averaged over 10 outputs around Ls = 0, 90, 180 and 270, at 4 local times.
#
# Input : /data/jnaar/july2022/saturation/satu_LT6.nc and satu_LT12.nc (REF-type run, one year, 443 MB each).
#         Each file has 1338 outputs = 2 outputs per sol; the first output of each pair is at the local time
#         of the file name, the second one 12 h later: LT6 file -> 6 am then 6 pm; LT12 file -> 12 am then 12 pm.
#         The saturation ratio is q_vap / q_sat on the altitude grid of the files (km above the surface).
# Output: saturation_zonal.nc, dimensions (local_time, ls, altitude, latitude).
# Usage : nice /data/jnaar/conda_envs/nom_env/bin/python extract_saturation_zonal.py
import numpy as np
from netCDF4 import Dataset

input_dir = '/data/jnaar/july2022/saturation/'
# Index (one per sol, i.e. every other output) of the center of the 10-sol window of each season.
# Ls = 0 is the beginning of the run: first 10 sols.
windows = {0: (0, 10), 90: (193 - 5, 193 + 5), 180: (372 - 5, 372 + 5), 270: (515 - 5, 515 + 5)}
# local time -> (file, parity of the output in the file)
local_times = {'00h': ('satu_LT12.nc', 0), '06h': ('satu_LT6.nc', 0), '12h': ('satu_LT12.nc', 1), '18h': ('satu_LT6.nc', 1)}

out = np.zeros((len(local_times), len(windows), 26, 49))
for i, (name, (file_name, parity)) in enumerate(local_times.items()):
    d = Dataset(input_dir + file_name)
    for j, (ls, (t0, t1)) in enumerate(windows.items()):
        # outputs t0..t1-1 of the sub-series [parity::2]
        s = d.variables['saturation'][2 * t0 + parity:2 * t1 + parity:2, :, :, :]
        out[i, j] = s[..., :64].mean(axis=0).mean(axis=-1)      # mean over the 10 sols, then over the first 64 longitudes (the 65th duplicates the first)
    alt_km, lat = d.variables['altitude'][:], d.variables['latitude'][:]
    d.close()

f = Dataset('saturation_zonal.nc', 'w')
f.createDimension('local_time', len(local_times)); f.createDimension('ls', len(windows))
f.createDimension('altitude', 26); f.createDimension('latitude', 49)
f.createVariable('local_time', str, ('local_time',))[:] = np.array(list(local_times), dtype=object)
for v, x, dims, units in (('ls', list(windows), ('ls',), 'deg'), ('altitude', alt_km, ('altitude',), 'km'),
                          ('latitude', lat, ('latitude',), 'degrees_north'),
                          ('saturation', out, ('local_time', 'ls', 'altitude', 'latitude'), '1')):
    f.createVariable(v, 'f4', dims).units = units
    f.variables[v][:] = x
f.title = 'Saturation ratio q_vap/q_sat, zonal mean, 10-sol mean around Ls = 0, 90, 180, 270'
f.close()
