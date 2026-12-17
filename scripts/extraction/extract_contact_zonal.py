# Extraction for figure 9: zonal mean of the water vapor column and of the cloud opacity for the three
# contact-parameter simulations (M95: m = 0.95, MT: m(T), M97: m = 0.97).
#
# Input : m095.nc, temp_dep_m.nc, m097.nc (one year, outputs already at 14:00 local time, time axis = Ls in degrees,
#         720 outputs; 2021 set of runs, see README).
# Output: ../../data/contact_zonal.nc (run, Ls, latitude)
import numpy as np
from netCDF4 import Dataset

input_dir = '../../../donnees_spirit/contact/'     # spirit: /data/jnaar/concat_present_day_WC/
runs = {'M95': 'm095', 'MT': 'temp_dep_m', 'M97': 'm097'}

out = {'mtot': [], 'tauTES': []}
for name, file_name in runs.items():
    d = Dataset(input_dir + file_name + '.nc')
    ls, lat = d.variables['Time'][:], d.variables['latitude'][:]
    for v in out:
        # zonal mean without the 65th longitude (duplicate of the first)
        out[v].append(np.mean(d.variables[v][:, :, :-1], axis=-1))
    d.close()

f = Dataset('../../data/contact_zonal.nc', 'w')
f.createDimension('run', 3); f.createDimension('Ls', len(ls)); f.createDimension('latitude', len(lat))
f.createVariable('run', str, ('run',))[:] = np.array(list(runs), dtype=object)
for v, x, dims, units in (('Ls', ls, ('Ls',), 'deg'), ('latitude', lat, ('latitude',), 'degrees_north'),
                          ('mtot', np.array(out['mtot']), ('run', 'Ls', 'latitude'), 'kg m-2'),
                          ('tauTES', np.array(out['tauTES']), ('run', 'Ls', 'latitude'), '1')):
    f.createVariable(v, 'f4', dims, zlib=True).units = units
    f.variables[v][:] = x
f.close()
