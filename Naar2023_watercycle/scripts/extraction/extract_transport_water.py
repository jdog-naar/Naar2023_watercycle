# Extraction for figure 3: total water (vapor + atmospheric ice + frost + perennial ice) in each
# latitude band, every 4 h, for the five simulations of the transport figure.
#
# Input : transport_<run>.npz, one per run, produced on the cluster by extraction_transport_spirit.py
#         (sum over longitudes, weighted by the cell area, of mtot, icetot, h2o_ice_s, watercap; in kg per latitude band).
# Output: ../../data/water_by_latitude.nc  (run, time, latitude)
import numpy as np
from netCDF4 import Dataset
from solar_longitude import sol_to_ls

input_dir = '../../../v3/cache/'     # directory of the transport_<run>.npz files (see extraction_transport_spirit.py)
runs = {'M95': 'm095_2024', 'MT': 'full_2024', 'M97': 'm097_2024', 'NAV14': 'navarro', 'REF': 'reference'}

water_kg = []
for name, run in runs.items():
    d = np.load(input_dir + 'transport_' + run + '.npz')
    water_kg.append(sum(d['R_' + v] for v in ('mtot', 'icetot', 'h2o_ice_s', 'watercap')))
    time_sol, lat = d['Time'], d['lat']       # same time axis and grid for all runs

f = Dataset('../../data/water_by_latitude.nc', 'w')
f.createDimension('run', len(runs)); f.createDimension('time', len(time_sol)); f.createDimension('latitude', len(lat))
f.createVariable('run', str, ('run',))[:] = np.array(list(runs), dtype=object)
for v, x, dims, units in (('time', time_sol, ('time',), 'sols'),
                          ('Ls', [sol_to_ls(t) for t in time_sol], ('time',), 'deg'),
                          ('latitude', lat, ('latitude',), 'degrees_north'),
                          ('water_kg', np.array(water_kg), ('run', 'time', 'latitude'), 'kg')):
    f.createVariable(v, 'f8', dims, zlib=True).units = units
    f.variables[v][:] = x
f.title = 'Total water (vapor + atmospheric ice + frost + perennial ice) per latitude band'
f.close()
