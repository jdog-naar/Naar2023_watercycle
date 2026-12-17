# Extraction for figure 3 (to be run on the cluster, spirit): total water in each latitude band, every 4 h.
# For each of mtot, icetot, h2o_ice_s and watercap, the sum over longitudes of the field times the cell area
# (kg per latitude band).
# Usage : python extraction_transport_spirit.py <run name> <diagfi file>   ->   transport_<run name>.npz
import sys
import numpy as np
from netCDF4 import Dataset

run_name, input_file = sys.argv[1], sys.argv[2]     # e.g. reference /data/jnaar/july2022/refsimus/diagfi10.nc
d = Dataset(input_file)
area = np.array(d.variables['aire'][:, :], dtype=float)
area[:, -1] = 0.     # the last longitude (180 degE) duplicates the first one (-180 degE)

res = {'lat': np.array(d.variables['latitude'][:]), 'Time': np.array(d.variables['Time'][:])}
for v in ('mtot', 'icetot', 'h2o_ice_s', 'watercap'):
    res['R_' + v] = np.zeros((len(res['Time']), len(res['lat'])))
    for t0 in range(0, len(res['Time']), 100):     # by blocks of 100 outputs (memory)
        sl = slice(t0, t0 + 100)
        res['R_' + v][sl] = np.sum(np.array(d.variables[v][sl, :, :], dtype=float) * area, axis=2)
np.savez('transport_' + run_name + '.npz', **res)
