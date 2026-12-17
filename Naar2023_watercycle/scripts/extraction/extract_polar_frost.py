# Extraction for figure 12: surface ice (perennial ice + frost) on the north polar cap, run LH (diag_temoin.nc), year 1.
#
# Input : diag_temoin_bilan.nc (watercap, h2o_ice_s, aire), diag_temoin_givre.nc (Ls), wloc.nc (mask of the
#         perennial cap), surface_mars.nc (surface albedo of the map background).
# Output: ../../data/north_polar_frost.nc, restricted to the latitudes north of 67.5N (the map starts at 72N;
#         one extra row of cells is kept at the edge), and ../../data/mars_surface_albedo.nc.
import numpy as np
from netCDF4 import Dataset

input_dir = '../../../donnees_spirit/'     # spirit: /data/jnaar/july2022/ (givre_extrait_fig/, diag_temoin.nc), surface_mars.nc, wloc.nc
d = Dataset(input_dir + 'givre/diag_temoin_bilan.nc')
lat = d.variables['latitude'][:]
north = lat >= 67.5
ls = Dataset(input_dir + 'givre/diag_temoin_givre.nc').variables['Ls'][:]
wloc = np.squeeze(Dataset(input_dir + 'wloc.nc').variables['waterloc'][:])

f = Dataset('../../data/north_polar_frost.nc', 'w')
f.createDimension('time', 4014); f.createDimension('latitude', north.sum()); f.createDimension('longitude', 65)
for v, x, dims, units in (('Ls', ls, ('time',), 'deg'), ('latitude', lat[north], ('latitude',), 'degrees_north'),
                          ('longitude', d.variables['longitude'][:], ('longitude',), 'degrees_east'),
                          ('aire', d.variables['aire'][north, :], ('latitude', 'longitude'), 'm2'),
                          ('cap_mask', wloc[north, :], ('latitude', 'longitude'), '1'),
                          ('h2o_ice_s', d.variables['h2o_ice_s'][:, north, :], ('time', 'latitude', 'longitude'), 'kg m-2'),
                          ('watercap', d.variables['watercap'][:, north, :], ('time', 'latitude', 'longitude'), 'kg m-2')):
    f.createVariable(v, 'f4', dims, zlib=True).units = units
    f.variables[v][:] = x
f.close()
d.close()

s = Dataset(input_dir + 'surface_mars.nc')
f = Dataset('../../data/mars_surface_albedo.nc', 'w')
f.createDimension('latitude', 180); f.createDimension('longitude', 360)
for v, dims, units in (('latitude', ('latitude',), 'degrees_north'), ('longitude', ('longitude',), 'degrees_east'),
                       ('albedo', ('latitude', 'longitude'), '1')):
    f.createVariable(v, 'f4', dims, zlib=True).units = units
    f.variables[v][:] = s.variables[v][:]
f.close()
