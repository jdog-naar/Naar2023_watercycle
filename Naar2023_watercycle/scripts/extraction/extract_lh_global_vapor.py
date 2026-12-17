# Extraction for figure 6 (to be run on the cluster, spirit): zonal mean water vapor column
# of the LH and NOLH runs, years 6 to 10 of the 10-year simulations.
#
# Input : /data/jnaar/july2022/latent_heat/mtot_lh.nc and mtot_nolh.nc (10 years, 4014 outputs per year,
#         one every 4 h, 49 lat x 65 lon; ~500 MB each), and /data/jnaar/july2022/nolh.nc for the cell areas.
# Output: lh_nolh_vapor_zonal.nc with mtot (kg m-2) averaged over the first 64 longitudes (the 65th duplicates
#         the first), the area of a latitude band (sum of the cell areas over the same 64 longitudes; the cell
#         area does not depend on longitude, so the weighted mean over latitude bands is the area-weighted global
#         mean), and the solar longitude of each output.
# Usage : nice /data/jnaar/conda_envs/nom_env/bin/python extract_lh_global_vapor.py   (solar_longitude.py in the same directory)
import numpy as np
from netCDF4 import Dataset
from solar_longitude import sol_to_ls

input_dir = '/data/jnaar/july2022/'
outputs_per_year = 4014
first_year, last_year = 6, 10

aire = Dataset(input_dir + 'nolh.nc').variables['aire'][:, :64]       # (lat, lon), m2

f = Dataset('lh_nolh_vapor_zonal.nc', 'w')
f.createDimension('time', (last_year - first_year + 1) * outputs_per_year)
f.createDimension('latitude', 49)
for run in ('lh', 'nolh'):
    d = Dataset(input_dir + 'latent_heat/mtot_' + run + '.nc')
    sl = slice((first_year - 1) * outputs_per_year, last_year * outputs_per_year)
    # read year by year to limit the memory
    zonal = np.concatenate([d.variables['mtot'][i:i + outputs_per_year, :, :64].mean(axis=-1)
                            for i in range(sl.start, sl.stop, outputs_per_year)])
    time_sol = d.variables['Time'][sl]
    lat = d.variables['latitude'][:]
    d.close()
    v = f.createVariable('mtot_' + run, 'f4', ('time', 'latitude'), zlib=True); v.units = 'kg m-2'; v[:] = zonal
ls = np.array([sol_to_ls(t) for t in time_sol])    # time restarts at 0 each year
for name, x, dims, units in (('time', time_sol, ('time',), 'sols (restarts each year)'), ('Ls', ls, ('time',), 'deg'),
                             ('latitude', lat, ('latitude',), 'degrees_north'),
                             ('area_band', aire.sum(axis=1), ('latitude',), 'm2')):
    v = f.createVariable(name, 'f8', dims); v.units = units; v[:] = x
f.title = 'Zonal mean vapor column, runs LH and NOLH, years 6 to 10'
f.close()
