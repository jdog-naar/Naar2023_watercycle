# Extraction for figure 10: subset of the model fields compared with the ACS-MIR profiles (MY35).
#
# Input : <run>_<MO|EV>_S_fig.nc for runs ref_wc (CTRL) and nava_wc (NAV14): water ice radius (rice) and water ice
#         mass mixing ratio (h2o_ice) over a year, 3D, with one file for the morning (MO) and one for the evening (EV)
#         local times; ~400 MB each. LTsolzenangle is the local time of each grid point.
# Output: ../../data/acs_model_<run>_<MO|EV>.nc with only what the figure uses: the profiles (Ls 190-240,
#         latitudes 40-90N) are taken in sols 372-470 and between 40N and 90N; the model is interpolated
#         linearly between neighbouring grid points, so one extra grid row (37.5N) and two extra sols are kept.
#         Altitudes above 62 km are dropped (the figure stops at 60 km).
import numpy as np
from netCDF4 import Dataset

input_dir = '../../../donnees_spirit/acs/'     # directory of the model files (spirit: /data/jnaar/july2022/ACS_extrait_fig/)
sol_min, sol_max = 370, 472
alt_max_m = 62000.

for run in ('ref_wc', 'nava_wc'):
    for side in ('MO', 'EV'):
        d = Dataset(input_dir + run + '_' + side + '_S_fig.nc')
        sol = d.variables['Time'][:]
        lat = d.variables['latitude'][:]
        alt = d.variables['altitude'][:]
        it = np.where((sol >= sol_min) & (sol <= sol_max))[0]
        ila = np.where(lat >= 37.5)[0]
        iz = np.where(alt <= alt_max_m)[0]
        f = Dataset('../../data/acs_model_%s_%s.nc' % (run, side), 'w')
        f.createDimension('Time', len(it)); f.createDimension('altitude', len(iz))
        f.createDimension('latitude', len(ila)); f.createDimension('longitude', 65)
        for v, x, dims, units in (('Time', sol[it], ('Time',), 'sols'), ('altitude', alt[iz], ('altitude',), 'm'),
                                  ('latitude', lat[ila], ('latitude',), 'degrees_north'),
                                  ('longitude', d.variables['longitude'][:], ('longitude',), 'degrees_east'),
                                  ('LTsolzenangle', d.variables['LTsolzenangle'][it, :, :][:, ila, :], ('Time', 'latitude', 'longitude'), 'hours')):
            f.createVariable(v, 'f4', dims, zlib=True).units = units
            f.variables[v][:] = x
        for v, units in (('rice', 'm'), ('h2o_ice', 'kg kg-1')):
            out = f.createVariable(v, 'f4', ('Time', 'altitude', 'latitude', 'longitude'), zlib=True, shuffle=True,
                                   least_significant_digit=11 if v == 'h2o_ice' else 10)
            out.units = units
            for k, t in enumerate(it):        # one sol at a time (memory)
                out[k] = d.variables[v][t, :, :, :][iz][:, ila, :]
        f.close()
        d.close()
        print(run, side, flush=True)
