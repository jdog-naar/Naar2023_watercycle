# Extraction for figures 1 and 2: zonal mean of column water vapor (mtot) and cloud opacity (tauTES)
# at 14:00 local time, for the NAV14 and REF simulations.
#
# Input : full model output over one year (4014 outputs, one every 4 h, 49 lat x 65 lon),
#         ~100 MB per run, extracted from the diagfi files on the cluster (see README).
# Output: one small file per run with (sol, latitude) fields.
#
# Run from the authors' working directory (not needed to reproduce the figures).
import numpy as np
from netCDF4 import Dataset
from solar_longitude import sol_to_ls

# NAV14: refsimus/navarro_wc.nc ; REF: refsimus/diagfi10.nc (/data/jnaar/july2022/ on spirit)
input_dir = '../../../donnees_spirit/'     # files with mtot and tauTES extracted from the runs (spirit: /data/jnaar/july2022/refsimus/)
runs = {'NAV14': input_dir + 'navarro_wc_mtot_tauTES.nc',
        'REF': input_dir + 'diagfi10_mtot_tauTES.nc'}


for name, path in runs.items():
    d = Dataset(path)
    time_sol = np.array(d.variables['Time'][:])
    lon = np.array(d.variables['longitude'][:])
    lat = np.array(d.variables['latitude'][:])
    sols = np.arange(int(np.floor(time_sol[0])), int(np.ceil(time_sol[-1])))

    out = {}
    for var in ('mtot', 'tauTES'):
        data = np.array(d.variables[var][:])
        data_14h = np.zeros((len(sols), len(lat), len(lon)))
        # At each longitude, the local time 14:00 happens at sol + (14 - lon/15)/24:
        # linear interpolation in time between the two surrounding outputs.
        for k in range(len(lon)):
            t_14h = sols + (14. - lon[k] / 15.) / 24.
            i = np.clip(np.searchsorted(time_sol, t_14h), 1, len(time_sol) - 1)
            w = np.clip((t_14h - time_sol[i - 1]) / (time_sol[i] - time_sol[i - 1]), 0., 1.)
            data_14h[:, :, k] = data[i - 1, :, k] * (1 - w)[:, None] + data[i, :, k] * w[:, None]
        # zonal mean without the last longitude (180 degE = -180 degE, duplicated in the grid)
        out[var] = data_14h[:, :, :-1].mean(axis=-1)
    d.close()

    # Ls of the sol at longitude 0 and 14:00
    ls = np.array([sol_to_ls(s + 14. / 24.) for s in sols])

    f = Dataset('../../data/lt14_zonal_%s.nc' % name, 'w')
    f.createDimension('sol', len(sols)); f.createDimension('latitude', len(lat))
    for v, x, dims, units in (('sol', sols + 14. / 24., ('sol',), 'sols'), ('Ls', ls, ('sol',), 'deg'),
                              ('latitude', lat, ('latitude',), 'degrees_north'),
                              ('mtot', out['mtot'], ('sol', 'latitude'), 'kg m-2'),
                              ('tauTES', out['tauTES'], ('sol', 'latitude'), '1')):
        f.createVariable(v, 'f4', dims, zlib=True).units = units
        f.variables[v][:] = x
    f.title = 'Zonal mean at 14:00 local time, run ' + name
    f.close()
