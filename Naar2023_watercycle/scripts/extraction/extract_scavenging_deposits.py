# Extraction for figure 14: annual deposit of CO2 snow and of the aerosols (water ice, dust) scavenged
# by the CO2 snow, zonal mean, for the scavenging simulations.
#
# Input : <run>_fig.nc, 4-hourly output over one year (4014 outputs) of the SC10, SC20, SC20-ice-only and SC100 runs
#         (rscav10, rscav20, rscav20_h2o, rscav100; ~1.5 GB each, 3D fields on the 26 model levels).
# Output: ../../data/scavenging_deposits.nc, variable deposit_kg_m2(run, species, kind, latitude)
#   species: co2 (CO2 ice), h2o (water ice scavenged), dust (dust scavenged)
#   kind   : 0 = deposited on the surface (as diagnosed by the model);
#            1 = removed from the atmosphere above 8.8 km only;
#            2 = same, extrapolated below 8.8 km (see below).
# The files are read by blocks of 300 outputs (memory).
import numpy as np
from netCDF4 import Dataset

input_dir = '../../../donnees_spirit/scavenging/'     # spirit: /data/jnaar/july2022/scavenging_bierj_extrait_fig/
runs = ['rscav10', 'rscav20', 'rscav20_h2o', 'rscav100']

g = 3.72                      # Mars gravity (m s-2)
output_interval_s = 88775. / 6    # one output every 4 h = 1/6 sol
k_8km = 11                    # model level at 8.8 km
nlon = 64                     # the 65th longitude duplicates the first
species = ['co2', 'h2o', 'dust']

deposit = np.zeros((len(runs), 3, 3, 49))
for r, run in enumerate(runs):
    d = Dataset(input_dir + run + '_fig.nc')
    ap, bp = d.variables['ap'][:], d.variables['bp'][:]
    nt = len(d.variables['Time'])
    total = {kind: {v: 0. for v in species} for kind in range(3)}     # sum over outputs, (lat, lon)
    for i0 in range(0, nt, 300):
        t = slice(i0, min(i0 + 300, nt))
        ps = d.variables['ps'][t, :, :nlon]
        p_interface = ap[None, :, None, None] + bp[None, :, None, None] * ps[:, None, :, :]
        air_mass = (p_interface[:, :-1] - p_interface[:, 1:]) / g        # kg m-2 of air in each layer
        rho = d.variables['rho'][t, :, :, :nlon]
        # zdq_scav < 0 when the cell loses aerosol: change the sign to get a positive deposit
        tendency = {'h2o': -d.variables['zdq_scav_h2o'][t, :, :, :nlon] * air_mass,      # kg m-2 s-1 per layer
                    'dust': -d.variables['zdq_scav_dust'][t, :, :, :nlon] * air_mass,
                    'co2': d.variables['zcondicea'][t, :, :, :nlon]}                      # already in kg m-2 s-1
        surface = {'co2': d.variables['zfallice'][t, :, :nlon],
                   'h2o': d.variables['zdqs_scav_h2o'][t, :, :nlon],
                   'dust': d.variables['zdqs_scav_dust'][t, :, :nlon]}
        for v in species:
            above = tendency[v][:, k_8km:].sum(axis=1)
            # Below 8.8 km the scavenging is not diagnosed in the model output: extrapolate with a tendency per
            # unit volume (kg m-3 s-1) constant and equal to its value at 8.8 km (Alsaeed et al. 2022).
            per_m3 = tendency[v][:, k_8km] / air_mass[:, k_8km] * rho[:, k_8km]
            below = (per_m3[:, None] / rho[:, :k_8km] * air_mass[:, :k_8km]).sum(axis=1)
            total[0][v] += surface[v].sum(axis=0)
            total[1][v] += above.sum(axis=0)
            total[2][v] += (above + below).sum(axis=0)
    d.close()
    for kind in range(3):
        for s, v in enumerate(species):
            deposit[r, s, kind] = output_interval_s * total[kind][v].mean(axis=1)    # annual sum, zonal mean (kg m-2)
    print(run, 'done', flush=True)
lat = Dataset(input_dir + runs[0] + '_fig.nc').variables['latitude'][:]

f = Dataset('../../data/scavenging_deposits.nc', 'w')
f.createDimension('run', len(runs)); f.createDimension('species', 3); f.createDimension('kind', 3); f.createDimension('latitude', 49)
f.createVariable('run', str, ('run',))[:] = np.array(runs, dtype=object)
f.createVariable('species', str, ('species',))[:] = np.array(species, dtype=object)
f.createVariable('latitude', 'f8', ('latitude',))[:] = lat
v = f.createVariable('deposit_kg_m2', 'f8', ('run', 'species', 'kind', 'latitude')); v.units = 'kg m-2 yr-1'; v[:] = deposit
f.comment = 'kind: 0 = surface, 1 = above 8.8 km, 2 = extrapolated from 8.8 km to the surface'
f.close()
