# Extraction for figure 8 (to be run on the cluster, spirit): distribution of the cloud ice mass of the REF run in
# temperature and altitude (model layer), for three regions and seasons.
#
# Input : /data/jnaar/july2022/refsimus/diagfi10.nc (REF: one year, 4014 outputs every 4 h, i.e. all local times;
#         64x48 grid (65 longitudes, the last one duplicates the first), 26 layers). Variables: temp (K),
#         h2o_ice (kg of ice per kg of air), ps (Pa); layer pressure interfaces ap + bp * ps.
# Output: cloud_ice_T_alt_REF_saison.nc: for each region, the mean cloud ice mass (kg) per 1 K temperature class and per
#         model layer (pseudo-altitude in km).
#
# Definition of the weighting: the ice mass of each grid box is h2o_ice * (dp / g) * area, with dp the pressure
# difference between the two interfaces of the layer. The mass is summed over all longitudes and all the
# latitudes of the region, and averaged over all the outputs (all local times) of the Ls window of the region.
# An output belongs to the window if its Ls falls within the 10-degree Ls bins [ls_min, ls_max); a window with
# ls_min > ls_max wraps around Ls = 360 (e.g. 150 -> 60 is Ls 150-360 then 0-60).
# Ls windows: the whole season of each cloud feature in REF, read on the seasonal cycle of the zonal-mean cloud ice
# column averaged over the latitudes of the region (north 45-75N: present from Ls 150 to Ls 60 of the next year;
# south 40-75S: Ls 120-220; ACB: Ls 60-140).
# Usage : nice /data/jnaar/conda_envs/nom_env/bin/python extract_cloud_T_alt_saison.py
import numpy as np
from netCDF4 import Dataset
from solar_longitude import sol_to_ls

input_file = '/data/jnaar/july2022/refsimus/diagfi10.nc'
output_file = '/data/jnaar/july2022/publication_extraits/brouillon_fig8/cloud_ice_T_alt_REF_saison.nc'
g_m_s2 = 3.72                      # Martian gravity

# name, latitude range (deg), Ls window (deg)
regions = [('Aphelion Cloud Belt', -10, 30, 60, 140),
           ('North polar hood', 45, 75, 150, 60),
           ('South polar hood', -75, -40, 120, 220)]


def in_window(bins, ls_min, ls_max):
    if ls_min < ls_max:
        return (bins >= ls_min // 10) & (bins < ls_max // 10)
    return (bins >= ls_min // 10) | (bins < ls_max // 10)      # window across Ls = 360


# 1 K temperature classes. Temperatures outside [90, 260) K are put in the first/last class so that no ice mass is
# lost (the clipped values are a negligible part of the mass; checked below).
T_edges_K = np.arange(90., 261., 1.)
T_centers_K = T_edges_K[:-1] + 0.5

d = Dataset(input_file)
lat = d.variables['latitude'][:]
ap = d.variables['ap'][:]                              # 27 interfaces
bp = d.variables['bp'][:]
alt_km = d.variables['altitude'][:]                    # pseudo-altitude of the layers
area_m2 = d.variables['aire'][:, :-1]                  # without the duplicated longitude
n_outputs = len(d.dimensions['Time'])

# Ls of each output; the time axis is in sols, output t is at sol (t + 1) / 6 (4-hourly output)
ls_deg = np.array([sol_to_ls((t + 1) / 6.) for t in range(n_outputs)])
ls_bin = np.clip((ls_deg // 10).astype(int), 0, 35)    # 10-degree Ls bin index, 0 ... 35

n_layers = len(ap) - 1
ice_hist = np.zeros((len(regions), len(T_centers_K), n_layers))
n_in_window = np.zeros(len(regions))
ice_clipped = np.zeros(len(regions))
chunk = 60
for t0 in range(0, n_outputs, chunk):
    sl = slice(t0, min(t0 + chunk, n_outputs))
    # the chunk is read only if at least one region needs it
    needed = [r for r, (name, lat_min, lat_max, ls_min, ls_max) in enumerate(regions)
              if np.any(in_window(ls_bin[sl], ls_min, ls_max))]
    if len(needed) == 0:
        continue
    ps = d.variables['ps'][sl, :, :-1]
    T_K = d.variables['temp'][sl, :, :, :-1]
    q_ice = d.variables['h2o_ice'][sl, :, :, :-1]
    p_interface = ap[None, :, None, None] + bp[None, :, None, None] * ps[:, None]
    mass_air = (p_interface[:, :-1] - p_interface[:, 1:]) / g_m_s2 * area_m2        # kg per grid box, (t, z, lat, lon)
    mass_ice = mass_air * q_ice
    for r in needed:
        name, lat_min, lat_max, ls_min, ls_max = regions[r]
        in_ls = in_window(ls_bin[sl], ls_min, ls_max)
        in_lat = (lat > lat_min - 0.1) & (lat < lat_max + 0.1)          # 0.1 deg: tolerance on the grid latitudes
        m = mass_ice[in_ls][:, :, in_lat]
        T = T_K[in_ls][:, :, in_lat]
        layer = np.broadcast_to(np.arange(n_layers)[None, :, None, None], m.shape).ravel()
        m = m.ravel(); T = T.ravel()
        ice_hist[r] += np.histogram2d(np.clip(T, T_edges_K[0], T_edges_K[-1] - 1e-6), layer, bins=[T_edges_K, np.arange(n_layers + 1) - 0.5], weights=np.ma.filled(m, 0.))[0]
        # (an empty selection of a masked array gives 'masked', hence the filled(0))
        ice_clipped[r] += np.ma.filled(m[(T < T_edges_K[0]) | (T >= T_edges_K[-1])], 0.).sum()
        n_in_window[r] += in_ls.sum()
d.close()
ice_hist = ice_hist / n_in_window[:, None, None]
print('outputs per region:', n_in_window)
print('mean ice mass (kg):', ice_hist.sum(axis=(1, 2)))
print('part of the mass outside 90-260 K:', ice_clipped / n_in_window / ice_hist.sum(axis=(1, 2)))

f = Dataset(output_file, 'w')
f.description = ('REF run (diagfi10.nc): mean cloud ice mass per 1 K temperature class and per layer, for each region. '
                 'Mass = h2o_ice * dp/g * area, summed over longitudes and region latitudes, '
                 'averaged over all outputs (all local times) of the Ls window.')
f.createDimension('region', len(regions)); f.createDimension('T_bin', len(T_centers_K)); f.createDimension('layer', n_layers)
f.createVariable('region', str, ('region',))[:] = np.array([r[0] for r in regions], dtype=object)
for v, x, dims, units in (('T_bin_center', T_centers_K, ('T_bin',), 'K'),
                          ('lat_min', [r[1] for r in regions], ('region',), 'degrees_north'),
                          ('lat_max', [r[2] for r in regions], ('region',), 'degrees_north'),
                          ('ls_min', [r[3] for r in regions], ('region',), 'degrees'),
                          ('ls_max', [r[4] for r in regions], ('region',), 'degrees'),
                          ('n_outputs', n_in_window, ('region',), '1'),
                          ('altitude_km', alt_km, ('layer',), 'km'),
                          ('ice_mass', ice_hist, ('region', 'T_bin', 'layer'), 'kg')):
    f.createVariable(v, 'f8', dims).units = units
    f.variables[v][:] = x
f.close()
