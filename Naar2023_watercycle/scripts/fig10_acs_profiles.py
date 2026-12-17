# Figure 10: profiles of water ice particle radius (left) and water ice mass mixing ratio (right) at the edge of the
# north polar hood, ACS-MIR (MY35) occultation profiles against the model (CTRL and NAV14).
#
# Method: the ACS profiles with Ls 190-240 and latitude 40-90N are selected. For each profile the model is
# interpolated linearly in space and time to the place and date of the profile, using the morning (MO) or evening (EV)
# model files according to the local time of the profile, then interpolated vertically onto the ACS altitude grid
# (altitude above the local surface). The thick lines are the means over all profiles, on the vertical grid of the model.
# A profile is excluded from the means when the model has no value at its location (test on CTRL only).
#
# Input : data/acs_profiles/ (ACS profiles and their coordinates)
#         data/acs_model_<ref_wc|nava_wc>_<MO|EV>.nc (model subset, built by extraction/extract_acs_subset.py)
# Run from the scripts/ directory.
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from netCDF4 import Dataset

def ls_to_sol(ls_deg):
    """ Sol of the Martian year corresponding to the solar longitude (inverse of the orbit equations of the model). """
    year_day = 668.6          # sols per year
    peri_day = 485.35         # date of perihelion (sols)
    time_peri = 1.90258341759902   # 2 pi (1 - Ls_perihelion / 360)
    e = 0.0934                # eccentricity
    true_anomaly = np.radians(ls_deg) + time_peri
    eccentric_anomaly = 2.0 * np.arctan(np.tan(0.5 * true_anomaly) / np.sqrt((1. + e) / (1. - e)))
    mean_anomaly = eccentric_anomaly - e * np.sin(eccentric_anomaly)
    sol = mean_anomaly / (2. * np.pi) * year_day + peri_day
    if sol < 0.:
        sol = sol + year_day
    if sol >= year_day:
        sol = sol - year_day
    return sol

def interp_to_place(lon, lat, sol, lon_grid, lat_grid, sol_grid, field):
    """ Linear interpolation of field(sol, lat, lon) to one point (lon, lat, sol): in time, then latitude, then longitude.
    lat_grid is descending. Each argmax below returns 0 if the point is outside the grid (all-False array);
    this does not happen for the profiles used here (Ls 190-240, 40-90N: checked). NaN if one of the 8 surrounding values is missing (1e20 in the model files). """
    i_lon = np.argmax((lon_grid[:-1] <= lon) & (lon <= lon_grid[1:]))
    i_lat = np.argmax((lat_grid[1:] <= lat) & (lat <= lat_grid[:-1]))
    i_sol = np.argmax((sol_grid[:-1] <= sol) & (sol <= sol_grid[1:]))
    box = field[i_sol:i_sol + 2, i_lat:i_lat + 2, i_lon:i_lon + 2]
    if np.any(box > 1.e19):
        return np.nan
    t_coeff = (sol - sol_grid[i_sol]) / (sol_grid[i_sol + 1] - sol_grid[i_sol])
    y_coeff = (lat - lat_grid[i_lat]) / (lat_grid[i_lat + 1] - lat_grid[i_lat])
    x_coeff = (lon - lon_grid[i_lon]) / (lon_grid[i_lon + 1] - lon_grid[i_lon])
    in_time = box[0] + t_coeff * (box[1] - box[0])                 # (lat, lon)
    in_lat = in_time[0] + y_coeff * (in_time[1] - in_time[0])      # (lon)
    return in_lat[0] + x_coeff * (in_lat[1] - in_lat[0])

def interp_profile(df_profile, alt_grid):
    """ Vertical interpolation of every column of df_profile (indexed by altitude) onto alt_grid; NaN outside the profile. """
    df = pd.DataFrame()
    for name in df_profile.columns:
        y = df_profile[name]
        ok = ~pd.isnull(y)
        df[name] = np.interp(alt_grid, df_profile.index[ok], y[ok], left=np.nan, right=np.nan) if ok.any() else np.full(len(alt_grid), np.nan)
    df['alt_surf[km]'] = alt_grid
    return df

# ---------------------------------------------------------------- ACS profiles: Ls 190-240, 40-90N
folder = '../data/acs_profiles/'
profiles = pd.read_csv(folder + 'ACS-MIR_profiles_coordinates_MY35.csv')
profiles['side'] = np.where((profiles['Loct'] > 0) & (profiles['Loct'] < 12), 'MO', 'EV')     # morning if local time 0-12 h
profiles = profiles[(profiles['Ls'] > 190) & (profiles['Ls'] <= 240) & (profiles['Lat'] >= 40) & (profiles['Lat'] <= 90)]

# ---------------------------------------------------------------- model subsets, morning and evening
runs = {'CTRL': 'ref_wc', 'NAV14': 'nava_wc'}
colors = {'ACS': '#555555', 'CTRL': '#0077BB', 'NAV14': '#EE7733'}
model = {}
for run, file_name in runs.items():
    model[run] = {}
    for side in ('MO', 'EV'):
        d = Dataset('../data/acs_model_%s_%s.nc' % (file_name, side))
        # missing values set to 1e20, as the interpolation function expects
        local_time = np.ma.filled(d.variables['LTsolzenangle'][:], 1e20)
        rice_um = np.ma.filled(d.variables['rice'][:], 1e20) * 1e6               # m -> um (missing values stay > 1e19)
        ice_mmr = np.ma.filled(d.variables['h2o_ice'][:], 1e20) * 1e5            # kg/kg -> 1e-5 kg/kg
        model[run][side] = [local_time, rice_um, ice_mmr]
        model[run]['lon'], model[run]['lat'] = d.variables['longitude'][:], d.variables['latitude'][:]
        model[run]['alt_km'], model[run]['sol'] = d.variables['altitude'][:] / 1000, d.variables['Time'][:]
        d.close()
alt_model_km = model['CTRL']['alt_km']

fig, ax = plt.subplots(1, 2, figsize=(7.5, 4.5), sharey=True)
acs_all, model_all = [], {run: [] for run in runs}
for _, prof in profiles.iterrows():
    acs = pd.read_csv(folder + prof['Filename'], sep=r'\s+', index_col=0, usecols=['Alt[km]', 'Reff[µm]'])
    ax[0].plot(acs['Reff[µm]'], acs.index, c=colors['ACS'], lw=0.4, alpha=0.5)
    sol = int(ls_to_sol(prof['Ls']))          # the model is interpolated at the integer sol of the profile
    valid = True
    interpolated = {}
    for run in runs:
        m = model[run]
        local_time, rice_um, ice_mmr = m[prof['side']]
        if run == 'CTRL' and np.isnan(interp_to_place(prof['Lon'], prof['Lat'], sol, m['lon'], m['lat'], m['sol'], local_time)):
            valid = False                     # no model value at this place: profile excluded from the means
        # interpolation in place and time at each model altitude
        columns = {name: [interp_to_place(prof['Lon'], prof['Lat'], sol, m['lon'], m['lat'], m['sol'], x[:, k, :, :])
                          for k in range(len(m['alt_km']))] for name, x in (('rice', rice_um), ('iceq', ice_mmr))}
        on_acs_grid = interp_profile(pd.DataFrame(columns, index=m['alt_km']), acs.index.values).set_index('alt_surf[km]')
        for i, name in enumerate(('rice', 'iceq')):
            ax[i].plot(on_acs_grid[name], acs.index, c=colors[run], lw=0.4, alpha=0.5)
        interpolated[run] = interp_profile(on_acs_grid, m['alt_km'])      # back on the model vertical grid, for the means
    if valid:
        acs_all.append(interp_profile(acs, alt_model_km))
        for run in runs:
            model_all[run].append(interpolated[run])

# ---------------------------------------------------------------- mean profiles on the vertical grid of the model
acs_mean = pd.concat(acs_all).groupby('alt_surf[km]').mean()
ax[0].plot(acs_mean['Reff[µm]'], acs_mean.index, c='k', lw=2.5, label='ACS-MIR (MY35)')
for run in runs:
    mean = pd.concat(model_all[run]).groupby('alt_surf[km]').mean()
    for i, name in enumerate(('rice', 'iceq')):
        ax[i].plot(mean[name], mean.index, c=colors[run], lw=2.5, label=run if i == 0 else None)
print(len(profiles), 'ACS profiles,', len(acs_all), 'in the means')

ax[0].set_ylabel('Altitude above local surface (km)')
ax[0].set_xlabel('Water ice particle radius ($\\mu$m)')
ax[1].set_xlabel('Water ice mass mixing ratio (10$^{-5}$ kg kg$^{-1}$)')
for a in ax:
    a.set_ylim(alt_model_km[0], 60)
    a.set_xlim(left=0)
    a.grid(True, ls='--', c='grey', lw=0.3, alpha=0.7)
    a.tick_params(which='both', top=True, right=True, direction='in')
ax[0].legend(frameon=False)
# panel letter: lowercase bold, inside the panel at the top left (no extra white space between panels),
# shifted to the right of the profiles that reach the top of the panel near zero
for a, letter in zip(ax, 'ab'):
    a.text(0.09, 0.96, letter, transform=a.transAxes, ha='left', va='top', fontweight='bold', fontsize=11)
fig.tight_layout()
plt.savefig('../figures/fig10_acs_profiles.pdf')
