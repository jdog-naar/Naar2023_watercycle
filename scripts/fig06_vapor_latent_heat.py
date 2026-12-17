# Figure 6: global mean water vapor column with and without latent heat (LH, NOLH), years 6 to 10
# of the 10-year runs, compared with the TES MY26 global mean.
# Model: all outputs (every 4 h), area-weighted mean over the whole planet, smoothed over 30 outputs (5 sols).
# Older years are drawn thinner and more transparent; year 10 is the thick opaque line.
#
# Input : data/lh_nolh_vapor_zonal.nc (built on the cluster by extraction/extract_lh_global_vapor.py)
#         data/TES.SeasonalClimatology.nc
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt
from netCDF4 import Dataset

# Plot style of the manuscript
plt.rcParams.update({'font.size': 15, 'axes.linewidth': 2,
                     'xtick.major.size': 6, 'xtick.major.width': 2, 'xtick.minor.visible': True,
                     'xtick.minor.size': 1, 'xtick.minor.width': 1.5, 'xtick.direction': 'in',
                     'xtick.top': True, 'xtick.major.pad': 6,
                     'ytick.major.size': 6, 'ytick.major.width': 2, 'ytick.minor.visible': True,
                     'ytick.minor.size': 4, 'ytick.minor.width': 1.5, 'ytick.direction': 'in',
                     'ytick.right': True, 'ytick.major.pad': 6})

outputs_per_year = 4014
smoothing_points = 30        # 30 outputs = 5 sols

# ---------------------------------------------------------------- model: global mean vapor column (pr. um)
d = Dataset('../data/lh_nolh_vapor_zonal.nc')
ls_deg = d.variables['Ls'][:]
area_band_m2 = d.variables['area_band'][:]
# weighted mean over latitude bands of the zonal means = area-weighted global mean
global_mean_um = {run: d.variables['mtot_' + run][:] @ area_band_m2 / area_band_m2.sum() * 1e3     # kg m-2 -> pr. um
                  for run in ('lh', 'nolh')}
d.close()

def running_mean(x, n):
    return np.convolve(x, np.ones(n), 'valid') / n

# ---------------------------------------------------------------- TES MY26: global mean over the observed bins
tes = Dataset('../data/TES.SeasonalClimatology.nc')
time_tes = np.array(tes.variables['time'][:])
lat_tes = np.array(tes.variables['latitude'][:])
my26 = (time_tes > 720) & (time_tes < 1080)
vapor_tes = np.ma.filled(np.ma.masked_invalid(tes.variables['water'][my26, :, 0]).astype(float), np.nan)
tes.close()
# Area of each 2-degree latitude band (proportional to the difference of sin(latitude)).
# At each Ls the mean is taken over the bands observed at that Ls only.
band_area = np.sin(np.radians(lat_tes + 1)) - np.sin(np.radians(lat_tes - 1))
observed = np.isfinite(vapor_tes)
# At the Ls with no observed band at all the denominator is zero: the result is NaN, i.e. a gap in the curve (intended).
with np.errstate(invalid='ignore', divide='ignore'):
    tes_global_um = np.nansum(vapor_tes * band_area, axis=1) / np.sum(observed * band_area, axis=1)

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 1, figsize=(12, 7))
for k in range(5):                   # k = 0..4: years 6..10
    year = k + 5                     # index of the year in the original run (0 = year 1), used for the line style
    sl = slice(k * outputs_per_year, (k + 1) * outputs_per_year)
    for run, color, style, label in (('nolh', 'r', '-', 'Simu NOLH, years 6 to 10'), ('lh', 'b', '--', 'Simu LH, years 6 to 10')):
        ax.plot(running_mean(ls_deg[sl], smoothing_points), running_mean(global_mean_um[run][sl], smoothing_points),
                ls=style, c=color, alpha=0.06 * (year + 1), lw=0.15 * (2 * year + 1),
                label=label if k == 4 else None)
ax.plot(time_tes[my26] - 720, tes_global_um, label='TES MY26', ls='dotted', c='k', lw=4)
ax.set_ylabel('Global mean water vapor column (prec. $\\mu$m)')
ax.set_xlabel('Solar longitude (Ls, $^\\circ$)')
ax.set_xticks([0, 60, 120, 180, 240, 300, 360])
ax.set_xlim(0, 360)
ax.legend()
plt.savefig('../figures/fig06_vapor_latent_heat.pdf')
