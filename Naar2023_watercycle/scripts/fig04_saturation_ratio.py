# Figure 4: zonal mean saturation ratio (q_vap / q_sat) as a function of latitude and altitude,
# averaged over 10 sols, at 4 local times (columns) and 4 solar longitudes (rows).
# Same figure as in the paper (original notebook saturation_full.ipynb): the field plotted is log10 of the
# 10-sol, zonal mean saturation ratio, with the colormap, levels and labels of the original figure.
#
# Input : data/saturation_zonal.nc (built on the cluster by extraction/extract_saturation_zonal.py)
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from netCDF4 import Dataset

# Plot style of the manuscript
plt.rcParams.update({'font.size': 15, 'axes.linewidth': 2,
                     'xtick.major.size': 6, 'xtick.major.width': 2, 'xtick.minor.visible': True,
                     'xtick.minor.size': 1, 'xtick.minor.width': 1.5, 'xtick.direction': 'in',
                     'xtick.top': True, 'xtick.major.pad': 6,
                     'ytick.major.size': 6, 'ytick.major.width': 2, 'ytick.minor.visible': True,
                     'ytick.minor.size': 4, 'ytick.minor.width': 1.5, 'ytick.direction': 'in',
                     'ytick.right': False, 'ytick.major.pad': 6})

d = Dataset('../data/saturation_zonal.nc')
saturation = np.log10(d.variables['saturation'][:])              # (local_time, ls, altitude, latitude); local times 00h, 06h, 12h, 18h = columns
altitude_km = d.variables['altitude'][:]
lat = d.variables['latitude'][:]
d.close()

# Colormap: dark blue for unsaturated air (ratio < 1), then white to dark red for supersaturation.
# The color scale is linear below and above 1 separately (white is exactly at ratio = 1).
colors_unsaturated = plt.cm.seismic([0.15])
colors_saturated = plt.cm.seismic(np.linspace(0.05, 0.95, 128))
cmap = mcolors.LinearSegmentedColormap.from_list('cmap_custom', np.vstack((colors_unsaturated, colors_saturated)))
norm = mcolors.TwoSlopeNorm(vmin=0.99, vcenter=1., vmax=10.)
levels = np.arange(0, 10.1, 0.2)

titles = ['Midnight (12 AM)', 'Morning (6am)', 'Noon (12pm)', 'Evening (6pm)']
ls_rows = [0, 90, 180, 270]

fig, axes = plt.subplots(nrows=4, ncols=4, figsize=(12, 15), sharey=True)
for row in range(4):
    for col in range(4):
        ax = axes[row, col]
        cs = ax.contourf(lat, altitude_km, saturation[col, row], cmap=cmap, extend='both', levels=levels, norm=norm)
        ax.set_xticks(np.arange(-90, 91, 45))
        ax.tick_params(axis='both', direction='in')
        if row < 3:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel('Latitude')
        if row == 0:
            ax.set_title(titles[col])
    axes[row, 0].set_ylabel('Ls = %d' % ls_rows[row])
axes[0, 0].set_yticks(np.arange(0, 81, 20))
axes[0, 0].set_yticklabels(['0', '20', '40', '60', 'Alt (km)'])
fig.colorbar(cs, ax=axes, ticks=[1, 2, 5, 10], orientation='horizontal', label='Saturation ratio', pad=0.06)
plt.savefig('../figures/fig04_saturation_ratio.pdf', bbox_inches='tight')
