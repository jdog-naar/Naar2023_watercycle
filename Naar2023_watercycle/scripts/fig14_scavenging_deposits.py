# Figure 14: annual deposit of CO2 snow (left) and of the water ice and dust scavenged by the CO2 snow
# (middle and right), zonal mean, for latitudes poleward of 50 degrees (north: top row, south: bottom row).
# Solid: deposit on the surface; dashed (SC20 only): removed above 8.8 km; dotted (SC20 only): same,
# extrapolated below 8.8 km with a constant tendency per unit volume.
#
# Input : data/scavenging_deposits.nc (built by extraction/extract_scavenging_deposits.py)
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt
from netCDF4 import Dataset

d = Dataset('../data/scavenging_deposits.nc')
run_names = list(d.variables['run'][:])
lat = d.variables['latitude'][:]
deposit = d.variables['deposit_kg_m2'][:]           # (run, species, kind, latitude); species co2, h2o, dust; kind surface, above, extrapolated
d.close()

runs = ['rscav10', 'rscav20', 'rscav20_h2o', 'rscav100']
labels = ['R$_{\\rm scav}$=10', 'R$_{\\rm scav}$=20', 'R$_{\\rm scav}$=20 (H$_2$O ice only)', 'R$_{\\rm scav}$=100']
colors = ['#4477AA', '#228833', '#66CCEE', '#AA3377']    # Paul Tol "bright", the same as in Figure 13
run_with_profiles = 'rscav20'     # the dashed and dotted curves are shown for this run only

# unit factors used for the axes
factor = {'co2': 1e-2, 'h2o': 1e2, 'dust': 1e2}
species = ['co2', 'h2o', 'dust']
titles = {'co2': 'CO$_2$ ice', 'h2o': 'H$_2$O ice scavenged by CO$_2$', 'dust': 'Dust scavenged by CO$_2$'}
ylabels = {'co2': 'Deposited CO$_2$ ice (10$^2$ kg m$^{-2}$)', 'h2o': 'Deposited H$_2$O ice (10$^{-2}$ kg m$^{-2}$)',
           'dust': 'Deposited dust (10$^{-2}$ kg m$^{-2}$)'}

fig, axes = plt.subplots(2, 3, figsize=(11, 6.0))
for run, label, color in zip(runs, labels, colors):
    k = run_names.index(run)
    for row, in_hemisphere in enumerate([lat >= 49, lat <= -49]):     # north (row 0), south (row 1)
        x = np.abs(lat[in_hemisphere])
        for col, sp in enumerate(species):
            ax = axes[row, col]
            surface, above, extrapolated = (deposit[k, col, kind][in_hemisphere] * factor[sp] for kind in range(3))
            ax.plot(x, surface, c=color, lw=1.8, label=label if (row, col) == (0, 0) else None)
            if run == run_with_profiles:
                ax.plot(x, above, c=color, lw=1.2, ls='--')
                ax.plot(x, extrapolated, c=color, lw=1.2, ls=':')
for col, sp in enumerate(species):
    axes[0, col].set_title(titles[sp])
    # panel letter: lowercase bold, inside the panel at the top left (no extra white space between panels),
    # on a light white box so that it stays readable over the data
    axes[0, col].text(0.02, 0.96, 'abc'[col], transform=axes[0, col].transAxes, ha='left', va='top', fontweight='bold', fontsize=12,
            bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=1.5), zorder=10)
    axes[1, col].text(0.02, 0.96, 'def'[col], transform=axes[1, col].transAxes, ha='left', va='top', fontweight='bold', fontsize=12,
            bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=1.5), zorder=10)
    for row, hemisphere in enumerate(['N', 'S']):
        ax = axes[row, col]
        ax.set_xlim(50, 90); ax.set_ylim(bottom=0)
        ax.set_xticks(np.arange(50, 91, 10)); ax.set_xticklabels(['%d$^\\circ$%s' % (l, hemisphere) for l in range(50, 91, 10)])
        ax.set_ylabel(ylabels[sp], fontsize=8)
        ax.tick_params(which='both', top=True, right=True, direction='in')
axes[0, 0].plot([], [], c='k', lw=1.2, ls='--', label='only above 8.8 km')
axes[0, 0].plot([], [], c='k', lw=1.2, ls=':', label='extrapolated from 8.8 km')
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='lower center', ncol=3, fontsize=9, frameon=False)
fig.tight_layout(rect=(0, 0.07, 1, 1))
plt.savefig('../figures/fig14_scavenging_deposits.pdf')
