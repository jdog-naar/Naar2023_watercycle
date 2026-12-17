# Figure 13: global mean water vapor (top) and water ice (bottom) columns for the different scavenging
# ratios R_scav (SC10 to SC100), the no-scavenging run (CTRL, "No scav") and TES MY26 (vapor only).
# Model: area-weighted mean over the whole planet, all outputs (every 4 h), smoothed over 5 sols.
# TES: area-weighted mean over the 2-degree latitude bands observed at each Ls.
#
# Input : data/scavenging_vapor_zonal.nc (built by extraction/extract_scavenging_vapor.py)
#         data/TES.SeasonalClimatology.nc
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt
from netCDF4 import Dataset

smoothing_points = 30      # 30 outputs = 5 sols
labels = {'rscav10': 'R$_{10}$', 'rscav20': 'R$_{20}$', 'rscav20_h2o': 'R$_{20}$ no dust',
          'rscav50': 'R$_{50}$', 'rscav100': 'R$_{100}$', 'ref_wc': 'No scav'}
# Paul Tol "bright" colors, the same as in Figure 14
colors = {'rscav10': '#4477AA', 'rscav20': '#228833', 'rscav20_h2o': '#66CCEE',
          'rscav50': '#EE6677', 'rscav100': '#AA3377', 'ref_wc': 'k'}

def running_mean(x, n):
    return np.convolve(x, np.ones(n), 'valid') / n

d = Dataset('../data/scavenging_vapor_zonal.nc')
runs = list(d.variables['run'][:])
ls_deg = d.variables['Ls'][:]
area_band = d.variables['area_band'][:]
mtot, icetot = d.variables['mtot'][:], d.variables['icetot'][:]     # (run, time, latitude), kg m-2
d.close()

# TES MY26 (time axis between 720 and 1080)
tes = Dataset('../data/TES.SeasonalClimatology.nc')
time_tes = np.array(tes.variables['time'][:])
my26 = (time_tes > 720) & (time_tes < 1080)
lat_tes = np.array(tes.variables['latitude'][:])
vapor_tes = np.ma.filled(np.ma.masked_invalid(tes.variables['water'][my26, :, 0]).astype(float), np.nan)
tes.close()
band_area_tes = np.sin(np.radians(lat_tes + 1)) - np.sin(np.radians(lat_tes - 1))     # area of the 2-degree bands
observed = np.isfinite(vapor_tes)
# At the Ls with no observed band at all the denominator is zero: the result is NaN, i.e. a gap in the curve (intended).
with np.errstate(invalid='ignore', divide='ignore'):
    vapor_tes_global = np.nansum(vapor_tes * band_area_tes, axis=1) / np.sum(observed * band_area_tes, axis=1)

fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, figsize=(7, 7.5))
# plotting order of the figure: R10, R20, R20 no dust, R50, R100, No scav
for name in ('rscav10', 'rscav20', 'rscav20_h2o', 'rscav50', 'rscav100', 'ref_wc'):
    k = runs.index(name)
    vapor_um = mtot[k] @ area_band / area_band.sum() * 1e3        # global mean, kg m-2 -> pr. um
    ice_um = icetot[k] @ area_band / area_band.sum() * 1e3
    ax1.plot(running_mean(ls_deg, smoothing_points), running_mean(vapor_um, smoothing_points), c=colors[name], lw=1.6, label=labels[name])
    ax2.plot(running_mean(ls_deg, smoothing_points), running_mean(ice_um, smoothing_points), c=colors[name], lw=1.6, label=labels[name])
ax1.plot(time_tes[my26] - 720, vapor_tes_global, c='k', ls=':', lw=2.5, label='TES MY26')
ax1.set_ylabel('Global mean water vapor (pr. $\\mu$m)')
ax2.set_ylabel('Global mean water ice (pr. $\\mu$m)')
ax2.set_xlabel('Solar longitude L$_s$ ($^\\circ$)')
ax2.set_xticks(np.arange(0, 361, 60)); ax2.set_xlim(0, 360)
for ax in (ax1, ax2):
    ax.tick_params(which='both', top=True, right=True, direction='in')
ax1.legend(ncol=2, fontsize=9, frameon=False)
# panel letter: lowercase bold, inside the panel at the top left (no extra white space between panels),
# on a light white box so that it stays readable over the data
ax1.text(0.02, 0.96, 'a', transform=ax1.transAxes, ha='left', va='top', fontweight='bold', fontsize=12,
        bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=1.5), zorder=10)
ax2.text(0.02, 0.96, 'b', transform=ax2.transAxes, ha='left', va='top', fontweight='bold', fontsize=12,
        bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=1.5), zorder=10)
fig.tight_layout()
plt.savefig('../figures/fig13_scavenging_vapor_ice.pdf')
