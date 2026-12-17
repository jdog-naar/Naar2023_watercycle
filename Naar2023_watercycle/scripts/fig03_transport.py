# Figure 3: northward transport of water (vapor + ice) across 75N, 67.5N, 30N and the equator.
#
# Method: water budget. The flux across a latitude is the time derivative of the total water
# (vapor + atmospheric ice + frost + perennial ice) located north of that latitude, smoothed over 20 sols.
# (The direct flux q v dp/g does not close the budget, so it is not used.)
# Positive = northward.
#
# Input : data/water_by_latitude.nc (water mass in each latitude band every 4 h; built by extraction/extract_transport_water.py)
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt
from netCDF4 import Dataset

d = Dataset('../data/water_by_latitude.nc')
run_names = list(d.variables['run'][:])
water_kg = d.variables['water_kg'][:]        # (run, time, latitude)
lat = d.variables['latitude'][:]             # 90 -> -90, 3.75 deg
Ls_deg = d.variables['Ls'][:]
d.close()

output_interval_s = 14795.8     # one output every 4 h = 1/6 sol (sol = 88775 s)
smoothing_points = 120          # 20 sols = 120 outputs
latitudes = [(75.0, '75°N'), (67.5, '67.5°N'), (30.0, '30°N'), (0.0, 'Equator')]
# Dashed: sensitivity to the contact parameter (M95, MT, M97); solid: NAV14 and REF
styles = {'M95': dict(color='#EE7733', ls=(0, (5, 1.5)), lw=1.5),
          'MT': dict(color='#228833', ls=(0, (5, 1.5)), lw=1.5),
          'M97': dict(color='#AA3377', ls=(0, (5, 1.5)), lw=1.5),
          'NAV14': dict(color='black', ls='-', lw=1.8),
          'REF': dict(color='#0077BB', ls='-', lw=1.8)}

fig, axes = plt.subplots(4, 1, figsize=(5.5, 7.4), sharex=True)
for i, (ax, (lat_target, lat_name)) in enumerate(zip(axes, latitudes)):
    # Fraction of each latitude band lying north of the target latitude: 1 for the bands to the north,
    # and the target band is cut in two, its northern half weighted by the area (sin(lat)).
    il = int(np.argmin(np.abs(lat - lat_target)))
    weight_north = np.zeros(len(lat))
    weight_north[:il] = 1.
    half_band = np.abs(lat[1] - lat[0]) / 2. * np.pi / 180.
    phi = lat[il] * np.pi / 180.
    weight_north[il] = (np.sin(phi + half_band) - np.sin(phi)) / (np.sin(phi + half_band) - np.sin(phi - half_band))

    for k, name in enumerate(run_names):
        water_north_kg = water_kg[k] @ weight_north
        # The year is not exactly periodic: remove the linear drift before smoothing (periodic smoothing),
        # put it back afterwards, so that the drift does not leak into the start and end of the year.
        drift = np.linspace(water_north_kg[0], water_north_kg[-1], len(water_north_kg))
        anomaly = water_north_kg - drift
        padded = np.concatenate([anomaly[-smoothing_points:], anomaly, anomaly[:smoothing_points]])
        smooth = np.convolve(padded, np.ones(smoothing_points), 'same')[smoothing_points:-smoothing_points] / smoothing_points
        flux_kg_s = np.gradient(smooth + drift, output_interval_s)
        ax.plot(Ls_deg[::12], flux_kg_s[::12] / 1e4, label=name, **styles[name])   # one point per 12 outputs (2 sols)

    ax.axhline(0, color='0.4', lw=0.6)
    ax.text(0.98, 0.06, lat_name, transform=ax.transAxes, fontsize=8, ha='right')
    # panel letter: lowercase bold, inside the panel at the top left (no extra white space between panels),
    # on a light white box so that it stays readable over the data
    ax.text(0.02, 0.96, 'abcd'[i], transform=ax.transAxes, ha='left', va='top', fontweight='bold', fontsize=9,
            bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=1.5), zorder=10)
    ax.set_ylabel('Northward flux\n($10^4$ kg s$^{-1}$)', fontsize=8)
    ax.tick_params(labelsize=7)

# legend in the order M95, MT, M97, NAV14, REF
axes[0].legend(ncol=5, fontsize=7.5, loc='lower center', bbox_to_anchor=(0.5, 1.0),
               frameon=False, handlelength=2.5, columnspacing=1.0)
axes[-1].set_xlim(0, 360); axes[-1].set_xticks(range(0, 361, 30))
axes[-1].set_xlabel('Solar longitude $L_S$ (°)', fontsize=8)
fig.tight_layout(h_pad=0.3)
fig.savefig('../figures/fig03_transport.pdf')
