# Figure 2: differences of the fields of Figure 1 (zonal means at 14:00 local time). Panels a-b: REF - TES MY26,
# only where TES observes; panels c-d: REF - NAV14 everywhere, with the region observed by TES outlined in grey.
# Differences are computed on the model latitudes (3.75 deg): TES is averaged onto them, weighted by area.
#
# Input : data/lt14_zonal_{NAV14,REF}.nc  (zonal mean at 14:00 local time, built by extraction/extract_lt14_zonal.py)
#         data/TES.SeasonalClimatology.nc (TES climatology; MY26 = time axis between 720 and 1080)
# Output: figures/fig02_watercycle_differences.pdf
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt
import cmocean
from netCDF4 import Dataset

# Plot style of the manuscript (thick axes, inward ticks on all sides, minor ticks)
plt.rcParams.update({'font.size': 15, 'axes.linewidth': 2,
                     'xtick.major.size': 6, 'xtick.major.width': 2, 'xtick.minor.visible': True,
                     'xtick.minor.size': 1, 'xtick.minor.width': 1.5, 'xtick.direction': 'in',
                     'xtick.top': True, 'xtick.major.pad': 6,
                     'ytick.major.size': 6, 'ytick.major.width': 2, 'ytick.minor.visible': True,
                     'ytick.minor.size': 4, 'ytick.minor.width': 1.5, 'ytick.direction': 'in',
                     'ytick.right': True, 'ytick.major.pad': 6})

# ---------------------------------------------------------------- levels and colors
ls_label = [0, 60, 120, 180, 240, 300, 360]
# Difference levels: as many classes on each side of 0, up to the polar-night values
tau_diff_abs = [0.025, 0.05, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3]
diff_levels = ([-30, -20, -15, -10, -5, -2, -1, 1, 2, 5, 10, 15, 20, 30],        # vapor (pr. um)
               [-x for x in tau_diff_abs[::-1]] + tau_diff_abs)                  # opacity
# Vapor differences: blues (deficit) and reds (excess), darker away from 0
reds = ['#fee8b0', '#fdc675', '#fc8d4a', '#e8432e', '#b30026', '#7a0060', '#2d0040']
blues = ['#d4ecf7', '#a3d3ea', '#6aaed6', '#3b82c0', '#1f56a0', '#123a7a', '#08204d']
pick = np.linspace(0, 6, len(diff_levels[0]) // 2).round().astype(int)
diff_colors_vapor = [blues[i] for i in pick[::-1]] + ['white'] + [reds[i] for i in pick]
# Opacity differences: cmocean ice (deficit) and matter (excess), without their palest end (too close to the white center)
diff_colors_tau = (list(cmocean.cm.ice_r(np.linspace(0.08, 1, 10)))[::-1] + ['white']
                   + list(cmocean.cm.matter(np.linspace(0.08, 1, 10))))
diff_colors = [diff_colors_vapor, diff_colors_tau]

# ---------------------------------------------------------------- TES MY26 (Ls, latitude), 14:00 local time
tes = Dataset('../data/TES.SeasonalClimatology.nc')
time_tes = np.array(tes.variables['time'][:])
lat_tes = np.array(tes.variables['latitude'][:])
my26 = (time_tes > 720) & (time_tes < 1080)
ls_tes = time_tes[my26] - 720.      # time axis = Ls + 720 for MY26
vapor_tes = np.ma.filled(np.ma.masked_invalid(tes.variables['water'][my26, :, 0]).astype(float), np.nan)    # pr. um
tau_tes = np.ma.filled(np.ma.masked_invalid(tes.variables['tauice'][my26, :, 0]).astype(float), np.nan)
tes.close()

# ---------------------------------------------------------------- models: average in the 2-degree Ls bins of TES
def to_tes_ls_bins(field, ls_model, lat_model, lat_out):
    """ Mean of field(sol, lat) in each Ls bin of TES, then interpolation onto latitudes lat_out
    (lat_model is descending in the files, np.interp needs ascending values). """
    dls = ls_tes[1] - ls_tes[0]
    out = np.full((len(ls_tes), len(lat_out)), np.nan)    # NaN (grey) where the model has no output in the bin
    for i in range(len(ls_tes)):
        in_bin = (ls_model >= ls_tes[i] - dls / 2.) & (ls_model < ls_tes[i] + dls / 2.)
        if in_bin.any():
            out[i, :] = np.interp(lat_out, lat_model[::-1], field[in_bin].mean(axis=0)[::-1])
    return out

fields_model_grid = {}   # on the model latitudes (3.75 deg)
for name in ('NAV14', 'REF'):
    d = Dataset('../data/lt14_zonal_%s.nc' % name)
    ls_model, lat_model = d.variables['Ls'][:], d.variables['latitude'][:]
    lat_model_ascending = lat_model[::-1]
    vapor_um = d.variables['mtot'][:] * 1e3     # kg m-2 -> pr. um
    tau = d.variables['tauTES'][:]
    d.close()
    fields_model_grid[name] = [to_tes_ls_bins(vapor_um, ls_model, lat_model, lat_model_ascending),
                               to_tes_ls_bins(tau, ls_model, lat_model, lat_model_ascending)]
lat_model = lat_model_ascending

# TES on the model latitudes: area-weighted mean of the 2-degree TES bins overlapping each model cell.
# A model cell is kept as soon as at least one TES bin that touches it is observed.
sin_lat = lambda x: np.sin(np.clip(x, -90, 90) * np.pi / 180.)    # polar cells stop at the pole
dlat = lat_model[1] - lat_model[0]
top = np.minimum.outer(lat_model + dlat / 2, lat_tes + 1)
bottom = np.maximum.outer(lat_model - dlat / 2, lat_tes - 1)
common_area = np.where(top > bottom, sin_lat(top) - sin_lat(bottom), 0.)     # (model lat, TES lat), area ~ sin(lat)
fields_model_grid['TES'] = []
for x in (vapor_tes, tau_tes):
    observed_area = np.isfinite(x).astype(float) @ common_area.T
    summed = np.nan_to_num(x) @ common_area.T
    fields_model_grid['TES'].append(np.where(observed_area > 0, summed / np.where(observed_area > 0, observed_area, 1.), np.nan))

# ---------------------------------------------------------------- figure layout (inches)
# Panels have the size of the 2 x 3 figure of the earlier version of the manuscript
width, height = 19 * (0.9 - 0.125) / 3.16, 9 * (0.88 - 0.11) / 2.1
x_panels = [1.0, 1.0 + width * 1.08]
bar_length, bar_thickness = 9 * 0.345, 19 * 0.01
gap = 0.45                           # between rows
bottom_margin, L = 1.75, x_panels[1] + width + 0.4      # room for the Ls axis and the color bar under the last row
y_panels = [bottom_margin + (1 - j) * (height + gap) for j in range(2)]
H = y_panels[0] + height + 0.45

fig = plt.figure(figsize=(L, H))
for k in (0, 1):    # k = 0: water vapor, k = 1: cloud opacity
    axes = [fig.add_axes([x_panels[k] / L, y / H, width / L, height / H]) for y in y_panels]
    seen_by_tes = np.isfinite(fields_model_grid['TES'][k])
    delta_ref_tes = np.where(seen_by_tes, fields_model_grid['REF'][k] - fields_model_grid['TES'][k], np.nan)
    delta_ref_nav = fields_model_grid['REF'][k] - fields_model_grid['NAV14'][k]
    levels = diff_levels[k]
    c_diff = axes[0].contourf(ls_tes, lat_model, delta_ref_tes.T, levels=levels, colors=diff_colors[k], extend='both')
    axes[0].set_title('[REF $-$ TES MY26]')
    axes[1].contourf(ls_tes, lat_model, delta_ref_nav.T, levels=levels, colors=diff_colors[k], extend='both')
    # level 0.999: the contour goes through the last observed points, like the edge of the masked row above
    axes[1].contour(ls_tes, lat_model, seen_by_tes.T.astype(float), levels=[0.999], colors='0.5', linewidths=1.5)
    axes[1].set_title('[REF $-$ NAV14]')   # brackets: difference between models, not restricted to the TES coverage

    for j, ax in enumerate(axes):
        ax.set_facecolor('0.85')     # grey: no data
        ax.set(xlim=(0, 360), xticks=ls_label, ylim=(-90, 90), yticks=np.arange(-90, 91, 45))
        ax.tick_params(which='both', top=True, right=True, labelbottom=(ax is axes[-1]), labelleft=(k == 0))
        if k == 0:
            ax.set_ylabel('Latitude ($^\\circ$)')
        # panel letters in reading order: a, b on row 1, c, d on row 2...
        ax.text(0.02, 1 + 6 / 72 / height, 'abcdef'[2 * j + k], transform=ax.transAxes, ha='left',
                va='baseline', fontsize=17, fontweight='bold')
    axes[-1].set_xlabel('Solar longitude L$_s$ ($^\\circ$)')

    # horizontal colorbar centered under the column
    def colorbar(mappable, y_top, ticks, label, length, tilted=False):
        cax = fig.add_axes([(x_panels[k] + (width - length) / 2) / L, (y_top - bar_thickness) / H, length / L, bar_thickness / H])
        cb = fig.colorbar(mappable, cax=cax, orientation='horizontal', label=label)
        cb.set_ticks(ticks, labels=[('%g' % t).replace('-', '\u2212') for t in ticks])
        cb.ax.minorticks_off()
        cb.ax.tick_params(labelsize=12)
        if tilted:    # crowded tick labels at 45 degrees
            plt.setp(cb.ax.get_xticklabels(), rotation=45, ha='right', rotation_mode='anchor', fontsize=10.5)
            cb.ax.xaxis.set_label_coords(0.5, -3.6)

    m = len(levels) // 2
    ticks_diff = levels if k == 0 else levels[:m][::-1][::2][::-1] + levels[m:][::2]   # opacity: one level out of two
    colorbar(c_diff, y_panels[1] - 0.8, ticks_diff,
             ('$\\Delta$ water vapor (pr. $\\mu$m)', '$\\Delta$ cloud opacity (825 cm$^{-1}$)')[k], width, tilted=True)

fig.savefig('../figures/fig02_watercycle_differences.pdf', bbox_inches='tight')
