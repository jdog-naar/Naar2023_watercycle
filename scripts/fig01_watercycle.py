# Figure 1: zonally averaged water vapor column and cloud opacity at 14:00 local time, for NAV14, REF and
# TES MY26 (panels a-f). The differences are in Figure 2 (fig02_watercycle_differences.py).
#
# Input : data/lt14_zonal_{NAV14,REF}.nc  (zonal mean at 14:00 local time, built by extraction/extract_lt14_zonal.py)
#         data/TES.SeasonalClimatology.nc (TES climatology; MY26 = time axis between 720 and 1080)
# Output: figures/fig01_watercycle.pdf
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt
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
vapor_levels = [0, 2.5, 5, 10, 15, 20, 30, 40, 50, 60, 70, 80, 90, 120, 130]   # pr. um
vapor_contours = [2, 5, 10, 15, 20, 30, 50, 80]
vapor_colors = ['DarkBlue', 'MediumBlue', 'b', 'DodgerBlue', 'DeepSkyBlue', 'Aqua', 'SpringGreen',
                'LightGreen', 'GreenYellow', 'Gold', 'Orange', 'OrangeRed', 'Red', 'Crimson']
tau_levels = [0., 0.025, 0.05, 0.075, 0.10, 0.12, 0.15, 0.17, 0.20, 0.50, 0.75, 1., 2., 3., 4., 5.]
tau_colors = ['Black', 'DarkMagenta', 'MediumBlue', 'RoyalBlue', 'CornflowerBlue', 'MediumTurquoise',
              'MediumSeaGreen', 'ForestGreen', 'LimeGreen', 'Lime', 'Yellow', 'Gold', 'OrangeRed', 'Red', 'Tomato']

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

fields_tes_grid = {}     # on the TES latitudes (2 deg)
for name in ('NAV14', 'REF'):
    d = Dataset('../data/lt14_zonal_%s.nc' % name)
    ls_model, lat_model = d.variables['Ls'][:], d.variables['latitude'][:]
    vapor_um = d.variables['mtot'][:] * 1e3     # kg m-2 -> pr. um
    tau = d.variables['tauTES'][:]
    d.close()
    fields_tes_grid[name] = [to_tes_ls_bins(vapor_um, ls_model, lat_model, lat_tes),
                             to_tes_ls_bins(tau, ls_model, lat_model, lat_tes)]
fields_tes_grid['TES'] = [vapor_tes, tau_tes]


# ---------------------------------------------------------------- figure layout (inches)
# Panels have the size of the 2 x 3 figure of the earlier version of the manuscript
width, height = 19 * (0.9 - 0.125) / 3.16, 9 * (0.88 - 0.11) / 2.1
x_panels = [1.0, 1.0 + width * 1.08]
bar_length, bar_thickness = 9 * 0.345, 19 * 0.01
gap = 0.45                           # between rows
bottom_margin, L = 1.75, x_panels[1] + width + 0.4      # room for the Ls axis and the color bar under the last row
y_panels = [bottom_margin + (2 - j) * (height + gap) for j in range(3)]
H = y_panels[0] + height + 0.45

fig = plt.figure(figsize=(L, H))
for k in (0, 1):    # k = 0: water vapor, k = 1: cloud opacity
    axes = [fig.add_axes([x_panels[k] / L, y / H, width / L, height / H]) for y in y_panels]
    # the model is drawn everywhere, TES only where observed
    for ax, name, title in zip(axes, ('NAV14', 'REF', 'TES'), ['NAV14', 'REF', 'TES MY26']):
        x = fields_tes_grid[name][k]
        if k == 0:
            c_abs = ax.contourf(ls_tes, lat_tes, x.T, levels=vapor_levels, colors=vapor_colors)
            cs = ax.contour(ls_tes, lat_tes, x.T, levels=vapor_contours, colors='white', linewidths=0.8)
            ax.clabel(cs, fontsize=12, inline=1, fmt='%2.0f')
        else:
            c_abs = ax.contourf(ls_tes, lat_tes, x.T, levels=tau_levels, colors=tau_colors + ['#ffd9d0'], extend='max')
        ax.set_title(title)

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

    ticks_abs = ([0, 5, 15, 30, 50, 70, 90, 130], [0, 0.05, 0.1, 0.15, 0.2, 0.75, 2, 4])[k]
    colorbar(c_abs, y_panels[2] - 0.8, ticks_abs, ('Water vapor (pr. $\\mu$m)', 'Cloud opacity (825 cm$^{-1}$)')[k], bar_length)

fig.savefig('../figures/fig01_watercycle.pdf', bbox_inches='tight')
