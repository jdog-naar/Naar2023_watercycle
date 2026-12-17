# Figure 9: zonally averaged water vapor column (top) and cloud opacity (bottom) at 14:00 local time
# for the three contact-parameter simulations: M95 (m = 0.95), MT (m(T)) and M97 (m = 0.97).
# The model is averaged in the 2-degree Ls bins of TES and interpolated onto the 2-degree TES latitudes,
# so that the panels have the same grid as Figure 1 (the TES observations themselves are not shown here).
#
# Input : data/contact_zonal.nc (built by extraction/extract_contact_zonal.py)
#         data/TES.SeasonalClimatology.nc (only for its Ls bins and latitudes)
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt
from netCDF4 import Dataset

# Levels and colors shared with Figure 1
vapor_levels = [0, 2.5, 5, 10, 15, 20, 30, 40, 50, 60, 70, 80, 90, 120, 130]   # pr. um
vapor_contours = [2, 5, 10, 15, 20, 30, 50, 80]
vapor_colors = ['DarkBlue', 'MediumBlue', 'b', 'DodgerBlue', 'DeepSkyBlue', 'Aqua', 'SpringGreen',
                'LightGreen', 'GreenYellow', 'Gold', 'Orange', 'OrangeRed', 'Red', 'Crimson']
tau_levels = [0., 0.025, 0.05, 0.075, 0.10, 0.12, 0.15, 0.17, 0.20, 0.50, 0.75, 1., 2., 3., 4., 5.]
tau_colors = ['Black', 'DarkMagenta', 'MediumBlue', 'RoyalBlue', 'CornflowerBlue', 'MediumTurquoise',
              'MediumSeaGreen', 'ForestGreen', 'LimeGreen', 'Lime', 'Yellow', 'Gold', 'OrangeRed', 'Red', 'Tomato']

# Ls bins and latitudes of TES (MY26 = time axis between 720 and 1080)
tes = Dataset('../data/TES.SeasonalClimatology.nc')
time_tes = np.array(tes.variables['time'][:])
ls_tes = time_tes[(time_tes > 720) & (time_tes < 1080)] - 720.
lat_tes = np.array(tes.variables['latitude'][:])
tes.close()

def to_tes_ls_bins(field, ls_model, lat_model):
    """ Mean of field(Ls, lat) in each 2-degree Ls bin of TES, then interpolation onto the TES latitudes
    (lat_model is descending, np.interp needs ascending values). """
    dls = ls_tes[1] - ls_tes[0]
    out = np.full((len(ls_tes), len(lat_tes)), np.nan)     # NaN (grey) where the model has no output in the bin
    for i in range(len(ls_tes)):
        in_bin = (ls_model >= ls_tes[i] - dls / 2.) & (ls_model < ls_tes[i] + dls / 2.)
        if in_bin.any():
            out[i, :] = np.interp(lat_tes, lat_model[::-1], field[in_bin].mean(axis=0)[::-1])
    return out

d = Dataset('../data/contact_zonal.nc')
run_names = list(d.variables['run'][:])
ls_model, lat_model = d.variables['Ls'][:], d.variables['latitude'][:]
mtot = d.variables['mtot'][:]
tau = d.variables['tauTES'][:]
d.close()
titles = {'M95': 'M95 ($m$ = 0.95)', 'MT': 'MT ($m = f(T)$)', 'M97': 'M97 ($m$ = 0.97)'}

fig, axes = plt.subplots(2, 3, figsize=(13, 6.5), sharex=True, sharey=True)
for i, name in enumerate(run_names):
    vapor_um = to_tes_ls_bins(mtot[i], ls_model, lat_model) * 1e3     # kg m-2 -> pr. um
    tau_825 = to_tes_ls_bins(tau[i], ls_model, lat_model)
    axes[0, i].set_title(titles[name])
    # panel letter: lowercase bold, top left, above the panel (there is room between the rows)
    axes[0, i].set_title('abc'[i], loc='left', fontweight='bold', fontsize=14)
    axes[1, i].set_title('def'[i], loc='left', fontweight='bold', fontsize=14)
    c1 = axes[0, i].contourf(ls_tes, lat_tes, vapor_um.T, colors=vapor_colors, levels=vapor_levels)
    cs = axes[0, i].contour(ls_tes, lat_tes, vapor_um.T, colors='white', levels=vapor_contours, linewidths=0.6)
    axes[0, i].clabel(cs, fontsize=7, inline=1, fmt='%2.0f')
    c2 = axes[1, i].contourf(ls_tes, lat_tes, tau_825.T, colors=tau_colors + ['#ffd9d0'], levels=tau_levels, extend='max')
    axes[1, i].set_xlabel('Solar longitude L$_s$ ($^\\circ$)')
    for k in (0, 1):
        axes[k, i].set_facecolor('0.85')          # grey: no model output in the bin
        axes[k, i].tick_params(which='both', top=True, right=True, direction='in')
axes[0, 0].set_xticks(np.arange(0, 361, 60)); axes[0, 0].set_xlim(0, 360)
axes[0, 0].set_yticks(np.arange(-90, 91, 45)); axes[0, 0].set_ylim(-90, 90)
for k in (0, 1):
    axes[k, 0].set_ylabel('Latitude ($^\\circ$)')
fig.subplots_adjust(left=0.07, right=0.89, bottom=0.1, top=0.94, wspace=0.08, hspace=0.12)
fig.colorbar(c1, cax=fig.add_axes([0.905, 0.535, 0.012, 0.405]), label='Water vapor (pr. $\\mu$m)')
fig.colorbar(c2, cax=fig.add_axes([0.905, 0.1, 0.012, 0.405]), label='Cloud opacity (825 cm$^{-1}$)')
plt.savefig('../figures/fig09_contact_parameter_maps.pdf')
