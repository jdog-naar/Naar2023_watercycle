# Figure 12: surface ice on the north polar cap.
# (a) net annual budget of surface ice (perennial ice + frost) on the cells of the perennial cap
# (b) maximum accumulation of seasonal frost since the beginning of the year
# (c) evolution of the frost in the three grid cells outlined in (b)
# Run: diag_temoin.nc (= lh.nc, the LH run with uniform albedo 0.33), year 1 of its 10-year series.
#
# Input : data/north_polar_frost.nc (north of 67.5N; built by extraction/extract_polar_frost.py)
#         data/mars_surface_albedo.nc (map background contours)
# Run from the scripts/ directory.
import numpy as np
import cmocean
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
from netCDF4 import Dataset
from matplotlib import patheffects
plt.rcParams['font.size'] = 17      # 17-inch figure reduced to the text width

d = Dataset('../data/north_polar_frost.nc')
ls = np.array(d.variables['Ls'][:])
lat, lon = np.array(d.variables['latitude'][:]), np.array(d.variables['longitude'][:])
frost = np.array(d.variables['h2o_ice_s'][:])                       # frost (kg m-2)
ice = np.array(d.variables['watercap'][:]) + frost                  # perennial ice + frost (kg m-2)
area_m2 = np.array(d.variables['aire'][:])
cap = np.array(d.variables['cap_mask'][:]) > 0.5                    # cells of the perennial cap
d.close()
s = Dataset('../data/mars_surface_albedo.nc')
lat_map, lon_map, albedo_map = s.variables['latitude'][:], s.variables['longitude'][:], s.variables['albedo'][:]
s.close()

# (a) annual budget: mean of the last 6 outputs (1 sol) minus mean of the first 6 outputs, in kg m-2 yr-1 = mm yr-1
budget = np.ma.masked_where(~cap, ice[-6:].mean(axis=0) - ice[:6].mean(axis=0))
print('total budget (1e11 kg):', (budget * area_m2)[:, :-1].sum() / 1e11)      # without the 65th longitude (duplicate)
# (b) maximum accumulation since the beginning of the year, before Ls ~158 (first 2000 outputs)
accumulation = np.ma.masked_where(~cap, np.max(frost[:2000] - frost[0], axis=0))

# The three grid cells studied in panel (c): an outlying cell of the cap, a cell of the outer cap and a cell of the inner cap
cells = [(np.where(lat <= 75)[0][0], np.where(lon >= 101.2)[0][0], 'Outlier'),
          (np.where(lat <= 82.5)[0][0], np.where(lon >= 0)[0][0], 'Outer cap'),
          (np.where(lat <= 87.5)[0][0], np.where(lon >= -55)[0][0], 'Inner cap')]
colors = ['C0', 'C1', 'C2']

proj = ccrs.NorthPolarStereo(central_longitude=0)
r70 = abs(proj.transform_point(0, 72, ccrs.PlateCarree())[1])     # square map tangent to the 72N parallel
dlon, dlat = lon[1] - lon[0], lat[0] - lat[1]
lon_b = np.append(lon[:-1] - dlon / 2, lon[-2] + dlon / 2)        # the 65th longitude duplicates the first
lat_b = np.clip(np.append(lat + dlat / 2, lat[-1] - dlat / 2), -90, 90)
corners = proj.transform_points(ccrs.PlateCarree(), *np.meshgrid(lon_b, lat_b))   # cell corners projected by hand
halo = [patheffects.withStroke(linewidth=6, foreground='w')]


def draw_map(rect, rect_cb, field, cmap, vmin, vmax, label, letter, title):
    ax = fig.add_axes(rect, projection=proj)
    ax.set_extent([-r70, r70, -r70, r70], crs=proj)
    mesh = ax.pcolormesh(corners[..., 0], corners[..., 1], field[:, :-1], cmap=cmap, vmin=vmin, vmax=vmax)
    ax.contour(lon_map, lat_map, albedo_map, np.arange(0, 1, 0.25), colors='black', alpha=0.5, linewidths=2, transform=ccrs.PlateCarree())
    ax.gridlines(xlocs=lon_b, ylocs=lat_b, color='k', alpha=0.8, linewidth=0.5, linestyle=':')   # edges of the model grid cells
    cb = fig.colorbar(mesh, cax=fig.add_axes(rect_cb), extend='both', label=label)
    cb.ax.minorticks_off()
    cb.solids.set_rasterized(False)   # vector colorbar (matplotlib rasterizes it by default)
    for la in (75, 80):
        ax.text(-62, la, '%d$^\\circ$N' % la, transform=ccrs.PlateCarree(), ha='center', va='center', fontsize=13, path_effects=halo, zorder=6)
    for lo, txt in ((0, '0$^\\circ$'), (45, '45$^\\circ$E'), (90, '90$^\\circ$E'), (135, '135$^\\circ$E'), (180, '180$^\\circ$'),
                    (-135, '135$^\\circ$W'), (-90, '90$^\\circ$W'), (-45, '45$^\\circ$W')):
        ax.text(lo, 72.9, txt, transform=ccrs.PlateCarree(), ha='center', va='center', fontsize=13, path_effects=halo, zorder=6)
    ax.set_title(title, fontsize=20)
    ax.set_title(letter, loc='left', fontweight='bold', fontsize=20)   # lowercase bold, top left, as in Figures 1 and 2
    return ax


fig = plt.figure(figsize=(17, 13.5))
fig.suptitle('Simulation LH', fontsize=21, x=0.45, y=1.0)   # centered between the centers of the two maps (0.20 and 0.70)
draw_map([0.0, 0.47, 0.40, 0.47], [0.40, 0.49, 0.012, 0.43], budget, 'bwr', -2, 2, 'Annual ground ice budget (mm yr$^{-1}$)', 'a', 'Yearly')
ax = draw_map([0.5, 0.47, 0.40, 0.47], [0.90, 0.49, 0.012, 0.43], accumulation, cmocean.cm.dense, 0, 1, 'Max. frost accumulation (kg m$^{-2}$)', 'b', 'Seasonal')
# outline each cell studied in (c) and point to it with an arrow of the color of its curve in (c)
for (i, j, _), c in zip(cells, colors):
    la0, la1 = lat[i] - dlat / 2, min(lat[i] + dlat / 2, 90)
    lo0, lo1 = lon[j] - dlon / 2, lon[j] + dlon / 2
    arc = np.linspace(lo0, lo1, 20)
    ax.plot(np.concatenate([arc, [lo1, lo1], arc[::-1], [lo0, lo0]]), np.concatenate([[la0] * 20, [la0, la1], [la1] * 20, [la1, la0]]),
            c=c, lw=4.5, transform=ccrs.PlateCarree(), zorder=5)
    xy = proj.transform_points(ccrs.PlateCarree(), np.array([lo0, lo1, lo0, lo1]), np.array([la0, la0, la1, la1]))
    x_m, y_bottom = xy[:, 0].mean(), xy[:, 1].min()
    if c == 'C2':   # inner cell: diagonal arrow from the left, outside the colored cells
        head, tail = (xy[:, 0].min() - 0.02 * r70, y_bottom - 0.02 * r70), (xy[:, 0].min() - 0.2 * r70, y_bottom - 0.2 * r70)
    else:
        head, tail = (x_m, y_bottom - 0.03 * r70), (x_m, y_bottom - 0.25 * r70)
    arrow = ax.annotate('', xy=head, xytext=tail,
                        arrowprops=dict(arrowstyle='-|>', color=c, lw=3, mutation_scale=25, shrinkA=0, shrinkB=0), zorder=6)
    arrow.arrow_patch.set_path_effects([patheffects.withStroke(linewidth=4.2, foreground='k'), patheffects.Normal()])   # thin black outline

ax3 = fig.add_axes([0.07, 0.05, 0.86, 0.33])
for (i, j, name), c in zip(cells, colors):
    ax3.plot(ls, frost[:, i, j] - frost[0, i, j], c=c, lw=3, label='%s : (%g;%g)' % (name, lat[i], lon[j]))
ax3.set_ylabel('Frost variation (kg m$^{-2}$)')
ax3.set_xlabel('Solar Longitude ($^\\circ$)')
ax3.set_xlim(0, 360)
ax3.set_xticks([0, 60, 120, 180, 240, 300, 360])
ax3.legend(loc='center right', bbox_to_anchor=(1, 0.6))
ax3.grid(True)
ax3.set_title('c', loc='left', fontweight='bold', fontsize=20)
plt.savefig('../figures/fig12_polar_frost.pdf', bbox_inches='tight')
