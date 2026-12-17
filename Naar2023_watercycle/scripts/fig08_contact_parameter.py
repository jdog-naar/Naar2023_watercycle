# Figure 8: temperature dependence of the contact parameter m of water ice nucleation on dust, and where the clouds
# of the REF run lie in temperature and altitude.
#
# Left axis: eight laws m(T) fitted on laboratory data (four linear, four hyperbolic tangent), and the constant value
# of Navarro et al. (2014). The law used in the model is "linear2": m = min(0.0044 T + 0.1831, 0.97).
# Right axis: cloud ice of the REF run in the (temperature, altitude) plane, for three cloud features. For each one,
# the contours enclose the smallest areas of the plane holding 75, 50 and 25 % of its ice mass (no smoothing:
# 1 K temperature classes, model layers). The shades get darker toward the core.
#
# Each cloud feature is taken over its whole season in REF (see extraction/extract_cloud_T_alt_saison.py).
#
# Input : data/cloud_ice_T_alt_REF_saison.nc (built on the cluster by extraction/extract_cloud_T_alt_saison.py)
# Output: figures/fig08_contact_parameter.pdf
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from netCDF4 import Dataset

plt.rcParams.update({'font.size': 14})

# ---------------------------------------------------------------- laws m(T)
def linear(T_K, m0, m1):
    return m0 * T_K + m1

def hyperb(T_K, m0, m1, m2, m3):
    return m2 + (m3 - m2) * np.tanh((T_K / m0) ** m1)

# Law used in the model: the linear law is capped at 0.97 (value adopted in the model, nuclea.F)
def m_model(T_K):
    return np.minimum(linear(T_K, 0.0044, 0.1831), 0.97)

temperature = np.arange(100, 300, 1)

# ---------------------------------------------------------------- cloud ice of the REF run
d = Dataset('../data/cloud_ice_T_alt_REF_saison.nc')
region_names = list(d.variables['region'][:])
T_bin_K = d.variables['T_bin_center'][:]
alt_km = d.variables['altitude_km'][:]                     # pseudo-altitude of the model layers
ice_T_z = d.variables['ice_mass'][:]                       # (region, 1 K class, layer), kg
d.close()

# numbers quoted in the text and in the answer to the reviewers: ice-weighted median temperature and mean m
for name, ice in zip(region_names, ice_T_z.sum(axis=2)):
    cumulative = ice.cumsum() / ice.sum()
    T50 = T_bin_K[cumulative.searchsorted(0.5)]
    m_mean = (ice * m_model(T_bin_K)).sum() / ice.sum()
    print(f'{name:20s} median cloud temperature {T50:.1f} K ; ice-weighted mean m(T) = {m_mean:.3f}')

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(figsize=(7.5, 5.5))
# one color per law: Paul Tol 'bright' (colorblind-safe), the colors of Figures 13 and 14; the law used in the model in black
ax.plot(temperature, linear(temperature, 0.0045, 0.1327), label='linear1', ls='--', c='#4477AA')
ax.plot(temperature, m_model(temperature), label='linear2 (in use)', ls='--', c='k', linewidth=3)
ax.plot(temperature, linear(temperature, 0.0045, 0.1387), label='linear3', ls='--', c='#228833')
ax.plot(temperature, linear(temperature, 0.0041, 0.122), label='linear4', ls='--', c='#CCBB44')
ax.plot(temperature, hyperb(temperature, 183.07, 7.21, 0.769, 0.995), label='hyperbolic1', ls='-.', c='#66CCEE')
ax.plot(temperature, hyperb(temperature, 147.74, 8.007, -0.471, 0.942), label='hyperbolic2', ls='-.', c='#EE6677')
ax.plot(temperature, hyperb(temperature, 158.284, 4.244, 0.469, 0.972), label='hyperbolic3', ls='-.', c='#AA3377')
ax.plot(temperature, hyperb(temperature, 144.21, 3.239, -0.698, 0.937), label='hyperbolic4', ls='-.', c='#BBBBBB')
ax.hlines(0.95, 120, 300, color='k', ls='--', alpha=0.5)
ax.annotate('Navarro 2014', (125, 0.96), alpha=0.5)
ax.set_xlim(120, 230)
ax.set_ylim(0.7, 1)
ax.set_xlabel('Temperature (K)')
ax.set_ylabel('Contact parameter')

# Clouds on a second vertical axis (altitude), drawn below the laws
ax_z = ax.twinx()
ax.set_zorder(ax_z.get_zorder() + 1)
ax.patch.set_visible(False)

colors = {'Aphelion Cloud Belt': '#0072B2', 'North polar hood': '#D55E00', 'South polar hood': '#009E73'}   # Okabe-Ito, colorblind-safe
styles = {'Aphelion Cloud Belt': '-', 'North polar hood': '--', 'South polar hood': ':'}   # one line style per cloud feature
fractions = [0.75, 0.5, 0.25]                              # share of the ice mass enclosed, from the edge to the core
opacities = [0.15, 0.32, 0.52]                 # one shade between two successive contours, darker inward
for r, name in enumerate(region_names):
    h = ice_T_z[r]
    # contour level enclosing a fraction p of the mass: sort the boxes from the densest, accumulate the mass,
    # and take the value of the box where the accumulated share reaches p
    sorted_h = np.sort(h.ravel())[::-1]
    cumulative = sorted_h.cumsum() / sorted_h.sum()
    levels = [sorted_h[cumulative.searchsorted(p)] for p in fractions] + [h.max() * 2]
    ax_z.contourf(T_bin_K, alt_km, h.T, levels=levels, colors=[to_rgba(colors[name], a) for a in opacities])
    ax_z.contour(T_bin_K, alt_km, h.T, levels=levels[:1], colors=[colors[name]], linewidths=1.6, linestyles=styles[name])
    ax_z.contour(T_bin_K, alt_km, h.T, levels=levels[1:-1], colors=[colors[name]], linewidths=1.0, linestyles=styles[name])

# label of each cloud feature, with the Ls window of the season used for it
labels = {'Aphelion Cloud Belt': ((197, 21), 'Aphelion Cloud Belt\n(L$_s$ 60\u2013140$^\\circ$)'),
          'North polar hood': ((121, 21), 'Northern polar hood\n(L$_s$ 150$^\\circ$ to 60$^\\circ$)'),
          'South polar hood': ((197, 2.5), 'Southern polar hood\n(L$_s$ 120\u2013220$^\\circ$)')}
for name in region_names:
    position, text = labels[name]
    ax_z.text(*position, text, color=colors[name], fontsize=10)
ax_z.set_ylim(0, 35)
ax_z.set_ylabel('Cloud altitude (km)')

# legend of the laws above the frame, so that it does not hide the clouds
legend_laws = ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.01), ncol=4, prop={'size': 9}, frameon=False)

# key of the shades: one column per cloud feature, ticks on the contours, labelled with the share of the mass they
# enclose; the top of the bar is the maximum
cax = ax.inset_axes([0.745, 0.25, 0.15, 0.18])
# one column per cloud feature, same order as the colors; rows from the edge (bottom) to the core (top)
key_image = np.array([[to_rgba(colors[name], a) for name in colors] for a in opacities])
cax.imshow(key_image, origin='lower', aspect='auto', extent=(0, 3, 0, 3))
cax.set_xticks([])
# the contours of each feature, with its own line style, on the boundaries between its shades
for i, name in enumerate(colors):
    for y, lw in ((0, 1.6), (1, 1.2), (2, 1.2)):
        cax.plot([i, i + 1], [y, y], color=colors[name], ls=styles[name], lw=lw, clip_on=False)
cax.set_xlim(0, 3); cax.set_ylim(0, 3)
cax.yaxis.tick_right()
cax.set_yticks([0, 1, 2], ['75 %', '50 %', '25 %'], fontsize=9)   # ticks on the contours, top of the bar = maximum
cax.tick_params(length=3, width=0.6)
for spine in cax.spines.values():
    spine.set_visible(False)
cax.set_title('Cloud mass\nenclosed (REF)', fontsize=9)

plt.savefig('../figures/fig08_contact_parameter.pdf', bbox_inches='tight', bbox_extra_artists=[legend_laws])
