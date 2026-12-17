# Figure 7: 1D experiments on the sublimation of a surface water ice layer (frost). For each of the 36 runs, maximum
# surface temperature reached before the ice has fully sublimated, versus the day of the ice disappearance.
# Each run is one marker: edge colour = latent heat (blue: on, red: off), face = frost albedo,
# size = thermal inertia, shape = wind speed.
#
# Input : data/diagram_tmax.csv (built by extraction/extract_diagram_tmax.py from the 1D runs)
# Run from the scripts/ directory.
import numpy as np
import matplotlib.pyplot as plt

# Plot style of the manuscript
plt.rcParams.update({'font.size': 16, 'axes.linewidth': 2,
                     'xtick.major.size': 6, 'xtick.major.width': 2, 'xtick.minor.visible': True,
                     'xtick.minor.size': 1, 'xtick.minor.width': 1.5, 'xtick.direction': 'in',
                     'xtick.top': True, 'xtick.minor.top': True, 'xtick.major.top': True, 'xtick.major.pad': 6,
                     'ytick.major.size': 6, 'ytick.major.width': 2, 'ytick.minor.visible': True,
                     'ytick.minor.size': 4, 'ytick.minor.width': 1.5, 'ytick.direction': 'in',
                     'ytick.right': True, 'ytick.major.pad': 6})

# ---------------------------------------------------------------- data
table = np.genfromtxt('../data/diagram_tmax.csv', delimiter=',', names=True, dtype=None, encoding='utf-8')

# Graphic code of each parameter value
edge_color = {True: 'b', False: 'r'}                        # latent heat
face_color = {0.35: 'grey', 0.4: 'None', 0.3: 'black'}          # frost albedo
marker_size = {240: 300, 400: 1100}                             # thermal inertia (SI)
marker_shape = {2.5: 's', 5.0: '^', 10.0: 'o'}                  # wind speed (m/s)

fig, ax = plt.subplots(1, 1, figsize=(12, 7))

# Melting temperature of water, as a reference
ax.hlines(273.15, xmin=0, xmax=100, color='k', ls='--', alpha=0.4)
ax.annotate('273.15 K : melting', (50, 274), alpha=0.4)
ax.annotate('temperature of water', (50, 271.5), alpha=0.4)

for run in table:
    ax.scatter(run['ice_disappearance_sol'], run['tmax_K'],
               facecolor=face_color[float(run['frost_albedo'])], edgecolor=edge_color[bool(run['latent_heat'])],
               marker=marker_shape[float(run['wind_m_s'])], s=marker_size[int(run['thermal_inertia_SI'])], linewidth=5)
ax.set_xlabel('Day of ice disappearance (sol)')
ax.set_ylabel('Maximum surface temperature (K)')
ax.set_xlim((0, 73))
ax.set_ylim((245, 277))

# ---------------------------------------------------------------- legends: invisible dummy points outside the axes
# (placed at (1, 1), outside of the plotted range) are used as legend handles
ro1 = ax.scatter(1, 1, facecolor='None', edgecolor='r', marker='o', s=300, linewidth=5)
bo1 = ax.scatter(1, 1, facecolor='None', edgecolor='b', marker='o', s=300, linewidth=5)
bo2 = ax.scatter(1, 1, facecolor='None', edgecolor='b', marker='o', s=1100, linewidth=5)
bo3 = ax.scatter(1, 1, facecolor='grey', edgecolor='b', marker='o', s=300, linewidth=5)
bo4 = ax.scatter(1, 1, facecolor='black', edgecolor='b', marker='o', s=300, linewidth=5)
bt1 = ax.scatter(1, 1, facecolor='None', edgecolor='b', marker='^', s=300, linewidth=5)
bs1 = ax.scatter(1, 1, facecolor='None', edgecolor='b', marker='s', s=300, linewidth=5)
titre = ax.scatter(1, 1, facecolor='None', edgecolor='b', marker='s', s=0, linewidth=0)    # empty handle for the titles

legend1 = ax.legend([titre, titre, ro1, bo1, bo1, bo2],
                     ['Latent heat', 'Thermal Inertia', 'False', '240', 'True', '400'],
                     markerfirst=True, ncol=3, loc='upper left', bbox_to_anchor=(-0.1, -0.12), frameon=False,
                     labelspacing=0.8, handletextpad=0.5, fontsize=14)
ax.add_artist(legend1)       # keep the first legend when the second one is created
legend2 = ax.legend([titre, titre, bo1, bo1, bo3, bt1, bo4, bs1],
                     ['Ice albedo', 'Wind (m.s$^{-1}$)', '0.4', '10', '0.35', '5', '0.3', '2.5'],
                     markerfirst=True, ncol=4, loc='upper left', bbox_to_anchor=(0.4, -0.12), frameon=False,
                     labelspacing=0.8, handletextpad=0.5, fontsize=14)

plt.savefig('../figures/fig07_diagram_tmax.pdf', bbox_inches='tight')
