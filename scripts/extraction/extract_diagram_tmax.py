# Extraction for figure 7: for each of the 36 1D runs (farm of runs simu1 ... simu36), maximum surface temperature
# reached before the surface water ice has fully sublimated, and day (sol) of the ice disappearance.
#
# Input : simuN/diagfi.nc (1D model, 48 outputs per sol, 1400 sols), indexarray.txt (line N = code of the
#         parameters of simuN, built by make_index.py), parameters_value.txt (meaning of the codes).
# Output: ../../data/diagram_tmax.csv (one line per run)
import numpy as np
from netCDF4 import Dataset

input_dir = '/Users/jnaar/Documents/These/Code/farm_1d_slopes_final/'     # authors' local copy of the farm of 1D runs
n_runs = 36

# Meaning of the codes of indexarray.txt (columns used: 0 latent heat, 2 frost albedo, 7 thermal inertia, 8 wind),
# from parameters_value.txt: the first value listed is code 1, the second code 2, etc.
latent_heat = {1: 'True', 2: 'False'}
frost_albedo = {1: 0.35, 2: 0.4, 3: 0.3}
thermal_inertia = {1: 240, 2: 400}               # SI
wind_m_s = {1: 2.5, 2: 5, 3: 10}
index = np.loadtxt(input_dir + 'indexarray.txt', dtype=int)

outputs_per_sol = 48
first_output = 900 * outputs_per_sol             # the first 900 sols are the spin-up
last_output = first_output + 195 * outputs_per_sol

lines = ['run,latent_heat,frost_albedo,thermal_inertia_SI,wind_m_s,ice_disappearance_sol,tmax_K']
for i in range(n_runs):
    d = Dataset(input_dir + 'simu' + str(i + 1) + '/diagfi.nc')
    tsurf_K = d.variables['tsurf'][first_output:last_output]
    ice_kg_m2 = d.variables['h2o_ice_s'][first_output:last_output]
    d.close()
    # first output where the surface ice is below 1e-6 kg/m2 (= fully sublimated); if it never happens in the window,
    # the whole window (195 sols) is kept for the maximum and the day is set to 200 (outside of the plotted range)
    below = np.where(ice_kg_m2 < 1e-6)[0]
    n_ice_outputs = below[0] if len(below) > 0 else 200 * outputs_per_sol
    tmax_K = tsurf_K[:n_ice_outputs].max()
    ice_disappearance_sol = n_ice_outputs / outputs_per_sol
    row = index[i]
    lines.append(f'{i + 1},{latent_heat[row[0]]},{frost_albedo[row[2]]},{thermal_inertia[row[7]]},{wind_m_s[row[8]]},'
                 f'{ice_disappearance_sol:.6f},{tmax_K:.4f}')
    print(lines[-1])

open('../../data/diagram_tmax.csv', 'w').write('\n'.join(lines) + '\n')
