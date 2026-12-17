# Data and scripts for the figures of "Water cycle on present-day Mars" (Naar et al., revision V5)

Each figure of the paper is produced by one script in `scripts/` (flat scripts, no classes, no
configuration file). They read the NetCDF files in `data/` (reduced model outputs and observations) with relative
paths, and write the PDF in `figures/`. **Run them from the `scripts/` directory.**

## Figures

| Paper figure | Script | Data (`data/`) | Model runs (see table below) |
|---|---|---|---|
| 1 (`fig01_watercycle.pdf`, panels a-f) | `fig01_watercycle.py` | `lt14_zonal_NAV14.nc`, `lt14_zonal_REF.nc`, `TES.SeasonalClimatology.nc` | NAV14, REF |
| 2 (`fig02_watercycle_differences.pdf`, panels a-d) | `fig02_watercycle_differences.py` | same as Figure 1 | NAV14, REF |
| 3 (`fig03_transport.pdf`) | `fig03_transport.py` | `water_by_latitude.nc` | M95, MT, M97 (2024 set), NAV14, REF |
| 4 (`fig04_saturation_ratio.pdf`) | `fig04_saturation_ratio.py` | `saturation_zonal.nc` | October 2022 simulation (see notes) |
| 5 (`fig05_latent_heat_1d.pdf`, 1D latent heat experiments) | **not provided** | | |
| 6 (`fig06_vapor_latent_heat.pdf`) | `fig06_vapor_latent_heat.py` | `lh_nolh_vapor_zonal.nc`, `TES.SeasonalClimatology.nc` | LH, NOLH (years 6-10) |
| 7 (`fig07_diagram_tmax.pdf`, 1D experiments) | `fig07_diagram_tmax.py` | `diagram_tmax.csv` | 36 1D runs (see notes) |
| 8 (`fig08_contact_parameter.pdf`: contact parameter laws, and REF cloud ice in temperature and altitude on a second axis) | `fig08_contact_parameter.py` | `cloud_ice_T_alt_REF_saison.nc` | REF |
| 9 (`fig09_contact_parameter_maps.pdf`) | `fig09_contact_parameter_maps.py` | `contact_zonal.nc`, `TES.SeasonalClimatology.nc` | M95, MT, M97 (2021 set) |
| 10 (`fig10_acs_profiles.pdf`) | `fig10_acs_profiles.py` | `acs_profiles/`, `acs_model_{ref_wc,nava_wc}_{MO,EV}.nc` | CTRL, NAV14 |
| 11 (`fig11_albedo_schematic.png`) | none: a drawing (schematic), copied as is into `figures/` | | |
| 12 (`fig12_polar_frost.pdf`) | `fig12_polar_frost.py` | `north_polar_frost.nc`, `mars_surface_albedo.nc` | LH (`diag_temoin.nc`), year 1 |
| 13 (`fig13_scavenging_vapor_ice.pdf`) | `fig13_scavenging_vapor_ice.py` | `scavenging_vapor_zonal.nc`, `TES.SeasonalClimatology.nc` | CTRL, SC10, SC20, SC20 (ice only), SC50, SC100 |
| 14 (`fig14_scavenging_deposits.pdf`) | `fig14_scavenging_deposits.py` | `scavenging_deposits.nc` | SC10, SC20, SC20 (ice only), SC100 |

Each script writes the figure with its own name (`figNN_name.py` -> `figures/figNN_name.pdf`).

Missing figure 5: the simulation results (1D latent heat experiments) were not found in the working directories when the package
was prepared. They have to be added by the authors.

## Regenerate everything

```
cd scripts
for f in fig*.py; do python $f; done
```

Takes about 1 minute in total.

## Where the reduced data come from

The files in `data/` are small subsets of the model outputs (diagfi files of the Mars PCM, 4-hourly output,
64x48 grid, 26 levels, 1 year = 4014 outputs). The scripts in `scripts/extraction/` produced them from the
full outputs; they are provided for transparency and need the full outputs, which are not part of this package.

| Reduced file | Extraction script | Full output (cluster spirit, `/data/jnaar/july2022/`) |
|---|---|---|
| `lt14_zonal_{NAV14,REF}.nc` | `extract_lt14_zonal.py` | `refsimus/navarro_wc.nc`, `refsimus/diagfi10.nc` (mtot, tauTES) |
| `water_by_latitude.nc` | `extract_transport_water.py` (input produced by `extraction_transport_spirit.py`) | `reviews_concats/{m095,full,m097}.nc` (M95, MT, M97 of 2024), `refsimus/navarro_wc.nc`, `refsimus/diagfi10.nc` |
| `saturation_zonal.nc` | `extract_saturation_zonal.py` | `saturation/satu_LT6.nc`, `satu_LT12.nc` |
| `lh_nolh_vapor_zonal.nc` | `extract_lh_global_vapor.py` | `latent_heat/mtot_lh.nc`, `latent_heat/mtot_nolh.nc` (10-year runs) |
| `contact_zonal.nc` | `extract_contact_zonal.py` | `concat_present_day_WC/{m095,temp_dep_m,m097}.nc` (2021 set, already at 14:00 local time) |
| `acs_model_*.nc`, `acs_profiles/` | `extract_acs_subset.py` | `ACS_extrait_fig/` (extracts of `refsimus/ref_wc.nc` = CTRL and `refsimus/navarro_wc.nc` = NAV14) |
| `north_polar_frost.nc`, `mars_surface_albedo.nc` | `extract_polar_frost.py` | `diag_temoin.nc` (= `lh.nc`), `givre_extrait_fig/`, `surface_mars.nc`, water cap mask `wloc.nc` |
| `scavenging_vapor_zonal.nc` | `extract_scavenging_vapor.py` | `scavenging_bierj_extrait_fig/*_vap.nc` (runs rscav10, 20, 20_h2o, 50, 100; CTRL = `refsimus/ref_wc.nc`) |
| `scavenging_deposits.nc` | `extract_scavenging_deposits.py` | `scavenging_bierj_extrait_fig/*_fig.nc` |
| `diagram_tmax.csv` | `extract_diagram_tmax.py` | farm of 1D runs `farm_1d_slopes_final/simu1 ... simu36` (`diagfi.nc`), codes of the parameters in `indexarray.txt` / `parameters_value.txt` |
| `cloud_ice_T_alt_REF_saison.nc` | `extract_cloud_T_alt_saison.py` | `refsimus/diagfi10.nc` (REF); cloud ice mass per 1 K temperature class and model layer, for the ACB (Ls 60-140) and each polar hood over its whole season (north Ls 150 to 60, south Ls 120-220) |
| `TES.SeasonalClimatology.nc` | copy | TES seasonal climatology (Smith 2004), MY26 = time axis 720-1080 |

`solar_longitude.py` (Ls from the sol number, same algorithm as the model) is used by several extraction scripts.

## Simulations

| Name in the paper | Output file | Description |
|---|---|---|
| NAV14 | `refsimus/navarro_wc.nc` | Navarro et al. (2014) configuration, 15 min time step, m = 0.95, albedo 0.35 |
| REF | `refsimus/diagfi10.nc` (= `ap32f5t05.nc`) | 7.5 min, m(T), albedo 0.35 (frost) / 0.32 (perennial ice) |
| CTRL | `refsimus/ref_wc.nc` | As REF with uniform albedo 0.33 |
| M95, MT, M97 | 2021 set: `concat_present_day_WC/` (figure 9); 2024 set: `reviews_concats/` (figure 3, where MT also includes frost metamorphism, threshold 0.05 kg m-2) | contact parameter m = 0.95, m(T), 0.97 |
| LH, NOLH | `latent_heat/mtot_lh.nc`, `mtot_nolh.nc` (10 years); `diag_temoin.nc` = `lh.nc` = year 1 of LH | with and without sublimation latent heat |
| SC10 ... SC100 | `rscav{10,20,50,100}`, `rscav20_h2o` | CO2 snow scavenging ratio 10 ... 100 (SC20 ice only: dust not scavenged) |

See table 1 of the paper for the parameters of each run.

## Notes on the figures

- Figures 1-2: model at 14:00 local time (linear interpolation in time at each longitude), zonal mean,
  averaged in the 2-degree Ls bins of TES. The model year shown is the last year of the run (`diagfi10`, `navarro_wc`).
- Figure 3: flux = time derivative of the water mass north of the latitude (water budget), smoothed over 20 sols.
- Figure 4: same figure as in the paper (reproduces the original notebook `saturation_full.ipynb`: log10 of the 10-sol
  zonal mean saturation ratio, same colormap, levels and labels). The provenance (which simulation, which configuration) of the two
  `saturation/satu_LT*.nc` files (made in October 2022) is not documented: to be established by the authors.
- Figure 6: the TES curve is the area-weighted mean over the observed 2-degree latitude bands. The TES curve of the
  figure of the submitted manuscript used erroneous latitude weights, so the TES curve of this script differs from
  the one of the manuscript (the model curves are identical). The model is averaged over the whole planet and TES
  over the observed bins only: the model is biased by about +1.9 um with respect to TES, and by up to +3.5 um if the
  model is sampled on the TES mask.
- Figure 13: the SC50 run is probably year 8 of its simulation and not year 10 (as noted in the paper, l. 656).
- Figure 7: each marker is a 1D run (36 runs = 2 latent heat x 3 frost albedos x 2 thermal inertias x 3 wind speeds; ice albedo 0.32 for the perennial cap is
  not varied). The first 900 sols are skipped (spin-up), then the 195 following sols are
  read (48 outputs per sol). Day of ice disappearance = first output where the surface ice is below 1e-6 kg m-2;
  Tmax = maximum surface temperature before that date.
- Figure 8 (`fig08_contact_parameter.py`): eight laws m(T) fitted on laboratory data (law in use: linear2, capped at 0.97)
  and the constant value of Navarro et al. (2014); on a second vertical axis, the cloud ice of the REF run in the
  (temperature, altitude) plane. Mass weighting: h2o_ice x dp/g x area, summed over longitudes and region latitudes,
  averaged over all 4-hourly outputs (all local times) of the Ls window. Regions: Aphelion Cloud Belt 10S-30N,
  Ls 60-140; North polar hood 45-75N, Ls 150 to 60 of the next year; South polar hood 75-40S, Ls 120-220: the whole season
  of each hood in REF, read on the seasonal cycle of the zonal-mean cloud ice column over the latitudes of the region.
  The script prints the ice-weighted median temperature and mean m(T) of each region (0.961, 0.908, 0.904). For each region the contours
  enclose the smallest areas holding 75, 50 and 25 % of its ice mass, computed on 1 K classes and model layers
  without smoothing. Cloud features in Okabe-Ito colors, one line style per feature; the key of the shades has one
  column per feature. Laws in Paul Tol 'bright' colors (as Figures 13 and 14), the law in use in black.
- Figure 12: run LH (`diag_temoin.nc`), year 1.
- Figure 10: 35 ACS profiles are selected (Ls 190-240, 40-90N; the paper says north of 50N: to be harmonized) and 25 enter
  the means (the profiles in polar night, where the model has no value, are excluded). The model files of the data directory are subsets (sols 370-472, latitudes north of 37.5N, altitudes
  below 62 km), stored with a reduced precision (1e-10 m for the radius, 1e-11 kg/kg for the mixing ratio).

## Input paths of the extraction scripts

Each extraction script starts with a variable `input_dir` (and `runs`) giving where the full outputs are read from.
In this package they point to the authors' local copies (`../../../donnees_spirit/...`); the original locations on
the cluster are given in the comment next to the variable and in the table above (`/data/jnaar/july2022/...`).
Scripts marked "cluster" in their header (`extract_saturation_zonal.py`, `extract_lh_global_vapor.py`,
`extraction_transport_spirit.py`) were run on the cluster with the absolute paths written in them.

## Environment

Python 3.12.16, numpy 2.5.5, netCDF4 1.7.5, pandas 3.1.1,
matplotlib 3.11.2, cartopy 0.26.0 (figure 12), cmocean 3.0.3 (figures 2 and 12).
The submitted figures were produced with older matplotlib versions (3.1 to 3.5), so small rendering differences
(a few pixels) are expected.

## 1D runs (`farm_1d_slopes_final/`)

Outputs and notebooks of the 1D experiments of section 4.2 (Figure 7), from the first version of this repository.
`scripts/extraction/extract_diagram_tmax.py` builds `data/diagram_tmax.csv` from these runs.
