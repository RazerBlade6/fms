# Earth against observations

The scorecard of the model on Earth and the constants tuned against it. The file is replaced in place as the numbers change: it is the current state, not a history (earlier comparisons are in [OBSERVATIONS.md](OBSERVATIONS.md), O-42). The tables are made by `output/m2.16.4/earth_tables.py` from the scorecard CSVs, not typed.

## How the numbers are made

- **Prescribed** runs hold the sea's temperature and ice at observed values (`--prescribed-sea data/reference/prescribed_sea.bin`): three years, the third scored. The sea rows are then trivially right. **Coupled** runs use the model's own ocean and ice: the nine-year preset, the ninth year scored.
- Grids: 2,562 cells for experiments, 10,242 cells for the final say.
- `.venv/bin/python scripts/scorecard.py output/<run> --csv FILE` scores a run against the references in [reference/earth/SOURCES.md](../../reference/earth/SOURCES.md); `--members` adds the spread of several runs.
- The noise column is the standard deviation over six members of the prescribed 2,562-cell run (CO₂ 420.000 to 420.0005 ppm), in `output/m2.16.2/baseline`. A difference under about two noises is not a result.
- One column: `fms-climate run --terrain-frequency 160 --climate-frequency 16 --heightmap data/ETOPO_2022_v1_60s_N90W180_surface.tif --prescribed-sea data/reference/prescribed_sea.bin --years 3 --out-dir output/<run>` (`--climate-frequency 32` for 10,242 cells; leave out `--prescribed-sea` and `--years` for a coupled run; `--params FILE` for a fitted set). See [CLI.md](CLI.md).

## The default model

Observed values are from the references named in each heading. Sea ice is meaningful in the coupled columns only (the prescribed sea is the observed ice). The coupled 10,242-cell run has no clear-sky fluxes, so those cells are blank.

| measure | units | observed | prescribed 10,242 | prescribed 2,562 (± noise) | coupled 10,242 | coupled 2,562 |
| --- | --- | --- | --- | --- | --- | --- |
| *Radiation (CERES)* | |  |  |  |  |  |
| global absorbed sunlight | W/m² | 241.4 | 227.9 | 228 ± 0.21 | 227.8 | 228.8 |
| global outgoing longwave | W/m² | 240.4 | 230.1 | 230.3 ± 0.096 | 227.3 | 228.7 |
| global net at the top | W/m² | 0.99 | -2.255 | -2.284 ± 0.18 | 0.4632 | 0.0934 |
| global clear-sky outgoing longwave | W/m² | 268.3 | 245.2 | 245.2 ± 0.12 | – | 246.1 |
| global clear-sky absorbed sunlight | W/m² | 287.2 | 292.2 | 292.1 ± 0.052 | – | 292.7 |
| global shortwave cloud effect | W/m² | -45.72 | -64.29 | -64.03 ± 0.19 | -64.21 | -63.94 |
| global longwave cloud effect | W/m² | 27.88 | 15.07 | 14.93 ± 0.048 | 17.85 | 17.43 |
| global cloud cover | 0–1 | 0.674 | 0.6476 | 0.6381 ± 0.0015 | 0.631 | 0.6207 |
| zonal RMS absorbed sunlight | W/m² | – | 24.12 | 24.14 ± 0.19 | 26.93 | 26.67 |
| zonal RMS outgoing longwave | W/m² | – | 14 | 13.48 ± 0.08 | 16.69 | 15.48 |
| zonal RMS shortwave cloud effect | W/m² | – | 25.98 | 25.95 ± 0.23 | – | 27.01 |
| zonal RMS longwave cloud effect | W/m² | – | 16.32 | 16.17 ± 0.057 | – | 13.99 |
| *Surface (NCEP)* | |  |  |  |  |  |
| global downward longwave | W/m² | 336.8 | 347 | 345.5 ± 0.14 | – | 340.2 |
| global clear-sky downward longwave | W/m² | 311 | 314.7 | 312.9 ± 0.17 | – | 306.2 |
| global sensible heat (published) | W/m² | 21 | 3.668 | 4.42 ± 0.088 | 3.048 | 2.931 |
| global latent heat (published) | W/m² | 82 | 101.3 | 101.1 ± 0.17 | 97.68 | 99.92 |
| *Temperature (ERA5)* | |  |  |  |  |  |
| land surface temperature | K | 282.4 | 283.7 | 282.8 ± 0.12 | 281.5 | 281.4 |
| map RMSE surface temperature over land | K | – | 3.675 | 3.299 ± 0.059 | 4.62 | 4.674 |
| seasonal range, land 40–70° N | K | 32.84 | 35.28 | 38.22 | – | 35.83 |
| *Temperature by region (ERA5 skin)* | |  |  |  |  |  |
| Arctic Ocean | K | 261.9 | 259.7 | 259.1 ± 0.27 | 258.3 | 258.3 |
| Southern Ocean | K | 274.9 | 274.8 | 274.8 ± 0.019 | 280.9 | 281.6 |
| Siberia | K | 265.2 | 264.7 | 264.6 ± 0.35 | 264.9 | 265.2 |
| Sahara | K | 300.2 | 299.8 | 299.3 ± 0.43 | 296.4 | 295.5 |
| Amazon | K | 298 | 306 | 301.7 ± 0.72 | 302.5 | 298.6 |
| Tibet | K | 275 | 275.7 | 279.4 ± 0.32 | 270.2 | 276.5 |
| *Layers (NCEP)* | |  |  |  |  |  |
| layer 1 global temperature | K | 236.1 | 219.2 | 219.2 ± 0.054 | – | 218.9 |
| layer 2 global temperature | K | 243.6 | 246.6 | 245.3 ± 0.072 | – | 241.6 |
| layer 3 global temperature | K | 270.8 | 272.2 | 271.9 ± 0.049 | – | 269.7 |
| layer 4 global temperature | K | 284.4 | 282.8 | 282.5 ± 0.033 | – | 282.5 |
| *Winds* | |  |  |  |  |  |
| south surface westerlies speed (ERA5 10 m) | m/s | 6.901 | 4.485 | 3.559 ± 0.27 | – | 2.645 |
| north surface westerlies speed (ERA5 10 m) | m/s | 1.607 | 1.548 | 0.6475 ± 0.17 | – | 1.085 |
| south peak eastward surface stress (NCEP) | N/m² | 0.1866 | 0.08504 | 0.06041 ± 0.0049 | 0.04405 | 0.0335 |
| north peak eastward surface stress (NCEP) | N/m² | 0.07372 | 0.03455 | 0.01461 ± 0.0034 | 0.03179 | 0.01542 |
| south upper jet speed (NCEP 250 hPa) | m/s | 27.97 | 42.83 | 41.83 ± 0.42 | 30.84 | 29.82 |
| north upper jet speed (NCEP 250 hPa) | m/s | 24.7 | 30.6 | 28.27 ± 0.31 | 27.86 | 25.31 |
| south Hadley strength (NCEP) | 10⁹ kg/s | -81.23 | -60.09 | -79.21 ± 3.6 | -45.93 | -47.08 |
| north Hadley strength (NCEP) | 10⁹ kg/s | 73.85 | 65.26 | 45.44 ± 4 | 71.97 | 48.96 |
| south Hadley edge (NCEP) | ° | -31.85 | -25.11 | -25.33 ± 0.21 | -23.92 | -23.17 |
| north Hadley edge (NCEP) | ° | 33.49 | 27.41 | 27.18 ± 0.33 | 25.99 | 26.19 |
| *Water (GPCP)* | |  |  |  |  |  |
| global precipitation | mm/day | 2.691 | 3.508 | 3.51 ± 0.0049 | 3.381 | 3.469 |
| zonal RMS precipitation | mm/day | – | 1.066 | 1.153 ± 0.011 | 1.134 | 1.223 |
| map correlation precipitation |  | – | 0.5072 | 0.5564 ± 0.013 | 0.3696 | 0.3661 |
| rain within 10° of the equator | mm/day | 4.542 | 5.098 | 4.912 ± 0.018 | 4.419 | 4.385 |
| rain at 20–30° | mm/day | 1.915 | 3.124 | 3.307 ± 0.055 | 3.284 | 3.534 |
| rain belt, swing | ° | 9.982 | 6.487 | 8.648 ± 0.36 | 6.974 | 7.398 |
| global precipitable water (NCEP) | kg/m² | 24.16 | 24.29 | 23.57 ± 0.052 | 20.76 | 20.95 |
| *Rain by region (GPCP)* | |  |  |  |  |  |
| rain, Sahara | mm/day | 0.184 | 3.3 | 3.486 ± 0.11 | 3.127 | 3.838 |
| rain, Amazon | mm/day | 6.35 | 2.209 | 3.942 ± 0.3 | 1.908 | 4.016 |
| rain, Sahel | mm/day | 1.587 | 4.346 | 4.848 ± 0.17 | 4.417 | 5.308 |
| rain, India | mm/day | 3.073 | 4.915 | 4.529 ± 0.29 | 4.166 | 3.856 |
| *Sea ice (NSIDC area) and ocean* | |  |  |  |  |  |
| north ice area, annual | 10⁶ km² | 9.393 | 9.341 | 9.432 | 10.36 | 9.457 |
| north ice area, max | 10⁶ km² | 13.3 | 13.22 | 13.42 | 15.8 | 14.38 |
| north ice area, min | 10⁶ km² | 4.253 | 4.456 | 4.437 | 1.5 | 1.69 |
| south ice area, annual | 10⁶ km² | 8.858 | 9.79 | 9.76 | 1.691 | 1.076 |
| south ice area, max | 10⁶ km² | 14.48 | 15.8 | 15.7 | 3.685 | 2.253 |
| south ice area, min | 10⁶ km² | 2.449 | 2.725 | 2.8 | 0.2155 | 0.1516 |
| *Health* | |  |  |  |  |  |
| largest jump across the lowest interface | K | – | 52.76 | 57.68 ± 2.5 | 54.9 | 57.66 |

## The fitted set (awaiting review; not the default)

`reference/earth/fit2.params` (use it with `run --params`). Two defect fixes from M2.16.3 are switched on (`moisture.exact_condensation_level`, `surface_layer.wetness_in_buoyancy`). Then 14 radiation and cloud constants were fitted together by `scripts/tune_earth.py`, in prescribed-sea runs at 2,562 cells against 22 targets, among them the forcing of doubled CO₂ at a fixed sea and the feedback to a sea 4 K warmer (`scripts/offset_prescribed_sea.py` makes that sea; the fits' configurations and logs are in `output/m2.16.4/tune`). They are fitted together because the model re-adjusts: constants fitted one group at a time, or on observed columns, did not hold in a run (the top layer warmed 12 K, the surface's longwave fell 25 W/m², the response to doubled CO₂ was 5.8 K). The fit was in two stages (45 and 36 evaluations).

| constant | default | fitted |
| --- | --- | --- |
| radiation.water_opacity | 60.0 | 0.6163 |
| radiation.water_spread | 10.0 | 2.223 |
| radiation.water_edge | 0.02 | 0.1269 |
| radiation.continuum_opacity | 0.03 | 0.02598 |
| radiation.rayleigh | 0.06 | 0.08427 |
| radiation.water_absorption | 0.062 | 0.08156 |
| radiation.co2_wing | 30.0 | 16.97 |
| radiation.co2_width | 160.0 | 177.2 |
| land.albedo | 0.2 | 0.2299 |
| moisture.clouds.albedo (high, low) | 0.4, 0.5 | 0.4036, 0.3079 |
| moisture.clouds.critical_humidity (high, low) | 0.45, 0.5 | 0.2535, 0.35 (low one at its lower bound) |
| moisture.clouds.convective | 0.15 | 0.3593 |
| moisture.clouds.emissivity (set, not fitted) | 0.8, 1.0 | 1, 1 |

Of the 14 only the one marked is at a bound. The first stage had two at bounds (water_spread 2, the first cloud albedo 0.45). The water bands' four strengths are `water_opacity × 10 / water_spread^j` for j = 0 to 3: 600, 60, 6 and 0.6 m²/kg by default, 6.2, 2.8, 1.2 and 0.56 fitted.

Same rows as above, for the radiation, surface, temperature, layers, water and regions, with the southern stress, the upper jets and Hadley strength from the winds; sea ice and the other winds left out.

| measure | units | observed | default prescribed 10,242 | fitted prescribed 10,242 | fitted prescribed 2,562 | fitted coupled 2,562 |
| --- | --- | --- | --- | --- | --- | --- |
| *Radiation (CERES)* | |  |  |  |  |  |
| global absorbed sunlight | W/m² | 241.4 | 227.9 | 239.8 | 240.5 | 244.4 |
| global outgoing longwave | W/m² | 240.4 | 230.1 | 239.7 | 240.3 | 244.2 |
| global net at the top | W/m² | 0.99 | -2.255 | 0.0892 | 0.1572 | 0.1661 |
| global clear-sky outgoing longwave | W/m² | 268.3 | 245.2 | 265.1 | 265.8 | 271.1 |
| global clear-sky absorbed sunlight | W/m² | 287.2 | 292.2 | 286.8 | 286.8 | 287.2 |
| global shortwave cloud effect | W/m² | -45.72 | -64.29 | -46.98 | -46.35 | -42.83 |
| global longwave cloud effect | W/m² | 27.88 | 15.07 | 25.43 | 25.46 | 26.87 |
| global cloud cover | 0–1 | 0.674 | 0.6476 | 0.6869 | 0.6768 | 0.61 |
| zonal RMS absorbed sunlight | W/m² | – | 24.12 | 20.14 | 18.98 | 23.05 |
| zonal RMS outgoing longwave | W/m² | – | 14 | 10.64 | 10.87 | 12.94 |
| zonal RMS shortwave cloud effect | W/m² | – | 25.98 | 16.61 | 15.79 | 17.23 |
| zonal RMS longwave cloud effect | W/m² | – | 16.32 | 10.19 | 10.58 | 10.36 |
| *Surface (NCEP)* | |  |  |  |  |  |
| global downward longwave | W/m² | 336.8 | 347 | 346.5 | 345.9 | 343.8 |
| global clear-sky downward longwave | W/m² | 311 | 314.7 | 313.6 | 313.3 | 313.1 |
| global sensible heat (published) | W/m² | 21 | 3.668 | 4.286 | 5.802 | 2.991 |
| global latent heat (published) | W/m² | 82 | 101.3 | 106.5 | 105.3 | 108.3 |
| *Temperature (ERA5)* | |  |  |  |  |  |
| land surface temperature | K | 282.4 | 283.7 | 282.6 | 282.6 | 281.6 |
| map RMSE surface temperature over land | K | – | 3.675 | 3.082 | 3.417 | 4.373 |
| seasonal range, land 40–70° N | K | 32.84 | 35.28 | 34.72 | 37.37 | 34.79 |
| *Temperature by region (ERA5 skin)* | |  |  |  |  |  |
| Arctic Ocean | K | 261.9 | 259.7 | 258.5 | 258.3 | 256.7 |
| Southern Ocean | K | 274.9 | 274.8 | 274.7 | 274.7 | 284.2 |
| Siberia | K | 265.2 | 264.7 | 264.3 | 263.2 | 261.3 |
| Sahara | K | 300.2 | 299.8 | 303.2 | 302.5 | 300.9 |
| Amazon | K | 298 | 306 | 298.4 | 298.6 | 295.5 |
| Tibet | K | 275 | 275.7 | 276 | 279.4 | 278.1 |
| *Layers (NCEP)* | |  |  |  |  |  |
| layer 1 global temperature | K | 236.1 | 219.2 | 228.6 | 229 | 230.6 |
| layer 2 global temperature | K | 243.6 | 246.6 | 246.7 | 246.4 | 244.3 |
| layer 3 global temperature | K | 270.8 | 272.2 | 270.9 | 270.9 | 269.4 |
| layer 4 global temperature | K | 284.4 | 282.8 | 282.4 | 282.5 | 283.7 |
| *Winds* | |  |  |  |  |  |
| south peak eastward surface stress (NCEP) | N/m² | 0.1866 | 0.08504 | 0.08079 | 0.06778 | 0.02451 |
| south upper jet speed (NCEP 250 hPa) | m/s | 27.97 | 42.83 | 33.29 | 32.52 | 26.96 |
| north upper jet speed (NCEP 250 hPa) | m/s | 24.7 | 30.6 | 31.06 | 28.4 | 29.15 |
| south Hadley strength (NCEP) | 10⁹ kg/s | -81.23 | -60.09 | -69.07 | -63.58 | -42.77 |
| north Hadley strength (NCEP) | 10⁹ kg/s | 73.85 | 65.26 | 53.12 | 55.84 | 53.29 |
| *Water (GPCP)* | |  |  |  |  |  |
| global precipitation | mm/day | 2.691 | 3.508 | 3.688 | 3.651 | 3.764 |
| zonal RMS precipitation | mm/day | – | 1.066 | 1.256 | 1.228 | 1.445 |
| map correlation precipitation |  | – | 0.5072 | 0.6676 | 0.6278 | 0.4767 |
| rain within 10° of the equator | mm/day | 4.542 | 5.098 | 5.297 | 5.219 | 5.092 |
| rain at 20–30° | mm/day | 1.915 | 3.124 | 3.479 | 3.454 | 3.723 |
| rain belt, swing | ° | 9.982 | 6.487 | 6.118 | 6.855 | 4.826 |
| global precipitable water (NCEP) | kg/m² | 24.16 | 24.29 | 23.5 | 23.36 | 21.64 |
| *Rain by region (GPCP)* | |  |  |  |  |  |
| rain, Sahara | mm/day | 0.184 | 3.3 | 1.853 | 1.961 | 2.051 |
| rain, Amazon | mm/day | 6.35 | 2.209 | 5.372 | 5.37 | 6.154 |
| rain, Sahel | mm/day | 1.587 | 4.346 | 3.573 | 3.634 | 3.947 |
| rain, India | mm/day | 3.073 | 4.915 | 4.58 | 4.948 | 3.713 |
| *Health* | |  |  |  |  |  |
| largest jump across the lowest interface | K | – | 52.76 | 57.08 | 58.78 | 53.95 |

The response to doubled CO₂ (sea prescribed, 2,562 cells; coupled for the last row). The aims are a forcing of about 3.9 W/m² and a feedback of about 1.7 W/m² per K.

| | default | fit1 | fit2 (this set) |
| --- | --- | --- | --- |
| forcing, W/m² | 5.96 | 5.92 | 4.14 |
| feedback, W/m² per K | 1.79 | 1.13 | 1.45 |
| forcing over feedback, K | 3.34 | 5.22 | 2.85 |
| coupled warming for doubled CO₂, K | 2.91 | 5.84 | 3.15 |

(The default's forcing and feedback have both M2.16.3 fixes on.)

### What it does not fix or makes worse

- Rain is 3.65 to 3.69 mm/day against 2.69 (default 3.51), and the latent heat is 105 to 106 W/m² against 82 and sensible 4 to 6 against 15 to 21: the split is untouched (O-61).
- The Sahara's temperature is 3 K too warm (303.2 K against 300.2 at 10,242 cells), and its rain is 1.9 mm/day against 0.18. Tibet at 2,562 cells is 4 K too warm (279.4 against 275.0).
- The feedback, 1.45, is short of its aim, 1.7.
- Coupled (2,562 cells): global 289.23 K (default 288.34, observed 288.28), Southern Ocean +9.3 K (default +6.7), Arctic Ocean −5.2 K (−3.7); the southern sea ice is 0.4 M km² annual against 8.9.
- The largest jump across the lowest interface is 57 to 59 K in prescribed runs, nearer the 63 K limit than the default's 53 to 58 K.
- The low cloud's albedo (0.31) is below the high cloud's (0.40), a sign of too much low cloud (O-25).
- The top layer is 229 K against 236 observed and its humidity 0.15 g/kg (O-60); the rain belt swings 6.1 to 6.9° against 10.0.
- Coupled at 10,242 cells (year 9; `output/m2.16.4/scorecard-fit2.csv` has the column): global 288.35 K, absorbed sunlight 241.8 and outgoing longwave 241.7 W/m², but the Arctic Ocean is 8.4 K too cold (default 3.7), northern sea ice 12.5 M km² annual and 17.2 at its maximum (default 10.4 and 15.8; observed 9.4 and 13.3), the Southern Ocean 7.9 K too warm (default 6.0), land 1.9 K too cold (default 0.9), and the largest jump 58.6 K.

## Notes on the observed values

- CERES's clear sky is sampled over cloud-free scenes. The model's clear sky is its column with the clouds removed, so its clear-sky outgoing longwave is aimed at 266 W/m² (not 268.3) and the longwave cloud effect at 25.5 (not 27.9).
- NCEP's surface fluxes are a reanalysis's. The published budget (Wild et al. 2015: sensible 21, latent 82, downward longwave 342 W/m²) was entered from memory and is to be checked against the paper.
- Layer 1 (above σ 0.25) takes in the stratosphere, so its observed "temperature" by the model's definition (236 K) is 21 K above its mass-mean (215 K).
- In prescribed runs the sea rows are trivially right.
