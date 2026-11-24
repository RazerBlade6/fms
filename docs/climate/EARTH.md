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

Note, 2026-11-24: the reference files were rebuilt on the thin-top layers (σ 0.125,
0.25, 0.4, 0.6, 0.85) with the humidity above 300 hPa extended (O-75). The set and the
tables below are still the old layers' (σ 0.25, 0.4, 0.55, 0.7, 0.85); their layer rows
were scored against the old reference, and the scorecard now prints no observed values on
the layer rows for a run on the old layers. A set for the thin-top layers is being fitted
and this section will be replaced when it is.

`reference/earth/anchored.params` (use it with `run --params`, on six layers: `--levels
0.25,0.4,0.55,0.7,0.85`). This is the working set of 2026-11-24, after
`surface_layer.top_profile` (O-72) and the refit that followed; the set before it is
this file at commit a4737bf. It switches on the two defect fixes of M2.16.3
(`moisture.exact_condensation_level`, `surface_layer.wetness_in_buoyancy`), the surface
air's lapse rate of 6.5 K/km (`surface_layer.air_lapse_rate`, O-61),
`surface_layer.top_profile` (what crosses the bottom layer's top carries the leaving
layer's value at that interface, no chosen number) and `radiation.capped_top_profile`.

The water bands, the continuum and the CO₂ band's width are fixed outside any run, by a
damped least-squares fit against observed columns on six layers (CERES clear-sky
outgoing longwave and NCEP clear-sky downward longwave by 10 K bin of 2 m temperature,
CO₂'s share of the greenhouse effect and the rise of outgoing longwave per kelvin on an
idealised column). The rest is fitted in runs (Earth, sea prescribed, 2,562 cells), each
group against what it controls: `moisture.stratosphere_factor` against the top layer's
global temperature (215.07 K, NCEP's mass mean), `radiation.co2_wing` against the
forcing of doubled CO₂ at a fixed sea (3.9 W/m²), `moisture.condensation_humidity`
against NCEP's humidity of layers 2 to 6, and `radiation.rayleigh`,
`radiation.water_absorption`, `land.albedo` and `moisture.clouds.*` against CERES's
clear-sky and cloud effects, the downward longwave at the surface (341.5 W/m²) and,
softly, the cloud cover (0.674 ± 0.08). The thresholds and the closures were refitted on
2026-11-24 with `surface_layer.top_profile` on. Not aimed at by any fit: the net at the
top, the outgoing longwave, the clear-sky downward longwave, the land temperature, rain,
the winds and the feedback. The file's header gives the sources and
`scripts/earth_chain.py` repeats the two refitted groups.

| constant                                      | default        | working set                                            |
| --------------------------------------------- | -------------- | ------------------------------------------------------ |
| moisture.stratosphere_factor                  | 1.0            | 0.946                                                  |
| moisture.condensation_humidity                | 0.45, 0.7, 0.9 | 0.61, 0.93, 0.88                                       |
| moisture.clouds.critical_humidity (high, low) | 0.45, 0.5      | 0.4189, 0.605                                          |
| moisture.clouds.albedo (high, low)            | 0.4, 0.5       | 0.5582, 0.3296                                         |
| moisture.clouds.convective                    | 0.15           | 0.5555                                                 |
| moisture.clouds.emissivity (set, not fitted)  | 0.8, 1.0       | 1, 1                                                   |
| land.albedo                                   | 0.2            | 0.2469                                                 |
| radiation.rayleigh                            | 0.06           | 0.08008                                                |
| radiation.water_absorption                    | 0.062          | 0.1129                                                 |
| radiation.water_opacity                       | 60.0           | 60.8289                                                |
| radiation.water_spread                        | 10.0           | 9.34552                                                |
| radiation.water_weights                       | 0.25 each      | 0.0260684499, 0.0769300909, 0.2270268820, 0.6699745773 |
| radiation.water_edge                          | 0.02           | 0.3                                                    |
| radiation.continuum_opacity                   | 0.03           | 0.013642                                               |
| radiation.co2_wing                            | 30.0           | 17.5098                                                |
| radiation.co2_width                           | 160.0          | 193.378                                                |
| radiation.ozone_absorption                    | 0.046          | 0.030                                                  |
| surface_layer.air_lapse_rate                  | 0              | 0.0065                                                 |

Same rows as above, for the radiation, surface, temperature, layers, water and regions,
with the southern stress, the upper jets and Hadley strength from the winds; sea ice and
the other winds left out. The prescribed 10,242 column is the run `fine`; the prescribed
2,562 column is the mean of three members; the coupled column is year 9. The layer rows,
with their observed values, are on the six layers (σ levels 0.25, 0.4, 0.55, 0.7 and
0.85) in the three fitted columns; the default column is on its four layers (observed
236.1, 243.6, 270.8 and 284.4 K). The seasonal range row was not scored for these runs:
its fitted cells are the set of M2.16.4's.

| measure | units | observed | default prescribed 10,242 | fitted prescribed 10,242 | fitted prescribed 2,562 | fitted coupled 2,562 |
| --- | --- | --- | --- | --- | --- | --- |
| *Radiation (CERES)* |  |  |  |  |  |  |
| global absorbed sunlight | W/m² | 241.4 | 227.9 | 240.4 | 241.2 | 240.6 |
| global outgoing longwave | W/m² | 240.4 | 230.1 | 242 | 242.6 | 240.7 |
| global net at the top | W/m² | 0.99 | -2.255 | -1.601 | -1.46 | -0.1054 |
| global clear-sky outgoing longwave | W/m² | 268.3 | 245.2 | 266.9 | 268 | 267.9 |
| global clear-sky absorbed sunlight | W/m² | 287.2 | 292.2 | 286.8 | 287.1 | 287.5 |
| global shortwave cloud effect | W/m² | -45.72 | -64.29 | -46.34 | -45.9 | -46.87 |
| global longwave cloud effect | W/m² | 27.88 | 15.07 | 24.9 | 25.37 | 27.23 |
| global cloud cover | 0–1 | 0.674 | 0.6476 | 0.5822 | 0.5763 | 0.5796 |
| zonal RMS absorbed sunlight | W/m² | – | 24.12 | 19.4 | 17.94 | 21.03 |
| zonal RMS outgoing longwave | W/m² | – | 14 | 12.27 | 12.98 | 10.45 |
| zonal RMS shortwave cloud effect | W/m² | – | 25.98 | 16.3 | 15.14 | 15.5 |
| zonal RMS longwave cloud effect | W/m² | – | 16.32 | 10.68 | 11.34 | 10.07 |
| *Surface (NCEP)* |  |  |  |  |  |  |
| global downward longwave | W/m² | 336.8 | 347 | 344.1 | 342.8 | 341.2 |
| global clear-sky downward longwave | W/m² | 311 | 314.7 | 311.3 | 309.9 | 306.8 |
| global sensible heat (published) | W/m² | 20.7 | 3.668 | 14.63 | 15.59 | 15.46 |
| global latent heat (published) | W/m² | 82 | 101.3 | 94.35 | 93.46 | 91.73 |
| *Temperature (ERA5)* |  |  |  |  |  |  |
| land surface temperature | K | 282.4 | 283.7 | 282.1 | 282.1 | 281 |
| map RMSE surface temperature over land | K | – | 3.675 | 3.66 | 3.575 | 4.952 |
| seasonal range, land 40–70° N | K | 32.84 | 35.28 | 34.72 | 37.37 | 34.79 |
| *Temperature by region (ERA5 skin)* |  |  |  |  |  |  |
| Arctic Ocean | K | 261.9 | 259.7 | 260.1 | 260.9 | 260.3 |
| Southern Ocean | K | 274.9 | 274.8 | 274.8 | 274.8 | 281.8 |
| Siberia | K | 265.2 | 264.7 | 267.5 | 265 | 260.6 |
| Sahara | K | 300.2 | 299.8 | 300 | 299.6 | 297.1 |
| Amazon | K | 298 | 306 | 298.9 | 298.5 | 295.8 |
| Tibet | K | 275 | 275.7 | 272.2 | 279.5 | 275 |
| *Layers (NCEP)* |  |  |  |  |  |  |
| layer 1 global temperature | K | 236.1 | 219.2 | 215 | 215.5 | 214.8 |
| layer 2 global temperature | K | 237.2 | 246.6 | 240 | 239.8 | 237.6 |
| layer 3 global temperature | K | 255.1 | 272.2 | 256.4 | 256.5 | 254.6 |
| layer 4 global temperature | K | 267.9 | 282.8 | 269 | 269 | 267.5 |
| layer 5 global temperature | K | 277 | – | 276.2 | 276.4 | 275.6 |
| layer 6 global temperature | K | 284.4 | – | 283.4 | 283.4 | 283.3 |
| *Winds* |  |  |  |  |  |  |
| south peak eastward surface stress (NCEP) | N/m² | 0.1866 | 0.08504 | 0.1388 | 0.1125 | 0.06287 |
| south upper jet speed (NCEP 250 hPa) | m/s | 27.97 | 42.83 | 39.84 | 39 | 33.43 |
| north upper jet speed (NCEP 250 hPa) | m/s | 24.7 | 30.6 | 26.56 | 29.4 | 25.51 |
| south Hadley strength (NCEP) | 10⁹ kg/s | -79.7 | -60.09 | -56.91 | -62.6 | -37.2 |
| north Hadley strength (NCEP) | 10⁹ kg/s | 72.2 | 65.26 | 47.56 | 48.13 | 43.6 |
| *Water (GPCP)* |  |  |  |  |  |  |
| global precipitation | mm/day | 2.691 | 3.508 | 3.275 | 3.267 | 3.196 |
| zonal RMS precipitation | mm/day | – | 1.066 | 0.9088 | 0.9043 | 0.9676 |
| map correlation precipitation |  | – | 0.5072 | 0.6434 | 0.6286 | 0.5544 |
| rain within 10° of the equator | mm/day | 4.542 | 5.098 | 4.922 | 4.836 | 4.504 |
| rain at 20–30° | mm/day | 1.915 | 3.124 | 2.89 | 2.778 | 2.743 |
| rain belt, swing | ° | 9.982 | 6.487 | 5.555 | 7.566 | 7.777 |
| global precipitable water (NCEP) | kg/m² | 24.16 | 24.29 | 25.08 | 24.42 | 23.19 |
| *Rain by region (GPCP)* |  |  |  |  |  |  |
| rain, Sahara | mm/day | 0.184 | 3.3 | 0.9073 | 1.174 | 1.42 |
| rain, Amazon | mm/day | 6.35 | 2.209 | 4.624 | 4.975 | 5.437 |
| rain, Sahel | mm/day | 1.587 | 4.346 | 2.371 | 3.214 | 2.197 |
| rain, India | mm/day | 3.073 | 4.915 | 3.088 | 2.921 | 2.537 |
| *Health* |  |  |  |  |  |  |
| largest jump across the lowest interface | K | – | 52.76 | 41.51 | 37.16 | 37.95 |

The response to doubled CO₂ (sea prescribed, 2,562 cells, the three members' mean;
coupled for the last row). The aims are a forcing of about 3.9 W/m² and a feedback of
about 1.7 W/m² per K.

|                                    | default | working set (this set) |
| ---------------------------------- | ------- | ---------------------- |
| forcing, W/m²                      | 5.96    | 3.97                   |
| feedback, W/m² per K               | 1.79    | 1.89                   |
| forcing over feedback, K           | 3.34    | 2.10                   |
| coupled warming for doubled CO₂, K | 2.91    | 2.92                   |

(The default's forcing and feedback have both M2.16.3 fixes on.)

### What it does not fix or makes worse

- Rain is 3.27 mm/day against 2.69 (default 3.51), the latent heat 93 to 94 W/m² against
  82 and the sensible heat 14.6 to 15.6 against 20.7: the split is closer but not right
  (O-61). Sensible heat was 18.2 W/m² before the thresholds and the closures were
  refitted; the refit took most of that back (O-72).
- The net at the top is −1.46 W/m² (the members' mean; −1.60 at 10,242 cells) against
  0.99, and the clear-sky outgoing longwave 268.0 (266.9 at 10,242 cells) against its
  aim of 266.0. With the sea prescribed the model loses about 2.5 W/m² too much at the
  top (O-63, O-68).
- The coupled planet is 0.9 K colder than with the set before. Coupled at 10,242 cells
  (year 9): global 287.76 K (observed 288.28), land 2.3 K too cold (280.15 K; the set
  before 1.4), the tropical ocean 1.0 K too cold, the Arctic Ocean 3.4 K too cold (it
  was 5.4), the Southern Ocean 6.2 K too warm (it was 7.4); the sea ice is 10.6 M km²
  annual and 17.8 at its maximum in the north (observed 9.4 and 13.3), 0.7 and 1.6 in
  the south (8.9 and 14.5); the largest jump across the lowest interface is 40.5 K.
  Because the feedback is now nearer the observed, the same loss at the top costs more
  kelvin.
- The land map's error against ERA5 at 10,242 cells with the sea prescribed is 3.66 K
  (3.15 with the set before): Siberia 2.3 K too warm (was 0.6), Antarctica south of 60°
  S 3.7 K too cold (2.6), India 2.7 K too cold (5.0), the Sahara 0.2 K too cold (1.2 too
  warm). Coupled it is 4.67 K (4.36). The sea-level pressure map's error is 4.93 hPa
  (5.23).
- The polar winter is still too cold. Arctic (70° to 90° N, 10,242 cells): the surface
  3.0 K too cold with the sea prescribed (7.0 before) and 10.3 K coupled (13.3); the
  bottom layer 4.6 and 11.2 K (9.8 and 15.3). The coupled bottom layer's humidity there
  is 0.41 of NCEP's. The air is too dry and too little heat arrives (O-69, O-70).
  Antarctic winter (south of 70° S, sea prescribed): the surface 5.4 K too cold (3.8
  before).
- Cloud cover is 0.576 (members' mean; 0.582 at 10,242 cells) against 0.674 ± 0.08, just
  outside its band, and the low cloud's fitted albedo (0.33) is below the high cloud's
  (0.56): the two sheets are still trading cover against brightness (O-25, O-71).
- The heat carried poleward is 27 to 35% below what CERES implies, unchanged by this set
  (O-70). The southern upper jet is 39 to 40 m/s against 28.0, the northern 27 to 29
  against 24.7, and the Hadley cells are 63 and 48 against 79.7 and 72.2 (O-50); the
  rain belt swings 5.6 to 7.6° against 10.0.
- The Sahara (rain 0.9 to 1.2 mm/day against 0.18) and the Sahel (2.4 and 3.2 against
  1.59) are too wet, and Tibet at 2,562 cells is 4.5 K too warm (279.5 K against 275.0).
  The top layer is 215.5 K against 215.07 (NCEP's mass mean) with the humidity 0.017
  g/kg (O-60); layer 3 is 8% too dry in humidity (0.92 of NCEP's). The feedback, 1.89
  W/m² per K (1.80 at 10,242 cells), is above its aim of 1.7, and the forcing at 10,242
  cells, 4.15 W/m², is outside 3.9 ± 0.15.

## Notes on the observed values

- CERES's clear sky is sampled over cloud-free scenes. The model's clear sky is its column with the clouds removed, so its clear-sky outgoing longwave is aimed at 266 W/m² (not 268.3) and the longwave cloud effect at 25.5 (not 27.9).
- NCEP's surface fluxes are a reanalysis's. The published budget is Wild et al. (2015), Table 3: sensible 20.7, latent 82.0, downward longwave 341.5 W/m².
- Layer 1 (above σ 0.25) takes in the stratosphere, so its observed "temperature" by the model's definition (236 K) is 21 K above its mass-mean (215 K).
- In prescribed runs the sea rows are trivially right.
