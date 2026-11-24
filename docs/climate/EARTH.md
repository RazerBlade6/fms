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

`reference/earth/anchored.params` (use it with `run --params`, on six layers: `--levels
0.125,0.25,0.4,0.6,0.85`). This is the working set of 2026-11-24 on the thin-top layers,
with the humidity reference mended above 300 hPa (O-75); the set for the old layers (σ
0.25, 0.4, 0.55, 0.7, 0.85) is this file at commit 76113a7. The layers, the mend and
keeping `surface_layer.top_profile` are the user's decisions of 2026-11-24; the fitted
values await the user's review. The same switches are on as before: the
two defect fixes of M2.16.3 (`moisture.exact_condensation_level`,
`surface_layer.wetness_in_buoyancy`), the surface air's lapse rate of 6.5 K/km
(`surface_layer.air_lapse_rate`, O-61), `surface_layer.top_profile` (what crosses the
bottom layer's top carries the leaving layer's value at that interface, no chosen number)
and `radiation.capped_top_profile`.

The water bands, the continuum and the CO₂ band's width and wing are fixed outside any
run, by a damped least-squares fit (`scripts/anchor_longwave.py`, on the thin-top layers
and the mended columns, four constants) against observed columns on six layers (CERES
clear-sky outgoing longwave and NCEP clear-sky downward longwave by 10 K bin of 2 m
temperature, CO₂'s share of the greenhouse effect, the fall of outgoing longwave under
doubled CO₂ and the rise of outgoing longwave per kelvin on an idealised column).
Line-by-line columns are a check, not a target (O-76). The rest is fitted in runs (Earth,
sea prescribed, 2,562 cells), each group against what it controls:
`moisture.stratosphere_factor` against the top layer's global temperature (212.63 K,
NCEP's mass mean above σ 0.125), `moisture.condensation_humidity` against NCEP's
humidity of layers 2 to 6 (extended above 300 hPa), and `radiation.rayleigh`,
`radiation.water_absorption`, `land.albedo` and `moisture.clouds.*` against CERES's
clear-sky and cloud effects, the downward longwave at the surface (341.5 W/m²) and,
softly, the cloud cover (0.674 ± 0.08). The fit of the thresholds put its best on the
bottom threshold's lower bound, so a nearby evaluation inside the bounds, within the
fit's noise of it, was taken (O-77). `radiation.co2_wing` is now fixed outside runs, and
the forcing of doubled CO₂ at a fixed sea is a check (4.05 ± 0.08 W/m² over six members
against 3.9 ± 0.15), no longer a fit target. Not aimed at by any fit: the net at the
top, the outgoing longwave, the clear-sky downward longwave, the land temperature, rain,
the winds and the feedback. The file's header gives the sources and
`scripts/earth_chain.py` repeats the two refitted groups.

| constant                                      | default        | working set                                            |
| --------------------------------------------- | -------------- | ------------------------------------------------------ |
| moisture.stratosphere_factor                  | 1.0            | 0.921                                                  |
| moisture.condensation_humidity                | 0.45, 0.7, 0.9 | 0.62, 0.75, 0.87                                       |
| moisture.clouds.critical_humidity (high, low) | 0.45, 0.5      | 0.312, 0.6064                                          |
| moisture.clouds.albedo (high, low)            | 0.4, 0.5       | 0.5868, 0.314                                          |
| moisture.clouds.convective                    | 0.15           | 0.07751                                                |
| moisture.clouds.emissivity (set, not fitted)  | 0.8, 1.0       | 1, 1                                                   |
| land.albedo                                   | 0.2            | 0.2395                                                 |
| radiation.rayleigh                            | 0.06           | 0.08103                                                |
| radiation.water_absorption                    | 0.062          | 0.115                                                  |
| radiation.water_opacity                       | 60.0           | 50.8559                                                |
| radiation.water_spread                        | 10.0           | 9.34552                                                |
| radiation.water_weights                       | 0.25 each      | 0.0260684499, 0.0769300909, 0.2270268820, 0.6699745773 |
| radiation.water_edge                          | 0.02           | 0.3                                                    |
| radiation.continuum_opacity                   | 0.03           | 0.0117903                                              |
| radiation.co2_wing                            | 30.0           | 16.2558                                                |
| radiation.co2_width                           | 160.0          | 178.497                                                |
| radiation.ozone_absorption                    | 0.046          | 0.030                                                  |
| surface_layer.air_lapse_rate                  | 0              | 0.0065                                                 |

Same rows as above, for the radiation, surface, temperature, layers, water and regions,
with the southern stress, the upper jets and Hadley strength from the winds; sea ice and
the other winds left out. The prescribed 10,242 column is the run `fine`; the prescribed
2,562 column is the mean of the chain's three members; the coupled column is year 9 at
2,562 cells. The layer rows and their observed values are on the thin-top layers (σ
levels 0.125, 0.25, 0.4, 0.6 and 0.85) in the three fitted columns; the default column is
on its own four layers (observed 236.1, 243.6, 270.8 and 284.4 K). The Hadley strengths'
observed values are now read at σ 0.4 (83.9 and 75.1; they were 79.7 and 72.2 on the old
layers, which is what the default column was scored against). The seasonal range row was
not scored for these three columns; coupled at 10,242 cells it is 33.1 K against 32.8.

| measure | units | observed | default prescribed 10,242 | fitted prescribed 10,242 | fitted prescribed 2,562 | fitted coupled 2,562 |
| --- | --- | --- | --- | --- | --- | --- |
| *Radiation (CERES)* |  |  |  |  |  |  |
| global absorbed sunlight | W/m² | 241.4 | 227.9 | 239.4 | 241.4 | 238.8 |
| global outgoing longwave | W/m² | 240.4 | 230.1 | 242.6 | 244.8 | 239 |
| global net at the top | W/m² | 0.99 | -2.255 | -3.198 | -3.353 | -0.1836 |
| global clear-sky outgoing longwave | W/m² | 268.3 | 245.2 | 268.2 | 269.5 | 266.6 |
| global clear-sky absorbed sunlight | W/m² | 287.2 | 292.2 | 286.7 | 287.1 | 286.5 |
| global shortwave cloud effect | W/m² | -45.72 | -64.29 | -47.32 | -45.71 | -47.65 |
| global longwave cloud effect | W/m² | 27.88 | 15.07 | 25.61 | 24.71 | 27.56 |
| global cloud cover | 0–1 | 0.674 | 0.6476 | 0.5723 | 0.5666 | 0.5712 |
| zonal RMS absorbed sunlight | W/m² | – | 24.12 | 16.59 | 14.99 | 22.16 |
| zonal RMS outgoing longwave | W/m² | – | 14 | 11.81 | 13.87 | 11.14 |
| zonal RMS shortwave cloud effect | W/m² | – | 25.98 | 13.83 | 12.33 | 17.58 |
| zonal RMS longwave cloud effect | W/m² | – | 16.32 | 10.5 | 11.77 | 10.9 |
| *Surface (NCEP)* |  |  |  |  |  |  |
| global downward longwave | W/m² | 336.8 | 347 | 342.3 | 341.7 | 332.1 |
| global clear-sky downward longwave | W/m² | 311 | 314.7 | 308.3 | 307.5 | 295.3 |
| global sensible heat (published) | W/m² | 20.7 | 3.668 | 11.01 | 13.15 | 14.08 |
| global latent heat (published) | W/m² | 82 | 101.3 | 97.08 | 96.3 | 89.34 |
| *Temperature (ERA5)* |  |  |  |  |  |  |
| land surface temperature | K | 282.4 | 283.7 | 281.9 | 282.2 | 279.3 |
| map RMSE surface temperature over land | K | – | 3.675 | 2.926 | 3.394 | 5.443 |
| seasonal range, land 40–70° N | K | 32.84 | 35.28 | – | – | – |
| *Temperature by region (ERA5 skin)* |  |  |  |  |  |  |
| Arctic Ocean | K | 261.9 | 259.7 | 262.2 | 261.9 | 260 |
| Southern Ocean | K | 274.9 | 274.8 | 275 | 274.9 | 281.4 |
| Siberia | K | 265.2 | 264.7 | 265.2 | 264 | 258.3 |
| Sahara | K | 300.2 | 299.8 | 300.6 | 300.2 | 296.3 |
| Amazon | K | 298 | 306 | 297.6 | 297.5 | 294.1 |
| Tibet | K | 275 | 275.7 | 273.8 | 280.5 | 274.1 |
| *Layers (NCEP)* |  |  |  |  |  |  |
| layer 1 global temperature | K | 235.5 | 219.2 | 212.1 | 212.8 | 211.6 |
| layer 2 global temperature | K | 218.4 | 246.6 | 224.7 | 224.6 | 222.5 |
| layer 3 global temperature | K | 237.2 | 272.2 | 239.6 | 239.6 | 235.6 |
| layer 4 global temperature | K | 257.4 | 282.8 | 261.1 | 261.2 | 257.2 |
| layer 5 global temperature | K | 274.1 | – | 274.2 | 274.4 | 272.1 |
| layer 6 global temperature | K | 284.4 | – | 283.8 | 283.8 | 282.5 |
| *Winds* |  |  |  |  |  |  |
| south peak eastward surface stress (NCEP) | N/m² | 0.1866 | 0.08504 | 0.1445 | 0.1107 | 0.07739 |
| south upper jet speed (NCEP 250 hPa) | m/s | 27.97 | 42.83 | 30.08 | 30.2 | 25.97 |
| north upper jet speed (NCEP 250 hPa) | m/s | 24.7 | 30.6 | 26.6 | 26.7 | 25.42 |
| south Hadley strength (NCEP) | 10⁹ kg/s | -83.92 | -60.09 | -52.95 | -58.9 | -32.44 |
| north Hadley strength (NCEP) | 10⁹ kg/s | 75.13 | 65.26 | 37.11 | 40.34 | 52.46 |
| *Water (GPCP)* |  |  |  |  |  |  |
| global precipitation | mm/day | 2.691 | 3.508 | 3.362 | 3.357 | 3.119 |
| zonal RMS precipitation | mm/day | – | 1.066 | 0.9282 | 0.9717 | 0.9689 |
| map correlation precipitation |  | – | 0.5072 | 0.7297 | 0.7115 | 0.538 |
| rain within 10° of the equator | mm/day | 4.542 | 5.098 | 5.184 | 5.3 | 4.437 |
| rain at 20–30° | mm/day | 1.915 | 3.124 | 2.839 | 2.718 | 2.907 |
| rain belt, swing | ° | 9.982 | 6.487 | 7.069 | 8.796 | 7.339 |
| global precipitable water (NCEP) | kg/m² | 24.16 | 24.29 | 25.53 | 25.13 | 21.71 |
| *Rain by region (GPCP)* |  |  |  |  |  |  |
| rain, Sahara | mm/day | 0.184 | 3.3 | 1.163 | 1.162 | 1.515 |
| rain, Amazon | mm/day | 6.35 | 2.209 | 5.724 | 5.699 | 5.176 |
| rain, Sahel | mm/day | 1.587 | 4.346 | 3.263 | 3.422 | 3.963 |
| rain, India | mm/day | 3.073 | 4.915 | 4.106 | 4.264 | 4.021 |
| *Health* |  |  |  |  |  |  |
| largest jump across the lowest interface | K | – | 52.76 | 38.46 | 39.67 | 45.05 |

The response to doubled CO₂ (sea prescribed, 2,562 cells; the working set's forcing and
feedback are the means of six members, the default's of three; coupled for the last
row). The aims are a forcing of about 3.9 W/m² and a feedback of about 1.7 W/m² per K.

|                                    | default | working set (this set) |
| ---------------------------------- | ------- | ---------------------- |
| forcing, W/m²                      | 5.96    | 4.05                   |
| feedback, W/m² per K               | 1.79    | 1.79                   |
| forcing over feedback, K           | 3.34    | 2.26                   |
| coupled warming for doubled CO₂, K | 2.91    | 3.05                   |

(The default's forcing and feedback have both M2.16.3 fixes on.)

### What it does not fix or makes worse

Against the old layers' set, the set gains on the winds, the maps and the poles. The
jets: the southern upper jet is 30.1 m/s at 10,242 cells (was 39.8; observed 28.0) and
the northern 26.6 at 46.3° N (was 52.5° N; observed 24.7 at 36.9° N); at 2,562 cells
30.2 and 26.7 (were 39.0 and 29.4). With the sea prescribed at 10,242 cells the land map's
error is 2.93 K (was 3.66), the sea-level pressure map's 4.55 hPa (4.93) and the rain
map's correlation 0.730 (0.643). The Hadley cells' edges are at 29.6° S and 30.2° N (were
25.1° and 27.8°; observed 31.7° and 32.5°). Siberia is 0.1 K too warm (was 2.3) and
Antarctica south of 60° S 1.9 K too cold (was 3.7). Coupled, the Arctic Ocean is 1.8 K too
cold (was 3.4) and its minimum ice is 2.7 M km² (was 0.7). The costs follow, most
important first.

- The planet loses 4 W/m² too much at the top, and the cause is the air aloft (O-77). The
  net is −3.35 W/m² (the members' mean; −3.20 at 10,242 cells) against 0.99 (was −1.46 and
  −1.60), and the clear-sky outgoing longwave 269.5 (268.2) against its aim of 266.0 (was
  268.0 and 266.9). Absorbed sunlight is on its aim; the outgoing longwave is 244.8
  against 240.4. The longwave constants are not the cause: on the observed columns the
  same constants give the outgoing longwave within 0.4 W/m² of its aim (263.57 against
  263.93). The whole 3.5 W/m² of clear-sky excess is the model's own state: layer 4
  (σ 0.4 to 0.6) too warm by 3.7 K accounts for 2.0, layer 3's humidity (22% too dry)
  for 1.0, layer 2's warmth (6.3 K) for 0.7 and layer 3's warmth (2.4 K) for 0.4. Layers
  2 to 4 are +6.2, +2.4 and +3.8 K against NCEP (were +2.6, +1.4 and +1.1). Layer 4 is
  too warm at every latitude, although the radiation cools it more than line by line
  does (65 against 46 W/m² on the 290 K column), so its heating by condensation and
  convection, or the flow, is the suspect; not traced. The surface gives the air 109.4
  W/m² of latent and sensible heat together against the published 102.7, and the net
  heat into the sea at 10,242 cells is −4.0 W/m² against +2.2: about 6 W/m² too much,
  which the air carries up as rain and loses at the top.
- The coupled planet is colder, which the loss above explains. Coupled at 10,242 cells
  (year 9): global 287.08 K (−1.2; was −0.5), land 279.14 K (−3.3; was −2.3), the
  tropical ocean 298.09 K (−2.1; was −1.0), the Southern Ocean 5.9 K too warm (was 6.2);
  the sea ice is 10.6 M km² annual, 16.7 at its maximum and 2.7 at its minimum in the
  north (observed 9.4, 13.3 and 4.3) and 0.7 and 1.5 annual and maximum in the south (8.9
  and 14.5). The land map's error is 5.14 K (was 4.67), the rain map's correlation 0.55
  (0.56), the clear-sky downward longwave 295.8 W/m² against 311.0 (it was 306.8 at 2,562
  cells), the precipitable water 22.10 kg/m² against 24.16, and the largest jump across
  the lowest interface 47.6 K (40.5). The net at the top is −0.2. The coupled warming for
  doubled CO₂ is 3.05 K (was 2.92).
- Rain is 3.36 mm/day against 2.69 (was 3.27; default 3.51), the latent heat 96.3 W/m²
  (97.1 at 10,242 cells) against 82.0 and the sensible heat 13.1 (11.0) against 20.7
  (was 93.5 and 15.6). Rain at 20° to 30° is 2.72 mm/day against 1.91 (was 2.78).
  Convection's share of the rain fell to 0.39 (0.32 at 10,242 cells) from 0.58 (0.54).
- The humidity of layers 2 and 3 is 0.85 and 0.78 of NCEP's (members; 0.88 and 0.82 at
  10,242 cells), against the mended targets. At the thresholds taken, layers 2 to 6 hold
  0.0457, 0.245, 1.244, 3.543 and 8.382 g/kg against 0.0578, 0.328, 1.192, 3.651 and
  7.910: layer 3 about 25% too dry and layer 6 about 6% too moist, and the three
  thresholds cannot mend both. The fit's best put the bottom threshold on its lower
  bound (0.80) for the third time (O-77). The top layer holds 0.0022 g/kg (its aim is at
  most 0.00698).
- The Hadley cells are weak: 53 and 37 × 10⁹ kg/s at 10,242 cells (59 and 40 for the
  members) against 83.9 and 75.1 observed at σ 0.4 (were 57 and 48). The northern jet is
  still 9° too far north (7° at 2,562 cells). The heat carried poleward by the atmosphere
  is 4.68 PW at 40° S, 4.03 at 40° N and 1.33 at 70° N against 6.52, 5.44 and 1.69 (was
  4.36, 4.24 and 1.25). The southern peak surface stress is 0.144 N/m² against 0.187 and
  the northern 0.064 against 0.074; the rain belt swings 7.1° against 10.0.
- Cloud cover is 0.567 (members' mean; 0.572 at 10,242 cells) against 0.674 ± 0.08, outside
  its band, and the low cloud's fitted albedo (0.314) is below the high cloud's (0.5868):
  the two sheets are still trading cover against brightness (O-25, O-71). The closures'
  fit ended at a cost of 9.14 (the old chain's best was 5.0). Its largest misses, in
  tolerances: the shortwave cloud effect over land −30.0 against −33.8 ± 2 (1.9), cloud
  cover (1.3), the zonal RMS of the longwave cloud effect 11.8 W/m² (1.2) and of the
  shortwave 12.2 (1.0), and the shortwave cloud effect over sea −52.6 against −50.6 ± 2
  (1.0).
- The Sahara (rain 1.16 mm/day against 0.18), the Sahel (3.26 against 1.59) and India
  (4.11 against 3.07) are too wet (were 0.91, 2.37 and 3.09; the Amazon is better, 5.72
  against 6.35, was 4.62). The land is too cold in India by 2.1 K and the Sahel by 2.4,
  and Tibet at 2,562 cells is 5.5 K too warm (280.5 K against 275.0).
- The forcing of doubled CO₂ is at the edge of its tolerance: 4.05 ± 0.08 W/m² over six
  members against 3.9 ± 0.15 (the chain's three gave 4.08 ± 0.16), and 4.32 for the one
  pair at 10,242 cells (was 4.15). Its parts, over six members: clear-sky longwave 4.23
  (the old set's 4.30), absorbed sunlight +0.25 (was −0.44) and the longwave cloud effect
  −0.43 (was +0.11). The feedback is 1.79 W/m² per K (1.65 at 10,242 cells) against 1.7.
- Not re-measured for this set: the polar winter with the sea prescribed (the Arctic and
  Antarctic winter figures of the old set). Coupled, skin temperature minus ERA5 by
  month: the Arctic (70° to 90° N) between +1.8 K (May) and −5.4 K (March), −3.1 to
  −5.4 K from December to March (the old set: autumn 5 to 8 K too warm, late winter 8 to
  12 K too cold); 50° to 70° N −1.5 to −6.2 K all year; 30° S to 30° N −2.7 to −3.2 K
  all year; 50° to 70° S +5.0 to +7.2 K all year. Coupled, layers 2 to 6 hold 0.66, 0.54,
  0.81, 0.88 and 0.97 of NCEP's humidity.

## Notes on the observed values

- CERES's clear sky is sampled over cloud-free scenes. The model's clear sky is its column with the clouds removed, so its clear-sky outgoing longwave is aimed at 266 W/m² (not 268.3) and the longwave cloud effect at 25.5 (not 27.9).
- NCEP's surface fluxes are a reanalysis's. The published budget is Wild et al. (2015), Table 3: sensible 20.7, latent 82.0, downward longwave 341.5 W/m².
- Layer 1 (above σ 0.25) takes in the stratosphere, so its observed "temperature" by the model's definition (236 K) is 21 K above its mass-mean (215 K).
- In prescribed runs the sea rows are trivially right.
