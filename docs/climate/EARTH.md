# Earth against observations

The scorecard of the model on Earth and the constants tuned against it. The file is replaced in place as the numbers change: it is the current state, not a history (earlier comparisons are in [OBSERVATIONS.md](OBSERVATIONS.md), O-42). The tables are made by `output/m2.16.4/earth_tables.py` from the scorecard CSVs, not typed. The current default model is the section "The default model (the working set of M2.16.5, the default since 2026-11-24)"; the first section is the model before M2.16.

## How the numbers are made

- **Prescribed** runs hold the sea's temperature and ice at observed values (`--prescribed-sea data/reference/prescribed_sea.bin`): three years, the third scored. The sea rows are then trivially right. **Coupled** runs use the model's own ocean and ice: the nine-year preset, the ninth year scored.
- Grids: 2,562 cells for experiments, 10,242 cells for the final say.
- `.venv/bin/python scripts/scorecard.py output/<run> --csv FILE` scores a run against the references in [reference/earth/SOURCES.md](../../reference/earth/SOURCES.md); `--members` adds the spread of several runs.
- The noise column is the standard deviation over six members of the prescribed 2,562-cell run (CO₂ 420.000 to 420.0005 ppm), in `output/m2.16.2/baseline`. A difference under about two noises is not a result.
- One column: `fms-climate run --terrain-frequency 160 --climate-frequency 16 --heightmap data/ETOPO_2022_v1_60s_N90W180_surface.tif --prescribed-sea data/reference/prescribed_sea.bin --years 3 --out-dir output/<run>` (`--climate-frequency 32` for 10,242 cells; leave out `--prescribed-sea` and `--years` for a coupled run; `--params FILE` for another set; the current defaults need none). See [CLI.md](CLI.md).

## The model before M2.16 (the old defaults)

These were the model's defaults until 2026-11-24; `fms-climate run --params reference/earth/before-m2.16.params --levels 0.25,0.5,0.85` reproduces them.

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

## The default model (the working set of M2.16.5, the default since 2026-11-24; snow on sea ice 0.80 since 2026-11-26)

_Since 2026-11-26 (the user's decision; OBSERVATIONS.md O-83, O-84, O-86):_ the snow on sea
ice has albedo 0.80 (`ocean.ice.snow_albedo`; it was the sea-ice scheme's 0.65), the value at
which the clear-sky albedo over snow-covered Arctic sea ice meets CERES's in the first sunlit
months. Nothing else changed: the closures were not refitted (the chain found nothing to
refit). The table's three default columns are runs with it (`output/m2.16.5/arctic/chain4`,
`snow-members`, `snow/cpl-a080`); the text of this section below the table still describes
the runs of 2026-11-24, except as follows.

- With the sea prescribed, little moves: the net at the top is −1.79 W/m² on three members
  (it was −1.47) and −1.41 at 10,242 cells (−1.30); absorbed sunlight is 240.5 W/m² on the
  members (241.3) and 238.9 at 10,242 cells (239.9), which is now 1.0 outside its tolerance
  there; the forcing of doubled CO₂ is 3.88 ± 0.10 W/m² on three members and 3.85 at 10,242
  cells.
- Coupled at 10,242 cells (two runs of nine years, year 9): the Arctic keeps its summer ice,
  2.9 and 3.3 M km² at its least over years 5 to 9 (it was 0.0; observed 4.3), and the warm
  autumn is gone (the worst month of the five-year mean is −2.9 and −3.6 K against ERA5; it
  was +9.1 K). Winter ice is more extensive than observed (15.7 M km² against 13.3).
- The coupled planet is colder: the globe −0.44 and −0.32 K, land −1.94 and −1.77 K, the
  tropical ocean −1.75 and −1.40 K (they were +0.09, −1.38 and −1.28 K), and the land map's
  error is 4.64 and 4.86 K (4.52). My reading: the dark snow had been hiding part of the
  loss at the top (fault 9 in FAULTS.md).
- The coupled warming for doubled CO₂ is 3.13 K at 2,562 cells and 3.5 to 3.6 K at 10,242
  cells (it was 2.89 and 3.11 K).
- Two runs of the same set differ in year 9 by 0.1 to 0.2 K on the globe and on land, 0.35 K
  on the tropical ocean and 3 K in the Arctic's worst month, so the Arctic's months are read
  on the mean of years 5 to 9 (O-84).

These values and these layers (`--levels 0.125,0.25,0.4,0.6,0.85`) are the model's defaults
since the switch (the user's decision of 2026-11-24, O-81), so no `--params` or `--levels` is
needed; `reference/earth/anchored.params` holds the same values with their sources. The
tables below are O-80's chain, run before the switch with the set given explicitly; the
switched model reproduces such runs bit for bit (O-81). This is the working set of the evening of 2026-11-24 on the
thin-top layers, with the humidity reference mended above 300 hPa (O-75) and
`radiation.shortwave_pressure_path` on (O-78, O-80), so it needs a build that knows that
parameter. The set without the switch is this file at commit
472c360; the set for the old layers (σ 0.25, 0.4, 0.55, 0.7, 0.85) is this file at commit
76113a7. The layers, the mend, keeping `surface_layer.top_profile` and adopting the switch
are the user's decisions of 2026-11-24; the user made this set the default on 2026-11-24. The
same switches are on as before: the two defect fixes of M2.16.3
(`moisture.exact_condensation_level`, `surface_layer.wetness_in_buoyancy`), the surface
air's lapse rate of 6.5 K/km (`surface_layer.air_lapse_rate`, O-61),
`surface_layer.top_profile` (what crosses the bottom layer's top carries the leaving
layer's value at that interface, no chosen number) and `radiation.capped_top_profile`.

The water bands, the continuum and the CO₂ band's width and wing are fixed outside any
run, by a damped least-squares fit (`scripts/anchor_longwave.py`, on the thin-top layers
and the mended columns, four constants, the anchor's averaging term 2.6 W/m² as measured
on these layers) against observed columns on six layers (CERES clear-sky outgoing
longwave and NCEP clear-sky downward longwave by 10 K bin of 2 m temperature, CO₂'s share
of the greenhouse effect, the fall of outgoing longwave under doubled CO₂ and the rise of
outgoing longwave per kelvin on an idealised column). Line-by-line columns are a check,
not a target (O-76). The rest is fitted in runs (Earth, sea prescribed, 2,562 cells),
each group against what it controls: `moisture.stratosphere_factor` against the top
layer's global temperature (212.63 K, NCEP's mass mean above σ 0.125; not refitted for
the switch), `moisture.condensation_humidity` against NCEP's humidity of layers 2 to 6
(extended above 300 hPa), and `radiation.rayleigh`, `radiation.water_absorption`,
`land.albedo` and `moisture.clouds.*` against CERES's clear-sky and cloud effects, the
downward longwave at the surface (341.5 W/m²) and, softly, the cloud cover
(0.674 ± 0.08). The fit of the thresholds put its best on the bottom threshold's lower
bound for the fifth time, so the nearest evaluation inside the bounds was taken (O-80;
it is about 1.2 beyond the fit's noise of the best). The closures' fit kept its start,
the afternoon's values, so the clouds' constants, `land.albedo` and `radiation.rayleigh`
are the afternoon set's and `radiation.water_absorption` is 0.14 (its unit is now per
root of pressure-weighted water). `radiation.co2_wing` is fixed outside runs, and the
forcing of doubled CO₂ at a fixed sea is a check (3.92 ± 0.06 W/m² over six members
against 3.9 ± 0.15), no longer a fit target. Not aimed at by any fit: the net at the top,
the outgoing longwave, the clear-sky downward longwave, the land temperature, rain, the
winds and the feedback. The file's header gives the sources and `scripts/earth_chain.py`
repeats the two refitted groups.

| constant                                      | before M2.16   | default now                                            |
| --------------------------------------------- | -------------- | ------------------------------------------------------ |
| radiation.shortwave_pressure_path             | false          | true                                                   |
| moisture.stratosphere_factor                  | 1.0            | 0.921                                                  |
| moisture.condensation_humidity                | 0.45, 0.7, 0.9 | 0.68, 0.77, 0.82                                       |
| moisture.clouds.critical_humidity (high, low) | 0.45, 0.5      | 0.312, 0.6064                                          |
| moisture.clouds.albedo (high, low)            | 0.4, 0.5       | 0.5868, 0.314                                          |
| moisture.clouds.convective                    | 0.15           | 0.07751                                                |
| moisture.clouds.emissivity (set, not fitted)  | 0.8, 1.0       | 1, 1                                                   |
| land.albedo                                   | 0.2            | 0.2395                                                 |
| radiation.rayleigh                            | 0.06           | 0.08103                                                |
| radiation.water_absorption                    | 0.062          | 0.14                                                   |
| radiation.water_opacity                       | 60.0           | 51.5335                                                |
| radiation.water_spread                        | 10.0           | 9.34552                                                |
| radiation.water_weights                       | 0.25 each      | 0.0260684499, 0.0769300909, 0.2270268820, 0.6699745773 |
| radiation.water_edge                          | 0.02           | 0.3                                                    |
| radiation.continuum_opacity                   | 0.03           | 0.0118026                                              |
| radiation.co2_wing                            | 30.0           | 16.2872                                                |
| radiation.co2_width                           | 160.0          | 179.459                                                |
| radiation.ozone_absorption                    | 0.046          | 0.030                                                  |
| surface_layer.air_lapse_rate                  | 0              | 0.0065                                                 |

Same rows as above, for the radiation, surface, temperature, layers, water and regions,
with the southern stress, the upper jets and Hadley strength from the winds; sea ice and
the other winds left out. The prescribed 10,242 column is the run `fine`; the prescribed
2,562 column is the mean of the chain's three members; the coupled column is year 9 at
2,562 cells. The layer rows and their observed values are on the thin-top layers (σ
levels 0.125, 0.25, 0.4, 0.6 and 0.85) in the three fitted columns; the before-M2.16 column is
on its own four layers (observed 236.1, 243.6, 270.8 and 284.4 K). The Hadley strengths'
observed values are now read at σ 0.4 (83.9 and 75.1; they were 79.7 and 72.2 on the old
layers, which is what the before-M2.16 column was scored against). The seasonal range row was
not scored for these three columns; coupled at 10,242 cells it is 31.3 K against 32.8.

| measure | units | observed | before M2.16, prescribed 10,242 | default, prescribed 10,242 | default, prescribed 2,562 | default, coupled 2,562 |
| --- | --- | --- | --- | --- | --- | --- |
| *Radiation (CERES)* |  |  |  |  |  |  |
| global absorbed sunlight | W/m² | 241.4 | 227.9 | 238.9 | 240.5 | 238.4 |
| global outgoing longwave | W/m² | 240.4 | 230.1 | 240.4 | 242.3 | 238.4 |
| global net at the top | W/m² | 0.99 | -2.255 | -1.412 | -1.789 | 0.0161 |
| global clear-sky outgoing longwave | W/m² | 268.3 | 245.2 | 268.6 | 269.9 | 269 |
| global clear-sky absorbed sunlight | W/m² | 287.2 | 292.2 | 286.1 | 286.4 | 286.6 |
| global shortwave cloud effect | W/m² | -45.72 | -64.29 | -47.13 | -45.92 | -48.23 |
| global longwave cloud effect | W/m² | 27.88 | 15.07 | 28.2 | 27.67 | 30.61 |
| global cloud cover | 0–1 | 0.674 | 0.6476 | 0.5326 | 0.527 | 0.5351 |
| zonal RMS absorbed sunlight | W/m² | – | 24.12 | 13.41 | 11.99 | 18.14 |
| zonal RMS outgoing longwave | W/m² | – | 14 | 13.07 | 15.24 | 11.6 |
| zonal RMS shortwave cloud effect | W/m² | – | 25.98 | 10.87 | 9.735 | 13.06 |
| zonal RMS longwave cloud effect | W/m² | – | 16.32 | 11.3 | 12.51 | 11.41 |
| *Surface (NCEP)* |  |  |  |  |  |  |
| global downward longwave | W/m² | 336.8 | 347 | 340.8 | 340.1 | 336.2 |
| global clear-sky downward longwave | W/m² | 311 | 314.7 | 310.5 | 309.8 | 304.1 |
| global sensible heat (published) | W/m² | 20.7 | 3.668 | 6.039 | 8.655 | 9.203 |
| global latent heat (published) | W/m² | 82 | 101.3 | 97.74 | 95.96 | 91 |
| *Temperature (ERA5)* |  |  |  |  |  |  |
| land surface temperature | K | 282.4 | 283.7 | 282.2 | 282.5 | 281 |
| map RMSE surface temperature over land | K | – | 3.675 | 2.873 | 3.253 | 4.793 |
| seasonal range, land 40–70° N | K | 32.84 | 35.28 | – | – | – |
| *Temperature by region (ERA5 skin)* |  |  |  |  |  |  |
| Arctic Ocean | K | 261.9 | 259.7 | 261 | 260.8 | 256 |
| Southern Ocean | K | 274.9 | 274.8 | 274.8 | 274.8 | 282.3 |
| Siberia | K | 265.2 | 264.7 | 266 | 264.8 | 262 |
| Sahara | K | 300.2 | 299.8 | 299.8 | 299.9 | 298.1 |
| Amazon | K | 298 | 306 | 297.4 | 297.5 | 295.3 |
| Tibet | K | 275 | 275.7 | 273 | 281.2 | 274.4 |
| *Layers (NCEP)* |  |  |  |  |  |  |
| layer 1 global temperature | K | 235.5 | 219.2 | 211.5 | 212.3 | 211.6 |
| layer 2 global temperature | K | 218.4 | 246.6 | 220.3 | 220 | 217.4 |
| layer 3 global temperature | K | 237.2 | 272.2 | 238.5 | 238.3 | 235.6 |
| layer 4 global temperature | K | 257.4 | 282.8 | 260.9 | 261 | 258.3 |
| layer 5 global temperature | K | 274.1 | – | 274.6 | 274.7 | 273.5 |
| layer 6 global temperature | K | 284.4 | – | 284.4 | 284.4 | 284 |
| *Winds* |  |  |  |  |  |  |
| south peak eastward surface stress (NCEP) | N/m² | 0.1866 | 0.08504 | 0.152 | 0.1094 | 0.07324 |
| south upper jet speed (NCEP 250 hPa) | m/s | 27.97 | 42.83 | 28.79 | 28.34 | 23.99 |
| north upper jet speed (NCEP 250 hPa) | m/s | 24.7 | 30.6 | 25.07 | 24.39 | 22.3 |
| south Hadley strength (NCEP) | 10⁹ kg/s | -83.92 | -60.09 | -59.59 | -65.27 | -41.79 |
| north Hadley strength (NCEP) | 10⁹ kg/s | 75.13 | 65.26 | 37.8 | 41.75 | 52.7 |
| *Water (GPCP)* |  |  |  |  |  |  |
| global precipitation | mm/day | 2.691 | 3.508 | 3.379 | 3.345 | 3.168 |
| zonal RMS precipitation | mm/day | – | 1.066 | 0.9355 | 0.9701 | 0.8876 |
| map correlation precipitation |  | – | 0.5072 | 0.7381 | 0.716 | 0.6078 |
| rain within 10° of the equator | mm/day | 4.542 | 5.098 | 5.187 | 5.311 | 4.683 |
| rain at 20–30° | mm/day | 1.915 | 3.124 | 2.878 | 2.697 | 2.745 |
| rain belt, swing | ° | 9.982 | 6.487 | 7.889 | 8.905 | 8.026 |
| global precipitable water (NCEP) | kg/m² | 24.16 | 24.29 | 25.3 | 24.86 | 23 |
| *Rain by region (GPCP)* |  |  |  |  |  |  |
| rain, Sahara | mm/day | 0.184 | 3.3 | 1.617 | 1.476 | 1.187 |
| rain, Amazon | mm/day | 6.35 | 2.209 | 5.891 | 5.912 | 5.08 |
| rain, Sahel | mm/day | 1.587 | 4.346 | 3.731 | 3.765 | 2.954 |
| rain, India | mm/day | 3.073 | 4.915 | 3.88 | 3.388 | 3.141 |
| *Health* |  |  |  |  |  |  |
| largest jump across the lowest interface | K | – | 52.76 | 38.54 | 39.94 | 41.97 |

The response to doubled CO₂ (sea prescribed, 2,562 cells; the default now's forcing and
feedback are the means of six members, the before-M2.16 model's of three; coupled for the last
row). The aims are a forcing of about 3.9 W/m² and a feedback of about 1.7 W/m² per K.

|                                    | before M2.16 | default now |
| ---------------------------------- | ------------ | ----------- |
| forcing, W/m²                      | 5.96         | 3.92        |
| feedback, W/m² per K               | 1.79         | 1.78        |
| forcing over feedback, K           | 3.34         | 2.20        |
| coupled warming for doubled CO₂, K | 2.91         | 2.89        |

(The before-M2.16 forcing and feedback have both M2.16.3 fixes on.)

At 10,242 cells the coupled warming after nine years is 3.11 K (288.36 to 291.47 K; O-82),
inside the exit rule's 2 to 4.5 K.

### What it does not fix or makes worse

Against the afternoon set (the same layers, without the switch), the set gains on the
coupled planet and the winds: the coupled globe is +0.1 K (was −1.2), land −1.4 K (was
−3.3) and the tropical ocean −1.3 K (was −2.1), the coupled land map's error 4.52 K (was
5.14) and its rain map's correlation 0.611 (0.548); the jets are on their observed speeds
at 10,242 cells (28.8 and 24.9 m/s against 28.0 and 24.7; were 30.1 and 26.6); the forcing
of doubled CO₂ is on its aim (3.92 ± 0.06 W/m², was 4.05 ± 0.08); the clear-sky downward
longwave is back on target (310.1 W/m² against 311.0; was 307.5); layers 2 and 3 are
within 1.7 and 1.2 K of NCEP (were +6.2 and +2.4 K); and the sea-level pressure map's
error is 4.21 hPa (was 4.55). The costs follow, most important first (O-80).

- The clear sky still loses 4 W/m² too much, and cloud covers 2 of it. The net is −1.47
  W/m² (the members' mean; −1.30 at 10,242 cells) against 0.99 (was −3.35 and −3.20), but
  the gain of 1.9 is the longwave cloud effect's (27.5 against 25.5 ± 1.5, so now 0.5 out
  of its tolerance): the clear-sky outgoing longwave is 270.2 (269.0 at 10,242 cells)
  against its aim of 266.0, 0.7 more than the afternoon set's, and with the longwave cloud
  effect on its aim the net would be about −3.5. It is the thresholds' refit that does
  it, not the switch alone: a higher top threshold gives more high cloud and a lower
  bottom one less low cloud. The state accounts for 4.6 W/m² of the clear-sky outgoing
  longwave: layer 4's warmth 1.9, layer 3's dryness 1.5, layer 2's dryness 0.8, layer 5's
  warmth 0.5. Layers 2 to 4 are +1.7, +1.2 and +3.5 K against NCEP (were +6.2, +2.4 and
  +3.8); layer 4 is too warm at every latitude, and neither it nor the dryness of layers
  2 and 3 has a cause. The outgoing longwave is 242.8 against 240.4 (244.8 before).
- The Arctic loses its summer ice and is warm in autumn, and the Southern Ocean is too
  warm. Coupled at 10,242 cells (year 9): the north's sea ice is 7.4 M km² annual, 14.4 at
  its maximum and 0.0 at its minimum (0.1 at 2,562 cells) against 9.4, 13.3 and 4.3 (the
  afternoon set kept 2.7, on a planet 1.2 K too cold); the Arctic Ocean is 2.8 K too warm
  (was 1.8 K too cold). Skin temperature minus ERA5 north of 70° N is +9.0 K in November
  and +7.6 in December (+3.1 in January, −1.5 in February, −1.3 in March; the afternoon
  set was −5.4 K in March). The Southern Ocean is 7.0 K too warm (was 5.9), Antarctica
  south of 60° S 6.7 K too warm (was 3.8), and the south's ice 0.3 M km² annual and 0.7 at
  its maximum (8.9 and 14.5 observed). 30° S to 30° N is 2 K too cold all year, and 50° to
  70° S 6 to 8 K too warm; the globe's +0.1 K is a balance of these. Coupled, the jets
  are weaker than with the sea prescribed (23.3 and 22.6 m/s; the southern one 11° too far
  north) and the Hadley cells 39 and 45 × 10⁹ kg/s.
- The surface gives too little sensible heat: 8.8 W/m² (6.4 at 10,242 cells) against 20.7
  (was 13.1 and 11.0). With the switch the two lowest layers absorb 6.1 W/m² more
  sunlight, the bottom layer is 0.6 K warmer and takes less from the surface. Latent heat
  is 96.3 W/m² (97.8 at 10,242 cells) against 82.0, latent and sensible together 105.1
  against the published 102.7 (was 109.4), and the net heat into the sea at 10,242 cells
  is −1.5 W/m² against +2.2 (was −4.0).
- Rain is 3.35 mm/day against 2.69 (3.39 at 10,242 cells; before M2.16 3.51), and 2.71 at 20°
  to 30° against 1.91. Convection's share of the rain is 0.42 (0.37 at 10,242 cells).
- The air aloft is dry and the bottom layer moist. The humidity of layers 2 and 3 is 0.62
  and 0.71 of NCEP's (members; 0.66 and 0.75 at 10,242 cells; were 0.85 and 0.78), against
  the mended targets: at the thresholds taken layers 2 to 6 hold 0.0356, 0.232, 1.223,
  3.592 and 8.376 g/kg against 0.0578, 0.328, 1.192, 3.651 and 7.910. The fit's best put
  the bottom threshold on its lower bound (0.80) for the fifth time; at the bound the
  bottom layer is still 5.4% too moist (5.9% at the values taken), so the bound is not
  what stops the fit (my reading), and going lower removes more low cloud. The top layer
  holds 0.0017 g/kg (its aim is at most 0.00698).
- The Hadley cells are weak: 59 and 41 × 10⁹ kg/s at 10,242 cells (64 and 43 for the
  members) against 83.9 and 75.1 observed at σ 0.4. Their edges are at 28.2° S and 28.9°
  N (26.3° and 29.0° for the members; observed 31.7° and 32.5°). The northern jet is
  still 8° too far north (7° at 2,562 cells) and the southern one 3.8° too far south at
  10,242 cells. The heat carried poleward by the atmosphere is 3.99 PW at 30° S, 3.98 at
  40° N and 1.30 at 70° N against 5.93, 5.44 and 1.69. The southern peak surface stress
  is 0.150 N/m² against 0.187 and the northern 0.065 against 0.074; the rain belt swings
  8.4° against 10.0.
- Cloud cover is 0.526 (members' mean; 0.528 at 10,242 cells) against 0.674 ± 0.08,
  outside its band (was 0.567), and the low cloud's fitted albedo (0.314) is below the
  high cloud's (0.5868): the two sheets are still trading cover against brightness (O-25,
  O-71). The closures' fit kept its start, at a cost of 10.42 (the afternoon's ended at
  9.14); its misses, in tolerances: cloud cover 0.525 (1.9), the shortwave cloud effect
  over land −31.0 against −33.8 ± 2 (1.4), the longwave cloud effect 27.4 (1.3), its zonal
  RMS 12.8 W/m² (1.3), and the shortwave cloud effect over sea (0.7). The longwave cloud
  effect is 0.5 outside its tolerance (0.8 at 10,242 cells), and low cloud fell with the
  bottom threshold (0.474 to 0.392).
- The regions: the Sahara (rain 1.40 mm/day against 0.18), the Sahel (3.67 against 1.59)
  and India (3.68 against 3.07; was 4.11) are too wet (the Amazon 5.75 against 6.35).
  Temperature minus ERA5: Siberia +1.4 K (was +0.1), Antarctica −0.8 (was −1.9), India
  −1.6, the Sahel −2.7 and Tibet −2.7 at 10,242 cells (+5.1 at 2,562).
- The top layer at 10,242 cells is 211.63 K, 1.0 under its aim (out of tolerance by 0.5);
  `moisture.stratosphere_factor` was not refitted for the switch. Precipitable water is
  25.31 kg/m² at 10,242 cells (out by 0.15).
- Not re-measured for this set: the polar winter with the sea prescribed (the Arctic and
  Antarctic winter figures of the old set).

## Notes on the observed values

- CERES's clear sky is sampled over cloud-free scenes. The model's clear sky is its column with the clouds removed, so its clear-sky outgoing longwave is aimed at 266 W/m² (not 268.3) and the longwave cloud effect at 25.5 (not 27.9).
- NCEP's surface fluxes are a reanalysis's. The published budget is Wild et al. (2015), Table 3: sensible 20.7, latent 82.0, downward longwave 341.5 W/m².
- Layer 1 (above σ 0.25) takes in the stratosphere, so its observed "temperature" by the model's definition (236 K) is 21 K above its mass-mean (215 K).
- In prescribed runs the sea rows are trivially right.
