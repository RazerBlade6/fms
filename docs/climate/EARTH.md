# Earth against observations

The scorecard of the default model on Earth and the constants behind it. Replaced in
place: the current state, not a history. What is still wrong, with causes and tests, is in
[FAULTS.md](FAULTS.md); findings are in [OBSERVATIONS.md](OBSERVATIONS.md).

## How the numbers are made

- **Prescribed** runs hold the sea's temperature and ice at observed monthly values
  (`--prescribed-sea data/reference/prescribed_sea.bin`), so the sea rows are trivially
  right. **Coupled** runs use the model's own ocean and ice: nine years, year 9 scored.
- **Grids:** 2,562 cells for experiments; 10,242 cells has the final say.
- **Scoring:** `.venv/bin/python scripts/scorecard.py output/<run> --csv FILE`, against
  the references in [reference/earth/SOURCES.md](../../reference/earth/SOURCES.md).
- **The chain:** `scripts/earth_chain.py run --params FILE --out DIR --steps members,fine`
  runs three members at 2,562 cells and one run at 10,242 with the sea prescribed, each
  also with doubled CO₂ and with a sea 4 K warmer, and writes `DIR/report.txt` with the
  kept targets and their tolerances. Without `--steps` it also refits the two starred
  groups below.
- **One run:** `fms-climate run --terrain-frequency 160 --climate-frequency 16 --heightmap
  data/ETOPO_2022_v1_60s_N90W180_surface.tif` (`--climate-frequency 32` for 10,242 cells),
  with `--prescribed-sea FILE --years 3` for a prescribed run.
- **Noise:** three members differ by up to 0.2 W/m² in the net at the top and 0.1 K on
  land. Two coupled runs of one set differ in year 9 by 0.1 to 0.2 K on the globe and on
  land, 0.35 K on the tropical ocean and 3 K in the Arctic's worst month, so the Arctic's
  months are read on the mean of years 5 to 9 (O-84).

## The default model

The model's defaults since 2026-11-28 (O-89): six layers (interfaces at σ 0.125, 0.25,
0.4, 0.6, 0.85) and the constants below. A run needs no `--params` or `--levels` for them.

- `reference/earth/anchored.params` holds the values with their sources;
  `reference/earth/working.params` is the same set.
- `reference/earth/pinned-2026-11-28.params` with the tag `m2.16-pin-2026-11-28` is the
  same model: the one M2.16 closed with.
- `reference/earth/before-m2.16.params` with `--levels 0.25,0.5,0.85` is the model before
  M2.16.

### How the constants are set

- **Fixed outside any run:** the water bands, the continuum and the CO₂ band's width and
  wing, by a least-squares fit (`scripts/anchor_longwave.py`) against observed columns on
  the six layers: CERES clear-sky outgoing longwave and NCEP clear-sky downward longwave
  by 10 K bin of 2 m temperature, CO₂'s share of the greenhouse effect, the fall of
  outgoing longwave under doubled CO₂ and its rise per kelvin on an idealised column.
  Line-by-line columns are a check, not a target (O-76).
- **Set from an observation, no fit:**
  - Snow on sea ice 0.80: CERES's clear-sky albedo over snow-covered Arctic sea ice
    (O-83).
  - The calm-air wind in the surface exchange, 4.0 m/s over the sea and 1.3 over land: the
    shortfall of the model's resolved 10 m wind against ERA5's mean speed (O-87, O-88).
  - Ozone's absorption of sunlight: Kiehl & Trenberth (1997).
- **Switches with no chosen number:** the surface air's humidity along the in-layer
  profile (O-86), what crosses the bottom layer's top carried at the interface's value
  (O-72), the shortwave's water counted along the pressure-weighted path (O-78), the
  parcel's exact condensation level and the surface's wetness in its buoyancy.
- **Fitted in runs** (Earth, sea prescribed, 2,562 cells; `scripts/earth_chain.py` repeats
  the two starred groups), each group against what it controls:
  - `moisture.stratosphere_factor`: the top layer's global temperature (212.63 K, NCEP's
    mass mean above σ 0.125).
  - `moisture.condensation_humidity` (\*): NCEP's humidity of layers 2 to 6, extended
    above 300 hPa (O-75).
  - `radiation.rayleigh`, `radiation.water_absorption`, `land.albedo` and
    `moisture.clouds.*` (\*): CERES's clear-sky sunlight and cloud effects, the downward
    longwave at the surface (341.5 W/m²) and, softly, the cloud cover (0.674 ± 0.08).
- **Checked, not fitted:** the forcing of doubled CO₂ with the sea fixed.
- **Not aimed at by any fit:** the net at the top, outgoing longwave, clear-sky downward
  longwave, land temperature, rain, the winds and the feedback.

| constant                                      | before M2.16   | default           |
| --------------------------------------------- | -------------- | ----------------- |
| layers (interior interfaces, σ)               | 0.25, 0.5, 0.85 | 0.125, 0.25, 0.4, 0.6, 0.85 |
| moisture.stratosphere_factor                  | 1.0            | 0.926             |
| moisture.condensation_humidity                | 0.45, 0.7, 0.9 | 0.89, 0.73, 0.82  |
| moisture.clouds.critical_humidity (high, low) | 0.45, 0.5      | 0.6525, 0.3485    |
| moisture.clouds.albedo (high, low)            | 0.4, 0.5       | 0.5369, 0.2783    |
| moisture.clouds.convective                    | 0.15           | 0.04702           |
| moisture.clouds.emissivity (set, not fitted)  | 0.8, 1.0       | 1, 1              |
| land.albedo                                   | 0.2            | 0.2389            |
| radiation.rayleigh                            | 0.06           | 0.07726           |
| radiation.water_absorption                    | 0.062          | 0.1383            |
| radiation.water_opacity                       | 60.0           | 51.5335           |
| radiation.water_spread                        | 10.0           | 9.34552           |
| radiation.water_weights                       | 0.25 each      | 0.0261, 0.0769, 0.2270, 0.6700 |
| radiation.water_edge                          | 0.02           | 0.3               |
| radiation.continuum_opacity                   | 0.03           | 0.0118026         |
| radiation.co2_wing                            | 30.0           | 16.2872           |
| radiation.co2_width                           | 160.0          | 179.459           |
| radiation.ozone_absorption                    | 0.046          | 0.030             |
| ocean.ice.snow_albedo                         | 0.65           | 0.80              |
| surface_layer.calm (over the sea)             | 1.0            | 4.0               |
| surface_layer.calm_over_land                  | 1.0            | 1.3               |
| surface_layer.air_lapse_rate                  | 0              | 0.0065            |
| surface_layer.air_humidity_profile            | false          | true              |
| surface_layer.top_profile                     | false          | true              |
| surface_layer.wetness_in_buoyancy             | false          | true              |
| radiation.shortwave_pressure_path             | false          | true              |
| radiation.capped_top_profile                  | false          | true              |
| moisture.exact_condensation_level             | false          | true              |

The water weights are given to four places; the file has them in full.

### Scorecard

- **Prescribed 10,242:** one run, year 3. **Prescribed 2,562:** the mean of the chain's
  three members.
- **Coupled:** year 9. The 10,242-cell run was made the night before the switch with the
  same values given as a file; the switched model reproduces such runs bit for bit (O-89).
- **Before M2.16:** on its own four layers, so its layer rows are left out.
- Observed values are those of the reference in each heading, except as the notes at the
  end say.

| measure | units | observed | before M2.16, prescribed 10,242 | prescribed 10,242 | prescribed 2,562 | coupled 10,242 | coupled 2,562 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| _Radiation (CERES)_ | | | | | | | |
| global absorbed sunlight | W/m² | 241.4 | 227.9 | 241.3 | 242 | 238.5 | 239.7 |
| global outgoing longwave | W/m² | 240.4 | 230.1 | 241.2 | 242.3 | 238 | 239.2 |
| global net at the top | W/m² | 0.99 | -2.255 | 0.1047 | -0.3176 | 0.4879 | 0.5365 |
| global clear-sky outgoing longwave | W/m² | 268.3 | 245.2 | 266.6 | 267.7 | 267.2 | 267.9 |
| global clear-sky absorbed sunlight | W/m² | 287.2 | 292.2 | 286.9 | 287.2 | 288.2 | 288.2 |
| global shortwave cloud effect | W/m² | -45.72 | -64.29 | -45.62 | -45.2 | -49.7 | -48.48 |
| global longwave cloud effect | W/m² | 27.88 | 15.07 | 25.38 | 25.43 | 29.14 | 28.72 |
| global cloud cover | 0–1 | 0.674 | 0.6476 | 0.6367 | 0.6351 | 0.6553 | 0.6525 |
| zonal RMS absorbed sunlight | W/m² | – | 24.12 | 13.18 | 11.08 | 20.74 | 18.45 |
| zonal RMS outgoing longwave | W/m² | – | 14 | 13.56 | 16.16 | 9.661 | 10.94 |
| zonal RMS shortwave cloud effect | W/m² | – | 25.98 | 10.76 | 8.97 | 15.05 | 13.19 |
| zonal RMS longwave cloud effect | W/m² | – | 16.32 | 12.24 | 13.8 | 10.31 | 11.41 |
| _Surface (NCEP)_ | | | | | | | |
| global downward longwave | W/m² | 341.5 | – | 346.7 | 346.4 | 348.6 | 347.7 |
| global clear-sky downward longwave | W/m² | 311 | 314.7 | 305.8 | 305.3 | 305 | 303.9 |
| global sensible heat | W/m² | 20.7 | 3.668 | 15.41 | 17.09 | 15.97 | 17.22 |
| global latent heat | W/m² | 82 | 101.3 | 92.83 | 91.87 | 90.24 | 89.69 |
| net heat into the sea | W/m² | 2.19 | – | 0.728 | 0.261 | 1.42 | 1.521 |
| _Temperature (ERA5)_ | | | | | | | |
| global surface temperature | K | 288.3 | – | 288.2 | 288.3 | 288.9 | 288.8 |
| land surface temperature | K | 282.4 | 283.7 | 282.5 | 282.6 | 281.9 | 281.8 |
| map RMSE surface temperature over land | K | – | 3.675 | 2.866 | 3.311 | 4.101 | 4.723 |
| seasonal range, land 40–70° N | K | 32.84 | 35.28 | – | – | 30.16 | – |
| _Temperature by region (ERA5 skin)_ | | | | | | | |
| Tropical ocean | K | 300.2 | – | 300.2 | 300.1 | 299.3 | 299 |
| Arctic Ocean | K | 261.9 | 259.7 | 260.8 | 260.2 | 261.2 | 255.9 |
| Southern Ocean | K | 274.9 | 274.8 | 274.9 | 274.8 | 282.9 | 283.3 |
| Siberia | K | 265.2 | 264.7 | 265.9 | 263.8 | 266.1 | 262.6 |
| Sahara | K | 300.2 | 299.8 | 300.3 | 300.3 | 298.6 | 298 |
| Amazon | K | 298 | 306 | 298.4 | 298.3 | 296.5 | 296.2 |
| Tibet | K | 275 | 275.7 | 273.3 | 280.5 | 269.1 | 276.3 |
| India | K | 299.4 | – | 297.9 | 296.4 | 295.5 | 295.8 |
| Sahel | K | 302.4 | – | 300.9 | 300.4 | 298.9 | 298.1 |
| _Layers (NCEP)_ | | | | | | | |
| top layer temperature, mass mean | K | 212.6 | – | 211.8 | 212.6 | 211.5 | 211.9 |
| layer 2 global temperature | K | 218.4 | – | 219.4 | 219.2 | 217.3 | 216.3 |
| layer 3 global temperature | K | 237.2 | – | 237.7 | 237.5 | 235.6 | 235.1 |
| layer 4 global temperature | K | 257.4 | – | 260 | 260.1 | 258 | 257.9 |
| layer 5 global temperature | K | 274.1 | – | 273.8 | 273.9 | 273.3 | 273.2 |
| layer 6 global temperature | K | 284.4 | – | 283.7 | 283.7 | 284.1 | 284 |
| layer 2 global specific humidity | g/kg | 0.05781 | – | 0.04427 | 0.04097 | 0.03274 | 0.02865 |
| layer 3 global specific humidity | g/kg | 0.3283 | – | 0.2688 | 0.2552 | 0.2211 | 0.1981 |
| _Winds_ | | | | | | | |
| south peak eastward surface stress (NCEP) | N/m² | 0.1866 | 0.08504 | 0.14 | 0.1073 | 0.08178 | 0.06061 |
| north peak eastward surface stress (NCEP) | N/m² | 0.07372 | 0.03455 | 0.06586 | 0.05056 | 0.05215 | 0.04081 |
| south upper jet speed (NCEP 250 hPa) | m/s | 27.97 | 42.83 | 27.51 | 27.57 | 24.86 | 24.4 |
| north upper jet speed (NCEP 250 hPa) | m/s | 24.7 | 30.6 | 23.83 | 23.76 | 20.03 | 22.2 |
| south upper jet latitude (NCEP 250 hPa) | ° | -49.48 | – | -52.13 | -44.77 | -34.53 | -34.16 |
| north upper jet latitude (NCEP 250 hPa) | ° | 36.92 | – | 47.07 | 44.17 | 45.47 | 43.33 |
| south Hadley strength (NCEP) | 10⁹ kg/s | -83.92 | – | -67.36 | -72.05 | -35.95 | -45.2 |
| north Hadley strength (NCEP) | 10⁹ kg/s | 75.13 | – | 40.98 | 42.51 | 59.28 | 60.91 |
| south Hadley edge (NCEP) | ° | -31.75 | -25.11 | -27.61 | -26.51 | -24.67 | -25.65 |
| north Hadley edge (NCEP) | ° | 32.5 | 27.41 | 28.12 | 28.91 | 27.87 | 28.13 |
| _Water (GPCP)_ | | | | | | | |
| global precipitation | mm/day | 2.691 | 3.508 | 3.208 | 3.197 | 3.122 | 3.122 |
| zonal RMS precipitation | mm/day | – | 1.066 | 0.885 | 0.9314 | 0.9871 | 0.9732 |
| map correlation precipitation |  | – | 0.5072 | 0.7802 | 0.749 | 0.6011 | 0.5666 |
| rain within 10° of the equator | mm/day | 4.542 | 5.098 | 5.308 | 5.234 | 4.622 | 4.594 |
| rain at 20–30° | mm/day | 1.915 | 3.124 | 2.763 | 2.714 | 2.748 | 2.8 |
| rain belt, swing | ° | 9.982 | 6.487 | 10.2 | 10.48 | 9.546 | 10.55 |
| global precipitable water (NCEP) | kg/m² | 24.16 | 24.29 | 24.79 | 24.48 | 23.88 | 23.5 |
| _Rain by region (GPCP)_ | | | | | | | |
| rain, land | mm/day | 2.155 | – | 2.673 | 2.605 | 2.779 | 2.771 |
| rain, ocean | mm/day | 2.908 | – | 3.424 | 3.436 | 3.261 | 3.264 |
| rain, Sahara | mm/day | 0.184 | 3.3 | 1.069 | 1.079 | 1.129 | 1.722 |
| rain, Amazon | mm/day | 6.35 | 2.209 | 6.12 | 6.148 | 5.165 | 4.88 |
| rain, Sahel | mm/day | 1.587 | 4.346 | 3.05 | 3.212 | 2.945 | 3.503 |
| rain, India | mm/day | 3.073 | 4.915 | 4.262 | 4.251 | 4.09 | 2.541 |
| _Sea ice (NSIDC area) and ocean_ | | | | | | | |
| north ice area, max | 10⁶ km² | 13.3 | – | – | – | 15.03 | 13.6 |
| north ice area, min | 10⁶ km² | 4.253 | – | – | – | 1.699 | 3.65 |
| south ice area, max | 10⁶ km² | 14.48 | – | – | – | 0.6346 | 0.956 |
| south ice area, min | 10⁶ km² | 2.449 | – | – | – | 0.1131 | 0.0882 |
| _Health_ | | | | | | | |
| largest jump across the lowest interface | K | – | 52.76 | 40 | 40 | 45.49 | 44.04 |

### Doubled CO₂

Sea prescribed; the aims are a forcing of 3.9 ± 0.15 W/m² and a feedback of about 1.7 W/m²
per K.

|                                    | before M2.16 | 2,562 cells (three members) | 10,242 cells |
| ---------------------------------- | ------------ | --------------------------- | ------------ |
| forcing, W/m²                      | 5.96         | 3.76 ± 0.06                 | 3.83         |
| feedback, W/m² per K               | 1.79         | 1.77 ± 0.01                 | 1.65         |
| coupled warming for doubled CO₂, K | 2.91         | 2.99                        | not rerun    |

The coupled warming at 10,242 cells was 3.5 to 3.6 K on the default of 2026-11-26 and has
not been rerun on this one. The exit rule asks for 2 to 4.5 K.

### Against the exit rule

The rule is in [FAULTS.md](FAULTS.md); M2.16 closed on 2026-11-28 with this state. At
10,242 cells:

- **Sea prescribed:** every kept target is inside its tolerance except two.
  - The all-sky downward longwave: 346.7 W/m² against 341.5 ± 2 (CERES computes 346.4).
  - The top layer: 211.76 K against 212.63 ± 0.5. Its constant was fitted at 2,562 cells,
    where the layer reads 212.56 K.
  - The net at the top is +0.10 W/m², inside 1.5 of +1.0.
- **Coupled, year 9:** every count is met. North of 50° S −0.44 K; land −0.53 K; the
  tropical ocean −0.93 K; the land map's error 4.10 K (at most 4.5); the rain map's
  correlation 0.60 (at least 0.55); the Arctic's worst month on the mean of years 5 to 9
  −4.6 K and 50° to 70° N within 3.1 K in every month (at most 6).
- **Accepted as limits:** the Southern Ocean and its ice, the top layer's shape, the
  Hadley cells' strength, hot columns.

## Notes on the observed values

- CERES's clear sky is sampled over cloud-free scenes; the model's is its column with the
  clouds removed. So the clear-sky outgoing longwave is aimed at 266.0 W/m², not 268.3,
  and the longwave cloud effect at 25.5, not 27.9.
- The published surface budget is Wild et al. (2015): sensible heat 20.7, latent heat
  82.0, downward longwave 341.5 W/m² (from stations). CERES EBAF-Surface computes 346.4
  for the downward longwave.
- The clear-sky downward longwave's reference is not decided: NCEP gives 311.0 W/m², CERES
  318.2.
- For the Arctic's surface radiation the reference is CERES EBAF-Surface; NCEP has too
  little Arctic cloud.
- The top layer's aim is NCEP's mass mean above σ 0.125.
- ERA5's ice surface is 5 to 10 K too warm in clear, cold winter conditions (Batrak &
  Müller 2019), so the Arctic's winter reference is soft.
