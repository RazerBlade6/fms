# Earth reference values

Observed Earth climate for comparing a run against:

    python3 scripts/compare_earth.py output/<run>
    .venv/bin/python scripts/scorecard.py output/<run> [--members output/<run2> ...] [--csv FILE]

Full citations are in [REFERENCES.md](../../REFERENCES.md).

| File | Holds | Source |
|---|---|---|
| `zonal_era5.csv` | Monthly zonal means in 1° bands: skin and 2 m temperature (K), sea-level pressure (hPa), 10 m eastward and northward wind (m/s), precipitation (mm/day), sea temperature (K, sea points only: 271.35 + (1 − ice cover) × (max(skin temperature, 271.35) − 271.35), the open water's value where there is no ice) | ERA5, 1991–2020 (Hersbach et al. 2020) |
| `zonal_gpcp.csv` | Monthly zonal-mean precipitation (mm/day), 2.5° rows | GPCP v2.3, 1991–2020 (Adler et al. 2018) |
| `zonal_ceres.csv` | Monthly zonal means, 1° rows: incoming sunlight, absorbed sunlight, outgoing longwave, shortwave and longwave cloud effects (W/m²), cloud fraction, clear-sky outgoing longwave and absorbed sunlight | CERES EBAF TOA Ed4.2.1, 2001–2020 (Loeb et al. 2018) |
| `zonal_ncep_fluxes.csv` | Monthly zonal means on NCEP's Gaussian rows: latent and sensible heat (positive upward), eastward and northward stress on the surface (N/m²), downward, upward and clear-sky downward longwave, downward and upward shortwave at the surface (W/m²), precipitable water (kg/m², 2.5° rows interpolated to the Gaussian ones) | NCEP/NCAR Reanalysis 1, 1991–2020 (Kalnay et al. 1996) |
| `zonal_ncep_layers.csv` | Monthly zonal means, 2.5° rows, on six σ layers (1 at the top; interior interfaces 0.125, 0.25, 0.4, 0.6, 0.85, `SIGMA` in `scripts/build_reference.py`): temperature (K), eastward and northward wind (m/s), specific humidity (g/kg), relative humidity (0–1), and the plain mass-weighted temperature for comparison | NCEP R1 pressure levels and surface pressure, 1991–2020 |
| `circulation_ncep.csv` | First the layer set it and `zonal_ncep_layers.csv` were built on: `sigma_interface_1` … `sigma_interface_5` (the interior interfaces, top down) and `hadley_sigma`. Then annual means as `measure,value` in the names of the model's `circulation.csv`: Hadley cells (the streamfunction at the interior interface nearest σ = 0.5, ties to the upper one, as the model reads it: σ = 0.4), upper jets (layer 2, and NCEP's 200 and 250 hPa levels), lowest-layer westerlies; the rain belt (GPCP), at the model's months and by calendar month. The scorecard gives no observed value on the rows that depend on the layer set for a run on other layers | NCEP R1 layers above; GPCP |
| `regions.csv` | Annual means over the boxes in `regions.json`: all of the above, ERA5's terrain height, NCEP's skin temperature, the albedo and the area share; then ERA5's sea-level pressure and precipitation, NCEP's surface fluxes and precipitable water | All of these, with ERA5's land mask (NCEP's own for its fluxes) |
| `sea_ice.csv` | Monthly sea-ice area and extent per hemisphere (million km²) | NSIDC Sea Ice Index v4, G02135, 1991–2020 (Fetterer et al.) |
| `regions.json` | The region boxes, shared by the build and compare scripts | — |
| `grids/*.npz` | Gridded monthly climatologies (calendar months) for the scorecard's maps and `scripts/build_model_columns.py`, only the fields those read: `era5` (1°: skin temperature, sea-level pressure), `ceres` (absorbed sunlight, outgoing and clear-sky outgoing longwave, shortwave and longwave cloud effects), `gpcp` (precipitation), `ncep_fluxes` (latent heat, downward and clear-sky downward longwave); each with its grid's `lat`, `lon` and `land` mask. Stored as 16-bit steps (`scripts/reference_grids.py` reads them): 0.01 K, 0.01 hPa, 0.02 W/m², 0.002 mm/day | ERA5, CERES, GPCP, NCEP R1 as above |
| `prescribed_sea.npz` | The model's prescribed sea, from which `scripts/build_prescribed_sea.py` writes the `.bin` that `--prescribed-sea` reads: 12 slices of the model year on a 1° grid, sea temperature in steps of 0.01 K and ice cover in steps of 0.0001 | ERA5, 1991–2020 |
| `rivers_dai_trenberth_2002.csv` | The world's 50 largest rivers by flow at the mouth, which `scripts/river_basins.py` compares a drainage network with: flow at the farthest-downstream station and its standard deviation, the flow a river transport model gives there, the flow at the mouth (km³/year); the drainage area at the mouth and at the station (1000 km²); the station's longitude and latitude (degrees east and north, the farthest-downstream station's), name and record length (years). Facts transcribed from the paper's table | Dai & Trenberth (2002), _J. Hydrometeorol._ 3, 660–687, Table 2 |
| `land_albedo_wetness.csv` | Snow-free land's clear-sky surface albedo against the year's mean wetness of the model's own soil bucket, in bins of 0.05 of wetness: the share of the land's area and the albedo's mean and quartiles | CERES EBAF-Surface Ed4.2.1, 2001–2020 (Kato et al. 2018); ERA5, 1991–2020; `scripts/anchor_land_albedo.py` |

## Rebuilding

A fresh clone needs no downloads to score a run or to run with the prescribed
sea: the scorecard reads the committed grids, and

    .venv/bin/python -I scripts/build_prescribed_sea.py --from-reference

writes `data/reference/prescribed_sea.bin` (gitignored) from
`prescribed_sea.npz` alone. The rest is rarely needed.
`scripts/fetch-reference.sh` downloads NCEP, GPCP and NSIDC into
`data/reference/raw` (gitignored). Two files need a free account and are
downloaded by hand into the same folder:

- `era5.grib`: from the Copernicus Climate Data Store, "ERA5 monthly averaged
  data on single levels from 1940 to present", product type "monthly averaged
  reanalysis", 1991–2020, all months, GRIB. Variables: skin temperature, 2 m
  temperature, mean sea-level pressure, 10 m u and v wind, total
  precipitation, sea-ice area fraction, land–sea mask, geopotential (7.3 GB at
  0.25°; only the first four and the last two are used).
- `CERES_EBAF-4.nc`: from NASA's CERES ordering page (Earthdata login), EBAF
  TOA Edition 4.2.1, monthly 1°, netCDF, with incoming solar, all-sky and
  clear-sky shortwave and longwave, and total cloud area.
- `CERES_EBAF-surface.nc`: from the same page, EBAF Surface Edition 4.2.1, monthly 1°,
  netCDF, January 2001 to December 2020, with the surface's clear-sky and all-sky
  shortwave up and down and all-sky longwave up and down. Only
  `land_albedo_wetness.csv` reads it:
  `.venv/bin/python -I scripts/anchor_land_albedo.py --out reference/earth/land_albedo_wetness.csv`
  (it also reads ERA5's cached climatology in `data/reference/cache`, which
  `scripts/build_prescribed_sea.py` makes).

Then run `.venv/bin/python -I scripts/build_prescribed_sea.py` (the model's
prescribed sea: `prescribed_sea.npz`, and from it
`data/reference/prescribed_sea.bin`, never from the raw data directly, so a
run's sea depends on the committed file alone; it also caches ERA5's
climatology in `data/reference/cache`) and `.venv/bin/python -I
scripts/build_reference.py` (the tables and `grids/`). The project virtualenv
needs numpy, netCDF4 and eccodes.

## Caveats

- **Reanalyses are models.** Over ice sheets and sea ice ERA5's and NCEP's
  temperatures differ by a few kelvin (the Arctic Ocean, 262 against 259 K;
  the Sahara, 300 against 297 K). `regions.csv` keeps NCEP's skin temperature
  as a measure of that spread.
- **Land and ocean are ERA5's mask** (nearest point for GPCP and CERES). The
  model uses land fraction > 0.5, so coastal boxes differ a little.
- **CERES clear sky** is measured over the cloud-free parts of each region, not
  computed with the clouds removed as the model does. Its cloud effects can
  differ by a few W/m² for that reason alone (Loeb et al. 2018). Its cloud
  fraction over snow and ice and in polar night is less certain. The global
  means match the paper's Table 5 (July 2005–June 2015) to within 0.5 W/m².
- **Sea-ice area, not extent.** The model's ice cover is an area. NSIDC leaves
  the Arctic pole hole out of area, so `build_reference.py` adds it back as ice
  (0.31 million km² to 2007 and 0.029 from 2008; user guide, Table 8).
- **Calendar months.** The model's months start at the March equinox, so
  `compare_earth.py` interpolates the reference to the model's mid-months.
- **Height adjustment.** The "ΔT at ERA5 z" column moves the model's
  temperature to ERA5's terrain height at 6.5 K/km. That is a rough guide over
  ice sheets, where surface inversions break the lapse rate.
- **The model's surface air** is its bottom layer brought down dry-adiabatically.
  Over ice sheets that misses the inversion, so compare skin temperatures there.
- **The model's wind** in the comparison is its bottom layer's, about 1 km
  deep, which should be stronger than ERA5's 10 m wind.
- **NCEP layers.** Each layer runs from σ_top to σ_bottom × NCEP's surface
  pressure. Profiles are linear in pressure between levels; levels below the
  surface are left out and the lowest one above it is held down to the surface.
  Temperature is the layer's mass-weighted potential temperature times its mean
  Exner function, as the model defines it. Above 10 hPa the 10 hPa temperature
  is held (isothermal). NCEP has no humidity above 300 hPa, so it is extended
  (`extended_humidity` in `scripts/build_reference.py`, used by
  `scripts/build_columns.py` too; O-75): the 300 hPa relative humidity
  (specific humidity over saturation at the 300 hPa temperature, by the model's
  Magnus formulas, over ice below 0 °C) is carried up through NCEP's
  temperatures at 250, 200, 150 and 100 hPa, linear in pressure between
  levels, with nothing above 100 hPa. The relative humidity column keeps its
  300 hPa value up to 100 hPa. Layer 1 (σ 0–0.125) takes in the stratosphere's
  high potential temperature, so its temperature by the model's definition
  (global 235.5 K) is 23 K above its mass-weighted mean (212.6 K).
- **Published surface budgets.** The scorecard's "(published)" rows use the
  best estimates of Wild et al. (2015, Clim. Dyn. 44, 3393–3429,
  doi:10.1007/s00382-014-2430-z), Table 3, "This study", globe: sensible heat
  20.7, latent heat 82.0, downward longwave 341.5 W/m².
- **NCEP's momentum flux** is the stress on the air (westward under the
  southern westerlies); the tables give its negative, the stress on the surface.
- **Upper jet.** The reference reads the jets on layer 2 (σ 0.125–0.25): 28.3
  m/s at 30° S and 25.0 m/s at 36.5° N, against 25 m/s at 37° on the 250 hPa
  level. Layer 1's mean wind takes in the stratosphere's and is not used.
- **16-bit grids.** A value in `grids/` or `prescribed_sea.npz` is within half
  a step of the float32 value it was built from (0.005 K, 0.01 W/m²). Against
  the earlier float32 grids, two runs' scorecards printed the same.
- **Not yet included:** ERA5 cloud cover, and ERA5 pressure levels.
- **CO₂.** The reference period's mean is about 380 ppm; the model's default is
  420 ppm, which is worth a few tenths of a kelvin.
