"""Fetch ERA5's monthly mean 10 m wind speed (si10: the mean of the hourly speeds, not the
speed of the mean wind) into data/reference/raw/era5_si10.nc.

From anywhere, with the project's environment and a CDS key (~/.cdsapirc or CDSAPI_KEY):
    .venv/bin/python scripts/fetch-era5-si10.py

1991 to 2020, the years scripts/build_reference.py averages ERA5 over. GRID is the spacing
asked of the CDS in degrees (1.0 is ample for a model of 2 degree cells and a sixteenth of
the download); None asks for the native 0.25 degrees.
"""
from pathlib import Path

import cdsapi
import xarray as xr

RAW = Path(__file__).resolve().parent.parent / "data" / "reference" / "raw"
YEARS = range(1991, 2021)
GRID = 1.0
RAW_FILE = RAW / "era5_si10_download.nc"
FINAL_FILE = RAW / "era5_si10.nc"

request = {
    "product_type": ["monthly_averaged_reanalysis"],
    "variable": ["10m_wind_speed"],
    "year": [str(y) for y in YEARS],
    "month": [f"{m:02d}" for m in range(1, 13)],
    "time": ["00:00"],
    "data_format": "netcdf",
    "download_format": "unarchived",
}
if GRID is not None:
    request["grid"] = [GRID, GRID]

RAW.mkdir(parents=True, exist_ok=True)
if RAW_FILE.exists():
    print(f"{RAW_FILE} is already there: not downloading again")
else:
    cdsapi.Client().retrieve("reanalysis-era5-single-levels-monthly-means", request, str(RAW_FILE))

ds = xr.open_dataset(RAW_FILE)

if "valid_time" in ds.coords:
    ds = ds.rename({"valid_time": "time"})

drop_coords = [c for c in ["number", "expver"] if c in ds.coords]
if drop_coords:
    ds = ds.drop_vars(drop_coords)

ds["si10"].attrs.update(
    {
        "long_name": "10 metre wind speed",
        "standard_name": "wind_speed",
        "units": "m s**-1",
        "grid_resolution": f"{GRID if GRID is not None else 0.25} degree",
    }
)

months = ds["si10"].sizes["time"]
if months != 12 * len(YEARS):
    raise SystemExit(f"{RAW_FILE}: {months} months, not {12 * len(YEARS)}")

encoding = {"si10": {"zlib": True, "complevel": 4, "dtype": "float32"}}
ds[["si10"]].to_netcdf(FINAL_FILE, encoding=encoding)

print(f"Saved {FINAL_FILE} with shape: {ds['si10'].shape}")
