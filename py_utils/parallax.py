"""
The parallax correction of the CLI's output, as scripts/mtg.sh runs it after magic, with the
same functions as specmagic.run (see docs/physics.md):

    uv run python py_utils/parallax.py OUT_DIR IMAGE_FILE CLOUD_TOP_HEIGHT [MODE] [HOME]

- OUT_DIR: magic's output directory, with GHI, DNI, CAL, CSR and CSR_DNI in it.
- IMAGE_FILE: the image magic ran on, for its time and the satellite's position (satpy's
  orbital_parameters; else the nominal position).
- CLOUD_TOP_HEIGHT: one fixed height in metres, or a NetCDF file on the output grid with the
  variable cloud_top_height (lat, lon), in metres; NaN, its fill value, or 0 or less means no
  cloud.
- MODE: satellite, sun or both (the default).
- HOME: the directory with satellites/ (default: as for specmagic.run).

GHI, DNI and CAL are rewritten in place, and the attributes cloud_top_height_source,
satellite_parallax and sun_parallax are added to all five files. With STRICT_INPUTS=1, an
unusable cloud top height file stops with an error; otherwise the output is left uncorrected
and the problem is added to input_problems.
"""
import os
import sys
from pathlib import Path

import netCDF4
import numpy as np
import xarray as xr

import specmagic
from specmagic import _inputs, _mtg

OUTPUTS = ("GHI", "DNI", "CAL", "CSR", "CSR_DNI")
CORRECTED = ("GHI", "DNI", "CAL")


def image_variable(path):
    """The image's variable in its file: the one with a start_time attribute."""
    ds = xr.open_dataset(path, mask_and_scale=False)
    for name, var in ds.data_vars.items():
        if "start_time" in var.attrs:
            return var
    raise ValueError(f"{path} has no variable with a start_time attribute")


def read_output(out_dir, when):
    """magic's five outputs for the image's time, as one Dataset like specmagic.run's, and their paths."""
    stamp = f"{when:%Y%m%d%H%M}"
    paths = {name: Path(out_dir) / name / f"{name}{stamp}.nc" for name in OUTPUTS}
    data, coords = {}, None
    for name, path in paths.items():
        with xr.open_dataset(path, mask_and_scale=False, decode_times=False) as ds:
            data[name] = (("lat", "lon"), ds[name].values[0])
            coords = coords or {"lat": ds.lat.values, "lon": ds.lon.values}
    coords["time"] = np.datetime64(when, "ns")
    return xr.Dataset(data, coords=coords), paths


def cloud_top_height(value, output):
    """The fixed height, or the field of the file, which must be on the output grid."""
    try:
        return float(value)
    except ValueError:
        pass
    with xr.open_dataset(value) as ds:
        if "cloud_top_height" not in ds:
            raise ValueError(f"{value} has no variable cloud_top_height")
        field = ds["cloud_top_height"].load()
    lat, lon = output.lat.values, output.lon.values
    if field.dims != ("lat", "lon") or not _inputs.on_grid(field, lat, lon):
        raise ValueError(f"cloud_top_height in {value} must have exactly the dimensions (lat, lon) of the "
                         "output grid of magic-config.asc")
    field.attrs.setdefault("provenance", f"cloud_top_height from {value}")
    return field


def write(paths, corrected, attrs):
    for name, path in paths.items():
        with netCDF4.Dataset(path, "r+") as nc:
            if name in CORRECTED:
                var = nc[name]
                var.set_auto_maskandscale(False)
                var[0, :, :] = corrected[name].values.astype(var.dtype)
            for key, value in attrs.items():
                nc.setncattr(key, value)


def main(out_dir, image_file, height, mode="both", home=None):
    if mode not in ("satellite", "sun", "both"):
        raise SystemExit(f"invalid parallax correction {mode!r}; expected satellite, sun or both")
    satellite = os.environ.get("SATELLITE", "mtg")
    image = image_variable(image_file)
    output, paths = read_output(out_dir, _mtg.start_time(image))

    try:
        heights = cloud_top_height(height, output)
    except (ValueError, OSError) as e:
        message = f"cloud_top_height: {e}; no parallax correction"
        if os.environ.get("STRICT_INPUTS", "0") == "1":
            raise SystemExit(message)
        print(f"[WARNING]: {message}")
        with netCDF4.Dataset(paths["GHI"]) as nc:
            problems = getattr(nc, "input_problems", None)
        write(paths, output, {"input_problems": f"{problems}; {message}" if problems else message})
        return

    corrected = output
    if mode in ("satellite", "both"):
        corrected = specmagic.correct_satellite_parallax(
            corrected, heights, satellite_position=image.attrs.get("orbital_parameters"), satellite=satellite, home=home)
    if mode in ("sun", "both"):
        corrected = specmagic.correct_sun_parallax(corrected, heights, satellite=satellite, home=home)
    attrs = {key: corrected.attrs[key] for key in ("cloud_top_height_source", "satellite_parallax", "sun_parallax")
             if key in corrected.attrs}
    write(paths, corrected, attrs)
    for key, value in attrs.items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5, 6):
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
