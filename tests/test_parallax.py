"""
The parallax correction (python/specmagic/_parallax.py) on synthetic output over Denmark: one
cloud layer whose position in magic's output is made with the same geometry, so the
corrections can be checked at points well inside each region.

    uv run pytest tests/test_parallax.py
"""
import json

import numpy as np
import pytest
import xarray as xr

import specmagic
from specmagic import _parallax as P

WHEN = np.datetime64("2026-08-23T13:00", "ns")
STEP = 0.02
LAT = np.round(np.arange(54.0, 58.5 + STEP / 2, STEP), 6)
LON = np.round(np.arange(6.0, 14.0 + STEP / 2, STEP), 6)
CLOUD = (55.6, 56.0, 9.0, 10.0)        # lat_min, lat_max, lon_min, lon_max of the true cloud
HIGH = 10_000.0
NOMINAL = (0.0, 0.0, 42164.0 * 1000.0 - P.R)    # MTG's nominal position, as in satellites/mtg.toml

CLEAR = {"GHI": 800, "DNI": 900, "CAL": 0}
CLOUDY = {"GHI": 200, "DNI": 0, "CAL": 80}


def inside(lat2d, lon2d, box, dlat=0.0, dlon=0.0):
    lat_min, lat_max, lon_min, lon_max = box
    return ((lat2d - dlat >= lat_min) & (lat2d - dlat <= lat_max)
            & (lon2d - dlon >= lon_min) & (lon2d - dlon <= lon_max))


def output_with_cloud(dlat=0.0, dlon=0.0):
    """Clear-sky output with the cloud of CLOUD seen shifted by dlat, dlon."""
    lat2d, lon2d = np.meshgrid(LAT, LON, indexing="ij")
    cloud = inside(lat2d, lon2d, CLOUD, dlat, dlon)
    data = {name: (("lat", "lon"), np.where(cloud, CLOUDY[name], CLEAR[name]).astype(np.int16), {"units": "W m-2"})
            for name in ("GHI", "DNI", "CAL")}
    data["CSR"] = (("lat", "lon"), np.full(lat2d.shape, 800, np.int16), {"units": "W m-2"})
    data["CSR_DNI"] = (("lat", "lon"), np.full(lat2d.shape, 900, np.int16), {"units": "W m-2"})
    return xr.Dataset(data, coords={"lat": LAT, "lon": LON, "time": WHEN})


def satellite_shift():
    """Where MTG sees a 10 km cloud above the middle of CLOUD, as a shift in degrees."""
    lat0, lon0 = (CLOUD[0] + CLOUD[1]) / 2, (CLOUD[2] + CLOUD[3]) / 2
    a_lat, a_lon = P.apparent_position(np.array([lat0]), np.array([lon0]), np.array([HIGH]), NOMINAL)
    return a_lat[0] - lat0, a_lon[0] - lon0


def heights(value, box=CLOUD):
    lat2d, lon2d = np.meshgrid(LAT, LON, indexing="ij")
    return xr.DataArray(np.where(inside(lat2d, lon2d, box), value, np.nan).astype(np.float32),
                        dims=("lat", "lon"), coords={"lat": LAT, "lon": LON}, name="cloud_top_height",
                        attrs={"provenance": "test cth"})


def at(ds, lat, lon):
    """The output values at the pixel nearest to lat/lon."""
    one = ds.sel(lat=lat, lon=lon, method="nearest")
    return {name: int(one[name]) for name in ("GHI", "DNI", "CAL", "CSR", "CSR_DNI")}


## ------ Geometry ------

@pytest.mark.parametrize("height, zenith", [(2000, 30), (2000, 80), (10_000, 60), (10_000, 85)])
def test_shadow_ray_matches_the_closed_form(height, zenith):
    # The sun due south, so the shadow falls due north
    lat, _ = P.shadow_position(np.array([56.0]), np.array([10.0]), np.array([float(height)]),
                               np.array([float(zenith)]), np.array([180.0]))
    distance = np.deg2rad(lat[0] - 56.0) * P.R
    assert distance == pytest.approx(float(P.shadow_distance(height, zenith)), rel=1e-6)


def test_shadow_is_h_tan_zenith_for_low_sun_angles_only():
    assert float(P.shadow_distance(2000, 30)) == pytest.approx(2000 * np.tan(np.deg2rad(30)), rel=1e-3)
    # Spherical: 10 km at 85 degrees is 129 km, not 114 km; beyond about 86.8 degrees it misses
    assert float(P.shadow_distance(10_000, 85)) == pytest.approx(129_290, rel=1e-3)
    assert np.isnan(P.shadow_distance(10_000, 87))


def test_mtg_sees_a_cloud_over_denmark_about_twice_its_height_further_north():
    dlat, dlon = satellite_shift()
    north_km = dlat * 111.2
    assert 19 < north_km < 22
    assert dlon > 0     # and a little east, away from 0 degrees longitude


## ------ The satellite's position ------

def test_satellite_position_from_orbital_parameters():
    info = P.satellite_info(specmagic.default_home(), "mtg")
    op = {"satellite_actual_longitude": -0.29, "satellite_actual_latitude": 0.48, "satellite_actual_altitude": 35776671.2,
          "satellite_nominal_longitude": 0.0, "satellite_nominal_latitude": 0.0, "satellite_nominal_altitude": 35786400.0}
    assert P.satellite_position(op, info) == ((-0.29, 0.48, 35776671.2), "actual position from orbital_parameters")
    # satpy's CF writer stores it as JSON
    assert P.satellite_position(json.dumps(op), info)[0] == (-0.29, 0.48, 35776671.2)
    nominal = {k: v for k, v in op.items() if "nominal" in k}
    assert P.satellite_position(nominal, info)[1] == "nominal position from orbital_parameters"
    position, source = P.satellite_position(None, info)
    assert position == pytest.approx(NOMINAL) and source == "nominal position from the satellite's TOML"


## ------ The satellite correction ------

@pytest.fixture(scope="module")
def seen():
    """magic's output with the 10 km cloud where MTG sees it."""
    return output_with_cloud(*satellite_shift())


def test_the_cloud_moves_back_above_where_it_is(seen):
    out = specmagic.correct_satellite_parallax(seen, heights(HIGH))
    lat0, lon0 = (CLOUD[0] + CLOUD[1]) / 2, (CLOUD[2] + CLOUD[3]) / 2
    assert at(seen, CLOUD[0] + 0.05, lon0)["CAL"] == 0          # before: clear at the southern edge
    assert at(out, CLOUD[0] + 0.05, lon0) == {**CLOUDY, "CSR": 800, "CSR_DNI": 900}
    assert at(out, lat0, lon0)["CAL"] == 80
    # Far from the cloud nothing changes
    assert at(out, 54.5, 7.0) == at(seen, 54.5, 7.0)
    assert out.attrs["cloud_top_height_source"] == "test cth"
    assert "satellite at 0.000 E, 0.000 N" in out.attrs["satellite_parallax"]


def test_hidden_ground_without_a_cloud_top_height_is_clear(seen):
    dlat, _ = satellite_shift()
    hidden = (CLOUD[1] + dlat / 2, (CLOUD[2] + CLOUD[3]) / 2 + 0.1)    # north of the cloud, where MTG sees it
    assert at(seen, *hidden)["CAL"] == 80
    out = specmagic.correct_satellite_parallax(seen, heights(HIGH))
    assert at(out, *hidden) == {**CLEAR, "CSR": 800, "CSR_DNI": 900}


def test_hidden_ground_with_a_cloud_top_height_takes_the_nearest_cloud(seen):
    # A low cloud in the hidden strip, which MTG cannot see behind the high one
    dlat, _ = satellite_shift()
    strip = (CLOUD[1] + 0.02, CLOUD[1] + dlat - 0.02, CLOUD[2], CLOUD[3])
    cth = heights(HIGH).fillna(heights(1000.0, strip))
    out = specmagic.correct_satellite_parallax(seen, cth)
    middle = ((strip[0] + strip[1]) / 2, (CLOUD[2] + CLOUD[3]) / 2)
    assert at(out, *middle)["CAL"] == 80
    assert at(out, *middle)["GHI"] == 200
    assert "hidden pixels cloudy" in out.attrs["satellite_parallax"]


def test_heights_where_magic_sees_no_cloud_are_ignored(seen):
    far = (57.5, 57.8, 12.0, 12.5)
    cth = heights(HIGH).fillna(heights(5000.0, far))
    out = specmagic.correct_satellite_parallax(seen, cth)
    reference = specmagic.correct_satellite_parallax(seen, heights(HIGH))
    for name in ("GHI", "DNI", "CAL"):
        np.testing.assert_array_equal(out[name].values, reference[name].values)
    # The far ones are ignored, on top of a few at the cloud's edge, where the synthetic output
    # (one shift for the whole cloud) and the exact geometry differ by a pixel
    ignored = lambda ds: int(ds.attrs["satellite_parallax"].split(" given heights ignored")[0].split("; ")[-1])
    n = int(np.sum(inside(*np.meshgrid(LAT, LON, indexing="ij"), far)))
    assert ignored(out) - ignored(reference) == n


def test_a_cloud_without_a_height_takes_the_nearest_one(seen):
    # Heights only for the southern half of the cloud: the rest is filled from them
    half = (CLOUD[0], (CLOUD[0] + CLOUD[1]) / 2, CLOUD[2], CLOUD[3])
    out = specmagic.correct_satellite_parallax(seen, heights(HIGH, half))
    full = specmagic.correct_satellite_parallax(seen, heights(HIGH))
    lat0, lon0 = (CLOUD[0] + CLOUD[1]) / 2 + 0.1, (CLOUD[2] + CLOUD[3]) / 2
    assert at(out, lat0, lon0) == at(full, lat0, lon0)
    assert "with the nearest one" in out.attrs["satellite_parallax"]


def test_a_fixed_height_moves_the_clouds_magic_sees(seen):
    out = specmagic.correct_satellite_parallax(seen, HIGH)
    full = specmagic.correct_satellite_parallax(seen, heights(HIGH))
    lat0, lon0 = (CLOUD[0] + CLOUD[1]) / 2, (CLOUD[2] + CLOUD[3]) / 2
    assert at(out, CLOUD[0] + 0.05, lon0) == at(full, CLOUD[0] + 0.05, lon0)
    dlat, _ = satellite_shift()
    assert at(out, CLOUD[1] + dlat / 2, lon0 + 0.1)["CAL"] == 0      # hidden, and clear with a fixed height
    assert out.attrs["cloud_top_height_source"] == "fixed height of 10000 m"


def test_heights_on_another_grid_in_km_with_time(seen):
    # A coarser grid, in km, with two times: the nearest one is used
    coarse_lat, coarse_lon = np.arange(53.0, 60.0, 0.05), np.arange(5.0, 15.0, 0.05)
    lat2d, lon2d = np.meshgrid(coarse_lat, coarse_lon, indexing="ij")
    km = np.where(inside(lat2d, lon2d, CLOUD), HIGH / 1000, np.nan)
    times = np.array([WHEN - np.timedelta64(20, "m"), WHEN + np.timedelta64(5, "m")])
    cth = xr.DataArray(np.stack([np.full_like(km, np.nan), km]), dims=("time", "latitude", "longitude"),
                       coords={"time": times, "latitude": coarse_lat, "longitude": coarse_lon},
                       name="ctth", attrs={"units": "km"})
    out = specmagic.correct_satellite_parallax(seen, cth)
    lon0 = (CLOUD[2] + CLOUD[3]) / 2
    assert at(out, CLOUD[0] + 0.07, lon0)["CAL"] == 80
    assert "valid 2026-08-23T13:05" in out.attrs["cloud_top_height_source"]


def test_a_series_output_is_refused(seen):
    with pytest.raises(ValueError, match="one by one"):
        specmagic.correct_satellite_parallax(xr.concat([seen, seen], dim="time"), HIGH)


## ------ The sun correction ------

def shadow_shift(output):
    """Where the shadow of a 10 km cloud above the middle of CLOUD falls, as a shift in degrees."""
    lat0, lon0 = (CLOUD[0] + CLOUD[1]) / 2, (CLOUD[2] + CLOUD[3]) / 2
    info = P.satellite_info(specmagic.default_home(), "mtg")
    t = specmagic._mtg.scan_times(output.time.values, np.array([lat0]), np.array([lon0]), info)
    zenith, azimuth = P.sun_angles(t, np.array([lat0]), np.array([lon0]))
    s_lat, s_lon = P.shadow_position(np.array([lat0]), np.array([lon0]), np.array([HIGH]), zenith, azimuth)
    return s_lat[0] - lat0, s_lon[0] - lon0, zenith[0]


def test_the_direct_beam_moves_to_the_shadow():
    true = output_with_cloud()
    dlat, dlon, zenith = shadow_shift(true)
    assert dlat > 0.06 and dlon > 0.06          # the sun in the south-west, the shadow to the north-east
    out = specmagic.correct_sun_parallax(true, heights(HIGH))
    cos_z = float(P.corrected_cos_zenith(zenith))
    lon0 = (CLOUD[2] + CLOUD[3]) / 2

    # In the shadow, outside the cloud: no direct beam; the diffuse part stays
    shadow = at(out, CLOUD[1] + dlat / 2, lon0 + dlon)
    assert shadow["DNI"] == 0 and shadow["CAL"] == 0
    assert shadow["GHI"] == pytest.approx(800 - 900 * cos_z, abs=12)

    # Under the sunward edge of the cloud: the clear-sky beam
    lit = at(out, CLOUD[0] + dlat / 2, lon0)
    assert lit["DNI"] == 900 and lit["CAL"] == 80
    assert lit["GHI"] == pytest.approx(200 + 900 * cos_z, abs=12)

    # Under the cloud and in its shadow, and far away: unchanged; CSR and CAL never change
    lat0 = (CLOUD[0] + CLOUD[1]) / 2 + dlat / 2
    assert at(out, lat0, lon0 + dlon / 2) == at(true, lat0, lon0 + dlon / 2)
    assert at(out, 54.5, 7.0) == at(true, 54.5, 7.0)
    np.testing.assert_array_equal(out.CAL.values, true.CAL.values)
    np.testing.assert_array_equal(out.CSR.values, true.CSR.values)
    assert "lit under the edge of a cloud" in out.attrs["sun_parallax"]


def test_the_shadow_has_no_gaps():
    # Every pixel of the shadow's interior is dark, although the shadow is cast pixel by pixel
    true = output_with_cloud()
    dlat, dlon, _ = shadow_shift(true)
    out = specmagic.correct_sun_parallax(true, heights(HIGH))
    lat2d, lon2d = np.meshgrid(LAT, LON, indexing="ij")
    interior = (CLOUD[0] + 0.05, CLOUD[1] - 0.05, CLOUD[2] + 0.05, CLOUD[3] - 0.05)
    shadow = inside(lat2d, lon2d, interior, dlat, dlon)
    assert shadow.sum() > 200
    assert (out.DNI.values[shadow] == 0).all()


def test_night_and_missing_pixels_are_left_alone():
    true = output_with_cloud()
    night = true.copy(deep=True)
    for name in ("GHI", "DNI", "CAL", "CSR", "CSR_DNI"):
        night[name][:] = 0
    np.testing.assert_array_equal(specmagic.correct_sun_parallax(night, heights(HIGH)).GHI.values, night.GHI.values)

    missing = true.copy(deep=True)
    for name in ("GHI", "DNI", "CAL"):
        missing[name][:] = -1
    out = specmagic.correct_sun_parallax(missing, heights(HIGH))
    assert (out.GHI.values == -1).all()


def test_heights_on_a_satpy_area(seen):
    # As satpy gives a DataArray: x/y in metres, and the grid as a pyresample area in its
    # attributes rather than a grid mapping coordinate
    from pyresample import create_area_def
    area = create_area_def("dk", "EPSG:3035", area_extent=(4.0e6, 3.3e6, 4.6e6, 3.9e6), resolution=2000)
    x, y = area.get_proj_vectors()
    lons, lats = area.get_lonlats()
    km = np.where(inside(lats, lons, CLOUD), HIGH, np.nan)
    cth = xr.DataArray(km, dims=("y", "x"), coords={"y": y, "x": x}, name="ctth_alti",
                       attrs={"area": area, "units": "m"})
    out = specmagic.correct_satellite_parallax(seen, cth)
    assert at(out, CLOUD[0] + 0.07, (CLOUD[2] + CLOUD[3]) / 2)["CAL"] == 80
