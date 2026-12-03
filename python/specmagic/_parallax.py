"""
The parallax correction of magic's output from a cloud top height: where the clouds are, and
where their shadows fall. Both work on the output grid, after magic, as described in
docs/physics.md:

- Satellite: a cloud at height h above a pixel T is seen in the image at A(T), where the line
  from the satellite through the cloud reaches the ground. T takes CAL, and GHI and DNI as
  clear-sky indices, from A(T). Ground behind a higher cloud, as seen from the satellite, is
  hidden: cloudy (from the nearest visible cloud) if the cloud top height puts a cloud there,
  clear otherwise.
- Sun: the shadow of a cloud above C falls at S(C), where the sun ray through the cloud reaches
  the ground. The direct beam's clear-sky index moves from C to S(C); the diffuse part of GHI
  stays.

The Earth is a sphere here, of radius R, as in satpy's parallax correction. A cloud is one
opaque layer at its top height.
"""
import json
import tomllib
from pathlib import Path

import numpy as np
from pyorbital.astronomy import get_alt_az
from scipy.spatial import cKDTree

# Earth radius (m), the equatorial one as in satpy and pyorbital
R = 6378137.0

# magic treats a CAL below CAL_NOISE_THRESHOLD (0.04) as clear sky; CAL is output in %
CLOUDY_CAL = 4

# How far to look for a cloud top height for a cloud without one, and for the cloud of a
# hidden pixel, in metres
SEARCH_RADIUS = 50_000.0

# A pixel is hidden behind a cloud only if that cloud is this much higher (m). Clouds of nearly
# the same height that the rounding to the output grid puts in the same image pixel both see it.
HIDDEN_MIN_HEIGHT_DIFFERENCE = 500.0

# The fill value of the outputs
FILL = -1

MODES = ("sun", "satellite", "both")


## ------ Geometry on the sphere ------

def unit_vectors(lat, lon):
    """Unit vectors (..., 3) from the Earth's centre towards lat/lon in degrees."""
    lat, lon = np.deg2rad(lat), np.deg2rad(lon)
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)


def lat_lon(xyz):
    """Latitude and longitude in degrees of points (..., 3)."""
    x, y, z = xyz[..., 0], xyz[..., 1], xyz[..., 2]
    return np.rad2deg(np.arctan2(z, np.hypot(x, y))), np.rad2deg(np.arctan2(y, x))


def ground_hit(origin, direction):
    """
    Where the rays origin + t * direction (t > 0, direction of unit length) first reach the
    ground, the sphere of radius R; NaN where they miss it, or point away from it.
    """
    b = np.einsum("...i,...i", origin, direction)
    c = np.einsum("...i,...i", origin, origin) - R ** 2
    disc = b * b - c
    with np.errstate(invalid="ignore"):
        t = -b - np.sqrt(disc)
    t = np.where((disc >= 0) & (t > 0), t, np.nan)
    return origin + t[..., None] * direction


def apparent_position(lat, lon, height, satellite):
    """
    Where a cloud at height (m) above lat/lon is seen from the satellite (lon, lat, altitude
    in m): the line from the satellite through the cloud continued to the ground. The cloud
    stays where it is if its height is 0.
    """
    sat_lon, sat_lat, sat_alt = satellite
    top = unit_vectors(lat, lon) * (R + height)[..., None]
    sat = unit_vectors(sat_lat, sat_lon) * (R + sat_alt)
    line = top - sat
    line /= np.linalg.norm(line, axis=-1, keepdims=True)
    return lat_lon(ground_hit(top, line))


def shadow_position(lat, lon, height, sun_zenith, sun_azimuth):
    """
    Where the shadow of a cloud at height (m) above lat/lon falls, for the sun at zenith and
    azimuth (degrees, azimuth clockwise from north): the ray from the cloud away from the sun,
    to the ground. NaN where it misses the Earth.
    """
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    z, a = np.deg2rad(sun_zenith), np.deg2rad(sun_azimuth)
    up = unit_vectors(lat, lon)
    east = np.stack([-np.sin(lam), np.cos(lam), np.zeros_like(lam)], axis=-1)
    north = np.stack([-np.sin(phi) * np.cos(lam), -np.sin(phi) * np.sin(lam), np.cos(phi)], axis=-1)
    to_sun = (np.sin(z) * np.sin(a))[..., None] * east + (np.sin(z) * np.cos(a))[..., None] * north \
        + np.cos(z)[..., None] * up
    return lat_lon(ground_hit(up * (R + height)[..., None], -to_sun))


def shadow_distance(height, sun_zenith):
    """Great-circle distance (m) from the point below a cloud to its shadow; NaN where it misses the Earth."""
    t = np.deg2rad(sun_zenith)
    s = (R + np.asarray(height, dtype=float)) / R * np.sin(t)
    ok = (s <= 1) & (np.asarray(sun_zenith) < 90)
    return np.where(ok, R * (np.arcsin(np.minimum(s, 1)) - t), np.nan)


## ------ The satellite and the sun ------

def satellite_info(home, satellite):
    """The satellite's TOML, satellites/<satellite>.toml."""
    with open(Path(home) / "satellites" / f"{satellite}.toml", "rb") as f:
        return tomllib.load(f)


def satellite_position(orbital_parameters, info):
    """
    The satellite's (longitude, latitude, altitude above the surface in m) and where it came
    from: the actual, nominal or projection position of satpy's orbital_parameters (a dict,
    or the JSON string satpy's CF writer makes of it), or else the nominal position of the
    satellite's TOML.
    """
    op = orbital_parameters
    if isinstance(op, (str, bytes)):
        try:
            op = json.loads(op)
        except ValueError:
            op = None
    if isinstance(op, dict):
        for kind, prefix in (("actual", "satellite_actual_"), ("nominal", "satellite_nominal_"),
                             ("projection", "projection_")):
            keys = [prefix + k for k in ("longitude", "latitude", "altitude")]
            if all(k in op for k in keys):
                values = tuple(float(op[k]) for k in keys)
                if all(np.isfinite(values)):
                    return values, f"{kind} position from orbital_parameters"
    nav = info["navigation"]
    return ((float(nav["subsatellite_longitude_deg"]), 0.0, float(nav["satellite_radius_km"]) * 1000.0 - R),
            "nominal position from the satellite's TOML")


def describe_position(position, source):
    lon, lat, alt = position
    return f"{lon:.3f} E, {lat:.3f} N, {alt / 1000:.1f} km ({source})"


def sun_angles(times, lat, lon):
    """Solar zenith and azimuth (degrees, azimuth clockwise from north from 0 to 360)."""
    alt, azi = get_alt_az(times, lon, lat)
    return 90.0 - np.rad2deg(alt), np.mod(np.rad2deg(azi), 360.0)


def corrected_cos_zenith(zenith):
    """The cosine of the zenith angle with magic's correction for an FCI fault (correctZenithAngle)."""
    sza = np.deg2rad(zenith)
    return np.where(sza > 1.4, np.cos(sza) + 0.6 * (sza - 1.4), np.cos(sza))


## ------ The output grid ------

class Grid:
    """The regular lat/lon output grid: positions of its pixels, and the pixel at a lat/lon."""

    def __init__(self, lat, lon):
        self.lat, self.lon = np.asarray(lat, dtype=float), np.asarray(lon, dtype=float)
        self.shape = (len(self.lat), len(self.lon))
        self.step = float(self.lat[1] - self.lat[0]) if len(self.lat) > 1 else float(self.lon[1] - self.lon[0])
        self.lat2d, self.lon2d = np.meshgrid(self.lat, self.lon, indexing="ij")

    def fractional(self, lat, lon):
        """Fractional row and column of lat/lon; NaN where they are not finite."""
        row = (lat - self.lat[0]) / self.step
        col = np.mod(lon - self.lon[0] + 180.0, 360.0) - 180.0
        return row, col / self.step

    def flat_index(self, row, col):
        """The flat index of the nearest pixel to fractional row/col, and whether it is on the grid."""
        ok = np.isfinite(row) & np.isfinite(col)
        i = np.rint(np.where(ok, row, -1)).astype(np.int64)
        j = np.rint(np.where(ok, col, -1)).astype(np.int64)
        ok &= (i >= 0) & (i < self.shape[0]) & (j >= 0) & (j < self.shape[1])
        return np.where(ok, i * self.shape[1] + j, 0), ok

    def points(self, flat):
        """Cartesian positions (m) of pixels by flat index, for distance searches."""
        return unit_vectors(self.lat2d.ravel()[flat], self.lon2d.ravel()[flat]) * R


def nearest_within(grid, from_flat, to_flat, radius=SEARCH_RADIUS):
    """
    For each pixel in to_flat, the nearest pixel of from_flat within radius (straight-line
    distance, practically the great-circle distance at these ranges): its position in
    from_flat, or -1 if there is none.
    """
    if len(from_flat) == 0 or len(to_flat) == 0:
        return np.full(len(to_flat), -1, dtype=np.int64)
    _, k = cKDTree(grid.points(from_flat)).query(grid.points(to_flat), distance_upper_bound=radius)
    return np.where(k < len(from_flat), k, -1)


## ------ The output as arrays ------

class Fields:
    """The outputs of one image as flat float arrays, with NaN for fill, and their states."""

    NAMES = ("GHI", "DNI", "CAL", "CSR", "CSR_DNI")

    def __init__(self, output):
        missing = [name for name in self.NAMES if name not in output]
        if missing:
            raise ValueError(f"the output lacks {', '.join(missing)}; it must come from specmagic.run or the CLI "
                             "of this version, which give CSR_DNI")
        for name in self.NAMES:
            values = np.asarray(output[name].values, dtype=float).ravel()
            setattr(self, name, values)
        # Day pixels have a clear sky (CSR > 0). Night is all 0, invalid pixels have GHI -1 and
        # CSR 0, and day pixels without image data GHI, DNI and CAL -1.
        self.day = self.CSR > 0
        self.missing = self.day & (self.CAL == FILL)

    def copy(self):
        new = Fields.__new__(Fields)
        for name in self.NAMES:
            setattr(new, name, getattr(self, name).copy())
        new.day, new.missing = self.day, self.missing.copy()
        return new

    def beam_ratio(self):
        """DNI / CSR_DNI of day pixels: NaN without image data, 0 without a clear-sky beam."""
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(self.CSR_DNI > 0, self.DNI / self.CSR_DNI, 0.0)
        return np.where(self.missing, np.nan, ratio)

    def global_ratio(self):
        """GHI / CSR of day pixels: NaN without image data."""
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(self.CSR > 0, self.GHI / self.CSR, 0.0)
        return np.where(self.missing, np.nan, ratio)

    def put(self, output, attrs):
        """A copy of output with these values, rounded to the output's integers, and attrs added."""
        out = output.copy()
        for name in ("GHI", "DNI", "CAL"):
            values = np.where(np.isfinite(getattr(self, name)), np.rint(getattr(self, name)), FILL)
            out[name] = output[name].copy(data=values.reshape(output[name].shape).astype(output[name].dtype))
        out.attrs = {**output.attrs, **attrs}
        return out


## ------ The cloud top height ------

class Heights:
    """
    The cloud top height (m) of each pixel used by a correction, 0 where there is none, and
    where it came from: SOURCE_INPUT (the cloud top height field), SOURCE_NEAREST (the nearest
    one, for a cloud magic sees without one) or SOURCE_FIXED (a single fixed height).
    """
    NONE, SOURCE_INPUT, SOURCE_NEAREST, SOURCE_FIXED = 0, 1, 2, 3

    def __init__(self, height, source, ignored):
        self.height, self.source, self.ignored = height, source, ignored


def prepare_heights(grid, fields, cloud_top_height, seen_at=None):
    """
    The cloud top heights a correction uses, checked against the clouds magic sees.

    cloud_top_height is a number (one fixed height) or an array on the output grid, NaN where
    there is no cloud. seen_at(height) gives the flat index of the pixel where a cloud at
    height above each pixel is seen in magic's output, and whether that is on the grid; None
    for the output itself (the cloud is seen where it is).

    - A field of heights: a cloud that magic sees (CAL of at least CLOUDY_CAL) at a pixel
      without a height takes the nearest height within SEARCH_RADIUS.
    - A fixed height applies to every pixel.

    Then a height is only kept where magic sees a cloud where the cloud is seen; elsewhere it
    is ignored (0).
    """
    n = grid.shape[0] * grid.shape[1]
    cloudy = fields.day & ~fields.missing & (fields.CAL >= CLOUDY_CAL)
    source = np.zeros(n, dtype=np.int8)

    if np.ndim(cloud_top_height) == 0:
        fixed = float(cloud_top_height)
        height = np.where(fields.day & (fixed > 0), fixed, 0.0)
        source[height > 0] = Heights.SOURCE_FIXED
    else:
        given = np.asarray(cloud_top_height, dtype=float).ravel()
        given = np.where(np.isfinite(given) & (given > 0), given, 0.0)
        height = np.where(fields.day, given, 0.0)
        source[height > 0] = Heights.SOURCE_INPUT

        without = np.flatnonzero(cloudy & (height == 0))
        with_height = np.flatnonzero(height > 0)
        k = nearest_within(grid, with_height, without)
        height[without[k >= 0]] = height[with_height[k[k >= 0]]]
        source[without[k >= 0]] = Heights.SOURCE_NEAREST

    # Keep a height only where magic sees a cloud where that cloud is seen
    candidates = np.flatnonzero(height > 0)
    if seen_at is None:
        seen, on_grid = candidates, np.ones(len(candidates), dtype=bool)
    else:
        seen, on_grid = seen_at(candidates, height[candidates])
    keep = on_grid & cloudy[seen]
    ignored = int(np.sum(~keep & (source[candidates] == Heights.SOURCE_INPUT)))
    height[candidates[~keep]] = 0.0
    source[candidates[~keep]] = Heights.NONE
    return Heights(height, source, ignored)


## ------ The two corrections ------

def satellite_correction(output, cloud_top_height, satellite, satellite_source):
    """
    The output's fields with each cloud moved back above where it is, as seen from the
    satellite at (lon, lat, altitude in m), and the attributes describing it. See the module
    docstring.
    """
    grid = Grid(output.lat.values, output.lon.values)
    fields = Fields(output)
    lat, lon = grid.lat2d.ravel(), grid.lon2d.ravel()

    def seen_at(flat, height):
        a_lat, a_lon = apparent_position(lat[flat], lon[flat], height, satellite)
        return grid.flat_index(*grid.fractional(a_lat, a_lon))

    heights = prepare_heights(grid, fields, cloud_top_height, seen_at)
    h, source = heights.height, heights.source

    # Each day pixel T claims the image pixel A(T) where its cloud is seen; T itself if clear
    claimants = np.flatnonzero(fields.day)
    seen, on_grid = seen_at(claimants, h[claimants])
    cloudless = h[claimants] == 0
    seen[cloudless], on_grid[cloudless] = claimants[cloudless], True
    claimants, seen = claimants[on_grid], seen[on_grid]

    # The highest cloud seen in an image pixel hides the ground and lower clouds behind it
    highest = np.full(fields.GHI.size, -np.inf)
    np.maximum.at(highest, seen, h[claimants])
    hidden_mask = highest[seen] - h[claimants] > HIDDEN_MIN_HEIGHT_DIFFERENCE
    visible, visible_seen = claimants[~hidden_mask], seen[~hidden_mask]
    hidden = claimants[hidden_mask]

    # A visible cloud takes CAL and the clear-sky indices from where it is seen
    moved = (h[visible] > 0) & fields.day[visible_seen]
    t, a = visible[moved], visible_seen[moved]
    new = fields.copy()
    new.CAL[t] = np.where(fields.missing[a], np.nan, fields.CAL[a])
    new.GHI[t] = new.CSR[t] * fields.global_ratio()[a]
    new.DNI[t] = new.CSR_DNI[t] * fields.beam_ratio()[a]

    # A hidden pixel: the nearest visible cloud if the cloud top height field has a cloud
    # there, else clear sky
    cloudy_hidden = hidden[source[hidden] == Heights.SOURCE_INPUT]
    clear_hidden = hidden[source[hidden] != Heights.SOURCE_INPUT]
    new.CAL[clear_hidden] = 0.0
    new.GHI[clear_hidden] = new.CSR[clear_hidden]
    new.DNI[clear_hidden] = new.CSR_DNI[clear_hidden]

    new.missing = fields.day & ~np.isfinite(new.CAL)
    visible_cloud = visible[np.isfinite(new.CAL[visible]) & (new.CAL[visible] >= CLOUDY_CAL)]
    k = nearest_within(grid, visible_cloud, cloudy_hidden)
    found, near = cloudy_hidden[k >= 0], visible_cloud[k[k >= 0]]
    global_ratio, beam_ratio = new.global_ratio(), new.beam_ratio()
    new.CAL[found] = new.CAL[near]
    new.GHI[found] = new.CSR[found] * global_ratio[near]
    new.DNI[found] = new.CSR_DNI[found] * beam_ratio[near]

    n_source = lambda s: int(np.sum(source == s))
    attrs = {"satellite_parallax": (
        f"{len(t)} day pixels moved with a cloud top height ({n_source(Heights.SOURCE_NEAREST)} of them "
        f"with the nearest one); {heights.ignored} given heights ignored where magic sees no cloud; "
        f"{len(found)} hidden pixels cloudy, {len(cloudy_hidden) - len(found)} hidden pixels without a "
        f"cloud nearby left as they were, {len(clear_hidden)} hidden pixels clear; satellite at "
        f"{describe_position(satellite, satellite_source)}")}
    return new, attrs


def sun_correction(output, cloud_top_height, scan_times):
    """
    The output's fields with the direct beam moved to where the clouds' shadows fall, and the
    attributes describing it. scan_times(rows) gives the times at which the pixels of the
    given flat indices were scanned. See the module docstring.
    """
    grid = Grid(output.lat.values, output.lon.values)
    fields = Fields(output)
    lat, lon = grid.lat2d.ravel(), grid.lon2d.ravel()
    heights = prepare_heights(grid, fields, cloud_top_height)
    h = heights.height
    own = fields.beam_ratio()

    # The shadow of each cloud, cast from four points of its pixel so that a shadow stretched
    # by a change in height has no gaps; the darkest shadow wins
    casters = np.flatnonzero(fields.day & (h > 0) & (fields.CSR_DNI > 0))
    zenith, azimuth = sun_angles(scan_times(casters), lat[casters], lon[casters])
    s_lat, s_lon = shadow_position(lat[casters], lon[casters], h[casters], zenith, azimuth)
    row, col = grid.fractional(s_lat, s_lon)
    received = np.full(fields.GHI.size, np.inf)
    for dr, dc in ((-0.25, -0.25), (-0.25, 0.25), (0.25, -0.25), (0.25, 0.25)):
        target, ok = grid.flat_index(row + dr, col + dc)
        np.minimum.at(received, target[ok], own[casters][ok])

    # A pixel without a shadow on it is lit: with its own beam if no cloud is above it, and
    # with the clear-sky beam under the edge of a cloud whose shadow falls elsewhere
    shaded = received != np.inf
    ratio = np.where(shaded, received, np.where(h > 0, 1.0, own))
    ratio = np.where(shaded & (h == 0), np.minimum(received, own), ratio)

    changed = np.flatnonzero(fields.day & ~fields.missing & ~(ratio == own))
    new = fields.copy()
    zenith, _ = sun_angles(scan_times(changed), lat[changed], lon[changed])
    dni = fields.CSR_DNI[changed] * ratio[changed]
    new.DNI[changed] = dni
    new.GHI[changed] = np.maximum(fields.GHI[changed] + (np.rint(dni) - fields.DNI[changed])
                                  * corrected_cos_zenith(zenith), 0.0)

    darker = int(np.sum(ratio[changed] < own[changed]))
    lit = int(np.sum(~shaded[changed] & (h[changed] > 0)))
    attrs = {"sun_parallax": (
        f"{len(casters)} day pixels cast a shadow ({int(np.sum(heights.source == Heights.SOURCE_NEAREST))} "
        f"with the nearest cloud top height); {heights.ignored} given heights ignored where magic sees no "
        f"cloud; {darker} pixels darkened by a shadow, {lit} lit under the edge of a cloud")}
    return new, attrs
