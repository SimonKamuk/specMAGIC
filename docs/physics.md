# Some notes on physics

## SpecMAGIC-NOW

This code is a refactor of the SpecMAGIC-Now algorithm produced by Richard Mueller et al. at DWD.

## Rough overview

```mermaid
graph TD 
A[Get atmospheric state, lookup tables] 
A --> B[Get index in lookup table]
B --> C[Calculate solar irradiance for nearest neighbours via modified Lambert-Beer]
C --> D[Interpolate nearest neighbours]
D --> E[Apply correction for absorbers - water vapour and ozone]
E --> F[Apply correction for varying surface albedo]
```

## The spectral method

Previous iterations of SpecMAGIC-Now have worked in broadband, as this was suitable for the satellite at the time (Meteosat First Generation). The legacy code contains the option to swap between broadband and spectral options. This has not been ported forward to the new code.

The MAGIC code calculates irradiance values in bins of Kato wavelength bands. [This article by Kato et al ](https://www.sciencedirect.com/science/article/pii/S0022407398000752)(1999) introduces the bands and the concept behind them.

In principle, it should be possible to to resolve the GHI at arbitrarily small spectral intervals (dependent on sufficient memory). However, spectrally resolved input data are not always easy to find and are often given in the Kato wavelength bands.

## Land classes

The land class input data use some potentially cryptic codes which are handcoded into the program. The `Reflectivity` namespace contains several arrays that look like the below.

```cpp
static constexpr MAGIC_REAL d[20] = {
    0.40, 0.44, 0.32, 0.39, 0.22,
    0.28, 0.40, 0.47, 0.53, 0.53,
    0.35, 0.41, 0.10, 0.40, 0.10,
    0.40, 0.41, 0.58, 0.10, 0.10
};
```

There are 20 types of land. Each of these entries corresponds to a value of the given class. These are taken directly from the legacy code.

The table below shows the 20 land classes.

| Index | Land type |
|-------|-----------|
| 1 | Evergreen needle forest |
| 2 | Evergreen broadleaf forest |
| 3 | Deciduous needle forest |
| 4 | Deciduous broadleaf forest |
| 5 | Mixed forest |
| 6 | Closed shrubs |
| 7 | Open/shrubs |
| 8 | Woody savannah |
| 9 | Savannah |
| 10 | Grassland |
| 11 | Wetland |
| 12 | Cropland |
| 13 | Urban |
| 14 | Crop mosaic |
| 15 | Antarctic snow |
| 16 | Barren/desert |
| 17 | Ocean water |
| 18 | Tundra |
| 19 | Fresh snow |
| 20 | Sea ice |


## Parallax correction

magic computes each output pixel from the image pixel at the same position. That is right
for a clear sky, but a cloud is high above the ground, which shifts it twice:

- **The satellite** sees a cloud along a slanted line of sight, so the image shows it further
  from the point below the satellite than it is. Seen from MTG at 0° longitude, a cloud at
  10 km over Denmark appears about 20 km further north (and a few km east).
- **The sun** casts the cloud's shadow away from it, so the direct beam is blocked somewhere
  else than below the cloud: `h tan θ` away for a cloud at height `h` and the sun at zenith
  angle `θ`, which is 17 km for 10 km at 60°.

With a cloud top height (`cloud_top_height` in `specmagic.run`, `--cloud-top-height` in
`scripts/mtg.sh`; see [the input](inputs.md#cloud-top-height)), the output is corrected for
both, after magic has run and on the output grid. `parallax_correction` (`--parallax-correction`)
chooses `satellite`, `sun` or `both` (the default), in that order. The code is in
`python/specmagic/_parallax.py`; `specmagic.correct_satellite_parallax` and
`specmagic.correct_sun_parallax` apply each to an output you already have.

![The satellite step and the sun step, in a cross-section through one cloud](figures/parallax.svg)

### The satellite step

For each pixel T with a cloud at height `h` above it, A(T) is where the line from the
satellite through the cloud reaches the ground: where the image shows the cloud. T takes
the output computed at A(T):

- CAL as it is, since it describes the cloud;
- GHI and DNI as clear-sky indices, which carry the cloud but not the clear sky:
  `GHI(T) = CSR(T) · GHI(A) / CSR(A)` and `DNI(T) = CSR_DNI(T) · DNI(A) / CSR_DNI(A)`.

CAL is thereby taken where the satellite measured it, against the ground it actually looked
at, rather than against the albedo of the ground below the cloud.

**Hidden ground.** Several pixels can see their cloud in the same image pixel. The highest
cloud wins, and the others are hidden behind it, as seen from the satellite: the ground on
the far side of a cloud, about as wide as the shift (km 30-50 in the figure). Nothing was
observed there, so:

- where the cloud top height field puts a cloud there (a lower cloud hidden behind the higher
  one), the pixel takes CAL and the clear-sky indices of the nearest visible cloud within
  50 km, or keeps its uncorrected value if there is none;
- otherwise, and always with a single fixed height, the pixel is clear sky: CAL 0,
  GHI = CSR, DNI = CSR_DNI.

A pixel is only hidden behind a cloud at least 500 m higher than its own. Clouds of nearly the
same height that the rounding to the output grid puts in the same image pixel both take its
value.

### The sun step

The shadow of a cloud at height `h` above a pixel C falls at S(C), where the sun ray through
the cloud reaches the ground. The sun's zenith and azimuth come from pyorbital, at the time
the satellite scanned the pixel's line (`_mtg.scan_times`, the same scan as magic's
`Satellite::calcObsTime`: MTG scans the disc from south to north in 10 minutes, so Denmark
is seen about 8 minutes after the slot's start).

Only the direct beam moves, as its clear-sky index `DNI / CSR_DNI`:

- a pixel in the shadow of a cloud takes the cloud's index; where several shadows fall on a
  pixel, the darkest wins;
- a pixel under a cloud whose shadow falls elsewhere is lit by the sun shining in under the
  cloud's edge, so its index is 1, the clear-sky beam (km 0-17 in the figure);
- any other pixel keeps its own.

Then `DNI' = CSR_DNI · index` and `GHI' = GHI - DNI cos θ + DNI' cos θ`: the diffuse part of
GHI stays with the cloud overhead, since diffuse light comes from the whole sky, mostly from
above. `θ` has magic's correction for an FCI fault (`SunGeometry::correctZenithAngle`), as
magic's DNI does. CAL and CSR do not change.

Under a cloud's sunward edge, the pixel keeps the cloud's diffuse light and gains the full
beam, so its GHI can exceed the clear sky (by up to about 30% in tests over Denmark), as in
the cloud enhancement observed at the edges of cumulus clouds.

Each cloud pixel casts its shadow from four points across the pixel, so that a shadow
stretched by a change of height across a cloud has no gaps from the rounding to the grid.

### Which heights are used

The cloud top height and magic may disagree about where the clouds are. A cloud is what
magic sees with a CAL of at least 4% (`CAL_NOISE_THRESHOLD`, below which magic treats the
sky as clear).

- A pixel where magic sees a cloud but the cloud top height field has none takes the nearest
  height within 50 km. With none there, its cloud is not moved.
- A height is used only where magic sees a cloud where that cloud is seen: at A(T) for the
  satellite step, and at the pixel itself for the sun step. Elsewhere it is ignored (e.g. a
  cloud in the height field that magic does not see).
- A single fixed height applies to every cloud magic sees, for when no field is available.

The output attributes `satellite_parallax` and `sun_parallax` count what each step did,
including the heights ignored or taken from the nearest one.

### Geometry

Both steps intersect a ray with the Earth, a sphere of radius `R` = 6378.137 km as in
satpy's and pyorbital's parallax code. A cloud top at height `h` above the point with unit
vector `n` is `P = (R + h) n`, and the ray `P + t d` (unit `d`, `t > 0`) reaches the ground
at the smallest positive root of `|P + t d| = R`:

    t = -P·d - sqrt((P·d)² - |P|² + R²)

with `d` from the satellite through the cloud for the satellite step, and away from the sun
for the sun step. For the sun this is the same as the closed form
`R (asin((R + h)/R · sin θ) - θ)` for the distance along the ground, which is `h tan θ`
for small `h`. Where the square root is of a negative number, the shadow misses the Earth:
beyond `θ = asin(R / (R + h))`, about 86.8° for 10 km.

| Cloud top | Sun zenith angle | `h tan θ` | Spherical Earth |
|---|---|---|---|
| 10 km | 60° | 17.3 km | 17.4 km |
| 10 km | 75° | 37.3 km | 37.7 km |
| 10 km | 80° | 56.7 km | 58.2 km |
| 10 km | 85° | 114 km | 129 km |

Unlike satpy's `ParallaxCorrection`, which takes heights where the satellite sees the cloud
and uses `h / sin(elevation)` for the distance along the line of sight, the satellite step
here takes heights above the cloud's true position and intersects the line of sight
exactly.

### Assumptions and approximations

- **One opaque cloud layer at the cloud top height.** The cloud's thickness is ignored, so
  the shift is the largest the cloud could cause; the base of a thick cloud casts a shorter
  shadow. Thin, semi-transparent and multi-layer clouds are not handled correctly.
- **The heights carry their errors through.** An error of 1 km in height moves the satellite
  step by about 2 km over Denmark, and the shadow by `tan θ` km (5.7 km at θ = 80°).
- **A spherical Earth without terrain.** Heights are above a sphere of radius `R`, and the
  ground is at height 0. Latitude and longitude are used as if on that sphere.
- **Clear-sky indices carry over.** The cloud's effect on GHI and DNI is moved as clear-sky
  indices, assuming it is the same at the pixel it affects as where it was computed. CSR and
  CSR_DNI stay those of the pixel itself.
- **Diffuse light from the cloud overhead.** The sun step moves only the direct beam.
- **Hidden ground** is clear sky unless the cloud top height field has a cloud there; lower
  clouds behind a higher one are otherwise missed.
- **Nearest pixel, rounded to the output grid.** Shifts of less than half an output pixel
  change nothing. Near the edge of the output grid, a cloud seen outside it is not moved, and
  a shadow cast from outside it is missed.
- **A cloud is a CAL of 4% or more**, and the search for a missing height reaches 50 km.
- **Sun and satellite positions.** The sun is placed at the scan time of the pixel's line.
  The satellite is at the position the image gives in `orbital_parameters` (the actual one,
  else the nominal one), and at the nominal position of `satellites/<satellite>.toml`
  otherwise; MTG's actual and nominal positions change the shift over Denmark by about 2%.
- **One image at a time.** Clouds move between images, and the height is taken at its
  nearest time, however far.
