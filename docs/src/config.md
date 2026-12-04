# Configuration Reference

Data source configurations are defined in TOML files (legacy JSON is also supported).
Each config file tells `SatelliteGridding.jl` where to find input data, which variables
to grid, and what quality filters to apply.

## File Structure

```toml
filePattern = "S5P_PAL__L2B_SIF____YYYYMMDD*.nc"
folder = "/path/to/data/"

[basic]
lat = "PRODUCT/latitude"
lon = "PRODUCT/longitude"
lat_bnd = "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/latitude_bounds"
lon_bnd = "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/longitude_bounds"

[grid]
sif_743 = "PRODUCT/SIF_743"

[filter]
"PRODUCT/SUPPORT_DATA/GEOLOCATIONS/solar_zenith_angle" = "< 80"
"PRODUCT/qa_value" = "> 0.5"
```

## Variable masks

L2 footprint gridding defaults to `shared` masks. A sounding must pass the
configured quality filters and have finite values in every requested science
field. All fields share one weight sum and one set of optional overlap statistics.

To screen science values separately, set the following option.

```toml
[options]
variable_masks = "independent"
```

Each eligible sounding contributes its fractional footprint overlap to every
field with a finite value. All-missing soundings are dropped. A derived field
has its own mask and requires finite inputs, finite `valid_with` companion
variables (when configured), and a finite result. For example,
a sounding with valid `sif757` and missing `sif740` contributes to `sif757`
only. With independent masks, rectangular automatic oversampling selects one
base factor per file from the geometry- and filter-valid soundings before
science screening. A field's coverage and moments are independent of the other
requested science fields. With shared masks, the base factor uses the
soundings retained after science screening.

Independent output uses `n_<var>` for fractional weights and, when requested,
`sum_w2_<var>` and `n_soundings_<var>`. Each mean and `<var>_std` has a
`satellitegridding_weight` link and a CF `ancillary_variables` list.
The optional statistics also link to their corresponding weight. Read the
`satellitegridding_role` attributes to identify the linked variables.

Set `[options] min_weight` to require a minimum sum of fractional weights for
each L2 science mean and standard deviation under either mask policy. The
default is `1e-10`, which screens empty cells. Weights and overlap statistics
are written even below an explicit threshold. Omit `min_weight` for HEALPix
archives that will feed exact coarsening. Center-coordinate gridding, including
MODIS and vegetation products, requires shared masks and uses `[center] min_count`;
L2 footprint gridding ignores `min_count`, so one config can serve both.
NetCDF records the active threshold and `variable_masks` as global attributes.
An additive Zarr store records the latest run's settings at the root and the
settings for each science array in its processing provenance.

## NetCDF storage and provenance

Optional `[output]` settings control NetCDF precision, rounding, and lossless compression.

```toml
[output]
compression = "deflate"  # or "none"
deflate_level = 4         # 0–9; 0 disables compression
shuffle = false          # compare true on representative data
fill_value = -999.0       # or nan
precision = "float32"    # or "float64"
significant_digits_mean = 8   # L2 means; or "none"
significant_digits_std = 6    # L2 standard deviations; or "none"
significant_digits_center = 5 # center means and vegetation indices; or "none"
checksum = "none"        # or "fletcher32"
statistics = []          # optional L2 fields: "sum_w2", "n_soundings"
# chunksizes = [256, 256, 1]  # lon, lat, time; must fit spatial dimensions
```

Default chunks are at most 1024 × 1024 spatial cells and one time slice. Cube
chunks use one face; custom cube chunks follow `[Xdim, Ydim, nf, time]` order.
Chunks must be smaller than 4 GiB at the selected precision. NetCDF precision
applies to science variables, standard deviations, vegetation indices, and
`n`. The science fill must be finite in that precision or NaN. It applies to
empty science cells, including entirely empty time slices. `[center] fill_value`
describes input values and `[output] fill_value` describes output storage.
NetCDF stores zero in `n` for cells without observations and reserves its
independent `_FillValue` of `-1` for unwritten values. Entirely empty time
slices also store `n = 0`. A positive `n` can accompany missing science data,
for example in center cells below `min_count` or when a standard deviation
overflows. When aggregating a variable, mask its weights where it is missing.

Use `statistics = ["sum_w2", "n_soundings"]` to write either or both
overlap statistics in L2 NetCDF and independent-mask Zarr. Shared-mask
NetCDF writes one set alongside `n`. Independent masks write a set per field. `sum_w2` is the sum of squared fractional footprint weights,
stored in the selected output precision without decimal rounding. `n_soundings`
counts distinct contributing footprints per cell, regardless of the number
of sub-samples. It is stored as Int32. Gridding and HEALPix coarsening raise
an overflow error if the count exceeds 2,147,483,647. Both fields store
zero for empty cells and sum over disjoint days within each rolling window.
Center-coordinate gridding and shared-mask Zarr require an empty statistics list.

For independent soundings with a common mean and variance, use the fractional overlaps
as reliability weights. With `M2 = n * std²`, compute Kish effective sample
size `N_eff = n² / sum_w2`, unbiased sample variance
`s² = M2 / (n − sum_w2/n) = std² * N_eff / (N_eff − 1)`, and standard error
`SE = std / √(N_eff − 1)`. Require `sum_w2 > 0`, `n_soundings ≥ 2`, and
`N_eff > 1`. Mask a variable's missing mean or `std` even where its
overlap statistics are present. Avoid `M2 / (n − 1)` and `std / √n`.

Overlapping rolling slices reuse soundings. A footprint shared by adjacent
cells induces covariance, and correlated retrievals weaken the independence
assumption. **Do not use coarsened HEALPix `sum_w2` or `n_soundings` for sample
variance or SE.** [HEALPix coarsening](healpix.md#coarsening-a-nested-archive).

Each significant-digit setting accepts a positive integer or `"none"`.
Requests above 9 digits for Float32 or 17 for Float64 leave the output value
unrounded. Rounding uses the output type, with the default Float32 digit
settings retaining the historical rounding in grid precision. NetCDF writes
the science fill when a value is non-finite or overflows during decimal
rounding or conversion to the output type.

To archive Float64 results exactly, accumulate in Float64, set
`precision = "float64"`, and set `significant_digits_mean` and
`significant_digits_std` to `"none"` for L2 or `significant_digits_center`
to `"none"` for center mode. Set `fill_value = nan` to preserve finite
science values that coincide with a finite fill marker. In Julia, use Float64 bounds and spacings in
`GridSpec` (`RectangularGridSpec`), or pass `T=Float64` to
`CubedSphereGridSpec` or `HEALPixGridSpec` for sequential gridding.
On the sequential CLI, `--accumulator-precision float64` constructs a Float64 grid.
KA CPU and CUDA accumulate in Float64 by default. Set `accumulator_precision`
in Julia or `--accumulator-precision` on the CLI to choose the KA accumulator
precision. Metal requires Float32. Sequential rolling runs accumulate daily moments in Float64
for both mean and standard deviation. All rolling standard deviations merge centered
daily moments in Float64 before applying the output settings.
Use this Float64 configuration for outputs that feed aggregation, including
HEALPix 4:1 coarsening and regridding. Quantization of nearly equal child
means can dominate a small parent standard deviation at fine `nside`.
L2 NetCDF records `accumulator_precision` and, for spherical grids,
`geometry_precision` as global attributes.

Shared-mask Zarr requires `precision = "float32"` and ignores
`significant_digits_*`. It narrows science values and standard errors to
Float32 and rounds weights to Int16 counts. Its science fill is NaN and
its count fill is `-1` for unobserved cells. A small positive weight can
round to a count of zero. Independent-mask Zarr on rectangular and cubed-sphere
grids uses the configured output precision, science fill and rounding. It
writes fractional weights, population standard deviations and optional
overlap statistics with the same field names and links as NetCDF. Additive
writes targeting existing fields must match the store's array schema.

NetCDF outputs always record the package version, nearest Git tag, commit,
tracked dirty state, Julia version, command (when supplied), and filters.
Unavailable Git fields are `"unknown"`. Input satellite version fields are
detected automatically, including OCO's `product_version`, root `BuildId`, and
`Metadata/BuildId`. Optional metadata selectors control what else is retained:

```toml
[metadata]
# Optional override; first available source determines each file's product version.
# version_sources = ["@product_version", "@BuildId", "Metadata/BuildId"]
attributes = ["@institution", "@identifier_product_doi", "Metadata/CollectionLabel"]
variable_attributes = ["units", "long_name", "description"]

[metadata.overrides.daily_uncertainty]
units = "W m-2 sr-1 um-1"
long_name = "Daily SIF uncertainty"
```

Use `@name` for global attributes, `Group/@name` for group attributes, and
`Group/name` for small metadata variables (at most 1024 elements).
`satellite_product_version` lists distinct primary versions; `source_versions`
and `source_metadata` are JSON maps retaining all distinct selected values across
opened input files. Missing optional fields are skipped. Attributes describing
source storage, including packing, fill codes, `valid_range`, `valid_min`, and
`valid_max`, are excluded from gridded variables. The default variable attributes
are `units`, `long_name`, `description`, `unit`, and `longname`. Center-mode HDF4
skips source metadata.
Additive Zarr stores keep cumulative versions and software provenance per
science variable in `processing_provenance`.
Use `[metadata.overrides.<output_name>]` to set a field's `units` or `long_name`.
Overridden units also apply to its standard deviation or standard error.

## Top-Level Fields

| Field | Description |
|:------|:------------|
| `filePattern` | Glob pattern for input files. Supports date placeholders: `YYYY` (year), `MM` (month), `DD` (day), `DOY` (day of year) |
| `folder` | Root directory for input data. Also supports `YYYY`/`MM`/`DD` placeholders for date-organized directory trees |

These fields are required for pattern-based discovery. Omit them when you pass
`input_source` to `grid`, `grid_l2`, or `grid_center`, or use `--file-list`
on the CLI. An explicit list assigns all soundings in each file to the stated UTC
day. Files accumulate in the listed order within each day. Unlisted days supply
no observations. A file can appear only once in the entire mapping, including
when two paths resolve to the same file through a symlink. Only days covered
by the output windows are checked for missing or empty files. These checks
apply even with `keep_going`. A run with no input files stops before opening
its output destinations. Relative paths resolve against the working directory.
JSON.jl keeps the last occurrence of a repeated day key, so repeated JSON keys
cannot be detected after parsing.

```julia
input_source = Dict(Date(2021, 6, 20) => ["/data/granule_b.nc", "/data/granule_a.nc"])
grid_l2(config, grid_spec, time_spec; input_source, outfile="daily.nc")
```

NetCDF records the assignments for the covered days as JSON in `input_file_list`.
Additive Zarr stores retain these assignments per field in
`processing_provenance.input_file_lists`.

### Date Placeholders

The file pattern and folder path support these placeholders:

Existing directories are treated literally. For templated folders, only the
path below the deepest existing parent is expanded, so names containing `DD` or
`MM` by coincidence are preserved.

- `YYYY` — 4-digit year (e.g., `2019`)
- `YYMMDD` — compact date (e.g., `190701`)
- `MM` — 2-digit month (e.g., `07`)
- `DD` — 2-digit day (e.g., `01`)
- `DOY` — 3-digit day of year (e.g., `182`)

Example for OCO-2 with date-organized directories:
```toml
filePattern = "oco2_LtCO2_YYMMDD_*.nc4"
folder = "/data/OCO2/B9_SIF/"
```

## `[basic]` Section

Maps internal coordinate keys to NetCDF variable paths.

| Key | Description |
|:----|:------------|
| `lat` | Center latitude variable. Optional for L2 if centers can be derived from bounds |
| `lon` | Center longitude variable. Optional for L2 if centers can be derived from bounds |
| `lat_bnd` | Corner latitude bounds (N×4 or 4×N array) |
| `lon_bnd` | Corner longitude bounds (N×4 or 4×N array) |
| `radius` | Optional circular footprint radius variable for center-plus-radius products |

For quadrilateral L2 gridding, `lat_bnd` and `lon_bnd` are required. If `lat`
and `lon` are omitted, centers are derived from the four bound coordinates. For
circular L2 gridding, either provide `lat_bnd`/`lon_bnd` or provide center
`lat`/`lon` plus `radius` in `[basic]` or a scalar `[circle] radius`. For
center-coordinate gridding (`grid_center`), only `lat` and `lon` are needed.
For MODIS sinusoidal tiles, `[basic]` can be omitted and geolocation can be
generated from the tile ID in the filename.

NetCDF group paths use `/` separators (e.g., `"PRODUCT/SUPPORT_DATA/GEOLOCATIONS/latitude_bounds"`).

## `[grid]` Section

Maps output variable names to input NetCDF variable paths. The key becomes the
variable name in the output NetCDF file. At least one output variable must be
defined across `[grid]` and `[derived]`; `[grid]` can be omitted when all
outputs are defined in `[derived]`.

```toml
[grid]
sif_743 = "PRODUCT/SIF_743"           # Output name = "sif_743"
cloud_fraction = "PRODUCT/SUPPORT_DATA/INPUT_DATA/cloud_fraction_L2"
```

Variables are gridded in the order they appear. For MODIS vegetation indices,
use explicit band-role options in `[center]` so the result does not depend on
implicit column order.

## `[derived]` Section (Optional)

Each `[derived.<output_name>]` defines an additional output from input variable
paths, including paths into NetCDF groups. Derived fields appear after the
`[grid]` fields, in name order, and use the same accumulation and output
settings as the other science fields.

### Operations

| Operation | `inputs` | Value per sounding | Default metadata |
|:----------|:---------|:-------------------|:-----------------|
| `identity` | 1 path | Input value unchanged | Same configured `variable_attributes` as `[grid]` (with source `units` inherited by `_std`) |
| `product` | 2 or more paths | Product of inputs in listed order; any missing operand makes the product missing | `long_name`: `"product of <input> and <input>"`; `units`: UDUNITS product of input units |

For `product`, dimensionless inputs (such as `"1"` or `"n/a"`) drop out of the
combined units (`"mW/m2/sr/nm"` times a dimensionless factor stays
`"mW/m2/sr/nm"`). When multiplying multiple dimensional factors, terms
containing division are parenthesized, as in `"(mW/m2/sr/nm) s"`. Units are
omitted when an input has no units. Use `[metadata.overrides.<output_name>]`
to override `units` or `long_name` for any derived field.

### Companion validity (`valid_with`)

Any derived entry accepts an optional `valid_with = ["path", ...]`, a non-empty
list of input variable paths. A sounding's derived value is treated as missing
(`NaN`) unless every `valid_with` variable is finite for that sounding (after
the same fill, scale, and offset decoding used for science variables), in
addition to the operation's own missing-value rule. Variables already read for
`[grid]` or other derived inputs are reused without re-reading.

`valid_with` tests finiteness on the `Float64`-decoded value before any
narrowing to an accumulator or output type (sequential shared-mask and center
gridding decode in the grid precision). Under `variable_masks = "shared"` (the
default) and in center gridding, a missing derived value removes the whole
sounding from every output field, so `valid_with` acts as a row filter there.
In center gridding, the `[options]`/`[center]` `scale_factor`, `add_offset`,
`fill_value`, `valid_min`, and `valid_max` settings apply to companion variables
as well.

When `valid_with` is set, NetCDF and Zarr record it on the derived field as the
`satellitegridding_valid_with` attribute (paths joined with `"; "`), and Zarr
also stores the list under `processing_provenance.valid_with`.

### Uncertainty example

Under `variable_masks = "independent"`, a retrieval and its uncertainty (such as
OCO-2 Lite `SIF_740nm` and `SIF_Uncertainty_740nm`) can have mismatched missing
soundings. Mutually pairing each retrieval with its uncertainty via `valid_with`
gives both fields the exact same sounding mask and weights without dropping the
sounding from `sif757`:

```toml
[grid]
sif757 = "SIF_757nm"

[derived.sif740]
operation = "identity"
inputs = ["SIF_740nm"]
valid_with = ["SIF_Uncertainty_740nm"]

[derived.sif740_uncertainty]
operation = "identity"
inputs = ["SIF_Uncertainty_740nm"]
valid_with = ["SIF_740nm"]

[derived.sif740_daily]
operation = "identity"
inputs = ["Daily_SIF_740nm"]
valid_with = ["SIF_Uncertainty_740nm", "Science/daily_correction_factor"]

[derived.sif740_daily_uncertainty]
operation = "product"
inputs = ["SIF_Uncertainty_740nm", "Science/daily_correction_factor"]
valid_with = ["Daily_SIF_740nm"]
```

The gridded `sif740_daily_uncertainty` in this example is the weighted mean
single-sounding uncertainty `mean_σ`. It equals the error of the cell mean
when sounding errors are fully positively correlated (ρ = 1). The
`sif740_daily_uncertainty_std` field measures the spread `std_σ` of the
single-sounding uncertainties. For uncorrelated sounding errors, the cell-mean
random error is `sqrt(sum(wᵢ² σᵢ²))/n`. When the moments weighted by `wᵢ` also
describe the uncertainties weighted by `wᵢ²`, this is approximately
`sqrt((mean_σ² + std_σ²) / N_eff)`, where `N_eff = n² / sum_w2`.
Use the weight sum and `sum_w2` linked to the uncertainty field under
independent masks.

## Missing input values

Science values and quality filters honor `_FillValue` and `missing_value`.
When `_FillValue` is absent, the netCDF default fill is used for Float32 and
Float64 variables with fill enabled. Integer flags and HDF4 SDS values require
a declared sentinel to mask a storage code. The reader honors `_Unsigned` and
checks storage codes before applying CF scale and offset in floating point.
Missing filter values fail their filter. Center gridding applies the same
missing-value rule before computing vegetation indices. Configured center
calibration is applied to HDF4 values after masking.

## `[center]` Section (Optional)

Center-coordinate options are used by `grid_center`:

| Key | Description |
|:----|:------------|
| `scale_factor` | Multiplicative scale applied to raw values |
| `add_offset` | Offset added after scaling |
| `fill_value` | Raw value to reject |
| `valid_min` / `valid_max` | Raw valid range |
| `min_count` | Minimum observations required before writing a grid-cell value. Default: `5` |
| `min_nir_reflectance` | Optional low-NIR filter after scaling |
| `modis_pixels` | MODIS pixels per tile edge; `2400` for 500 m MCD43A4 |
| `vegetation_red` / `vegetation_nir` / `vegetation_blue` / `vegetation_swir` | `[grid]` keys used for EVI, NDVI, NIRv, and NDWI |

## `[circle]` Section (Optional)

Circular-footprint options are used by `CircularFootprintGridding`:

| Key | Description |
|:----|:------------|
| `radius` | Scalar footprint radius used for every sounding when `[basic] radius` is not present |
| `radius_unit` | Radius unit: `degrees`, `km`, or `m`. Default: `degrees` |

## `[filter]` Section (Optional)

Quality filter rules using intuitive string expressions. Each key is a NetCDF
variable path, and the value is a filter expression.

### Filter Expressions

Inside `[filter]`, quote variable paths that contain `/` (or other special
characters). Simple TOML keys may be quoted or bare. Quote the comparison on
the right. For example, to select OCO-2 SIF Lite nadir (0) and glint (1):

```toml
[filter]
"Quality_Flag" = "== 0"
"Metadata/MeasurementMode" = "0 <= x <= 1"
```

Use literal `x` for the observation in a range. ASCII `<=` and `>=` and their
Unicode equivalents `≤` and `≥` are accepted. Bounds must be finite numbers;
decimal and scientific notation are supported. Each filter variable must have
one value per observation in geolocation order; a singleton is not broadcast
over a swath. Unrecognized top-level tables are rejected so a misspelled
filter section cannot be ignored.

| Syntax | Meaning | Example |
|:-------|:--------|:--------|
| `"< value"` | Less than | `"< 80"` |
| `"<= value"` | Less than or equal to | `"<= 80"` |
| `"> value"` | Greater than | `"> 0.5"` |
| `">= value"` | Greater than or equal to | `">= 0.5"` |
| `"== value"` | Equality | `"== 0"` |
| `"lo < x <= hi"` | Range with independently inclusive or exclusive endpoints | `"1600 <= x < 2200"` |

An observation must pass every configured filter. For unpacked floating-point
variables, the decimal bound is rounded to the storage float type before
comparison. For CF-packed variables (integer or floating-point storage with
`scale_factor`/`add_offset`), decoded values are compared in physical units. A
value counts as equal to the bound when they differ by no more than the rounding
of the stored numbers to their types: half an ULP of a floating-point stored
value, of `scale_factor` (times the code), of `add_offset` and of the bound.
Integer-valued attributes that their type stores exactly count as exact. For
integer codes the tolerance stays below half the code spacing, so neighbouring
codes stay distinct; for floating-point storage, values within that rounding of
the bound are indistinguishable from it. For example, with a scale of `0.01f0`,
code `70` passes `>= 0.7` and `== 0.7` and fails `< 0.7`, while `>= 0.705` keeps
codes from `71`.
A range with equal endpoints requires both to be inclusive, and an inverted
range is rejected.

### Examples

```toml
[filter]
# Solar zenith angle less than 80 degrees
"PRODUCT/SUPPORT_DATA/GEOLOCATIONS/solar_zenith_angle" = "< 80"

# Quality flag equals 0 (good quality)
"xco2_quality_flag" = "== 0"

# Methane in valid range
"PRODUCT/methane_mixing_ratio_bias_corrected" = "1600 < x < 2200"
```

## Example Configurations

### TROPOMI SIF

```toml
filePattern = "S5P_PAL__L2B_SIF____YYYYMMDD*.nc"
folder = "/data/TROPOMI/SIF/"

[basic]
lat = "PRODUCT/latitude"
lon = "PRODUCT/longitude"
lat_bnd = "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/latitude_bounds"
lon_bnd = "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/longitude_bounds"

[grid]
sif_743 = "PRODUCT/SIF_743"

[filter]
"PRODUCT/SUPPORT_DATA/GEOLOCATIONS/solar_zenith_angle" = "< 80"
```

### OCO-2 XCO₂

```toml
filePattern = "oco2_LtCO2_YYMMDD_*.nc4"
folder = "/data/OCO2/B9_SIF/"

[basic]
lat = "latitude"
lon = "longitude"
lat_bnd = "vertex_latitude"
lon_bnd = "vertex_longitude"

[grid]
xco2 = "xco2"
aod = "Retrieval/aod_total"

[filter]
"xco2_quality_flag" = "== 0"
```

### TROPOMI CH₄

```toml
filePattern = "S5P_RPRO_L2__CH4____YYYYMMDD*.nc"
folder = "/data/TROPOMI/CH4/"

[basic]
lat = "PRODUCT/latitude"
lon = "PRODUCT/longitude"
lat_bnd = "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/latitude_bounds"
lon_bnd = "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/longitude_bounds"

[grid]
methane = "PRODUCT/methane_mixing_ratio_bias_corrected"

[filter]
"PRODUCT/qa_value" = "> 0.5"
"PRODUCT/methane_mixing_ratio_bias_corrected" = "1600 < x < 2200"
```

### GOSAT SIF Circular Footprints

With four circular-footprint bounding coordinates:

```toml
filePattern = "YYYY/MM/GOSAT-SIF-L2-??MMDD-B9200-fv1.nc"
folder = "/data/GOSAT_LITE/"

[basic]
# Center latitude/longitude are optional. If omitted, centers are derived from
# the four footprint coordinates.
lat = "Latitude"
lon = "Longitude"
lat_bnd = "Latitude_corners"
lon_bnd = "Longitude_corners"

[grid]
sif = "Daily_Averaged_SIF"
sif_757P = "SIF_P_757nm"
sif_771P = "SIF_P_771nm"

[filter]
SZA = "< 80"
```

With center coordinates and a scalar footprint radius:

```toml
filePattern = "YYYY/MM/GOSAT-SIF-L2-??MMDD-B9200-fv1.nc"
folder = "/data/GOSAT_LITE/"

[basic]
lat = "Latitude"
lon = "Longitude"

[circle]
radius = 5.25
radius_unit = "km"

[grid]
sif = "Daily_Averaged_SIF"
sif_757P = "SIF_P_757nm"
sif_771P = "SIF_P_771nm"

[filter]
SZA = "< 80"
```

If radius varies by sounding, put the variable in `[basic]` instead:

```toml
[basic]
lat = "Latitude"
lon = "Longitude"
radius = "FootprintRadius"

[circle]
radius_unit = "km"
```

Use this config with `CircularFootprintGridding(...)` from Julia or
`--footprint circle` from the CLI. It supports the sequential backend and KA
backends such as `--backend cpu`, `--backend cuda`, and `--backend metal`.

### MODIS MCD43A4

```toml
filePattern = "MCD43A4.AYYYYDOY.*.hdf"
folder = "/path/to/MODIS/MCD43A4/YYYY/DOY/"

[center]
scale_factor = 0.0001
fill_value = 32767
valid_min = 0
valid_max = 32766
min_count = 5
min_nir_reflectance = 0.03
modis_pixels = 2400
vegetation_red = "refl_band1"
vegetation_nir = "refl_band2"
vegetation_blue = "refl_band3"
vegetation_swir = "refl_band5"

[grid]
refl_band1 = "Nadir_Reflectance_Band1"
refl_band2 = "Nadir_Reflectance_Band2"
refl_band3 = "Nadir_Reflectance_Band3"
refl_band4 = "Nadir_Reflectance_Band4"
refl_band5 = "Nadir_Reflectance_Band5"
refl_band6 = "Nadir_Reflectance_Band6"
refl_band7 = "Nadir_Reflectance_Band7"
```

## Legacy JSON Format

The original JSON format is still supported:

```json
{
    "basic": {
        "lat": "PRODUCT/latitude",
        "lon": "PRODUCT/longitude",
        "lat_bnd": "...",
        "lon_bnd": "..."
    },
    "grid": {
        "sif_743": "PRODUCT/SIF_743"
    },
    "filter_lt": {
        "PRODUCT/.../solar_zenith_angle": 80
    },
    "filter_gt": {
        "PRODUCT/qa_value": 0.5
    },
    "filePattern": "...",
    "folder": "..."
}
```
