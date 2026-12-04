# SatelliteGridding.jl

[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://cfranken.github.io/SatelliteGridding/dev/)

A Julia package for gridding satellite Level-2 data onto regular lat/lon grids with footprint-aware oversampling.

Satellite instruments observe through irregularly shaped footprints that can overlap multiple grid cells. This package subdivides each footprint into n×n sub-pixels and distributes the observation across all grid cells the sub-pixels fall in. It supports quadrilateral footprints, circular footprints represented by four bounding coordinates or center-plus-radius metadata, and center-coordinate products such as MODIS.

## Prerequisites

**Julia ≥ 1.10** is required.

If you don't have Julia installed:

1. Download from [julialang.org/downloads](https://julialang.org/downloads/)
2. Follow the platform-specific install instructions
3. Verify: `julia --version`

MODIS HDF4/HDF-EOS2 files may require a system `libnetcdf` built with HDF4
support. The package first tries normal `NCDatasets.jl` reads and then falls
back to the system NetCDF C library for flat MODIS variables.

## Installation

From the Julia REPL (`julia` or press `]` for Pkg mode):

```julia
using Pkg
Pkg.add(url="https://github.com/cfranken/SatelliteGridding.git")
```

This installs the package and all its dependencies (NCDatasets, KernelAbstractions, ArgParse, etc.) automatically.

For development (editable local clone):

```julia
Pkg.develop(url="https://github.com/cfranken/SatelliteGridding.git")
```

## Quick Start — Julia API

```julia
using SatelliteGridding, Dates

# 1. Load a TOML config that describes the satellite data source
config = load_config("examples/tropomi_sif.toml")

# 2. Define the output grid (global, 0.5° resolution)
grid_spec = GridSpec(
    lat_min = -90f0,  lat_max = 90f0,
    lon_min = -180f0, lon_max = 180f0,
    dlat = 0.5f0, dlon = 0.5f0
)

# 3. Define the time range (8-day composites for a full year)
time_spec = TimeSpec(
    DateTime("2019-01-01"),
    DateTime("2019-12-31"),
    Dates.Day(8)
)

# 4. Run the gridding
grid_l2(config, grid_spec, time_spec;
        outfile = "tropomi_sif_2019.nc")
```

### Reading the output

```julia
using NCDatasets

ds = Dataset("tropomi_sif_2019.nc")
sif     = ds["sif_743"][:, :, 1]   # gridded SIF, first time step
weights = ds["n"][:, :, 1]          # observation count per cell
close(ds)
```

### Key options for `grid_l2`

| Keyword | Default | Description |
|:--------|:--------|:------------|
| `n_oversample` | `nothing` (auto) | Sub-pixel factor per footprint side. Multi-cell rectangular quadrilaterals use it as a minimum. |
| `footprint_method` | `SubpixelGridding(...)` | Geometry method for direct `grid_l2` calls. Use `CircularFootprintGridding(...)` for circular footprints |
| `variable_masks` | config or `SharedMasks()` | Use `IndependentMasks()` for per-variable science masks and weights |
| `compute_std` | `false` | Also compute per-cell standard deviation |
| `outfile` | `"gridded_output.nc"` | Output NetCDF file path |
| `backend` | `nothing` (sequential) | Compute backend — `nothing`, `CPU()`, `CUDABackend()`, `MetalBackend()`, or another compatible KernelAbstractions backend |
| `accumulator_precision` | Backend default | KA weights and daily moments. Float64 on KA CPU and CUDA, Float32 on Metal. |

To keep valid retrievals when another field has missing values, use
`variable_masks=IndependentMasks()`, `--variable-masks independent`, or
`variable_masks = "independent"` under `[options]`. Each field receives its
own fractional weight sum `n_<var>` and optional statistics `sum_w2_<var>`
and `n_soundings_<var>`. Means and standard deviations link to their weights
through metadata. Center, MODIS, and vegetation gridding require shared
masks. See the [variable mask configuration](docs/src/config.md#variable-masks).

### Center-coordinate gridding (MODIS)

For instruments without footprint bounds, use `grid_center`. MODIS sinusoidal
tile geolocation can be generated and cached per tile, so a large global lat/lon
lookup table is not required:

```julia
config = load_config("examples/modis_reflectance.toml")
grid_spec = GridSpec(dlat=0.05f0, dlon=0.05f0)
time_spec = TimeSpec(DateTime("2019-01-01"), DateTime("2019-12-31"), Dates.Day(1))

grid_center(config, grid_spec, time_spec;
            geo_provider=:modis,
            veg_indices=true, outfile="modis_2019.nc")
```

Experienced users can also use the dispatch-based library entry point:

```julia
grid(config, grid_spec, time_spec, SubpixelGridding(n_oversample=20);
     outfile="l2_output.nc")

grid(config, grid_spec, time_spec, CircularFootprintGridding(n_oversample=80);
     outfile="gosat_sif.nc")

center_radius_config = load_config("examples/gosat_sif_center_radius.toml")
grid(center_radius_config, grid_spec, time_spec,
     CircularFootprintGridding(n_oversample=80);
     backend=resolve_backend("cpu"),
     outfile="gosat_sif_center_radius.nc")

grid(config, grid_spec, time_spec, CenterPointGridding();
     geo_provider=:modis, outfile="modis_output.nc")
```

To pre-generate one or more MODIS geolocation tiles:

```bash
julia --project=. bin/generate_modis_geolocation.jl \
    --tiles h08v04,h09v04 \
    --cacheDir ~/.cache/SatelliteGridding/modis/sinusoidal_2400px_v1
```

## Quick Start — Command Line

The CLI entry point is `bin/grid.jl`. It has two commands: **`l2`** (footprint oversampling) and **`center`** (MODIS-style).

```bash
# TROPOMI SIF — 8-day composites at 0.5°
julia --project=. bin/grid.jl l2 \
    --config examples/tropomi_sif.toml \
    --dLat 0.5 --dLon 0.5 --dDays 8 \
    --startDate 2019-01-01 --stopDate 2019-12-31 \
    -o tropomi_sif_2019.nc

# OCO-2 XCO₂ — monthly composites at 2°
julia --project=. bin/grid.jl l2 \
    --config examples/oco2_xco2.toml \
    --dLat 2.0 --dLon 2.0 --monthly --dDays 1 \
    --startDate 2015-01-01 --stopDate 2020-12-31 \
    -o oco2_xco2_monthly.nc

# TROPOMI NO₂ with KA CPU backend for parallel execution
julia --project=. bin/grid.jl l2 \
    --config examples/tropomi_no2.toml \
    --backend cpu --dLat 0.25 --dLon 0.25 \
    --startDate 2019-01-01 --stopDate 2019-12-31 \
    -o tropomi_no2.nc

# GOSAT SIF with circular footprints
julia --project=. bin/grid.jl l2 \
    --config examples/gosat_sif_circular.toml \
    --footprint circle --nOversample 80 \
    --backend cpu \
    --dLat 1.0 --dLon 1.0 \
    --startDate 2010-01-01 --stopDate 2010-12-31 \
    -o gosat_sif_2010.nc

# GOSAT SIF with center coordinates plus a scalar 5.25 km radius
julia --project=. bin/grid.jl l2 \
    --config examples/gosat_sif_center_radius.toml \
    --footprint circle --nOversample 80 \
    --backend cpu \
    --dLat 1.0 --dLon 1.0 \
    --startDate 2010-01-01 --stopDate 2010-12-31 \
    -o gosat_sif_2010_radius.nc

# MODIS reflectance — center-coordinate mode with vegetation indices
julia --project=. bin/grid.jl center \
    --config examples/modis_reflectance.toml \
    --dLat 0.05 --dLon 0.05 --geoProvider modis --vegIndices \
    --startDate 2019-01-01 --stopDate 2019-12-31 \
    -o modis_2019.nc
```

Run `julia --project=. bin/grid.jl l2 --help` for all options.

### CLI flags (`l2` command)

| Flag | Default | Description |
|:-----|:--------|:------------|
| `--config`, `-c` | *required* | TOML (or JSON) configuration file |
| `--outFile`, `-o` | `gridded_output.nc` | Output NetCDF path |
| `--dLat` / `--dLon` | 1.0 | Grid resolution in degrees |
| `--latMin` / `--latMax` | -90 / 90 | Latitude bounds |
| `--lonMin` / `--lonMax` | -180 / 180 | Longitude bounds |
| `--startDate` / `--stopDate` | `2018-03-07` / `2018-10-31` | Date range (YYYY-MM-DD) |
| `--dDays` | 8 | Time step in days (or months with `--monthly`) |
| `--monthly` | false | Use months instead of days |
| `--variable-masks` | config or `shared` | Use `independent` for per-variable science masks and weights |
| `--nOversample` | Automatic | Use `0` or omit for automatic sampling. Use 1 to 1024 to set the factor. Multi-cell rectangular quadrilaterals use it as a minimum. |
| `--footprint` | `quad` | Footprint geometry: `quad` or `circle` |
| `--compSTD` | false | Compute standard deviation |
| `--backend` | `sequential` | `sequential`, `cpu`, `cuda`, or `metal` |

Both `l2` and `center` draw progress bars when stderr is a terminal. Pass
`--noProgress` to hide the bars and keep run status messages, or `--quiet` to
hide both. Library callers can pass `verbose=false` to suppress run status
messages and `progress=false` to disable progress bars.

## Configuration Files

Data sources are defined in TOML files. Each config tells the package where to find input files, which NetCDF variables to grid, and what quality filters to apply:

```toml
filePattern = "S5P_PAL__L2B_SIF____YYYYMMDD*.nc"
folder = "/path/to/tropomi/data/"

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

### Sections

| Section | Required | Description |
|:--------|:---------|:------------|
| `[basic]` | required for `l2`; optional for `center` | Variable paths for `lat`, `lon`, `lat_bnd`, `lon_bnd`, and optional circular `radius`. Center mode only needs `lat`/`lon`, and MODIS can use generated sinusoidal geolocation instead |
| `[grid]` | unless `[derived]` is set | Output name → input variable path. All listed variables are gridded |
| `[derived]` | no | Additional outputs computed per sounding before gridding (may be the only outputs) |
| `[filter]` | no | Quality filters using string expressions (see below) |
| `[center]` | no | Scale/fill options, MODIS pixel count, and explicit vegetation-index band roles for center gridding |
| `[circle]` | no | Circular-footprint options: scalar `radius` and `radius_unit` (`degrees`, `km`, or `m`) |
| `[output]` | no | NetCDF precision, rounding, compression, chunking, checksum, and science fill value |
| `[metadata]` | no | Source version selectors, retained attributes, and output metadata overrides |
| `filePattern` | for pattern input | Glob pattern with `YYYY`/`MM`/`DD`/`DOY`/`YYMMDD` placeholders |
| `folder` | for pattern input | Root directory for input files (also supports date placeholders) |

Pass `--file-list inputs.json` to `l2` or `center` to use a JSON mapping such as
`{"2021-06-20":["/data/granule_b.nc","/data/granule_a.nc"]}`. In Julia, pass
`input_source=Dict(Date(2021, 6, 20) => ["/data/granule_b.nc", "/data/granule_a.nc"])`
to a gridding entry point. Files are assigned to their listed UTC days and
accumulated in list order. Each file can appear only once across the mapping.
Missing or empty files raise an error when listed for a day covered by the run.

Use `[derived.<name>]` to compute per-sounding outputs before averaging
(`identity` for a single input or `product` for two or more inputs). Set
`valid_with` to require companion variables to be finite on the `Float64`-decoded
values before narrowing, so paired retrievals and uncertainties share identical
masks under `variable_masks = "independent"`. Under shared masks or center
gridding, a missing derived value drops the whole sounding from every field (so
`valid_with` acts as a row filter), and center gridding applies `[options]`
scaling and range checks to companions too. Set custom `units` or `long_name` in
`[metadata.overrides.<name>]`.

```toml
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

### Output size and missing values

By default, NetCDF stores science variables, standard deviations, counts, and
vegetation indices in Float32. The writer applies decimal rounding to science
data and then uses lossless DEFLATE level 4 to compress the stored values.
Spatial chunks are at most 1024 × 1024 cells, with one time slice per chunk
and one face for cubed-sphere output. This keeps slice writes local and avoids
rewriting chunks that span multiple times. The settings below can be changed.

```toml
[output]
compression = "deflate"    # "deflate" or "none"
deflate_level = 4           # 0–9; 0 disables compression
shuffle = false            # optional byte shuffling; compare on your data
fill_value = -999.0         # default; use nan for a NaN sentinel
precision = "float32"       # or "float64"
significant_digits_mean = 8 # L2 means; use "none" to disable rounding
significant_digits_std = 6  # L2 standard deviations; use "none" to disable rounding
significant_digits_center = 5 # center means and vegetation indices; or "none"
checksum = "none"          # or "fletcher32"
# chunksizes = [256, 256, 1]  # optional: lon, lat, time in Julia order
# Cubed sphere: [Xdim, Ydim, nf, time], e.g. [48, 48, 1, 1]
```

Explicit chunks must fit the grid's spatial dimensions and be smaller than 4 GiB
at the selected precision. `n` is floating point because footprint weights
can be fractional. Cells without observations store `n = 0`, including
entirely empty time slices. `n` has its own `_FillValue` of `-1` for unwritten
values. A positive `n` can accompany missing science data, for example below
`min_count` in center mode or when a standard deviation overflows.
NCDatasets and CF-aware readers decode science `_FillValue` as missing.
`[center] fill_value` still describes **input** values; `[output] fill_value`
controls the gridded file. The gridding readers check declared fill and missing
codes before CF unpacking. When a variable has no `_FillValue` attribute, the
netCDF default fill of its storage type is treated as missing. A missing quality
value fails its filter.

To archive Float64 results exactly, accumulate in Float64, set
`precision = "float64"`, and set `significant_digits_mean` and
`significant_digits_std` to `"none"` for L2 or `significant_digits_center`
to `"none"` for center mode. Use `fill_value = nan` so finite science values
can be distinguished from fill. For tiled sequential L2, pass Float64 bounds and
spacings to `GridSpec` or set `T=Float64` on `CubedSphereGridSpec` or
`HEALPixGridSpec` in Julia. KA CPU and CUDA use Float64 accumulators by default,
and sequential rolling L2 accumulates daily moments in Float64. Metal uses
Float32 accumulators. On the sequential CLI, pass `--accumulator-precision float64`
to construct a Float64 grid. A `CubedSphereGridSpec`
with `T=Float32` also computes cell centre and corner coordinates in Float32
before widening them to Float64 for NetCDF. Set `T=Float64` to compute and
write those coordinates in double precision. Use the Float64 configuration
for aggregation inputs, including HEALPix 4:1 coarsening and regridding. At
fine `nside`, quantization of nearly equal child means can dominate a small
parent standard deviation.

Shared-mask Zarr requires `precision = "float32"` and ignores `significant_digits_*`.
It narrows science values and standard errors to Float32 and rounds weights
to Int16 counts, with NaN science fill and a `-1` count for unobserved cells.
Independent-mask Zarr uses the configured science precision and writes
fractional weights, population standard deviations and optional overlap
statistics on rectangular and cubed-sphere grids.
Cubed-sphere netCDF and Zarr output include Float64 `cell_area(nf, Ydim, Xdim)`
in m², using the same spherical Earth radius as HEALPix.

Start with level 4, then compare level 1 for write speed and level 9 for smaller
compressed files on representative data. Byte shuffling is optional. It can help
dense fields but made a sparse OCO SIF sample larger, so it is off by default.
Repeated NaNs and numeric sentinels both compress well; changing the sentinel alone does not guarantee a
smaller file. Integer packing or quantization could reduce size further, but
needs a variable-specific accuracy budget and is not enabled here. The
[NCDatasets storage documentation](https://juliageo.org/NCDatasets.jl/stable/variables/)
describes the lossless filters. Zarr uses Zstd compression.

For a local comparison on a gridded Float32 variable, run:

```bash
julia --project=. bench/netcdf_storage.jl output.nc sif757 121 20
```

This compares filters on 20 slices starting at time index 121, verifies exact
round trips, and reports file size and write time. It leaves the source untouched.

Library callers can pass `output_options=NetCDFOptions(...)` to
`create_output_dataset`. `grid_l2` and `grid_center` read `[output]` from their
`DataSourceConfig` automatically.

### Software and satellite provenance

Every NetCDF output records `software_version`, `git_tag` (nearest reachable tag),
`git_commit`, `git_dirty` (tracked changes), and `julia_version`, together with the
command and quality filters. A checkout without tags records `git_tag="unknown"`;
a source archive without Git records unknown Git fields and retains the package
version. Fetch tags when cloning for production (CI uses full history).

Satellite versions are read from the inputs automatically, including OCO SIF's
`product_version` and `Metadata/BuildId`, and OCO XCO₂'s root `BuildId`.
`satellite_product_version` lists distinct versions, choosing the first available
version selector for each input file. `source_versions` retains **all** discovered
version fields as a JSON mapping from selector to distinct values, including
collection labels. Runs spanning multiple releases retain all encountered values.
These fields describe opened input files, including files rejected by quality
filters. Missing optional metadata is skipped; absent versions are `"unknown"`.

Select additional metadata without copying source processing history, spatial
coverage, or storage attributes into places where they would describe the
gridded product incorrectly:

```toml
[metadata]
# Optional override of automatic version detection; order sets precedence.
# version_sources = ["@product_version", "@BuildId", "Metadata/BuildId"]
attributes = ["@institution", "@identifier_product_doi", "Metadata/CollectionLabel"]
variable_attributes = ["units", "long_name", "description"]
```

Selectors use `@name` for global attributes, `Group/@name` for group attributes,
and `Group/name` for small metadata variables (at most 1024 elements). Additional
metadata is stored in the NetCDF global `source_metadata` JSON mapping; distinct
values are retained across inputs. `variable_attributes` selects attributes
copied to gridded science variables from the first input; its default is
`units`, `long_name`, `description`, `unit`, and `longname`.
Source packing, missing-value, and valid-range attributes are excluded from
gridded science variables. Metadata extraction currently uses netCDF inputs;
center-mode HDF4 inputs retain software provenance but skip source metadata.

Additive Zarr stores retain cumulative source versions and software provenance
in each science array's `processing_provenance` attribute, preserving independent
SIF and XCO₂ provenance when the same store receives both products.

### Accuracy tests

Run `julia --project=. -e 'using Pkg; Pkg.test()'`. CI tests Julia 1.10 and the
latest stable Julia. Synthetic NetCDF fixtures check analytically known overlap
fractions, weight conservation, multi-variable weighted means, population
standard deviations, packed inputs, missing data, quality rejection, center
binning, and rolling-window reuse. Expected values are derived independently
from rectangle areas and elementary statistics; both sequential and KA CPU
paths are checked. Storage and provenance tests reopen the files to verify the
on-disk results.

### Filter expressions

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


| Expression | Meaning | Example |
|:-----------|:--------|:--------|
| `"< value"` | Less than | `"< 80"` |
| `"<= value"` | Less than or equal to | `"<= 80"` |
| `"> value"` | Greater than | `"> 0.5"` |
| `">= value"` | Greater than or equal to | `">= 0.5"` |
| `"== value"` | Equality | `"== 0"` |
| `"lo < x <= hi"` | Range with independent bounds | `"1600 <= x < 2200"` |

All filters are combined with AND logic.

### Available example configs

| File | Instrument | Variables |
|:-----|:-----------|:----------|
| `examples/tropomi_sif.toml` | TROPOMI | SIF 743nm, cloud fraction |
| `examples/tropomi_no2.toml` | TROPOMI | Tropospheric NO₂ column |
| `examples/tropomi_ch4.toml` | TROPOMI | CH₄ mixing ratio |
| `examples/tropomi_co.toml` | TROPOMI | CO total column |
| `examples/oco2_sif.toml` | OCO-2 | SIF 757nm, SIF 771nm |
| `examples/oco2_xco2.toml` | OCO-2 | XCO₂, AOD, albedo |
| `examples/gosat_sif_circular.toml` | GOSAT | SIF with circular footprint gridding |
| `examples/gosat_sif_center_radius.toml` | GOSAT | SIF with center coordinates plus scalar circular radius |
| `examples/modis_reflectance.toml` | MODIS | Surface reflectance bands |

Runnable GOSAT API examples are `examples/gosat_sif_circular.jl` and
`examples/gosat_sif_center_radius.jl`. Set `SATGRID_BACKEND=cpu`, `cuda`, or
`metal` to use a KA backend.

## Backends

The package supports sequential gridding plus KernelAbstractions backends:

| Backend | CLI flag | Julia API | Description |
|:--------|:---------|:----------|:------------|
| Sequential | `--backend sequential` | default (`backend=nothing`) | Welford's online algorithm. Single-threaded. Supports `--compSTD`. |
| KA CPU | `--backend cpu` | `backend=CPU()` | KernelAbstractions CPU kernels. Parallel corner sorting + sub-pixel computation. Sum-based accumulation. |
| KA CUDA | `--backend cuda` | `backend=resolve_backend("cuda")` or `CUDABackend()` | NVIDIA GPU pipeline. Requires CUDA.jl. |
| KA Metal | `--backend metal` | `backend=resolve_backend("metal")` or `MetalBackend()` | Apple GPU pipeline. Requires Metal.jl on macOS/Apple Silicon. |

Rectangular and spherical KA gridding use reference-shifted sums. The replay pass
refines the mean for Float32 accumulators and computes the standard deviation
when requested with `compute_std=true` (`--compSTD`). KA CPU and CUDA default
to Float64 accumulators, and Metal uses Float32. Select the precision
with `accumulator_precision` or `--accumulator-precision`. All rolling
standard deviations merge centered daily moments in Float64.

### GPU example

```julia
using SatelliteGridding, Dates

config = load_config("examples/tropomi_sif.toml")
grid_spec = GridSpec(dlat=0.5f0, dlon=0.5f0)
time_spec = TimeSpec(DateTime("2019-07-01"), DateTime("2019-07-31"), Dates.Day(16))

grid_l2(config, grid_spec, time_spec;
        backend=resolve_backend("cuda"), outfile="output.nc")
```

## How oversampling works

On rectangular grids, oversampling uses the four corner latitude/longitude pairs
of each quadrilateral footprint.

1. Corners are sorted into counter-clockwise (CCW) order
2. Two opposite edges are subdivided into `n_fp` equally spaced points
3. Corresponding points are connected and each line is subdivided into `n_fp` points
4. Samples are mapped to cells via `floor()`. Each retained sample contributes
   `1/n_fp²`, summing to 1 when all samples are inside the grid. Expanded
   footprints count hits before adding one weight of `hits/n_fp²` per cell.

When all four corners fall in the same rectangular cell, it receives the full
weight immediately. Automatic sampling chooses a base factor per file from
three times the median footprint extent in grid cells, rounded up and clamped
to `2:20`. Use `n_oversample=10` or `--nOversample 10` to set the base factor
explicitly.

For a multi-cell footprint, let `e` be the larger continuous latitude or longitude
extent in cell units, and `span` the larger floored corner-index span.
The required factor is `req = max(span + 1, ceil(3e))`. Use `n_fp = n`
when the base factor `n` meets the requirement. Otherwise use `n_fp = req`
up to 256 per side, and count and skip footprints that need a larger expansion.

Compared with the previous fixed-factor rule, single-cell footprints and
multi-cell footprints with `req <= n` contribute bit-identical updates.
Cells touched exclusively by those footprints retain bit-identical results
at the same accumulation order. Footprints with `req > n` can change weights or
coverage, including footprints the old longitude-span check dropped. On fine
grids with an automatic base factor, expansion can affect roughly the larger
half of the extent distribution, including larger TROPOMI footprints at
0.05°. At 1° the TROPOMI changes are confined to polar regions.
With `n_oversample=1`, single-cell footprints still get unit weight and
boundary-straddling footprints now use at least two samples per side.
NetCDF records `rectangular_oversample_skipped` for every rectangular quad run,
including zero. Zarr records nonzero counts by input window in each science
variable's `processing_provenance.rectangular_oversample_skip_runs`. Reruns
replace an earlier count for the same window, including with zero. With independent masks
this geometry count includes skipped footprints whose value for that variable
is missing if another variable is finite. Verbose runs warn when skips occur.

Rectangular input screening requires all corners to lie strictly inside the grid
domain, whose longitude bounds may be ±180°, and the longitude span to be below
50°.

Rectangular subdivision interpolates linearly in latitude and longitude.
In the near-pole approximation, physical length per degree of longitude along an edge grows as
`sec²(λ)`, where `λ` is measured from the edge centre. Uniform longitude
sampling underweights the outer longitude cells relative to the footprint
centre. The edge-to-centre length excess `sec²(Δλ/2) − 1` is about 2% at a
16° span and 17% at 45°. The equatorward sag of the interpolated edge relative
to a geodesic shifts weight toward the equatorward latitude row. Use HEALPix or
cubed-sphere grids for polar analyses.

On cubed-sphere and HEALPix grids, all quadrilateral footprints are subdivided
on unit vectors. The adaptive rule uses four samples per mean cell spacing
along the longest corner-to-corner span, with `n` clamped to `4:24`. See the
[cubed-sphere](docs/src/cubed_sphere.md) and [HEALPix](docs/src/healpix.md) pages.
Use `n_oversample=10` or `--nOversample 10` to set a fixed count on these grids.

For circular products such as GOSAT, use `CircularFootprintGridding` or
`--footprint circle`. The footprint can be represented by four bounding
coordinates or by center `lat`/`lon` plus either a per-sounding `basic.radius`
variable or a scalar `[circle] radius`. Radius units can be `degrees`, `km`, or
`m`. This path supports the sequential backend plus KA CPU, CUDA, Metal, and
other compatible KernelAbstractions backends.

## Running tests

```julia
using Pkg
Pkg.test("SatelliteGridding")
```

Tests use synthetic data only — no real satellite files needed. Currently 320 tests covering oversampling, filtering, corner sorting, footprint geometry, KA kernels, and I/O.

## Documentation

Full documentation is available at **[cfranken.github.io/SatelliteGridding](https://cfranken.github.io/SatelliteGridding/dev/)**.

Docs are built automatically via GitHub Actions on every push to `main`. To build locally:

```bash
julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
julia --project=docs docs/make.jl
```

The generated HTML will be in `docs/build/`.

## Legacy scripts

The original standalone scripts are preserved in `legacy/` for reference. The canonical script was `gridL2_Dates.jl`. Legacy JSON configuration files are in `legacy/jsonFiles/`.
