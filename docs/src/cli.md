# CLI Reference

`SatelliteGridding.jl` includes a command-line interface via `bin/grid.jl`.

## Usage

```bash
julia --project=. bin/grid.jl <command> [options]
```

## Commands

### `l2` — Grid Level-2 Data

Grid satellite Level-2 data with footprint oversampling.

```bash
julia --project=. bin/grid.jl l2 [options]
```

#### Options

| Flag | Type | Default | Description |
|:-----|:-----|:--------|:------------|
| `--config`, `-c` | String | *required* | TOML/JSON configuration file |
| `--file-list` | String | Config glob | JSON file with ordered input paths by UTC day |
| `--outFile`, `-o` | String | `gridded_output.nc` | Output NetCDF filename |
| `--latMin` | Float32 | -90 | Lower latitude bound |
| `--latMax` | Float32 | 90 | Upper latitude bound |
| `--lonMin` | Float32 | -180 | Lower longitude bound |
| `--lonMax` | Float32 | 180 | Upper longitude bound |
| `--dLat` | Float32 | 1.0 | Latitude resolution (degrees, regular grid) |
| `--dLon` | Float32 | 1.0 | Longitude resolution (degrees, regular grid) |
| `--gridType` | String | `rect` | Output grid: `rect` (lat/lon), `cs` (cubed sphere), or `healpix` (NESTED HEALPix) |
| `--Nc` | Int | 0 | Cubed-sphere cells per panel edge (e.g. 360 for C360); required with `--gridType cs` |
| `--nside` | Int | 0 | HEALPix resolution, a positive power of two required with `--gridType healpix` |
| `--csConvention` | String | `gmao` | Cubed-sphere convention: `gmao` (GEOS/GCHP) or `equiangular` |
| `--startDate` | String | `2018-03-07` | Start date (YYYY-MM-DD) |
| `--stopDate` | String | `2018-10-31` | Stop date (YYYY-MM-DD) |
| `--dDays` | Int | 8 | Time step in days (or months with `--monthly`) |
| `--monthly` | Flag | false | Use months instead of days for time step |
| `--oversample_temporal` | Float32 | 1.0 | Temporal oversampling factor |
| `--sample_step` | Int | 0 | Rolling mean: snapshot spacing in days (>0 enables rolling mode) |
| `--window_days` | Int | 0 | Rolling mean: averaging half-width N in days (window = center ± N) |
| `--nOversample` | Int | Automatic | Use `0` or omit for automatic sampling. Use 1 to 1024 to set the factor. Multi-cell rectangular quadrilaterals use it as a minimum. |
| `--variable-masks` | String | config or `shared` | Use `independent` for per-variable science masks and fractional weights |
| `--footprint` | String | `quad` | Footprint geometry: `quad` or `circle` |
| `--compSTD` | Flag | false | Compute standard deviation |
| `--backend` | String | `sequential` | Compute backend: `sequential`, `cpu`, `cuda`, or `metal` |
| `--geometry-precision` | String | Backend default | Spherical KA geometry precision, `float32` or `float64` |
| `--accumulator-precision` | String | `float32` for tiled sequential and Metal, `float64` for sequential rolling, CUDA, and KA CPU | Precision for weights, sums, and deviations. On sequential runs it also sets the grid precision when supplied. Sequential rolling accumulates daily moments in Float64 and rejects an explicit `float32` request. Metal requires `float32`. |
| `--keepGoing` | Flag | false | Continue after per-file processing errors |
| `--zarrOut` | String | disabled | Additive Zarr v2 store for rectangular or cubed-sphere grids |
| `--zarrMeta` | String | disabled | Dashboard metadata directory for shared-mask rectangular Zarr stores |
| `--noProgress` | Flag | false | Don't draw progress bars. By default they're drawn only when stderr is a terminal |
| `--quiet` | Flag | false | Suppress progress bars and run status messages |

For rectangular quad footprints, the required factor is
`max(span + 1, ceil(3e))`, where `span` is the larger floored corner-index
span and `e` the larger continuous extent in cell units. When the requirement
exceeds the base, the run expands up to 256 per side or records a skip.
Single-cell footprints take the unit-weight fast path. With `--nOversample 1`,
boundary-straddling footprints still use at least two samples per side.
Coverage or weights can change for large latitude spans and anywhere the
required factor exceeds the base. NetCDF reports all rectangular quad skip
counts including zero, and Zarr keeps each run's count in per-variable
provenance. See [Algorithm](@ref) for weight normalization, independent-mask
counts, and polar geometry.

#### Examples

Preserve finite SIF from either wavelength when the other wavelength is missing.

```bash
julia --project=. bin/grid.jl l2 --config product.toml --variable-masks independent \
    --compSTD -o daily.nc
```

The flag overrides `[options] variable_masks`. Center, MODIS, and vegetation
gridding require shared masks. See [variable masks](config.md#variable-masks)
for output field names and statistics.

Grid the exact files selected for each UTC day. Save the mapping in `inputs.json`.

```json
{"2021-06-20": ["/data/granule_b.nc", "/data/granule_a.nc"]}
```

```bash
julia --project=. bin/grid.jl l2 --config product.toml --file-list inputs.json \
    --startDate 2021-06-20 --stopDate 2021-06-20 --dDays 1 -o daily.nc
```

When `--file-list` is supplied, `filePattern` and `folder` can be omitted.
Each file goes to its listed day, in the listed order. Unlisted days supply no
observations. Missing or empty listed files fail the run
even with `--keepGoing`. Relative paths resolve against the working directory.
A file may appear only once in the whole mapping, because multi-day and rolling
windows would otherwise count it twice; a granule that spans UTC midnight is
listed under one day and all its soundings go to that day.

Input files are resolved once, for all windows, before any output is written.
With a glob pattern, granules that arrive while a long run is in progress are
therefore not picked up; rerun the affected windows.

Global TROPOMI SIF at 0.5° / 8-day composites:
```bash
julia --project=. bin/grid.jl l2 \
    --config examples/tropomi_sif.toml \
    --dLat 0.5 --dLon 0.5 \
    --startDate 2019-01-01 --stopDate 2019-12-31 \
    --dDays 8 \
    -o tropomi_sif_2019_8day_05deg.nc
```

Regional OCO-2 XCO₂ with KA CPU backend:
```bash
julia --project=. bin/grid.jl l2 \
    --config examples/oco2_xco2.toml \
    --latMin -60 --latMax 80 \
    --dLat 2.0 --dLon 2.0 \
    --startDate 2019-01-01 --stopDate 2019-12-31 \
    --dDays 30 \
    --backend cpu \
    -o oco2_xco2_2019.nc
```

Monthly composites with standard deviation:
```bash
julia --project=. bin/grid.jl l2 \
    --config examples/tropomi_no2.toml \
    --dLat 0.25 --dLon 0.25 \
    --startDate 2019-01-01 --stopDate 2019-12-31 \
    --monthly --dDays 1 \
    --compSTD \
    -o tropomi_no2_2019_monthly.nc
```

GOSAT SIF with circular footprints:
```bash
julia --project=. bin/grid.jl l2 \
    --config examples/gosat_sif_center_radius.toml \
    --footprint circle --nOversample 80 \
    --backend cpu \
    --dLat 1.0 --dLon 1.0 \
    --startDate 2010-01-01 --stopDate 2010-12-31 \
    -o gosat_sif_2010_radius.nc
```

`--footprint circle` works with `--backend sequential`, `cpu`, `cuda`, and
`metal`. CUDA and Metal require the corresponding optional Julia GPU package and
hardware support.

Daily-sampled rolling mean over a centered ±7-day window (smooth time series):
```bash
julia --project=. bin/grid.jl l2 \
    --config examples/tropomi_sif.toml \
    --dLat 0.5 --dLon 0.5 \
    --startDate 2019-01-01 --stopDate 2019-12-31 \
    --sample_step 1 --window_days 7 \
    -o tropomi_sif_2019_rolling15d.nc
```

With `--sample_step > 0` the run switches to rolling mode: it emits one snapshot
every `--sample_step` days, each averaging the centered window
`[center − window_days, center + window_days]` (here a 15-day window stepped
daily). Consecutive windows overlap, so the time series is smooth; `--dDays` and
`--oversample_temporal` are ignored. Each calendar day is gridded only once and
reused across overlapping windows (in-memory day cache), so finer sampling does
not re-grid the same data. The `time` coordinate holds the window center, and
every output also carries `window_start`/`window_end` recording the exact
averaging interval (these clip naturally at the data edges). All four backends
support rolling means and `--compSTD` on all three grids. Rolling
standard deviations merge centered daily moments in Float64.

TROPOMI SIF onto a GEOS/GCHP C360 cubed sphere with CUDA:

```bash
julia --project=. bin/grid.jl l2 \
    --config examples/tropomi_sif.toml \
    --gridType cs --Nc 360 --backend cuda \
    --startDate 2020-07-01 --stopDate 2020-07-16 --dDays 16 \
    -o tropomi_sif_c360.nc
```

See [Cubed-Sphere Grids](cubed_sphere.md) for the convention, output layout, and
the `bin/run_tropomi_c360.sh` fan-out runner.

Use `--gridType healpix --nside 64` for a NESTED HEALPix grid with
49,152 cells. See [HEALPix Grids](healpix.md) for an example and the NetCDF
layout.

### `center` — Grid Center-Coordinate Data

Grid data using center coordinates only (no footprint bounds). Suitable for
MODIS-style data where each pixel maps to exactly one grid cell.

```bash
julia --project=. bin/grid.jl center [options]
```

#### Options

| Flag | Type | Default | Description |
|:-----|:-----|:--------|:------------|
| `--config`, `-c` | String | *required* | TOML/JSON configuration file |
| `--file-list` | String | Config glob | JSON file with ordered input paths by UTC day |
| `--outFile`, `-o` | String | `gridded_output.nc` | Output NetCDF filename |
| `--latMin` | Float32 | -90 | Lower latitude bound |
| `--latMax` | Float32 | 90 | Upper latitude bound |
| `--lonMin` | Float32 | -180 | Lower longitude bound |
| `--lonMax` | Float32 | 180 | Upper longitude bound |
| `--dLat` | Float32 | 0.5 | Latitude resolution (degrees) |
| `--dLon` | Float32 | 0.5 | Longitude resolution (degrees) |
| `--startDate` | String | `2018-01-01` | Start date (YYYY-MM-DD) |
| `--stopDate` | String | `2018-12-31` | Stop date (YYYY-MM-DD) |
| `--dDays` | Int | 1 | Time step in days (or months with `--monthly`) |
| `--monthly` | Flag | false | Use months instead of days for time step |
| `--geoProvider` | String | `auto` | Center geolocation provider: `auto`, `variables`, `lut`, or `modis` |
| `--geoTable` | String | *(none)* | Path to legacy monolithic geolocation lookup table (NetCDF) |
| `--geoCache` | String | user cache | Directory for generated per-tile MODIS sinusoidal geolocation |
| `--vegIndices` | Flag | false | Compute vegetation indices (EVI, NDVI, NIRv, NDWI) |
| `--keepGoing` | Flag | false | Continue after per-file processing errors |
| `--noProgress` | Flag | false | Don't draw progress bars. By default they're drawn only when stderr is a terminal |
| `--quiet` | Flag | false | Suppress progress bars and run status messages |

#### Example

```bash
julia --project=. bin/grid.jl center \
    --config examples/modis_reflectance.toml \
    --dLat 0.05 --dLon 0.05 \
    --startDate 2019-01-01 --stopDate 2019-12-31 \
    --geoProvider modis \
    --vegIndices \
    -o modis_2019.nc
```

MODIS geolocation tiles are generated on demand into the user cache. They can
also be generated ahead of time:

```bash
julia --project=. bin/generate_modis_geolocation.jl \
    --tiles h08v04,h09v04 \
    --cacheDir ~/.cache/SatelliteGridding/modis/sinusoidal_2400px_v1
```

### `coarsen` — Combine NESTED HEALPix Cells

```bash
julia --project=. bin/grid.jl coarsen --input fine.nc --output coarse.nc --levels 2
```

| Flag | Type | Description |
|:-----|:-----|:------------|
| `--input` | String | Required input NESTED HEALPix NetCDF |
| `--output` | String | Required output NetCDF path |
| `--levels` | Int | Number of levels to coarsen. Defaults to one when the target is omitted. |
| `--nside` | Int | Target power-of-two resolution, smaller than the input `nside` |
| `--legacy-std` | String | `error` (default), `by_name`, or `none` |

Supply either `--levels` or `--nside`. Coarsening processes every time
slice and writes unrounded Float64 moments. To prepare a fine archive on
the sequential backend, pass `--accumulator-precision float64` along with
the output settings in the [exact-archive recipe](healpix.md#exact-archive-recipe).
For L2 NetCDF, request the optional overlap fields with
[`output.statistics`](config.md#netcdf-storage-and-provenance).

Tagged archives use their explicit standard deviation and weight links. An untagged
`<name>` and `<name>_std` pair raises an error by default before any output
is created. Pass `--legacy-std by_name` for a legacy archive with complete,
disjoint population standard deviation pairs, or `--legacy-std none` to
treat all science fields as independent means. Untagged archives without
pairs coarsen as means.

## Backends

| Backend | Flag | Description |
|:--------|:-----|:------------|
| Sequential | `--backend sequential` | Default. Uses Welford's online algorithm for mean/std. Single-threaded. Supports `--compSTD`. |
| KA CPU | `--backend cpu` | KernelAbstractions CPU backend. Parallel sort + subpixel computation. Sum-based accumulation. |
| KA CUDA | `--backend cuda` | KernelAbstractions CUDA backend. Requires CUDA.jl. All computation on GPU with atomic scatter. |
| KA Metal | `--backend metal` | KernelAbstractions Metal backend. Requires Metal.jl on macOS/Apple GPU. |

The KernelAbstractions backends use shifted sums and a replay pass for
`--compSTD` on rectangular, cubed-sphere, and HEALPix grids.
