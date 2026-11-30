# # Tutorial: Gridding TROPOMI SIF Data
#
# This tutorial walks through gridding TROPOMI Solar-Induced Fluorescence (SIF)
# data onto a regular lat/lon grid using `SatelliteGridding.jl`.
#
# ## Setup
#
# First, load the package and define the time range:

using SatelliteGridding
using Dates

# ## Step 1: Load the Configuration
#
# Configuration files (TOML format) tell the package where to find data files,
# which NetCDF variables to read, and what quality filters to apply.
#
# Here's what a typical TROPOMI SIF config looks like:
#
# ```toml
# filePattern = "S5P_PAL__L2B_SIF____YYYYMMDD*.nc"
# folder = "/path/to/tropomi/sif/"
#
# [basic]
# lat = "PRODUCT/latitude"
# lon = "PRODUCT/longitude"
# lat_bnd = "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/latitude_bounds"
# lon_bnd = "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/longitude_bounds"
#
# [grid]
# sif_743 = "PRODUCT/SIF_743"
#
# [filter]
# "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/solar_zenith_angle" = "< 80"
# ```

config = load_config(joinpath(pkgdir(SatelliteGridding), "examples", "tropomi_sif.toml"))

# The `config` object contains:
# - `basic`: Coordinate variable paths (lat, lon, and corner bounds)
# - `grid_vars`: Variables to be gridded (e.g., SIF at 743 nm and its daylength-corrected version)
# - `filters`: Quality filter rules (here: solar zenith angle < 80°)
# - `file_pattern`: Glob pattern with date placeholders
# - `folder`: Root data directory

# ## Step 2: Define the Output Grid
#
# A `GridSpec` defines the spatial extent and resolution of the output grid.
# All values are in degrees. The package uses Float32 for memory efficiency.

grid_spec = GridSpec(
    lat_min = -60f0,    # Southern bound
    lat_max =  80f0,    # Northern bound
    lon_min = -180f0,   # Western bound
    lon_max =  180f0,   # Eastern bound
    dlat = 0.5f0,       # Latitude resolution (degrees)
    dlon = 0.5f0        # Longitude resolution (degrees)
)

# This creates a 720×280 grid. The `grid_spec.lat` and `grid_spec.lon` vectors
# contain cell center coordinates.
println("Grid dimensions: $(length(grid_spec.lon)) × $(length(grid_spec.lat))")

# ## Step 3: Define the Time Specification
#
# A `TimeSpec` controls temporal binning. You can use `Dates.Day` or `Dates.Month`
# for the time step.

time_spec = TimeSpec(
    DateTime("2019-07-01"),     # Start date
    DateTime("2019-07-31"),     # Stop date
    Dates.Day(16)               # 16-day composites
)

# For monthly composites:
# ```julia
# time_spec = TimeSpec(DateTime("2019-01-01"), DateTime("2019-12-31"),
#                      Dates.Month(1))
# ```

# ## Step 4: Run the Gridding
#
# The `grid_l2` function processes all matching files, applies filters,
# subdivides footprints, and writes the output NetCDF file.

## grid_l2(config, grid_spec, time_spec;
##         outfile = "tropomi_sif_july2019.nc",
##         n_oversample = 10)    # Baseline of 10×10 sub-pixels for multi-cell quads

# ### Key Options
#
# - `n_oversample`: Base sub-pixel subdivision factor for rectangular quads. Higher = more accurate spatial
#   distribution but slower. Default: auto-computed from footprint/grid ratio.
# - `compute_std`: Set to `true` to also compute per-cell standard deviation.
# - `backend`: Compute backend — `nothing` (sequential Welford), `CPU()` (KA parallel),
#   `CUDABackend()` (NVIDIA GPU), `MetalBackend()` (Apple GPU), or another compatible
#   KernelAbstractions backend.
#
# ### Using the KA Backend
#
# For large datasets, the KernelAbstractions backend parallelizes the computation:
#
# ```julia
# using KernelAbstractions
# grid_l2(config, grid_spec, time_spec;
#         outfile = "output.nc",
#         backend = CPU())
# ```
#
# The KA backend uses sum-based accumulation (instead of Welford's incremental mean),
# which is fully parallelizable. The mean is computed at the end: `mean = sum / weight`.

# ### Circular Footprints (GOSAT)
#
# Some products, such as GOSAT SIF, describe a circular footprint with four
# bounding coordinates or with center coordinates plus a radius. Use
# `CircularFootprintGridding` for those products:
#
# ```julia
# gosat_config = load_config("examples/gosat_sif_center_radius.toml")
# grid(gosat_config, grid_spec, time_spec,
#      CircularFootprintGridding(n_oversample=80);
#      backend=resolve_backend("cpu"),
#      outfile="gosat_sif.nc")
# ```
#
# For center-plus-radius configs, set `[basic] lat`, `[basic] lon`, and either
# `[basic] radius` or scalar `[circle] radius`.

# ## Step 5: Inspect the Output
#
# The output NetCDF file contains:
# - `lat`, `lon`: Grid cell center coordinates
# - `time`: Time step dates
# - `n`: Number of observations per cell
# - One variable per entry in `[grid]` (e.g., `sif_743`, `sif_743_corr`)
# - Optional `_std` suffix variables if `compute_std=true`
#
# ```julia
# using NCDatasets
# ds = Dataset("tropomi_sif_july2019.nc")
# sif = ds["sif_743"][:, :, 1]   # First time step
# weights = ds["n"][:, :, 1]
# close(ds)
# ```

# ## Center-Coordinate Gridding (MODIS)
#
# For instruments without footprint bounds (e.g., MODIS), use `grid_center`:
#
# ```julia
# config = load_config("examples/modis_reflectance.toml")
# grid_spec = GridSpec(dlat=0.05f0, dlon=0.05f0)
# time_spec = TimeSpec(DateTime("2019-01-01"), DateTime("2019-12-31"),
#                      Dates.Day(1))
# grid_center(config, grid_spec, time_spec;
#             geo_provider=:modis,
#             veg_indices=true,
#             outfile="modis_2019.nc")
# ```

# ## Cubed-Sphere (GEOS/GCHP) Output Grid
#
# To compare TROPOMI directly against GEOS-Chem (GCHP) output on its native grid,
# swap the rectangular `GridSpec` for a [`CubedSphereGridSpec`](@ref) — everything
# else (the config, the `grid` call) is identical. The default geometry is the
# GEOS/GCHP convention (equal-distance gnomonic, GEOS-native panels, -10° shift),
# so `Nc = 360` gives a GCHP-style C360 grid. Here we build a small C24 grid:

cs_spec = CubedSphereGridSpec(; Nc = 24)   # GMAOCubedSphereDefinition() by default

# The cube has `Nc` cells per panel edge across 6 panels. Internally it is folded
# into a 2D `(Nc, 6·Nc)` accumulator and un-folded to `(Xdim, Ydim, nf)` on write:
println("C$(cs_spec.Nc): grid_shape = $(grid_shape(cs_spec)), centers = $(size(cs_spec.centers_lon))")

# Grid exactly as before — only the grid spec changed (sequential CPU path):
#
# ```julia
# grid(config, cs_spec, time_spec, SubpixelGridding();
#      outfile = "tropomi_sif_c24.nc")
# ```
#
# Or from the CLI:
#
# ```bash
# julia --project=. bin/grid.jl l2 --config examples/tropomi_sif.toml \
#     --gridType cs --Nc 360 --startDate 2020-07-01 --stopDate 2020-07-16 \
#     --dDays 16 -o tropomi_sif_c360.nc
# ```
#
# The output matches native GCHP NetCDF (dims `nf`/`Ydim`/`Xdim`, 2D `lons`/`lats`
# and `corner_lons`/`corner_lats`, `coordinates = "lons lats"`), so it opens
# directly in Panoply and xarray. Plot one panel on its 2D coordinates:
#
# ```python
# import xarray as xr
# ds = xr.open_dataset("tropomi_sif_c360.nc")
# ds["sif_743"].isel(time=0, nf=2).plot(x="lons", y="lats")
# ```
#
# See the [Cubed-Sphere Grids](../cubed_sphere.md) page for the full convention,
# output layout, and the `bin/run_tropomi_c360.sh` fan-out runner.
