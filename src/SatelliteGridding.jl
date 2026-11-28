"""
    SatelliteGridding

A Julia package for gridding satellite Level-2 data onto regular rectangular grids
with footprint-aware oversampling.

Satellite instruments have irregularly shaped footprints (quadrilaterals defined by
4 corner coordinates) that can overlap multiple output grid cells. Rather than computing
exact geometric intersections, this package subdivides each footprint into n×n sub-pixels
and uses "point-in-box" binning. The mean per grid cell is computed incrementally using
Welford's online algorithm for numerical stability.

# Main functions
- [`grid_l2`](@ref): Grid Level-2 data with footprint oversampling
- [`grid_center`](@ref): Grid data using center coordinates only (e.g., MODIS)
- [`load_config`](@ref): Load a TOML/JSON data source configuration

# Example
```julia
using SatelliteGridding, Dates

config = load_config("tropomi_sif.toml")
grid_spec = GridSpec(lat_min=-90f0, lat_max=90f0, lon_min=-180f0, lon_max=180f0,
                     dlat=1f0, dlon=1f0)
time_spec = TimeSpec(DateTime("2019-01-01"), DateTime("2019-12-31"),
                     Day(8); oversample_temporal=1.0f0)
grid_l2(config, grid_spec, time_spec; outfile="output.nc")
```
"""
module SatelliteGridding

using Dates
using Printf
using Statistics
using TOML
using JSON
using OrderedCollections
using Glob
using NCDatasets
using ArgParse
import ProgressMeter
using KernelAbstractions
using Atomix: @atomic
using Libdl

# Progress bars are drawn on stderr only when `progress` is true: by default, only when stderr
# is a terminal (the `progress` keyword of `grid_l2` and `grid_center`). Redirected to a file or
# a pipe, every redraw would become new lines.
_default_progress() = stderr isa Base.TTY
_progress_bar(n, desc, progress::Bool) = ProgressMeter.Progress(n; desc=desc, enabled=progress)

include("types.jl")
include("grid_spec.jl")
include("cubed_sphere.jl")
include("healpix.jl")
include("backends.jl")
include("config.jl")
include("filepatterns.jl")
include("system_netcdf.jl")
include("output_options.jl")
include("provenance.jl")
include("ncio.jl")
include("zarrio.jl")
include("geolocation.jl")
include("filters.jl")
include("oversampling.jl")
include("geometry.jl")
include("overlap_statistics.jl")
include("averaging.jl")
include("ka_moments.jl")
include("spherical_ka.jl")
include("vegetation.jl")
include("l2_input.jl")
include("l2_processing.jl")
include("output_writer.jl")
include("coarsen_healpix.jl")
include("rolling.jl")
include("gridder.jl")
include("center.jl")
include("methods.jl")
include("cli.jl")

export AbstractGridSpec, AbstractSphericalGridSpec, RectangularGridSpec, GridSpec,
       DataSourceConfig, TimeSpec, FilterRule
export CubedSphereGridSpec, CubedSphereDefinition,
       GMAOCubedSphereDefinition, EquiangularCubedSphereDefinition,
       GnomonicPanelConvention, GEOSNativePanelConvention,
       EquiangularGnomonic, GMAOEqualDistanceGnomonic,
       AngularMidpointCenter, FourCornerNormalizedCenter,
       lonlat_to_panel_xy, grid_shape, accumulator_shape
export HEALPixGridSpec, ang2pix_nest, vec2pix_nest, pix2ang_nest, healpix_corners, nside2npix,
       healpix_parent, coarsen_healpix
export AbstractGriddingMethod, SubpixelGridding, CircularFootprintGridding,
       CenterPointGridding, ExactIntersectionGridding
export supported_backend_names, backend_help_lines, resolve_backend,
       cuda_backend, metal_backend
export SharedMasks, IndependentMasks
export load_config, find_files, NetCDFOptions
export AbstractInputSource, PatternInputSource, FileListInputSource, input_files, load_file_list
export read_nc_variable, read_nc_attribute, read_variable_from_file, read_array_from_file,
       read_arrays_from_file, create_output_dataset
export read_system_netcdf_variable, read_system_netcdf_variables
export init_zarr_store, write_zarr_day!, consolidate_zarr!, write_zarr_meta_json,
       to_zarr_slice, zarr_time_index
export AbstractCenterGeolocation, BasicVariableGeolocation,
       ModisMonolithicLUTGeolocation, ModisSinusoidalGeolocation,
       sort_files_for_provider, provider_tile_intersects_grid,
       modis_tile_geographic_bbox
export default_cache_dir, default_modis_cache_dir, parse_modis_tile,
       modis_sinusoidal_latlon, generate_modis_tile_geolocation,
       modis_tile_cache_path, write_modis_tile_geolocation,
       read_modis_tile_geolocation, load_or_generate_modis_tile_geolocation
export apply_filters
export compute_subpixels!, floor_indices!, compute_n_oversample
export polygon_area, exact_footprint_weights, circle_footprint_weights,
       footprint_weights
export sort_corners_ccw, sort_corners_ccw!, sort_corners_ccw_ka!
export compute_footprint_indices_ka!, compute_circular_footprint_indices_ka!,
       scatter_accumulate!, scatter_accumulate_ka!,
       scatter_accumulate_circular!, scatter_accumulate_circular_ka!
export accumulate_footprint!, accumulate_footprint_cs!, accumulate_circular_footprint!,
       accumulate_batch!, accumulate_circular_batch!, accumulate_center!
export finalize_mean!
export grid, grid_l2, grid_center
export compute_evi, compute_ndvi, compute_nirv, compute_ndwi
export parse_l2_args, parse_center_args, args_to_grid_spec, args_to_time_spec

end # module
