module SatelliteGriddingZarrExt

using SatelliteGridding
using Zarr
using Dates

# Pure helpers + constants that live in the parent (SatelliteGridding/src/zarrio.jl).
# `to_zarr_slice`, `zarr_time_index`, `RectangularGridSpec` are exported; the rest
# are internal and qualified via import.
import SatelliteGridding: RectangularGridSpec, CubedSphereGridSpec, to_zarr_slice, zarr_time_index,
                          ZARR_EPOCH, ZARR_HORIZON,
                          _output_names, _mask_policy_name, _zarr_array_exists, _output_spatial_shape, payload_dims,
                          _cube_cell_areas, _CELL_AREA_ATTRIBUTES, _EARTH_RADIUS, _payload_attributes,
                          _coordinate_names, _validate_weight_names, _weight_links, _weight_name,
                          _overlap_name, _overlap_type, _overlap_attributes, _weight_attributes,
                          _STATISTIC_ROLE, _STATISTIC_MEAN, _STATISTIC_STD, _STATISTIC_WEIGHT, _STD_SUFFIX,
                          _NETCDF_WEIGHT_FILL, _DEFAULT_MEAN_DIGITS, _DEFAULT_STD_DIGITS, _L2_MIN_WEIGHT,
                          _weight_slice, _masked_output_slice, _check_overlap_slice, _validate_zarr_output

const _ZarrGrid = Union{RectangularGridSpec,CubedSphereGridSpec}
const _ZARR_EMPTY_WEIGHT = 1f-10 # fractional overlap below which a cell is empty
const _ZARR_COUNT_MAX = Float32(typemax(Int16)) # largest stored rounded weight

# When Zarr is loaded, the parent's `init_zarr_store`/`write_zarr_day!` delegators
# call these implementations via `Base.get_extension(...).init_zarr_store(...)`.
# (Mirrors how SatelliteGriddingCUDAExt provides `cuda_backend`.)
#
# IMPORTANT (see src/zarrio.jl ORDERING CONTRACT): Zarr.jl reverses array
# dimensions in the on-disk `.zarray` metadata. Data arrays are therefore created
# in reversed Julia order `(NX, NY, NT)` = (lon, lat, time) so xarray/zarrita read
# them as `(NT, NY, NX)` = (time, lat, lon). Each day is written as `Z[:, :, ti]`.

"""
    init_zarr_store(path, grid_spec, grid_vars; epoch, horizon, compute_std) -> ZGroup

See `SatelliteGridding.init_zarr_store`. Open-or-create, additive: an existing store
is opened and only missing arrays are created. Data arrays are Julia `(NX, NY, NT)`
chunked `(NX, NY, 1)` (→ xarray/zarrita `(NT, NY, NX)` chunk `(1, NY, NX)`). For each
variable `v`: `v` (Float32, NaN fill), `v_n` (Int16, −1 fill), and — when
`compute_std` — `v_sem` (Float32, NaN fill), each with a CF `_ARRAY_DIMENSIONS`.
"""
function init_zarr_store(path::AbstractString, grid_spec::_ZarrGrid,
                         grid_vars; epoch::Date = ZARR_EPOCH,
                         horizon::Date = ZARR_HORIZON, compute_std::Bool = true,
                         variable_masks=SharedMasks(), output_options=NetCDFOptions())
    variables = _output_names(grid_vars)
    spatial = _output_spatial_shape(grid_spec)
    NT = Dates.value(horizon - epoch) + 1
    comp = Zarr.BloscCompressor(cname = "zstd", clevel = 5, shuffle = 1)
    _validate_zarr_output(grid_spec, output_options, variable_masks)
    _validate_zarr_names(variable_masks, grid_spec, variables, compute_std, output_options.statistics)

    fresh = !(isdir(path) && isfile(joinpath(path, ".zgroup")))
    g = fresh ?
        zgroup(path; attrs = Dict("Conventions" => "CF-1.10",
                                  "title" => "OCO-2 daily gridded SIF & XCO2",
                                  "created_with" => "SatelliteGridding.jl",
                                  "variable_masks" => _mask_policy_name(variable_masks))) :
        zopen(path, "w")

    if fresh
        # 1-D coordinates are unaffected by Zarr.jl's dimension reversal.
        t = zcreate(Float64, g, "time", NT; chunks = (NT,),
            attrs = Dict("_ARRAY_DIMENSIONS" => ["time"],
                         "units" => "days since $(epoch)",
                         "calendar" => "proleptic_gregorian"))
        t[:] = collect(0.0:(NT - 1))
        _write_spatial_coordinates!(g, grid_spec)
    else
        _validate_store_grid(g, grid_spec, variable_masks)
        NT = _zarr_time_length(variable_masks, g, epoch, NT)
    end

    dims = ["time", reverse(payload_dims(grid_spec))...]
    attributes = ["_ARRAY_DIMENSIONS" => dims; _payload_attributes(grid_spec)]
    shape = (spatial..., NT)
    chunks = (spatial..., 1)
    _define_zarr_payload!(variable_masks, g, path, grid_spec, variables, compute_std,
                          output_options, attributes, shape, chunks, comp)
    return g
end

function _define_zarr_payload!(::SharedMasks, g, path, spec, grid_vars, compute_std,
                               options, attributes, shape, chunks, comp)
    for name in grid_vars
        outputs = compute_std ? (name, name * "_n", name * "_sem") : (name, name * "_n")
        for output in outputs
            if _zarr_array_exists(path, output) && haskey(g[output].attrs, _STATISTIC_ROLE)
                throw(ArgumentError("Zarr array '$output' already uses independent variable masks"))
            end
        end
    end
    for v in grid_vars
        if !_zarr_array_exists(path, v)
            zcreate(Float32, g, v, shape...; chunks,
                compressor = comp, fill_value = NaN32,
                attrs = Dict(attributes...))
        end
        if !_zarr_array_exists(path, v * "_n")
            zcreate(Int16, g, v * "_n", shape...; chunks,
                compressor = comp, fill_value = Int16(-1),
                attrs = Dict(attributes..., "units" => "count",
                             "long_name" => "Number of pixels in average"))
        end
        if compute_std && !_zarr_array_exists(path, v * "_sem")
            zcreate(Float32, g, v * "_sem", shape...; chunks,
                compressor = comp, fill_value = NaN32,
                attrs = Dict(attributes..., "long_name" => "Standard error of the mean"))
        end
    end
    nothing
end

function _define_zarr_payload!(masks::IndependentMasks, g, path, spec, grid_vars, compute_std,
                               options, attributes, shape, chunks, comp)
    fields = NamedTuple[]
    for v in grid_vars
        _independent_zarr_fields!(fields, masks, spec, v, compute_std, options, attributes)
    end
    # Check the complete schema before adding arrays to an existing store.
    for (; name, fill, attrs) in fields
        _zarr_array_exists(path, name) || continue
        array = g[name]
        expected_attrs = ("_ARRAY_DIMENSIONS", _STATISTIC_ROLE, _STATISTIC_WEIGHT,
                          _STATISTIC_MEAN, _STATISTIC_STD, "ancillary_variables")
        if size(array) != shape || Base.nonmissingtype(eltype(array)) !== typeof(fill) ||
           !isequal(array.metadata.fill_value, fill) ||
           !all(key -> get(array.attrs, key, nothing) == get(attrs, key, nothing), expected_attrs)
            throw(ArgumentError("Zarr array '$name' has an incompatible independent-mask schema"))
        end
    end
    for (; name, fill, attrs) in fields
        _zarr_array_exists(path, name) && continue
        zcreate(typeof(fill), g, name, shape...; chunks, compressor=comp, fill_value=fill, attrs)
    end
    nothing
end

function _independent_zarr_fields!(fields, masks, spec, v, compute_std, options, attributes)
    statistics = options.statistics
    fill = options.fill_value
    std = v * _STD_SUFFIX
    weight = _weight_name(masks, v)
    links = _weight_links(masks, v, statistics)
    mean_attrs = Dict(attributes..., links..., _STATISTIC_ROLE => "mean")
    if compute_std
        mean_attrs[_STATISTIC_STD] = std
        std_attrs = Dict(attributes..., links..., _STATISTIC_ROLE => "population_std",
                         _STATISTIC_MEAN => v, "long_name" => "Weighted population standard deviation")
        push!(fields, (name=std, fill=fill, attrs=std_attrs))
    end
    push!(fields, (name=v, fill=fill, attrs=mean_attrs))
    weight_attrs = Dict(_weight_attributes(spec, masks, attributes))
    push!(fields, (name=weight, fill=oftype(fill, _NETCDF_WEIGHT_FILL), attrs=weight_attrs))
    for stat in statistics
        name = _overlap_name(masks, stat, v)
        S = _overlap_type(typeof(fill), Val(stat))
        attrs = Dict(attributes..., _overlap_attributes(masks, stat, weight)...)
        push!(fields, (name=name, fill=S(_NETCDF_WEIGHT_FILL), attrs=attrs))
    end
    nothing
end

function _write_spatial_coordinates!(g, spec::RectangularGridSpec)
    lat = zcreate(Float64, g, "lat", length(spec.lat); chunks=(length(spec.lat),),
        attrs=Dict("_ARRAY_DIMENSIONS" => ["lat"], "units" => "degrees_north",
                   "standard_name" => "latitude"))
    lat[:] = Float64.(reverse(spec.lat))
    lon = zcreate(Float64, g, "lon", length(spec.lon); chunks=(length(spec.lon),),
        attrs=Dict("_ARRAY_DIMENSIONS" => ["lon"], "units" => "degrees_east",
                   "standard_name" => "longitude"))
    lon[:] = collect(Float64.(spec.lon))
    nothing
end

_validate_zarr_names(masks::IndependentMasks, spec, vars, compute_std, statistics) =
    _validate_weight_names(masks, vars, compute_std, statistics, ("time", _coordinate_names(spec)...))

function _validate_zarr_names(::SharedMasks, spec, vars, compute_std, statistics)
    names = Set(("time", _coordinate_names(spec)...))
    suffixes = compute_std ? ("", "_n", "_sem") : ("", "_n")
    for name in vars, suffix in suffixes
        output = name * suffix
        output in names && throw(ArgumentError("Zarr output name '$output' is already used"))
        push!(names, output)
    end
    nothing
end

_zarr_time_length(::SharedMasks, g, epoch, n_times) = n_times
function _zarr_time_length(::IndependentMasks, g, epoch, n_times)
    time = g["time"]
    get(time.attrs, "units", nothing) == "days since $epoch" ||
        throw(ArgumentError("Zarr store has a different time epoch"))
    length(time)
end

_validate_store_grid(g, ::RectangularGridSpec, ::SharedMasks) =
    haskey(g, "lat") && haskey(g, "lon") ||
    throw(ArgumentError("Zarr store has a different grid"))

function _validate_store_grid(g, spec::RectangularGridSpec, ::IndependentMasks)
    _validate_store_grid(g, spec, SharedMasks())
    g["lat"][:] == Float64.(reverse(spec.lat)) && g["lon"][:] == Float64.(spec.lon) ||
        throw(ArgumentError("Zarr store has a different rectangular grid"))
    nothing
end

function _validate_store_grid(g, spec::CubedSphereGridSpec, masks)
    (haskey(g, "cell_area") && size(g["cell_area"]) == _output_spatial_shape(spec) &&
     g["cubed_sphere"].attrs["cs_coordinate_law"] == SatelliteGridding.coordinate_law_tag(
         SatelliteGridding.coordinate_law(spec.definition)) &&
     g["cubed_sphere"].attrs["cs_center_law"] == SatelliteGridding.center_law_tag(
         SatelliteGridding.center_law(spec.definition)) &&
     g["cubed_sphere"].attrs["cs_panel_convention"] == string(typeof(SatelliteGridding.panel_convention(spec.definition))) &&
     g["cubed_sphere"].attrs["cs_longitude_offset_deg"] == SatelliteGridding.longitude_offset_deg(spec.definition)) ||
        throw(ArgumentError("Zarr store has a different cubed-sphere grid"))
    nothing
end

function _write_cube_coordinate!(g, name, values, dims, attributes...)
    coord = zcreate(eltype(values), g, name, size(values)...; chunks=size(values),
                    attrs=Dict("_ARRAY_DIMENSIONS" => collect(reverse(dims)), attributes...))
    coord[ntuple(_ -> Colon(), ndims(values))...] = values
    nothing
end

function _write_spatial_coordinates!(g, spec::CubedSphereGridSpec)
    dims = payload_dims(spec)
    corner_dims = ("XCdim", "YCdim", "nf")
    _write_cube_coordinate!(g, "Xdim", Float64.(spec.centers_lon[:, 1, 1]), ("Xdim",))
    _write_cube_coordinate!(g, "Ydim", Float64.(spec.centers_lat[1, :, 1]), ("Ydim",))
    _write_cube_coordinate!(g, "nf", Int32.(axes(spec.centers_lat, 3)), ("nf",))
    _write_cube_coordinate!(g, "lons", Float64.(spec.centers_lon), dims, "units" => "degrees_east")
    _write_cube_coordinate!(g, "lats", Float64.(spec.centers_lat), dims, "units" => "degrees_north")
    _write_cube_coordinate!(g, "corner_lons", Float64.(spec.corners_lon), corner_dims, "units" => "degrees_east")
    _write_cube_coordinate!(g, "corner_lats", Float64.(spec.corners_lat), corner_dims, "units" => "degrees_north")
    _write_cube_coordinate!(g, "cell_area", _cube_cell_areas(spec), dims, _CELL_AREA_ATTRIBUTES...)
    _write_cube_coordinate!(g, "cubed_sphere", fill(Int32(0)), (),
        "grid_mapping_name" => "gnomonic cubed-sphere", "earth_radius" => _EARTH_RADIUS,
        "cs_coordinate_law" => SatelliteGridding.coordinate_law_tag(SatelliteGridding.coordinate_law(spec.definition)),
        "cs_center_law" => SatelliteGridding.center_law_tag(SatelliteGridding.center_law(spec.definition)),
        "cs_panel_convention" => string(typeof(SatelliteGridding.panel_convention(spec.definition))),
        "cs_longitude_offset_deg" => SatelliteGridding.longitude_offset_deg(spec.definition))
end

_zarr_slice(data, ::NTuple{2,Int}) = to_zarr_slice(data)
_zarr_slice(data, shape::NTuple{3,Int}) = reshape(data, shape)

"""
    write_zarr_day!(g, date, grid_data, grid_std, grid_weights, grid_vars, compute_std; epoch) -> ti

See `SatelliteGridding.write_zarr_day!`. Writes one `(NX, NY)` lat-flipped slice per
array at the absolute Julia time index `ti` (`Z[:, :, ti]`), i.e. exactly one chunk.
"""
function write_zarr_day!(g, date, grid_data::AbstractArray{<:Any,3},
                         grid_std::Union{Nothing,AbstractArray{<:Any,3}}, grid_weights::AbstractArray,
                         grid_vars, compute_std::Bool; epoch::Date = ZARR_EPOCH,
                         overlap=nothing, output_options=NetCDFOptions(), min_weight=_L2_MIN_WEIGHT,
                         variable_masks=nothing)
    ti = zarr_time_index(date, epoch)
    # Bound against the store's ACTUAL time axis (sized from its own epoch/horizon),
    # not the default constant — `epoch` here must match the store's epoch.
    NT = size(g["time"])[1]
    1 <= ti <= NT ||
        error("date $date is outside the Zarr store time axis (time index $ti, NT=$NT); check the epoch matches the store, or widen its horizon.")

    variables = _output_names(grid_vars)
    first_array = g[first(variables)]
    masks = variable_masks === nothing ? _zarr_array_masks(first_array) : variable_masks
    shape = Base.front(size(first_array))
    _write_zarr_slice!(masks, g, ti, grid_data, grid_std, grid_weights, variables, compute_std, shape,
                       overlap, output_options, min_weight)
    return ti
end

_zarr_array_masks(array) = haskey(array.attrs, _STATISTIC_WEIGHT) ? IndependentMasks() : SharedMasks()

function _write_zarr_slice!(::SharedMasks, g, ti, grid_data, grid_std, grid_weights::AbstractMatrix,
                            grid_vars, compute_std, shape, overlap, options, min_weight)
    expected = (first(shape), prod(Base.tail(shape)))
    size(grid_weights) == expected ||
        error("Accumulator shape $(size(grid_weights)) does not match the store grid $shape")
    spatial = map(_ -> Colon(), shape)
    weights = _zarr_slice(grid_weights, shape)
    wll = Float32.(weights)
    empty = wll .< _ZARR_EMPTY_WEIGHT
    masked = min_weight == _L2_MIN_WEIGHT ? empty : empty .| (weights .< min_weight)

    # Int16 per-cell count: rounded weight where populated, −1 fill where empty.
    cnt = Array{Int16}(undef, shape)
    @inbounds for i in eachindex(cnt)
        w = wll[i]
        cnt[i] = empty[i] ? Int16(-1) : round(Int16, clamp(w, 0f0, _ZARR_COUNT_MAX))
    end

    for (z, v) in enumerate(grid_vars)
        val = Float32.(_zarr_slice(view(grid_data, :, :, z), shape))
        @inbounds for i in eachindex(val)
            (masked[i] || !isfinite(val[i])) && (val[i] = NaN32)
        end
        g[v][spatial..., ti] = val
        g[v * "_n"][spatial..., ti] = cnt

        if compute_std
            sem = Float32.(_zarr_slice(view(grid_std, :, :, z), shape))
            @inbounds for i in eachindex(sem)
                if masked[i]
                    sem[i] = NaN32
                else
                    sem[i] = sem[i] / sqrt(max(wll[i], eps(Float32)))
                    isfinite(sem[i]) || (sem[i] = NaN32)
                end
            end
            g[v * "_sem"][spatial..., ti] = sem
        end
    end
    nothing
end

function _write_zarr_slice!(masks::IndependentMasks, g, ti, grid_data, grid_std, grid_weights::AbstractArray{T,3},
                            grid_vars, compute_std, shape, overlap, options, min_weight) where {T}
    expected = (first(shape), prod(Base.tail(shape)), length(grid_vars))
    size(grid_weights) == expected ||
        error("Accumulator shape $(size(grid_weights)) does not match the store grid $shape")
    _check_overlap_slice(overlap)
    spatial = map(_ -> Colon(), shape)
    for (column, v) in enumerate(grid_vars)
        weights = _weight_slice(masks, grid_weights, column)
        g[_weight_name(masks, v)][spatial..., ti] = _zarr_slice(weights, shape)
        for name in options.statistics
            data = _weight_slice(masks, overlap[name], column)
            g[_overlap_name(masks, name, v)][spatial..., ti] = _zarr_slice(data, shape)
        end
        mean = _masked_output_slice(view(grid_data, :, :, column), weights, options.fill_value,
                                    options.significant_digits_mean, _DEFAULT_MEAN_DIGITS; min_weight)
        g[v][spatial..., ti] = _zarr_slice(mean, shape)
        if compute_std
            std = _masked_output_slice(view(grid_std, :, :, column), weights, options.fill_value,
                                       options.significant_digits_std, _DEFAULT_STD_DIGITS; min_weight)
            g[v * _STD_SUFFIX][spatial..., ti] = _zarr_slice(std, shape)
        end
    end
    nothing
end

end # module
