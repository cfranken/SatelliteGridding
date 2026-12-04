"""
    read_nc_variable(dataset, path::String; bounds=false)

Read a variable from a NetCDF dataset, handling nested groups via `/` separators.

If `bounds=true`, reshape the result so that footprint vertices are in the last dimension,
returning an N×4 matrix (N soundings, 4 corners).
"""
function read_nc_variable(dataset, path::String; bounds::Bool=false)
    var = _nc_variable(dataset, path)
    bounds && return _read_bounds(var)
    data = var.var[:]
    occursin('/', path) ? vec(data) : data
end

# Resolve paths once for raw reads, CF reads, and variable attributes.
function _nc_variable(dataset, path::String)
    parts = split(strip(path, '/'), '/')
    node = dataset
    for group in parts[1:end-1]
        node = node.group[group]
    end
    node[parts[end]]
end

function _bounds_vertex_axis(var)
    shape = size(var)
    axes4 = findall(==(4), collect(shape))
    isempty(axes4) && return nothing
    # Size alone is ambiguous for four soundings. Prefer a named vertex axis;
    # retain the historical first size-4 axis when dimension names give no clue.
    names = lowercase.(String.(dimnames(var)))
    vertex_axes = filter(axes4) do axis
        name = names[axis]
        occursin(r"vertex|vertices|corner|bound|bnd|^n?v$|^nv4$", name)
    end
    length(vertex_axes) == 1 ? only(vertex_axes) : first(axes4)
end

function _read_bounds(var, raw=var.var[:])
    axis = _bounds_vertex_axis(var)
    axis === nothing && return raw
    shape = size(var)
    data = reshape(raw, shape)
    axis == ndims(var) && return reshape(data, :, 4)
    axis == 1 && return transpose(reshape(data, 4, :))
    order = (filter(!=(axis), collect(1:ndims(var)))..., axis)
    reshape(permutedims(data, order), :, 4)
end

function _read_with_fallback(read_nc, path, description, fallback)
    if fallback !== nothing && _looks_like_hdf4(path)
        return fallback()
    end
    try
        return Dataset(read_nc, path)
    catch e
        fallback === nothing && rethrow()
        try
            return fallback()
        catch fallback_error
            error("Could not read $description from '$path' with NCDatasets ($(sprint(showerror, e))) or system libnetcdf fallback ($(sprint(showerror, fallback_error)))")
        end
    end
end

"""
    read_variable_from_file(path, variable; bounds=false)

Read a variable from a NetCDF-like file. Falls back to the system `libnetcdf`
for flat HDF4/HDF-EOS variables when the Julia NetCDF build cannot open them.
"""
function read_variable_from_file(path::String, variable::String; bounds::Bool=false)
    fallback = bounds ? nothing : () -> read_system_netcdf_variable(path, variable)
    _read_with_fallback(path, "variable '$variable'", fallback) do ds
        read_nc_variable(ds, variable; bounds)
    end
end

# HDF4 (.hdf) files are not supported by the bundled NetCDF_jll on most
# platforms, so an `NCDatasets.Dataset(path)` attempt fails after a 150–500 ms
# NFS round-trip. Skip that try and go straight to the system libnetcdf path,
# which links against an HDF4-capable build.
_looks_like_hdf4(path::AbstractString) = endswith(lowercase(path), ".hdf")

"""
    read_array_from_file(path, variable)

Read a general-purpose array while preserving its dimensionality and the
reader's native decoding. Gridding applies its numeric storage rules separately.
"""
function read_array_from_file(path::String, variable::String)
    _read_with_fallback(path, "variable '$variable'", () -> read_system_netcdf_variable(path, variable)) do ds
        _read_nc_array(ds, variable)
    end
end

"""
    read_arrays_from_file(path, variables) -> Vector

Read multiple variables from a single file open. Each variable is read in full
(same semantics as `read_array_from_file`). Falls back to the system libnetcdf
path if NCDatasets cannot open or read the file.
"""
function read_arrays_from_file(path::String,
                               variables::AbstractVector{<:AbstractString})
    _read_with_fallback(path, "variables", () -> read_system_netcdf_variables(path, variables)) do ds
        Any[_read_nc_array(ds, String(v)) for v in variables]
    end
end

_read_nc_array(dataset, path::String) = _read_full_array(_nc_variable(dataset, path))

function _read_full_array(var)
    selectors = ntuple(_ -> Colon(), ndims(var))
    var[selectors...]
end

# Science inputs must honor CF packing and missing-value attributes. The public
# read_nc_variable helper retains its raw-read semantics for existing callers.
function _read_l2_values(dataset, path::String, ::Type{T}) where {T}
    _convert_l2_values(vec(_read_numeric_array(dataset, path)), T)
end

_convert_l2_values(data::AbstractVector{T}, ::Type{T}) where {T<:AbstractFloat} = data
_convert_l2_values(data, ::Type{T}) where {T} = map(T, data)

_read_numeric_array(dataset, path::String) = _read_numeric_array(_nc_variable(dataset, path))

@static if isdefined(NCDatasets, :nc_inq_format_extended)
    _nc_is_hdf4(ncid) = first(NCDatasets.nc_inq_format_extended(ncid)) == _NC_FORMATX_NC_HDF4
else
    # Some supported NCDatasets releases lack the extended-format wrapper.
    function _nc_is_hdf4(ncid)
        format = Ref{Cint}()
        NCDatasets.check(ccall((:nc_inq_format_extended, NCDatasets.libnetcdf), Cint,
                               (Cint, Ref{Cint}, Ptr{Cint}), ncid, format, C_NULL))
        format[] == _NC_FORMATX_NC_HDF4
    end
end

_read_numeric_array(var, decode=_decode_nc_storage) =
    _read_numeric_array(var, decode, _nc_is_hdf4(var.var.ds.ncid))

function _read_numeric_array(var, decode, hdf4, layout=identity)
    raw = _read_full_array(var.var)
    _decode_numeric_storage(decode, raw isa Number ? fill(raw) : layout(raw),
                            name -> get(var.attrib, name, nothing),
                            () -> first(NCDatasets.fillmode(var.var)), hdf4)
end

_hdf4_sds_order(raw) = ndims(raw) > 1 ? permutedims(raw, reverse(ntuple(identity, ndims(raw)))) : raw

_matches_storage_code(x, ::Nothing) = false
_matches_storage_code(x, code) = (code isa AbstractFloat && isnan(code)) ? isnan(x) : x == code
_is_storage_missing(x, fill, missing_values) =
    _matches_storage_code(x, fill) || any(code -> _matches_storage_code(x, code), missing_values)

function _storage_fill(::Type{T}, attribute, no_fill, hdf4) where {T}
    declared = attribute("_FillValue")
    declared === nothing && !hdf4 && T <: Union{Float32,Float64} && !no_fill() &&
        return NCDatasets.fillvalue(T)
    declared
end

_unsigned_storage(raw, attribute) = raw
function _unsigned_storage(raw::AbstractArray{T}, attribute) where {T<:Signed}
    flag = attribute("_Unsigned")
    flag isa AbstractString && lowercase(strip(flag)) == "true" ? reinterpret(unsigned(T), raw) : raw
end

_unsigned_code(::Type, code) = code
function _unsigned_code(::Type{T}, code::Signed) where {T<:Unsigned}
    typemin(signed(T)) <= code < 0 ? reinterpret(T, signed(T)(code)) : code
end

_storage_code(::Type, code) = code
function _storage_code(::Type{T}, code::Real) where {T<:AbstractFloat}
    isfinite(code) || return T(code)
    converted = T(code)
    # Match values as stored in `T`, without turning out-of-range finite codes into Inf or 0.
    isfinite(converted) && (iszero(code) || !iszero(converted)) ? converted : nothing
end

_storage_missing_values(::Nothing) = ()
_storage_missing_values(code::Number) = (code,)
_storage_missing_values(codes) = codes

function _decode_numeric_storage(decode, raw, attribute, no_fill, hdf4)
    fill = _storage_fill(eltype(raw), attribute, no_fill, hdf4)
    missing_values = _storage_missing_values(attribute("missing_value"))
    data = _unsigned_storage(raw, attribute)
    scale = hdf4 ? nothing : attribute("scale_factor")
    offset = hdf4 ? nothing : attribute("add_offset")
    # Sentinels follow the storage reinterpretation only when `_Unsigned` applied
    # it; a native unsigned variable keeps its declared codes as they are.
    storage_type = eltype(data)
    reinterpreted = storage_type !== eltype(raw)
    code(c) = _storage_code(storage_type, reinterpreted ? _unsigned_code(storage_type, c) : c)
    # HDF4 MODIS recipes supply their own calibration and raw validity bounds.
    decode(data, code(fill), map(code, missing_values), scale, offset)
end

function _decode_nc_storage(raw, fill, missing_values, ::Nothing, ::Nothing)
    _mask_nc_storage(raw, fill, missing_values)
end

function _decode_nc_storage(raw, fill, missing_values, scale, offset)
    _unpack_nc_storage(raw, fill, missing_values, scale, offset, _packing_type(raw, scale, offset))
end

function _packing_type(raw, scale, offset)
    T = eltype(raw)
    S = scale === nothing ? T : typeof(scale)
    O = offset === nothing ? T : typeof(offset)
    float(promote_type(T, S, O))
end

function _mask_nc_storage(raw::AbstractArray{T}, fill, missing_values) where {T<:AbstractFloat}
    replace!(x -> _is_storage_missing(x, fill, missing_values) ? T(NaN) : x, raw)
end

function _mask_nc_storage(raw::AbstractArray{T}, fill, missing_values) where {T<:Integer}
    fill === nothing && isempty(missing_values) && return raw
    _unpack_nc_storage(raw, fill, missing_values, nothing, nothing, Float64)
end

@inline function _unpacked_value(x, scale, offset, ::Type{T}) where {T}
    scaled = scale === nothing ? T(x) : T(x) * T(scale)
    offset === nothing ? scaled : scaled + T(offset)
end

function _unpack_nc_storage(raw, fill, missing_values, scale, offset, ::Type{T}) where {T}
    decoded = similar(raw, T)
    @inbounds for i in eachindex(raw, decoded)
        x = raw[i]
        decoded[i] = _is_storage_missing(x, fill, missing_values) ? T(NaN) :
                     _unpacked_value(x, scale, offset, T)
    end
    decoded
end

function _read_numeric_arrays_from_file(path, variables, filters=FilterRule[])
    fallback = () -> _system_netcdf_with_open(path) do ds
        hdf4 = _system_netcdf_is_hdf4(ds)
        layout = hdf4 ? _reshape_c_order : _reshape_netcdf_order
        read_array(name, decode) = _read_system_netcdf_var(ds, name, layout) do raw, attribute, no_fill
            _decode_numeric_storage(decode, raw, attribute, no_fill, hdf4)
        end
        _read_numeric_inputs(read_array, variables, filters)
    end
    _read_with_fallback(path, "variables", fallback) do ds
        hdf4 = _nc_is_hdf4(ds.ncid)
        layout = hdf4 ? _hdf4_sds_order : identity
        read_array(name, decode) = _read_numeric_array(_nc_variable(ds, name), decode, hdf4, layout)
        _read_numeric_inputs(read_array, variables, filters)
    end
end

function _read_numeric_inputs(read_array, variables, filters)
    (Any[read_array(name, _decode_nc_storage) for name in variables],
     Any[read_array(rule.variable, _quality_decoder(rule)) for rule in filters])
end

"""
    _read_l2_geolocation(dataset, path; bounds=false)

Read L2 coordinates in physical degrees, masking storage fill and missing
codes before applying any CF scale factor or offset. Unpacked floating-point
coordinates keep their storage precision.
"""
function _read_l2_geolocation(dataset, path::String; bounds::Bool=false)
    var = _nc_variable(dataset, path)
    data = vec(_read_numeric_array(var))
    return bounds ? _read_bounds(var, data) : data
end

"""
    read_nc_attribute(dataset, path::String, attr::String)

Read an attribute from a possibly group-nested variable.
"""
read_nc_attribute(dataset, path::String, attr::String) =
    _nc_variable(dataset, path).attrib[attr]


# Define the per-snapshot averaging-window bounds along the unlimited `time` dim.
# `time` itself holds the snapshot reference (start of interval, or window center for a
# rolling mean); `window_start`/`window_end` make the actual averaging interval explicit
# and self-documenting. Both are `(time,)` so they concatenate with ncrcat like `time`.
function _define_window_bounds!(ds, n_times::Int)
    ws = defVar(ds, "window_start", Float32, ("time",),
                attrib=["units" => "days since 1970-01-01",
                         "long_name" => "Averaging window start (inclusive)"])
    we = defVar(ds, "window_end", Float32, ("time",),
                attrib=["units" => "days since 1970-01-01",
                         "long_name" => "Averaging window end (inclusive)"])
    ws[1:n_times] = zeros(Float32, n_times)
    we[1:n_times] = zeros(Float32, n_times)
    nothing
end

# Transfer ownership to the caller only after all definitions succeed.
function _with_output_setup(f, outfile::String)
    ds = Dataset(outfile, "c")
    try
        f(ds)
    catch
        close(ds)
        rethrow()
    end
end

function _close_output_dataset!(ds, metadata::InputMetadata)
    ds === nothing && return nothing
    try
        _write_input_metadata!(ds, metadata)
    finally
        close(ds)
    end
    nothing
end

"""
    create_output_dataset(outfile, grid_spec, n_times, grid_vars, compute_std) -> Dataset, Dict

Create the output NetCDF4 file with dimensions, coordinate variables, and data variable
definitions. Returns the dataset and a Dict mapping variable names to NCDatasets variables.
The global `command` and `filters` attributes record the invocation and configured
quality-filter rules when provided.
"""
function create_output_dataset(outfile::String, spec::AbstractGridSpec,
                               n_times::Int, grid_vars,
                               compute_std::Bool;
                               window_bounds::Bool=false,
                               time_long_name::AbstractString="Time (UTC), start of interval",
                               command::Union{Nothing,String}=nothing,
                               filters::Vector{FilterRule}=FilterRule[],
                               output_options::NetCDFOptions=NetCDFOptions(),
                               vegetation_names::Tuple{Vararg{String}}=(),
                               variable_masks::AbstractVariableMasks=SharedMasks())
    variables = _output_names(grid_vars)
    T = typeof(output_options.fill_value)
    storage = _storage_kwargs(output_options, spec)
    _validate_weight_names(variable_masks, variables, compute_std, output_options.statistics,
                           ("time", "window_start", "window_end", _coordinate_names(spec)...))
    _with_output_setup(outfile) do ds
        write_coordinates!(ds, spec)
        # Unlimited time supports concatenation with ncrcat. Placeholder times
        # size all dependent variables; the gridders write the actual dates.
        defDim(ds, "time", Inf)
        time = defVar(ds, "time", Float32, ("time",);
                      attrib=["units" => "days since 1970-01-01", "long_name" => time_long_name])
        time[1:n_times] = zeros(Float32, n_times)
        window_bounds && _define_window_bounds!(ds, n_times)
        ds.attrib["title"] = _output_title(spec)
        ds.attrib["created_with"] = "SatelliteGridding.jl"
        ds.attrib["variable_masks"] = _mask_policy_name(variable_masks)
        _set_provenance_attributes!(ds, command, filters)
        if spec isa HEALPixGridSpec
            ds.attrib["significant_digits_mean"] = _rounding_attribute(T, output_options.significant_digits_mean)
            if compute_std
                ds.attrib["significant_digits_std"] = _rounding_attribute(T, output_options.significant_digits_std)
            end
        end

        dims = (payload_dims(spec)..., "time")
        attributes = _payload_attributes(spec)
        std_comment = "sqrt(M2/n), where M2 is the weighted sum of squared deviations and n is the sum of weights. " *
                      "Computed without Bessel correction. Zero for a cell touched by a single footprint when its moments are finite. " *
                      "Rolling windows combine centered daily moments in Float64."
        std_attributes = vcat(attributes, [
            "long_name" => "Weighted population standard deviation",
            "comment" => std_comment,
            _STATISTIC_ROLE => "population_std",
        ])
        mean_attributes = vcat(attributes, [_STATISTIC_ROLE => "mean"])
        nc_vars = Dict{String,Any}()
        for key in variables
            std_key = key * _STD_SUFFIX
            attrs = compute_std ? vcat(mean_attributes, [_STATISTIC_STD => std_key]) : mean_attributes
            links = _weight_links(variable_masks, key, output_options.statistics)
            nc_vars[key] = defVar(ds, key, T, dims; storage..., attrib=vcat(attrs, links))
            if compute_std
                nc_vars[std_key] = defVar(ds, std_key, T, dims; storage...,
                                         attrib=vcat(std_attributes, [_STATISTIC_MEAN => key], links))
            end
        end
        _define_weight_fields!(ds, nc_vars, variable_masks, variables,
                               output_options.statistics, spec, T, dims, storage, attributes)
        for name in vegetation_names
            nc_vars[name] = defVar(ds, name, T, dims; storage...)
        end
        ds, nc_vars
    end
end

const _STATISTIC_ROLE = "satellitegridding_role"
const _STATISTIC_MEAN = "satellitegridding_mean"
const _STATISTIC_STD = "satellitegridding_std"
const _STATISTIC_WEIGHT = "satellitegridding_weight"
const _STD_SUFFIX = "_std"

_coordinate_names(::AbstractGridSpec) = ()
_coordinate_names(::RectangularGridSpec) = ("lat", "lon")
_coordinate_names(::CubedSphereGridSpec) =
    ("Xdim", "Ydim", "nf", "lons", "lats", "corner_lons", "corner_lats", "cell_area", "cubed_sphere")
_coordinate_names(::HEALPixGridSpec) = ("cell_ids", "lat", "lon", "lat_bounds", "lon_bounds", "healpix", "cell_area")

_weight_name(::SharedMasks, key) = "n"
_weight_name(::IndependentMasks, key) = "n_" * key
_overlap_name(::SharedMasks, name, key) = string(name)
_overlap_name(::IndependentMasks, name, key) = string(name, "_", key)

_weight_links(::SharedMasks, key, statistics) = Pair{String,String}[]
function _weight_links(masks::IndependentMasks, key, statistics)
    weight = _weight_name(masks, key)
    ancillary = join((weight, (_overlap_name(masks, name, key) for name in statistics)...), " ")
    [_STATISTIC_WEIGHT => weight, "ancillary_variables" => ancillary]
end

function _validate_weight_names(::SharedMasks, variables, compute_std, statistics, reserved)
    for name in statistics
        string(name) in variables &&
            throw(ArgumentError("Grid variable '$name' conflicts with output.statistics"))
    end
    nothing
end

function _validate_weight_names(masks::IndependentMasks, variables, compute_std, statistics, reserved)
    names = Set(reserved)
    for key in variables
        science = compute_std ? (key, key * _STD_SUFFIX) : (key,)
        generated = (_weight_name(masks, key), (_overlap_name(masks, name, key) for name in statistics)...)
        for name in (science..., generated...)
            name in names && throw(ArgumentError("Output variable name '$name' is already used"))
            push!(names, name)
        end
    end
    nothing
end

function _define_weight_fields!(ds, nc_vars, masks::SharedMasks, keys, statistics, args...)
    _define_weight_group!(ds, nc_vars, masks, nothing, statistics, args...)
end

function _define_weight_fields!(ds, nc_vars, masks::IndependentMasks, keys, statistics, args...)
    for key in keys
        _define_weight_group!(ds, nc_vars, masks, key, statistics, args...)
    end
    nothing
end

function _define_weight_group!(ds, nc_vars, masks, key, statistics, spec, T, dims, storage, attributes)
    weight = _weight_name(masks, key)
    nc_vars[weight] = defVar(ds, weight, T, dims; storage..., fillvalue=T(_NETCDF_WEIGHT_FILL),
                             attrib=_weight_attributes(spec, masks, attributes))
    for name in statistics
        output = _overlap_name(masks, name, key)
        S = _overlap_type(T, Val(name))
        nc_vars[output] = defVar(ds, output, S, dims; storage..., fillvalue=S(_NETCDF_WEIGHT_FILL),
                                 attrib=vcat(attributes, _overlap_attributes(masks, name, weight)))
    end
    nothing
end

_weight_attributes(spec, masks, attributes) =
    ["units" => "1", "long_name" => _weight_long_name(spec, masks), attributes..., _STATISTIC_ROLE => "weight_sum"]

_overlap_weight_link(::SharedMasks, weight) = Pair{String,String}[]
_overlap_weight_link(::IndependentMasks, weight) = [_STATISTIC_WEIGHT => weight]

function _overlap_attributes(masks, name, weight)
    statistic = Val(name)
    ["units" => "1", "long_name" => _overlap_long_name(statistic),
     "comment" => _overlap_comment(statistic), _STATISTIC_ROLE => string(name),
     _overlap_weight_link(masks, weight)...]
end

_rounding_attribute(T, digits) = string(something(_output_digits(T, digits), "none"))

_overlap_long_name(::Val{:sum_w2}) = "Sum of squared fractional footprint overlap weights"
_overlap_long_name(::Val{:n_soundings}) = "Number of footprints touching the grid cell"
const _OVERLAP_ESTIMATOR_COMMENT =
    "For independent soundings with a common mean and variance, fractional overlaps are reliability weights. " *
    "Require n_soundings >= 2, sum_w2 > 0 and Kish N_eff = n^2/sum_w2 > 1. " *
    "With M2 = n*std^2, use s^2 = M2/(n - sum_w2/n) = std^2*N_eff/(N_eff - 1) " *
    "and SE = std/sqrt(N_eff - 1). Avoid M2/(n - 1) and std/sqrt(n). " *
    "Do not use coarsened overlap statistics for s^2 or SE."
_overlap_comment(::Val{:sum_w2}) =
    "Sum of w_pc^2 over footprints, where w_pc is the fractional overlap of a footprint with this cell. " *
    _OVERLAP_ESTIMATOR_COMMENT
_overlap_comment(::Val{:n_soundings}) =
    "Counts distinct footprints touching this cell, rather than sub-samples. " * _OVERLAP_ESTIMATOR_COMMENT

_output_title(::AbstractGridSpec) = "Gridded satellite data"
_output_title(::CubedSphereGridSpec) = "Gridded satellite data (cubed sphere)"
_output_title(::HEALPixGridSpec) = "Gridded satellite data (HEALPix)"
_payload_attributes(::AbstractGridSpec) = Pair{String,String}[]
_payload_attributes(::CubedSphereGridSpec) =
    ["coordinates" => "lons lats", "grid_mapping" => "cubed_sphere", "cell_measures" => "area: cell_area"]
_payload_attributes(::HEALPixGridSpec) =
    ["coordinates" => "lat lon cell_ids", "grid_mapping" => "healpix"]

_weight_long_name(::AbstractGridSpec, ::SharedMasks) = "Number of pixels in average"
_weight_long_name(::HEALPixGridSpec, ::SharedMasks) = "Sum of fractional footprint overlap weights"
_weight_long_name(::AbstractGridSpec, ::IndependentMasks) = "Sum of fractional footprint overlap weights"

function _set_provenance_attributes!(ds, command::Union{Nothing,String},
                                     filters::Vector{FilterRule})
    for (key, value) in _software_provenance()
        ds.attrib[key] = value
    end
    command === nothing || (ds.attrib["command"] = command)
    ds.attrib["filters"] = isempty(filters) ? "none" :
        join((_format_filter_rule(rule) for rule in filters), "; ")
    nothing
end

function _format_filter_rule(rule::FilterRule)
    if rule.op === :between
        lo = rule.lower.inclusive ? "<=" : "<"
        hi = rule.upper.inclusive ? "<=" : "<"
        "$(rule.variable): $(rule.lo) $lo x $hi $(rule.hi)"
    else
        operator = _FILTER_OPERATOR_TEXT[rule.op]
        "$(rule.variable): x $operator $(rule.lo)"
    end
end

function _capture_variable_attributes!(nc_vars, dataset, config, metadata)
    settings = get(config.options, "metadata", Dict())
    attributes = get(settings, "variable_attributes", DEFAULT_VARIABLE_ATTRIBUTES)
    if metadata === nothing
        nc_vars === nothing || copy_variable_attributes!(nc_vars, dataset, config.grid_vars; attributes)
        return nothing
    end
    _capture_science_attributes!(metadata, dataset, config.grid_vars, attributes)
    for (name, derived) in config.derived
        _capture_derived_attributes!(derived.operation, metadata, dataset, name, derived.inputs, attributes)
    end
    _apply_variable_attributes!(nc_vars, metadata)
end

function _capture_derived_attributes!(::Identity, metadata, dataset, name, inputs, attributes)
    _capture_science_attribute!(metadata, dataset, name, only(inputs), attributes)
end

function _capture_derived_attributes!(op::AbstractDerivedOperation, metadata, dataset, name, inputs, attributes)
    attrs = get!(Dict{String,Any}, metadata.variable_attributes, name)
    units = _derived_units(op, [_optional_attribute(dataset, path, "units") for path in inputs])
    if units !== nothing
        "units" in attributes && get!(attrs, "units", units)
        # Standard deviations inherit units even when the mean's attribute selection omits them.
        metadata.source_units[name] = units
    end
    if "long_name" in attributes
        long_name = _derived_long_name(op, inputs, dataset)
        long_name === nothing || get!(attrs, "long_name", long_name)
    end
    isempty(attrs) && delete!(metadata.variable_attributes, name)
    nothing
end

function _optional_attribute(dataset, path, attr)
    try
        string(read_nc_attribute(dataset, path, attr))
    catch
        nothing # Attribute metadata is optional, even for a file with no selected soundings.
    end
end

# Unit strings that mark a dimensionless input; they drop out of a product's units.
# OCO-2 Lite files label dimensionless fields (flags, correction factors) "n/a".
const _DIMENSIONLESS_UNITS = ("1", "", "-", "none", "unitless", "dimensionless", "n/a")

# Default metadata of a derived field; `[metadata.overrides.<name>]` replaces it.
_derived_long_name(::AbstractDerivedOperation, inputs, dataset) = nothing
_derived_long_name(::Product, inputs, dataset) = "product of " * join(inputs, " and ")

_derived_units(::AbstractDerivedOperation, units) = nothing
function _derived_units(::Product, units)
    any(isnothing, units) && return nothing # unknown when any input lacks units
    dimensional = filter(u -> lowercase(strip(u)) ∉ _DIMENSIONLESS_UNITS, units)
    isempty(dimensional) && return "1"
    length(dimensional) == 1 && return strip(only(dimensional))
    join((occursin('/', u) ? "(" * strip(u) * ")" : strip(u) for u in dimensional), " ")
end

function _capture_science_attribute!(metadata, dataset, name, path, attributes)
    for (key, value) in _source_science_attributes(dataset, path, attributes)
        attrs = get!(Dict{String,Any}, metadata.variable_attributes, name)
        get!(attrs, key, value)
    end
    # Standard deviations inherit units even when the mean's attribute selection omits them.
    units = _optional_attribute(dataset, path, "units")
    units === nothing || (metadata.source_units[name] = units)
    nothing
end

function _capture_science_attributes!(metadata, dataset, grid_vars, attributes)
    for (name, path) in grid_vars
        _capture_science_attribute!(metadata, dataset, name, path, attributes)
    end
    nothing
end

function _source_science_attributes(dataset, path, attributes)
    attrs = Dict{String,Any}()
    try
        source = _nc_variable(dataset, path).attrib
        for key in attributes
            key in _SOURCE_VARIABLE_REFERENCE_ATTRIBUTES && continue
            haskey(source, key) && (attrs[key] = source[key])
        end
    catch
        # Variable metadata is optional.
    end
    attrs
end

_apply_variable_attributes!(::Nothing, metadata) = nothing
function _apply_variable_attributes!(nc_vars, metadata)
    for (name, attrs) in metadata.variable_attributes, (key, value) in attrs
        nc_vars[name].attrib[key] = value
    end
    for var in values(nc_vars)
        get(var.attrib, _STATISTIC_ROLE, nothing) == "population_std" || continue
        units = _standard_deviation_units(metadata, var.attrib[_STATISTIC_MEAN])
        units === nothing || (var.attrib["units"] = units)
    end
    nothing
end

function _standard_deviation_units(metadata, name)
    attrs = get(metadata.variable_attributes, name, nothing)
    units = attrs === nothing ? nothing : get(attrs, "units", nothing)
    units === nothing ? get(metadata.source_units, name, nothing) : units
end

const _SOURCE_VARIABLE_REFERENCE_ATTRIBUTES = (
    _SOURCE_STORAGE_ATTRIBUTES...,
    "coordinates", "grid_mapping", "cell_measures", "bounds", "ancillary_variables", "formula_terms",
    "geometry", "node_coordinates", "climatology", _STATISTIC_ROLE, _STATISTIC_MEAN, _STATISTIC_STD, _STATISTIC_WEIGHT,
    _DERIVED_VALID_WITH,
)

"""
    copy_variable_attributes!(nc_vars, dataset, grid_vars)

Copy attributes (units, long_name, etc.) from the first input file to the output variables.
Source variable references are skipped. If a standard-deviation variable exists,
it inherits the source units independently of the configured attribute list.
"""
function copy_variable_attributes!(nc_vars::Dict, dataset, grid_vars::OrderedDict{String,String};
                                   attributes=DEFAULT_VARIABLE_ATTRIBUTES)
    for (key, value) in grid_vars
        for (at, attr_value) in _source_science_attributes(dataset, value, attributes)
            nc_vars[key].attrib[at] = attr_value
        end
        std_key = key * _STD_SUFFIX
        if haskey(nc_vars, std_key) && !haskey(grid_vars, std_key)
            try
                nc_vars[std_key].attrib["units"] = read_nc_attribute(dataset, value, "units")
            catch
            end
        end
    end
end
