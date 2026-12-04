"""
    load_config(config_path::String) -> DataSourceConfig

Load a configuration file (TOML or JSON) and return a `DataSourceConfig`.

The file must define at least one output variable in `[grid]` or `[derived]`.
Pattern-based runs require `filePattern` and `folder`, which can be omitted when
supplying an input source.
Footprint-aware L2 gridding usually uses `[basic]` entries for `lat_bnd` and
`lon_bnd`. Circular footprints can alternatively use center `lat`/`lon` plus a
`radius` variable or scalar `[circle] radius`. Center-coordinate gridding can use
`[basic]` `lat` and `lon`, a geolocation lookup table, or generated MODIS
sinusoidal geolocation. Filters are defined in an optional `[filter]` section
using intuitive string expressions:

# Example TOML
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
"PRODUCT/methane" = "1600 < x < 2200"
"PRODUCT/mode" = "== 1"
```

The legacy JSON format with separate `filter_gt`/`filter_lt`/`filter_eq` sections
is still supported for backward compatibility.
"""
function load_config(config_path::String)::DataSourceConfig
    if endswith(config_path, ".json")
        d = JSON.parsefile(config_path)
    else
        d = TOML.parsefile(config_path)
    end

    endswith(config_path, ".json") || _check_filter_sections(d, config_path)

    basic = Dict{String,String}()
    if haskey(d, "basic")
        basic = Dict{String,String}(k => string(v) for (k, v) in d["basic"])
    end

    # Preserve key order for grid variables (band order matters for MODIS).
    grid_vars = OrderedDict{String,String}()
    if haskey(d, "grid")
        raw_grid = d["grid"]
        raw_grid isa AbstractDict || error("Config 'grid' section must be a table: $config_path")
        for (k, v) in raw_grid
            grid_vars[k] = string(v)
        end
    end
    derived = _parse_derived(get(d, "derived", Dict()), grid_vars)
    (isempty(grid_vars) && isempty(derived)) &&
        error("Config must define at least one output variable in [grid] or [derived]: $config_path")

    filters = _parse_filters(d, config_path)

    file_pattern = string(get(d, "filePattern", ""))
    folder = string(get(d, "folder", ""))

    options = Dict{String,Any}()
    for section in ("options", "center", "modis", "circle")
        if haskey(d, section)
            for (k, v) in d[section]
                options[string(k)] = v
            end
        end
    end
    _warn_unknown_options(options)
    for section in ("output", "metadata")
        haskey(d, section) && (options[section] = d[section])
    end
    _variable_masks(options)
    _output_options(options) # Validate before creating an output file.
    _validate_metadata_options(get(options, "metadata", Dict()))

    DataSourceConfig(basic, grid_vars, filters, file_pattern, folder, options, derived)
end

function _parse_derived(settings, grid_vars)
    settings isa AbstractDict || throw(ArgumentError("derived must be a table"))
    derived = OrderedDict{String,DerivedVariable}()
    for name in sort!(collect(keys(settings)))
        spec = settings[name]
        haskey(grid_vars, name) &&
            throw(ArgumentError("Derived variable '$name' is already defined in grid"))
        spec isa AbstractDict && get(spec, "operation", nothing) isa AbstractString ||
            throw(ArgumentError("derived.$name requires a string operation"))
        derived[name] = _parse_derived_operation(Val(Symbol(spec["operation"])), name, spec)
    end
    derived
end

const _DERIVED_COMMON_KEYS = ("operation", "inputs", "valid_with")
const _IDENTITY_INPUT_COUNT = 1
const _PRODUCT_MIN_INPUTS = 2

_parse_derived_operation(::Val{Op}, name, spec) where {Op} =
    throw(ArgumentError("Unknown derived operation '$Op' for derived.$name"))

function _validate_derived_keys(name, op_name, spec, allowed=_DERIVED_COMMON_KEYS)
    all(k -> k in allowed, keys(spec)) ||
        throw(ArgumentError("derived.$name $op_name accepts only $(join(allowed, ", "))"))
    nothing
end

_is_nonempty_path_list(paths) =
    paths isa AbstractVector && !isempty(paths) &&
    all(path -> path isa AbstractString && !isempty(strip(path)), paths)

function _expected_input_count(min_inputs::Int, max_inputs::Union{Nothing,Int})
    max_inputs === nothing && return "at least $min_inputs"
    max_inputs == min_inputs && return "exactly $min_inputs"
    "between $min_inputs and $max_inputs"
end

function _parse_derived_inputs(name, spec, min_inputs::Int, max_inputs::Union{Nothing,Int}=nothing)
    paths = get(spec, "inputs", nothing)
    valid = _is_nonempty_path_list(paths) && length(paths) >= min_inputs &&
            (max_inputs === nothing || length(paths) <= max_inputs)
    valid || throw(ArgumentError(
        "derived.$name.inputs must contain $(_expected_input_count(min_inputs, max_inputs)) input variable path(s)"))
    String.(paths)
end

function _parse_derived_valid_with(name, spec)
    haskey(spec, "valid_with") || return String[]
    paths = spec["valid_with"]
    _is_nonempty_path_list(paths) ||
        throw(ArgumentError("derived.$name.valid_with must be a non-empty list of variable paths"))
    String.(paths)
end

function _parse_derived_operation(::Val{:identity}, name, spec)
    _validate_derived_keys(name, "identity", spec)
    DerivedVariable(Identity(), _parse_derived_inputs(name, spec, _IDENTITY_INPUT_COUNT, _IDENTITY_INPUT_COUNT),
                    _parse_derived_valid_with(name, spec))
end

function _parse_derived_operation(::Val{:product}, name, spec)
    _validate_derived_keys(name, "product", spec)
    DerivedVariable(Product(), _parse_derived_inputs(name, spec, _PRODUCT_MIN_INPUTS),
                    _parse_derived_valid_with(name, spec))
end

function _warn_unknown_options(options::Dict{String,Any})
    known = Set([
        "scale_factor", "add_offset", "fill_value", "valid_min", "valid_max",
        "transpose_data", "min_count", "min_weight", "min_nir_reflectance", "modis_pixels",
        "vegetation_red", "vegetation_nir", "vegetation_blue", "vegetation_swir",
        "radius", "radius_unit", "variable_masks",
    ])
    for key in keys(options)
        if !(key in known)
            @warn "Unknown config option; it will be ignored unless custom code reads it" option=key
        end
    end
    nothing
end

function _filter_table(d, section, config_path)
    table = get(d, section, Dict())
    table isa AbstractDict ||
        throw(ArgumentError("$config_path: [$section] must be a table of variable paths and filters"))
    table
end

const _FILTER_SECTIONS = ("filter", "filter_gt", "filter_lt", "filter_eq")
const _CONFIG_TABLES = ("basic", "grid", "derived", "options", "center", "modis",
                        "circle", "output", "metadata", _FILTER_SECTIONS...)

function _check_filter_sections(d, config_path)
    for (key, value) in d
        key == "filters" && throw(ArgumentError("$config_path: use [filter], not [filters]"))
        if !(key in _CONFIG_TABLES)
            if value isa AbstractDict
                throw(ArgumentError("$config_path: unknown table [$key]; filters belong in [filter]"))
            elseif value isa AbstractVector && any(v -> v isa AbstractDict, value)
                throw(ArgumentError("$config_path: unknown array of tables [[$key]]; filters belong in [filter]"))
            end
            continue
        end
        value isa AbstractDict ||
            throw(ArgumentError("$config_path: [$key] must be a table, not a scalar or array"))
        if key in ("basic", "grid", "options", "center", "modis", "circle")
            is_mapping = key in ("basic", "grid")
            for (name, entry) in value
                # A scalar named "filter" can be a legitimate output variable.
                is_container = entry isa AbstractDict || entry isa AbstractVector
                if name in (_FILTER_SECTIONS..., "filters", "fitler") && (!is_mapping || is_container)
                    throw(ArgumentError("$config_path: [$key.$name] is not a filter section; use top-level [filter]"))
                end
                if is_mapping && is_container
                    throw(ArgumentError("$config_path: [$key] entry $(repr(name)) must be a variable path, not a table or array"))
                end
            end
        end
    end
    nothing
end

function _parse_filters(d, config_path)
    filters = FilterRule[]
    for (variable, expr) in _filter_table(d, "filter", config_path)
        try
            push!(filters, _parse_filter_expr(variable, expr))
        catch e
            e isa ArgumentError || rethrow()
            throw(ArgumentError("$config_path: [filter] $(e.msg)"))
        end
    end
    # Legacy JSON tables accept numeric bounds, without string operators.
    for (section, op) in (("filter_gt", :gt), ("filter_lt", :lt), ("filter_eq", :eq))
        for (variable, value) in _filter_table(d, section, config_path)
            try
                _check_filter_path(variable)
                push!(filters, FilterRule(variable, op, _parse_filter_number(value)))
            catch e
                e isa ArgumentError || rethrow()
                throw(ArgumentError("$config_path: [$section] $(repr(variable)) = $(repr(value)): $(e.msg)"))
            end
        end
    end
    filters
end

const _FILTER_OPERATORS = Dict("<" => :lt, "<=" => :le, ">" => :gt, ">=" => :ge, "==" => :eq)
const _FILTER_OPERATOR_TEXT = Dict(op => text for (text, op) in _FILTER_OPERATORS)
const _FILTER_NUMBER = raw"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
const _FILTER_RANGE = Regex(raw"\A(" * _FILTER_NUMBER *
    raw")\s*(<=?)\s*x\s*(<=?)\s*(" * _FILTER_NUMBER * raw")\z")
const _FILTER_COMPARISON = Regex(raw"\A(?:x\s*)?(<=?|>=?|==)\s*(" *
    _FILTER_NUMBER * raw")\z")
const _FILTER_EQUALITY = Regex(raw"\A" * _FILTER_NUMBER * raw"\z")

function _check_filter_path(variable)
    # Accept an optional leading slash, but not empty groups or a trailing slash.
    path = startswith(variable, '/') ? chop(variable; head=1, tail=0) : variable
    any(isempty ∘ strip, split(path, '/')) &&
        throw(ArgumentError("expected a NetCDF variable path like \"Metadata/MeasurementMode\""))
    nothing
end

function _parse_filter_number(value)
    number = if value isa AbstractString
        tryparse(Float64, value)
    elseif value isa Real && !(value isa Bool)
        Float64(value)
    else
        nothing
    end
    number !== nothing && isfinite(number) ||
        throw(ArgumentError("expected a finite numeric bound"))
    number
end

"""
    _parse_filter_expr(variable, expr) -> FilterRule

Parse a quoted comparison or range, or a numeric equality shorthand. Only the
literal `x` denotes the value being filtered. This parser never evaluates code.
"""
function _parse_filter_expr(variable::String, expr)::FilterRule
    try
        _check_filter_path(variable)
        if expr isa Real && !(expr isa Bool)
            return FilterRule(variable, :eq, _parse_filter_number(expr))
        end
        expr isa AbstractString ||
            throw(ArgumentError("expected a quoted comparison or numeric equality"))
        s = replace(strip(expr), '≤' => "<=", '≥' => ">=", '−' => "-")
        m = match(_FILTER_RANGE, s)
        if m !== nothing
            return FilterRule(variable, :between, _FilterBound(_parse_filter_number(m[1]), m[2] == "<="),
                              _FilterBound(_parse_filter_number(m[4]), m[3] == "<="))
        end
        m = match(_FILTER_COMPARISON, s)
        if m !== nothing
            return FilterRule(variable, _FILTER_OPERATORS[m[1]], _parse_filter_number(m[2]))
        end
        occursin(_FILTER_EQUALITY, s) &&
            return FilterRule(variable, :eq, _parse_filter_number(s))
        throw(ArgumentError("expected a comparison like \"<= 1\" or a range like \"0 <= x < 2\"; use x for the value"))
    catch e
        e isa ArgumentError || rethrow()
        throw(ArgumentError("$(repr(variable)) = $(repr(expr)): $(e.msg)"))
    end
end
