struct _FilterBound{T<:AbstractFloat}
    value::T
    inclusive::Bool
end

"""
    FilterRule

A single filter condition for a NetCDF variable.

# Fields
- `variable`: Path to the NetCDF variable (may include group separators `/`)
- `op`: Operation — `:lt`, `:le`, `:gt`, `:ge`, `:eq`, `:between`
- `lo`: Lower bound (threshold for `:gt`/`:lt`/`:eq`, low end for `:between`)
- `hi`: Upper bound (only used for `:between`)

# Config syntax (TOML `[filter]` section)
```toml
[filter]
"solar_zenith_angle" = "< 80"         # less than
"qa_value" = "> 0.5"                  # greater than
"mode" = "== 1"                       # equality
"methane" = "1600 <= x < 2200"        # range with independent endpoints
```
"""
struct FilterRule
    variable::String
    op::Symbol
    lower::Union{Nothing,_FilterBound{Float64}}
    upper::Union{Nothing,_FilterBound{Float64}}

    function FilterRule(variable::String, op::Symbol,
                        lower::Union{Nothing,_FilterBound{Float64}},
                        upper::Union{Nothing,_FilterBound{Float64}})
        if op === :between
            lower !== nothing && upper !== nothing ||
                throw(ArgumentError("A range requires two filter bounds"))
            (lower.value < upper.value ||
             (lower.value == upper.value && lower.inclusive && upper.inclusive)) ||
                throw(ArgumentError("Empty or inverted filter range for '$variable'"))
        elseif op in (:lt, :le)
            lower === nothing && upper !== nothing && upper.inclusive == (op === :le) ||
                throw(ArgumentError("$op requires only a matching upper filter bound"))
        elseif op in (:gt, :ge)
            upper === nothing && lower !== nothing && lower.inclusive == (op === :ge) ||
                throw(ArgumentError("$op requires only a matching lower filter bound"))
        elseif op === :eq
            lower !== nothing && upper !== nothing && lower.inclusive && upper.inclusive &&
                lower.value == upper.value || throw(ArgumentError("Equality requires one inclusive value"))
        else
            throw(ArgumentError("Unknown filter operator '$op'"))
        end
        all(b -> b === nothing || isfinite(b.value), (lower, upper)) ||
            throw(ArgumentError("Filter bounds must be finite"))
        new(variable, op, lower, upper)
    end
end

function FilterRule(variable::String, op::Symbol, value::Real)
    bound = _FilterBound(Float64(value), op in (:le, :ge, :eq))
    op in (:lt, :le) && return FilterRule(variable, op, nothing, bound)
    op in (:gt, :ge) && return FilterRule(variable, op, bound, nothing)
    op === :eq && return FilterRule(variable, op, bound, bound)
    op === :between && throw(ArgumentError("A range requires an upper filter bound"))
    throw(ArgumentError("Unknown filter operator '$op'"))
end

function FilterRule(variable::String, op::Symbol, lo::Real, hi::Real)
    op === :between || throw(ArgumentError("An upper filter bound is only accepted for ranges"))
    FilterRule(variable, op, _FilterBound(Float64(lo), false), _FilterBound(Float64(hi), false))
end

function Base.getproperty(rule::FilterRule, name::Symbol)
    name === :lo && return something(rule.lower, rule.upper).value
    name === :hi && return rule.op === :between ? rule.upper.value : NaN
    getfield(rule, name)
end

Base.propertynames(::FilterRule, private::Bool=false) =
    private ? (:variable, :op, :lo, :hi, :lower, :upper) : (:variable, :op, :lo, :hi)

"""Policy for screening the values of a sounding."""
abstract type AbstractVariableMasks end

"""Keep soundings with finite values in every requested variable."""
struct SharedMasks <: AbstractVariableMasks end

"""Accumulate each requested variable using only its own finite values."""
struct IndependentMasks <: AbstractVariableMasks end

# A weight layout that does not match the policy must fail, not be mis-indexed.
# Data arrays are `(spatial..., variable)`; shared weights omit the variable axis.
_check_mask_layout(::SharedMasks, data, weights) =
    ndims(weights) == ndims(data) - 1 ||
        throw(ArgumentError("Shared masks need one weight array without a variable axis"))
_check_mask_layout(::IndependentMasks, data, weights) =
    size(weights) == size(data) ||
        throw(ArgumentError("Independent masks need one weight array per variable"))

_parse_variable_masks(masks::AbstractVariableMasks) = masks
_parse_variable_masks(masks) = throw(ArgumentError("variable_masks must be shared or independent"))
function _parse_variable_masks(masks::AbstractString)
    masks == "shared" && return SharedMasks()
    masks == "independent" && return IndependentMasks()
    throw(ArgumentError("variable_masks must be shared or independent"))
end

_variable_masks(options::AbstractDict, override=nothing) =
    _parse_variable_masks(override === nothing ? get(options, "variable_masks", SharedMasks()) : override)
_mask_policy_name(::SharedMasks) = "shared"
_mask_policy_name(::IndependentMasks) = "independent"

_weight_shape(::SharedMasks, shape, n_vars) = shape
_weight_shape(::IndependentMasks, shape, n_vars) = (shape..., n_vars)
_weight_slice(::SharedMasks, weights, v) = weights
_weight_slice(::IndependentMasks, weights, v) = view(weights, :, :, v)
@inline _weight_index(::SharedMasks, cell, index) = cell
@inline _weight_index(::IndependentMasks, cell, index) = index

_spatial_shape(a) = (size(a, 1), size(a, 2))
_spatial_length(a) = size(a, 1) * size(a, 2)

abstract type AbstractDerivedOperation end
struct Identity <: AbstractDerivedOperation end
struct Product <: AbstractDerivedOperation end

struct DerivedVariable
    operation::AbstractDerivedOperation
    inputs::Vector{String}
    valid_with::Vector{String}
end

DerivedVariable(operation::AbstractDerivedOperation, inputs::Vector{String}) =
    DerivedVariable(operation, inputs, String[])

Base.:(==)(a::DerivedVariable, b::DerivedVariable) =
    a.operation == b.operation && a.inputs == b.inputs && a.valid_with == b.valid_with
Base.hash(d::DerivedVariable, h::UInt) =
    hash(d.valid_with, hash(d.inputs, hash(d.operation, hash(:DerivedVariable, h))))

_derived_paths(derived::DerivedVariable) = Iterators.flatten((derived.inputs, derived.valid_with))

"""
    DataSourceConfig

Configuration loaded from a TOML/JSON file that defines a satellite data source.

# Fields
- `basic`: Maps internal keys (`"lat"`, `"lon"`, `"lat_bnd"`, `"lon_bnd"`, `"radius"`) to variable paths in the NetCDF files
- `grid_vars`: Ordered mapping of output variable names to input variable paths (all will be gridded)
- `filters`: Quality filter rules parsed from `[filter]` section
- `file_pattern`: Glob pattern with YYYY/MM/DD/DOY placeholders for finding input files
- `folder`: Root folder for input data (may also contain YYYY/MM/DD placeholders)
- `options`: Processing settings plus nested `[output]` storage and `[metadata]` selection tables
- `derived`: Ordered mapping of additional outputs to per-observation operations
"""
struct DataSourceConfig
    basic::Dict{String,String}
    grid_vars::OrderedDict{String,String}
    filters::Vector{FilterRule}
    file_pattern::String
    folder::String
    options::Dict{String,Any}
    derived::OrderedDict{String,DerivedVariable}
end

DataSourceConfig(basic, grid_vars, filters, file_pattern, folder,
                 options=Dict{String,Any}()) =
    DataSourceConfig(basic, grid_vars, filters, file_pattern, folder, options,
                     OrderedDict{String,DerivedVariable}())

_output_variables(config::DataSourceConfig) = vcat(collect(keys(config.grid_vars)), collect(keys(config.derived)))

# Output APIs also accept the name-to-path dictionaries used by existing callers.
_output_names(vars::AbstractDict) = keys(vars)
_output_names(names) = names

# The output-grid geometry types (`AbstractGridSpec`, `RectangularGridSpec`,
# `GridSpec` alias) and their dispatch interface live in `grid_spec.jl`. The
# top-level `SatelliteGridding.jl` includes that file immediately after this
# one so the configuration / metadata records above stay independent of the
# grid-extensibility surface.

"""
    TimeSpec

Specification of the temporal gridding parameters.

Two temporal modes are supported:

- **Tiled (default):** snapshots are spaced by `time_step`; each snapshot averages a
  forward window `[d, d + time_step·oversample_temporal − 1 day]`. With
  `oversample_temporal == 1` the windows tile with no overlap.
- **Rolling mean:** set `sample_step` and `window_halfwidth_days`. Snapshots are spaced
  by `sample_step` and each averages a *centered* window `[c − N, c + N]` (N =
  `window_halfwidth_days`). When `2N+1 > sample_step` the windows overlap, smoothing the
  temporal evolution. Each calendar day is gridded only once and reused across
  overlapping windows (in-memory day cache). `time_step`/`oversample_temporal` are
  ignored in this mode.

# Fields
- `start_date`, `stop_date`: Date range of snapshot centers
- `time_step`: Tiled-mode bin size (`Dates.Day` or `Dates.Month`)
- `oversample_temporal`: Tiled-mode window multiplier (>1 gives moving-average-like behavior)
- `sample_step`: Rolling-mode snapshot spacing (`Dates.Day`), or `nothing` for tiled mode
- `window_halfwidth_days`: Rolling-mode half-width N (days), or `nothing` for tiled mode
"""
struct TimeSpec
    start_date::DateTime
    stop_date::DateTime
    time_step::Union{Dates.Day,Dates.Month}
    oversample_temporal::Float32
    sample_step::Union{Nothing,Dates.Day}
    window_halfwidth_days::Union{Nothing,Int}
end

"""
    TimeSpec(start_date, stop_date, time_step; oversample_temporal=1.0f0,
             sample_step=nothing, window_halfwidth_days=nothing)

Construct a `TimeSpec`. Pass both `sample_step` and `window_halfwidth_days` to enable
rolling-mean mode; pass neither for the default tiled mode.
"""
function TimeSpec(start_date::DateTime, stop_date::DateTime,
                  time_step::Union{Dates.Day,Dates.Month};
                  oversample_temporal::Float32=1.0f0,
                  sample_step::Union{Nothing,Dates.Day}=nothing,
                  window_halfwidth_days::Union{Nothing,Int}=nothing)
    (sample_step === nothing) == (window_halfwidth_days === nothing) ||
        error("Rolling mean requires both sample_step and window_halfwidth_days, or neither.")
    if window_halfwidth_days !== nothing && window_halfwidth_days < 0
        error("window_halfwidth_days must be ≥ 0; got $window_halfwidth_days.")
    end
    TimeSpec(start_date, stop_date, time_step, oversample_temporal,
             sample_step, window_halfwidth_days)
end

"""
    is_rolling(ts::TimeSpec) -> Bool

True when `ts` is configured for centered rolling-mean gridding.
"""
is_rolling(ts::TimeSpec) = ts.sample_step !== nothing

"""
    AbstractGriddingMethod

Dispatch marker for choosing how observations are mapped onto the output grid.
Use [`SubpixelGridding`](@ref) for footprint-aware oversampling,
[`CircularFootprintGridding`](@ref) for circular or near-circular footprints,
[`CenterPointGridding`](@ref) for fast center-coordinate binning, and
[`ExactIntersectionGridding`](@ref) as the future exact geometry hook.
"""
abstract type AbstractGriddingMethod end

"""Largest explicit footprint oversampling factor per side (1024)."""
const N_OVERRIDE_MAX = 1024

"""Target number of rectangular sub-pixel samples per cell width."""
const RECT_OVERSAMPLE_PER_CELL = 3

"""Largest per-side subdivision factor used to expand a wide rectangular quad."""
const RECT_WIDE_OVERSAMPLE_MAX = 256

const _N_OVERSAMPLE_ERROR = "n_oversample must be an integer in 1:$N_OVERRIDE_MAX or nothing"

_validate_n_oversample(::Nothing, message=_N_OVERSAMPLE_ERROR) = nothing
function _validate_n_oversample(n, message=_N_OVERSAMPLE_ERROR)
    n isa Integer && !(n isa Bool) && 0 < n <= N_OVERRIDE_MAX ||
        throw(ArgumentError(message))
    return Int(n)
end

"""
    SubpixelGridding(; n_oversample=nothing)

Footprint-aware gridding by sampling an `n × n` grid of subpoints inside each
quadrilateral footprint. Set `n_oversample` to an integer in `1:1024`, or leave it
as `nothing` to use the grid's default. On rectangular grids this sets the minimum
subdivision factor for multi-cell footprints. Single-cell footprints take the
unit-weight fast path. Spherical grids use an explicit factor as a fixed sample count.
"""
struct SubpixelGridding <: AbstractGriddingMethod
    n_oversample::Union{Nothing,Int}

    SubpixelGridding(n_oversample) = new(_validate_n_oversample(n_oversample))
end

SubpixelGridding(; n_oversample=nothing) =
    SubpixelGridding(n_oversample)

"""
    CircularFootprintGridding(; n_oversample=nothing)

Footprint-aware gridding for circular or near-circular footprints described by
a center coordinate and four bounding coordinates (or a radius). Symmetric
latitude and longitude radii are inferred from the farthest corner
(`max |corner - center|` along each axis; `≲ 0.1%` edge weight bias for
GOSAT-like viewing geometry), and an `n × n` grid over the bounding box is
masked to the inferred circle or ellipse. Out-of-grid sub-samples are dropped
without renormalizing remaining weights. An explicit count must be in `1:1024`;
`nothing` keeps the automatic oversampling heuristic.
"""
struct CircularFootprintGridding <: AbstractGriddingMethod
    n_oversample::Union{Nothing,Int}

    CircularFootprintGridding(n_oversample) = new(_validate_n_oversample(n_oversample))
end

CircularFootprintGridding(; n_oversample=nothing) =
    CircularFootprintGridding(n_oversample)

"""
    CenterPointGridding()

Fast center-coordinate gridding. Each observation or pixel contributes to the
single output cell containing its center coordinate.
"""
struct CenterPointGridding <: AbstractGriddingMethod end

"""
    ExactIntersectionGridding()

Reserved method for exact footprint/grid-cell intersection gridding. This is not
implemented yet, but the type keeps the public API open for an exact geometry
backend without changing callers.
"""
struct ExactIntersectionGridding <: AbstractGriddingMethod end
