@inline function _passes_quality_filter(value, rule::FilterRule)
    (ismissing(value) || !isfinite(value)) && return false
    _passes_lower(value, rule.lower) && _passes_upper(value, rule.upper)
end

@inline _passes_lower(value, ::Nothing) = true
@inline _passes_upper(value, ::Nothing) = true
@inline _passes_lower(value, bound::_FilterBound) =
    bound.inclusive ? bound.value <= value : bound.value < value
@inline _passes_upper(value, bound::_FilterBound) =
    bound.inclusive ? value <= bound.value : value < bound.value

_quality_decoder(rule) = (raw, fill, missing_values, scale, offset) ->
    _quality_mask(raw, fill, missing_values, scale, offset, rule)

_storage_bound(::Type, bound) = bound
_storage_bound(::Type{T}, bound::_FilterBound) where {T<:AbstractFloat} =
    _FilterBound(T(bound.value), bound.inclusive)

function _quality_mask(raw, fill, missing_values, ::Nothing, ::Nothing, rule)
    lower = _storage_bound(eltype(raw), rule.lower)
    upper = _storage_bound(eltype(raw), rule.upper)
    map(raw) do x
        isfinite(x) && !_is_storage_missing(x, fill, missing_values) &&
            _passes_lower(x, lower) && _passes_upper(x, upper)
    end
end

# CF-packed values are compared in physical units. A decoded value counts as
# equal to the bound when they differ by no more than the rounding of the stored
# numbers to their types: half an ULP of a floating-point stored value (times
# |scale|), of `scale_factor` (times |code|), of `add_offset` and of the bound,
# plus the Float64 evaluation. Decimal bounds thus keep their meaning: with
# `scale_factor = 0.01f0`, code 70 passes `>= 0.7` and `== 0.7`. For integer
# codes the tolerance stays below half the code spacing, so neighbouring codes
# never merge.
const _PACKED_CODE_SPACING_FRACTION = 0.49

# Half an ULP of a number stored in its type. An integer-valued attribute that its
# type stores exactly (spacing below 1) is taken as the exact intended value.
_half_ulp(x::AbstractFloat) = Float64(eps(x)) / 2
_half_ulp(::Integer) = 0.0
_attribute_half_ulp(x::AbstractFloat) = isinteger(x) && eps(x) < 1 ? 0.0 : _half_ulp(x)
_attribute_half_ulp(::Integer) = 0.0

_code_spacing_cap(::Integer, scale) = _PACKED_CODE_SPACING_FRACTION * abs(Float64(scale))
_code_spacing_cap(::AbstractFloat, scale) = Inf

function _packed_tolerance(x, value, scale, offset, bound)
    tol = _half_ulp(x) * abs(Float64(scale)) + _attribute_half_ulp(scale) * abs(Float64(x)) +
          _attribute_half_ulp(offset) + _half_ulp(Float64(bound)) + eps(abs(value))
    min(tol, _code_spacing_cap(x, scale))
end

@inline _passes_packed_lower(value, tol, ::Nothing) = true
@inline _passes_packed_upper(value, tol, ::Nothing) = true
# Compare the difference (exact by Sterbenz near the bound) rather than a shifted
# bound, which would round outward by another ULP.
@inline _passes_packed_lower(value, tol, b::_FilterBound) =
    b.inclusive ? value - b.value >= -tol : value - b.value > tol
@inline _passes_packed_upper(value, tol, b::_FilterBound) =
    b.inclusive ? value - b.value <= tol : value - b.value < -tol

_bound_value(::Nothing) = 0.0
_bound_value(b::_FilterBound) = b.value

function _quality_mask(raw, fill, missing_values, scale, offset, rule)
    T = _packing_type(raw, scale, offset)
    scale = something(scale, 1)
    offset = something(offset, 0)
    lower, upper = rule.lower, rule.upper
    if iszero(scale) || !isfinite(scale) || !isfinite(offset)
        lo, hi = _storage_bound(T, lower), _storage_bound(T, upper)
        return map(raw) do x
            value = _unpacked_value(x, scale, offset, T)
            !_is_storage_missing(x, fill, missing_values) && isfinite(value) &&
                _passes_lower(value, lo) && _passes_upper(value, hi)
        end
    end
    map(raw) do x
        _is_storage_missing(x, fill, missing_values) && return false
        isfinite(_unpacked_value(x, scale, offset, T)) || return false
        value = fma(Float64(x), Float64(scale), Float64(offset)) # one rounding on every target
        tol_lo = _packed_tolerance(x, value, scale, offset, _bound_value(lower))
        tol_hi = _packed_tolerance(x, value, scale, offset, _bound_value(upper))
        _passes_packed_lower(value, tol_lo, lower) && _passes_packed_upper(value, tol_hi, upper)
    end
end

function _spatial_mask(spec::RectangularGridSpec, lat_bounds, lon_bounds)
    min_lat = minimum(lat_bounds, dims=2)
    max_lat = maximum(lat_bounds, dims=2)
    min_lon = minimum(lon_bounds, dims=2)
    max_lon = maximum(lon_bounds, dims=2)

    # Add the criteria so missing coordinates propagate even when another
    # spatial or quality criterion fails.
    ((min_lat[:, 1] .> spec.lat_min) .+
     (max_lat[:, 1] .< spec.lat_max) .+
     (min_lon[:, 1] .> spec.lon_min) .+
     (max_lon[:, 1] .< spec.lon_max) .+
     ((max_lon[:, 1] .- min_lon[:, 1]) .< 50)) .== 5
end

_spatial_mask(::AbstractSphericalGridSpec, lat_bounds, lon_bounds) = trues(size(lat_bounds, 1))

_combine_quality(spatial::Bool, quality::Bool) = spatial & quality
_combine_quality(::Missing, ::Bool) = missing

# Length alone cannot distinguish two differently ordered swath axes. Use
# product dimension names when comparable; aliases and singleton axes are common.
_non_singleton_dimensions(var; skip=nothing) =
    [String(name) for (i, name) in enumerate(dimnames(var)) if i != skip && size(var, i) != 1]

function _check_filter_dimensions(var, path, reference)
    reference === nothing && return nothing
    dims = _non_singleton_dimensions(var)
    if dims != reference && length(dims) == length(reference) && Set(dims) == Set(reference)
        throw(DimensionMismatch("Filter variable '$path' has sounding axes $dims, " *
                                "but geolocation uses $reference; align the axes before gridding"))
    end
    nothing
end

"""
    apply_filters(dataset, config, lat_bounds, lon_bounds, grid_spec) -> Vector{Int}

Return the indices of pixels passing all configured quality filters. Rectangular
grids also require all four footprint corners strictly inside the domain and a
longitude span below 50°. Spherical grids cover the entire sphere, including
dateline and polar footprints. Input preparation checks their coordinate validity
before accumulation.
"""
function apply_filters(dataset, config::DataSourceConfig,
                       lat_bounds::AbstractMatrix, lon_bounds::AbstractMatrix,
                       spec::AbstractGridSpec; sounding_dimensions=nothing)::Vector{Int}
    mask = _spatial_mask(spec, lat_bounds, lon_bounds)
    for rule in config.filters
        var = _nc_variable(dataset, rule.variable)
        _check_filter_dimensions(var, rule.variable, sounding_dimensions)
        data = _read_numeric_array(var, _quality_decoder(rule))
        ndims(data) > 0 && length(data) == length(mask) ||
            throw(DimensionMismatch("Filter variable '$(rule.variable)' has shape $(size(data)); " *
                                    "expected one value per sounding ($(length(mask)) values)"))
        mask .= _combine_quality.(mask, vec(data))
    end
    findall(mask)
end

"""
    apply_center_filters(lat, lon, grid_spec::RectangularGridSpec) -> Vector{CartesianIndex}

Apply spatial bounding box filter for center-coordinate gridding (no footprint bounds).
Returns CartesianIndices of pixels within the grid bounds.
"""
function apply_center_filters(lat::AbstractArray, lon::AbstractArray,
                              grid_spec::RectangularGridSpec)
    findall((lat .> grid_spec.lat_min) .& (lat .< grid_spec.lat_max) .&
            (lon .> grid_spec.lon_min) .& (lon .< grid_spec.lon_max))
end
