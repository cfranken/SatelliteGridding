# Zarr v2 daily emit -----------------------------------------------------------
#
# Additive, per-day Zarr v2 store written alongside the NetCDF output, readable
# unchanged by Zarr.jl, xarray/zarr, and zarrita.js. One store grows over time;
# each day is one chunk per array.
#
# Zarr is a SOFT (weak) dependency: the array-creating/writing functions
# (`init_zarr_store`, `write_zarr_day!`) live in the `SatelliteGriddingZarrExt`
# package extension and only become available after `using Zarr`. The pure
# helpers below (layout transform, time index, consolidated metadata, meta.json)
# need no Zarr and always load. The public `init_zarr_store`/`write_zarr_day!`
# here are thin delegators to the extension (mirrors `cuda_backend`/`metal_backend`).
#
# ORDERING CONTRACT (the whole risk of this feature) -----------------------------
# The in-memory grid here is `[lon, lat, var]` with latitude ASCENDING (index 1 =
# −89.5, south) and longitude in [−180,180) (index 1 = −179.5). The store is
# logical `(time, lat, lon)` with latitude DESCENDING (row 0 = +89.5, north) and
# longitude ascending.
#
# KEY FACT: Zarr.jl writes Julia arrays with their dimensions REVERSED in the
# on-disk `.zarray` metadata (with `order:"C"`). A Julia ZArray of shape
# `(NX, NY, NT)` is therefore read by xarray/zarrita as `(NT, NY, NX)` =
# `(time, lat, lon)` — exactly the logical layout we want. So the data arrays are
# CREATED in reversed Julia order `(lon, lat, time)`, and the ONLY per-slice
# transform is flipping latitude south-up → north-up (`to_zarr_slice`, a reverse
# along the lat axis); Zarr.jl's dimension reversal supplies the rest. Nothing is
# ever "fixed" in the browser. The ramp-probe test (test/test_zarr_ordering.jl +
# test/zarr_probe/) enforces this across Julia, Python, and the browser.

# Time axis is pre-allocated to a generous horizon; Zarr only materializes chunks
# that are written, so empty future/past days cost nothing. EPOCH/HORIZON MUST be
# identical across every run that shares one store (they define the time axis).
const ZARR_EPOCH = Date(2021, 1, 1)
const ZARR_HORIZON = Date(2031, 1, 1)

# Dashboard variable registry (label/units/vmin/vmax/cmap/mask) for meta.json.
# Unknown vars fall back to `_default_registry_entry`.
const ZARR_VAR_REGISTRY = Dict{String,Dict{String,Any}}(
    "xco2"     => Dict("label" => "XCO2", "units" => "ppm", "vmin" => 406, "vmax" => 424, "cmap" => "rdylbu_r", "mask" => "none"),
    "xco2_unc" => Dict("label" => "XCO2 uncertainty", "units" => "ppm", "vmin" => 0.2, "vmax" => 1.1, "cmap" => "cividis", "mask" => "none"),
    "sif757"   => Dict("label" => "SIF 757 nm", "units" => "W m-2 sr-1 um-1", "vmin" => 0, "vmax" => 2.2, "cmap" => "viridis", "mask" => "land"),
    "sif771"   => Dict("label" => "SIF 771 nm", "units" => "W m-2 sr-1 um-1", "vmin" => 0, "vmax" => 1.8, "cmap" => "viridis", "mask" => "land"),
    "sifdaily" => Dict("label" => "Daily-mean SIF 757 nm", "units" => "W m-2 sr-1 um-1", "vmin" => 0, "vmax" => 1.6, "cmap" => "magma", "mask" => "land"),
)

_default_registry_entry(v) = Dict{String,Any}(
    "label" => v, "units" => _zarr_units(v), "vmin" => 0, "vmax" => 1,
    "cmap" => "viridis", "mask" => "none")

# Best-effort display units for the dashboard registry in meta.json.
function _zarr_units(v::AbstractString)
    lv = lowercase(v)
    startswith(lv, "xco2") && return "ppm"
    occursin("sif", lv) && return "W m-2 sr-1 um-1"
    return ""
end

"""
    to_zarr_slice(slice_lonlat) -> Matrix

Prepare one in-memory `[lon, lat]` slice (size `(NX, NY)`, latitude ascending /
south-up) for writing as a Zarr `(lon, lat)` Julia slice with latitude DESCENDING
(north-up). This is the single ordering guard: it flips latitude (`reverse` along
dim 2). It does NOT transpose — the data array is created in reversed Julia order
`(lon, lat, time)` so Zarr.jl's dimension reversal makes xarray/zarrita read it as
`(time, lat, lon)`. Result is `(NX, NY)` with column 0 (lat) at +89.5.
"""
to_zarr_slice(slice_lonlat::AbstractMatrix) = reverse(slice_lonlat; dims = 2)

# Absolute, date-based time index (1-based) → identical across runs and re-runs,
# which is what makes per-day writes idempotent and date-parallel-safe.
zarr_time_index(date, epoch::Date = ZARR_EPOCH) = Dates.value(Date(date) - epoch) + 1

# True if a Zarr array `name` already exists under the store at `path`.
_zarr_array_exists(path, name) = isfile(joinpath(path, name, ".zarray"))

_validate_zarr_grid(::Union{RectangularGridSpec,CubedSphereGridSpec}) = nothing
_validate_zarr_grid(spec::AbstractGridSpec) =
    error("Zarr output requires a rectangular or cubed-sphere grid. Got $(typeof(spec)).")

_validate_zarr_meta_grid(::RectangularGridSpec) = nothing
_validate_zarr_meta_grid(spec::AbstractGridSpec) =
    error("Zarr output requires a rectangular lat/lon grid for the dashboard meta.json. Got $(typeof(spec)).")

_validate_zarr_output(spec, options) = _validate_zarr_output(spec, options, SharedMasks())
_validate_zarr_output(spec, options, ::IndependentMasks) = _validate_zarr_grid(spec)
_validate_zarr_meta_masks(::SharedMasks) = nothing
_validate_zarr_meta_masks(::IndependentMasks) =
    throw(ArgumentError("Dashboard Zarr metadata requires shared variable masks"))

function _validate_zarr_output(spec, options::NetCDFOptions, ::SharedMasks)
    isempty(options.statistics) ||
        throw(ArgumentError("Zarr output does not support output.statistics; use NetCDF"))
    _validate_zarr_grid(spec)
    options isa NetCDFOptions{Float64} &&
        throw(ArgumentError("Zarr output requires output.precision = \"float32\""))
    nothing
end

"""
    init_zarr_store(path, grid_spec, grid_vars; epoch, horizon, compute_std) -> ZGroup

Open-or-create the Zarr v2 store at `path` and ensure it has the arrays for every
variable in `grid_vars`. Additive: an existing store is opened and only the arrays
it lacks are created, so several gridding runs (e.g. SIF and XCO2) can write their
own variables into one combined store.

Requires `using Zarr` (provided by the `SatelliteGriddingZarrExt` extension).
"""
function init_zarr_store(path::AbstractString, spec::AbstractGridSpec, grid_vars; kwargs...)
    _validate_zarr_grid(spec)
    ext = Base.get_extension(@__MODULE__, :SatelliteGriddingZarrExt)
    ext === nothing &&
        error("Zarr daily emit requires Zarr.jl. Run `using Zarr` to load the SatelliteGriddingZarrExt extension (add Zarr to your environment first).")
    # invokelatest so it works even when Zarr was loaded at runtime (newer world age),
    # e.g. bin/grid.jl's `@eval using Zarr` when --zarrOut is set.
    Base.invokelatest(ext.init_zarr_store, path, spec, grid_vars; kwargs...)
end

"""
    write_zarr_day!(g, date, grid_data, grid_std, grid_weights, grid_vars, compute_std; epoch)

Write one day's gridded fields into the store `g` (the group returned by
[`init_zarr_store`](@ref)) at the absolute time index for `date`. `grid_data`,
`grid_std` are `[lon, lat, var]` (`grid_std` may be `nothing` for mean-only writes);
shared weights have shape `[lon, lat]`. Shared-mask writes store the mean,
the rounded `Int16` weight, and, when requested, the standard error `std / √n`.
Independent weights have shape `[lon, lat, var]`. Independent-mask writes store
the mean, fractional weight sum, optional overlap statistics, and optional
population standard deviation. Pass the same `output_options` used to
initialize the store. The destination array metadata identifies the mask policy
when `variable_masks` is omitted.

Requires `using Zarr` (provided by the `SatelliteGriddingZarrExt` extension).
"""
function write_zarr_day!(args...; kwargs...)
    ext = Base.get_extension(@__MODULE__, :SatelliteGriddingZarrExt)
    ext === nothing &&
        error("Zarr daily emit requires Zarr.jl. Run `using Zarr` to load the SatelliteGriddingZarrExt extension (add Zarr to your environment first).")
    Base.invokelatest(ext.write_zarr_day!, args...; kwargs...)
end

"""
    consolidate_zarr!(path)

Regenerate consolidated metadata (`.zmetadata`) so the browser fetches all store
metadata in one request. Pure Julia (no Zarr needed): walk the store and embed
every `.zgroup`, `.zarray`, and `.zattrs`.
"""
function consolidate_zarr!(path::AbstractString)
    meta = Dict{String,Any}()
    for (root, _, files) in walkdir(path)
        for f in files
            if f in (".zgroup", ".zarray", ".zattrs")
                rel = replace(relpath(joinpath(root, f), path), '\\' => '/')
                meta[rel] = JSON.parsefile(joinpath(root, f))
            end
        end
    end
    open(joinpath(path, ".zmetadata"), "w") do io
        JSON.print(io, Dict("zarr_consolidated_format" => 1, "metadata" => meta))
    end
    return path
end

# Zarr output is additive and may combine independent SIF / XCO2 runs. Keep
# provenance per output variable so one product cannot overwrite another's.
_zarr_deviation_name(::SharedMasks, name) = name * "_sem"
_zarr_deviation_name(::IndependentMasks, name) = name * _STD_SUFFIX
_zarr_matching_deviation(::SharedMasks, attrs, name) = true
_zarr_matching_deviation(::IndependentMasks, attrs, name) =
    get(attrs, _STATISTIC_ROLE, nothing) == "population_std" &&
    get(attrs, _STATISTIC_MEAN, nothing) == name

function _record_rect_oversample_skips!(provenance, window, source_files, skipped)
    skipped === nothing && return nothing
    key = "rectangular_oversample_skip_runs"
    runs = get(provenance, key, Any[])
    matching = findall(runs) do run
        all(get(run, field, nothing) == value for (field, value) in window) ||
            (source_files !== nothing && get(run, "input_file_list", nothing) == source_files)
    end
    record = merge(window, Dict("count" => skipped))
    if isempty(matching)
        skipped == 0 && return nothing
        push!(runs, record)
    else
        runs[first(matching)] = record
        deleteat!(runs, matching[2:end])
    end
    provenance[key] = runs
    nothing
end

# Like consolidate_zarr!, this helper needs no Zarr package dependency.
function _write_zarr_provenance!(path, config::DataSourceConfig, metadata::InputMetadata, command, masks,
                                 min_weight, compute_std, input_date_range)
    policy = _mask_policy_name(masks)
    globals_file = joinpath(path, ".zattrs")
    globals = isfile(globals_file) ? JSON.parsefile(globals_file) : Dict{String,Any}()
    # The root describes the most recent run. Additive stores may combine products.
    globals["variable_masks"] = policy
    globals["min_weight"] = min_weight
    open(globals_file, "w") do io
        JSON.print(io, globals)
    end
    software = _software_provenance()
    source_files = metadata.input_file_list === nothing ? nothing : JSON.parse(metadata.input_file_list)
    skipped = metadata.rectangular_oversample_skipped
    start_date, stop_date = input_date_range
    for name in _output_variables(config)
        file = joinpath(path, name, ".zattrs")
        attrs = JSON.parsefile(file)
        provenance = get!(attrs, "processing_provenance", Dict{String,Any}())
        history = get!(provenance, "software", Any[])
        software in history || push!(history, software)
        for (key, current) in (("source_versions", metadata.versions),
                               ("source_metadata", metadata.attributes))
            saved = get!(provenance, key, Dict{String,Any}())
            for (selector, entries) in current
                existing = get!(saved, selector, Any[])
                for value in entries
                    any(x -> isequal(x, value), existing) || push!(existing, value)
                end
            end
        end
        versions = get!(provenance, "satellite_product_versions", Any[])
        for version in sort!(collect(metadata.product_versions))
            version in versions || push!(versions, version)
        end
        command === nothing || (provenance["last_command"] = command)
        provenance["variable_masks"] = policy
        provenance["min_weight"] = min_weight
        provenance["filters"] = [_format_filter_rule(r) for r in config.filters]
        derived = get(config.derived, name, nothing)
        if derived !== nothing && !isempty(derived.valid_with)
            provenance["valid_with"] = copy(derived.valid_with)
        else
            delete!(provenance, "valid_with")
        end
        window = if source_files === nothing
            Dict("start_date" => string(start_date), "stop_date" => string(stop_date))
        else
            lists = get!(provenance, "input_file_lists", Any[])
            index = findfirst(==(source_files), lists)
            index === nothing && (index = length(push!(lists, source_files)))
            Dict("input_file_list_index" => index)
        end
        _record_rect_oversample_skips!(provenance, window, source_files, skipped)
        variable_attributes = get(metadata.variable_attributes, name, nothing)
        # Units are replaced only by a run that knows them, so an additive store keeps
        # units an earlier run wrote (the store itself no longer guesses them).
        for key in _SOURCE_STORAGE_ATTRIBUTES
            pop!(attrs, key, nothing)
        end
        pop!(attrs, _DERIVED_VALID_WITH, nothing)
        variable_attributes === nothing || merge!(attrs, variable_attributes)
        open(file, "w") do io
            JSON.print(io, attrs)
        end
        std_file = joinpath(path, _zarr_deviation_name(masks, name), ".zattrs")
        if compute_std && isfile(std_file)
            std = JSON.parsefile(std_file)
            if _zarr_matching_deviation(masks, std, name)
                units = _standard_deviation_units(metadata, name)
                units === nothing || (std["units"] = units)
                open(std_file, "w") do io
                    JSON.print(io, std)
                end
            end
        end
    end
    nothing
end

"""
    write_zarr_meta_json(webdir, grid_spec, grid_vars; epoch, registry)

Emit/merge `meta.json` (grid definition + per-variable dashboard registry) into
`webdir`. Additive: an existing `meta.json` is read and its `variables` are merged,
so the SIF and XCO2 runs both contribute their variables to one registry. Pure
Julia (no Zarr needed).
"""
function write_zarr_meta_json(webdir::AbstractString, grid_spec::RectangularGridSpec,
                              grid_vars; epoch::Date = ZARR_EPOCH,
                              registry = ZARR_VAR_REGISTRY)
    isdir(webdir) || mkpath(webdir)
    path = joinpath(webdir, "meta.json")

    variables = Dict{String,Any}()
    if isfile(path)
        prev = JSON.parsefile(path)
        haskey(prev, "variables") && merge!(variables, Dict{String,Any}(prev["variables"]))
    end
    for v in _output_names(grid_vars)
        variables[v] = get(registry, v, _default_registry_entry(v))
    end

    doc = Dict(
        "grid" => Dict("nx" => length(grid_spec.lon), "ny" => length(grid_spec.lat),
                       "lat0" => grid_spec.lat_max, "lon0" => grid_spec.lon_min,
                       "dLat" => grid_spec.dlat, "dLon" => grid_spec.dlon),
        "epoch" => string(epoch),
        "variables" => variables,
    )
    open(path, "w") do io
        JSON.print(io, doc)
    end
    return path
end

function write_zarr_meta_json(webdir::AbstractString, spec::AbstractGridSpec, grid_vars; kwargs...)
    _validate_zarr_meta_grid(spec)
end
