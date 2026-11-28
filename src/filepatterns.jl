"""
    find_files(pattern::String, folder::String, date::DateTime) -> Vector{String}

Find input files matching the given pattern for a specific date.

Resolves `YYYY`, `YY`, `MM`, `DD`, and `DOY` placeholders in both `pattern` and `folder`,
then globs for matching files. Returns only non-empty files.
"""
function find_files(pattern::String, folder::String, date::DateTime)::Vector{String}
    file_pattern = _resolve_date_placeholders(pattern, date)
    # An existing directory is a literal path. In particular, random temporary
    # directory names can contain DD / MM / YY by coincidence.
    folder_resolved = _resolve_date_folder(folder, date)
    files = glob(file_pattern, folder_resolved)
    filter(files) do file
        st = stat(file)
        isfile(st) && st.size > 0
    end
end

abstract type AbstractInputSource end

"""Discover nonempty input files from a date-templated pattern and folder."""
struct PatternInputSource <: AbstractInputSource
    pattern::String
    folder::String

    function PatternInputSource(pattern::AbstractString, folder::AbstractString)
        isempty(pattern) && throw(ArgumentError("Config missing required 'filePattern' for pattern input"))
        isempty(folder) && throw(ArgumentError("Config missing required 'folder' for pattern input"))
        new(pattern, folder)
    end
end

"""
    FileListInputSource(files)

Assign ordered lists of input paths to UTC days. Keys may be `Date` values or
ISO `YYYY-MM-DD` strings. Relative paths resolve against the working directory.
"""
struct FileListInputSource <: AbstractInputSource
    files::Dict{Date,Vector{String}}

    function FileListInputSource(files::AbstractDict)
        days = Dict{Date,Vector{String}}()
        for (key, paths) in files
            day = _input_day(key)
            haskey(days, day) && throw(ArgumentError("Duplicate file-list day $day"))
            paths isa AbstractVector && all(p -> p isa AbstractString && !isempty(p), paths) ||
                throw(ArgumentError("File list for $day must be an array of nonempty paths"))
            days[day] = String.(paths)
        end
        source = new(days)
        _check_file_list_duplicates(source)
        source
    end
end

_input_day(day::Date) = day
function _input_day(key)
    key isa AbstractString && occursin(r"^\d{4}-\d{2}-\d{2}$", key) ||
        throw(ArgumentError("Invalid file-list day '$key', expected YYYY-MM-DD"))
    Date(key)
end

"""Load a JSON object mapping ISO dates to ordered arrays of input paths."""
function load_file_list(path::AbstractString)
    files = JSON.parsefile(path)
    files isa AbstractDict || throw(ArgumentError("File list must be a JSON object"))
    FileListInputSource(files)
end

_resolve_input_source(config, ::Nothing) = PatternInputSource(config.file_pattern, config.folder)
_resolve_input_source(config, source::AbstractInputSource) = source
_resolve_input_source(config, files::AbstractDict) = _resolve_input_source(config, FileListInputSource(files))
function _file_list_identity(path)
    try
        realpath(path)
    catch err
        # Unavailable entries outside the windows may still be present in the list.
        err isa Union{Base.IOError,SystemError,ArgumentError} || rethrow()
        abspath(path)
    end
end

function _check_file_list_duplicates(source::FileListInputSource)
    seen = Dict{String,Date}()
    for day in sort!(collect(keys(source.files))), path in source.files[day]
        canonical = _file_list_identity(path)
        previous = get(seen, canonical, nothing)
        previous === nothing ||
            throw(ArgumentError("Duplicate file in input list for $previous and $day: $path"))
        seen[canonical] = day
    end
    nothing
end

_window_days(from, to) = (Date(d) for d in from:Dates.Day(1):to)

function _run_input_files(source, windows)
    days = Dict{Date,Vector{String}}()
    for (from, to) in windows, day in _window_days(from, to)
        get!(() -> input_files(source, day), days, day)
    end
    any(paths -> !isempty(paths), values(days)) || _no_input_files(source)
    days
end

function _window_files(days, from, to)
    files = String[]
    for day in _window_days(from, to)
        append!(files, days[day])
    end
    files
end

"""Return the files assigned to the given UTC day in accumulation order."""
input_files(source::PatternInputSource, day) = find_files(source.pattern, source.folder, DateTime(day))

function input_files(source::FileListInputSource, day)
    date = Date(day)
    paths = get(source.files, date, nothing)
    paths === nothing && return String[]
    for path in paths
        st = stat(path)
        isfile(st) || throw(ArgumentError("File listed for $date is missing or is not a regular file: $path"))
        st.size > 0 || throw(ArgumentError("File listed for $date is empty: $path"))
    end
    paths
end

_no_input_files(source::PatternInputSource) =
    error("No input files matched pattern '$(source.pattern)' in folder '$(source.folder)'")
_no_input_files(::FileListInputSource) = error("No input files were listed for the requested days")
_no_input_files(source::AbstractInputSource) = error("No input files found for $(typeof(source))")

function _resolve_date_folder(folder::String, date::DateTime)::String
    isdir(folder) && return folder
    # Only expand the part below the deepest existing directory. A literal
    # parent may itself contain DD, even when its child is a YYYY/DOY template.
    parent = dirname(folder)
    suffix = basename(folder)
    while !isdir(parent) && dirname(parent) != parent
        suffix = joinpath(basename(parent), suffix)
        parent = dirname(parent)
    end
    normpath(joinpath(parent, _resolve_date_placeholders(suffix, date)))
end

"""
    find_files_range(pattern, folder, start_date, end_date) -> Vector{String}

Find files for a date range (inclusive), one day at a time.
"""
function find_files_range(pattern::String, folder::String,
                          start_date::DateTime, end_date::DateTime)::Vector{String}
    input_files(PatternInputSource(pattern, folder), start_date, end_date)
end

function input_files(source::AbstractInputSource, start_date, end_date)::Vector{String}
    files = String[]
    for d in start_date:Dates.Day(1):end_date
        append!(files, input_files(source, Date(d)))
    end
    files
end

function _resolve_date_placeholders(s::String, date::DateTime)::String
    reduce(replace, [
        "YYYY" => lpad(Dates.year(date), 4, "0"),
        "YY"   => lpad(Dates.year(date) % 100, 2, "0"),
        "MM"   => lpad(Dates.month(date), 2, "0"),
        "DD"   => lpad(Dates.day(date), 2, "0"),
        "DOY"  => lpad(Dates.dayofyear(date), 3, "0"),
    ]; init=s)
end
