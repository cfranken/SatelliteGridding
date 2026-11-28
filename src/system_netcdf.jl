const _SYSTEM_NETCDF_LIB = Ref{Union{Nothing,String}}(nothing)
const _SYSTEM_NETCDF_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)
const _SYSTEM_NETCDF_CHECKED = Ref(false)

const _NC_NOWRITE = Cint(0)
const _NC_BYTE = Cint(1)
const _NC_CHAR = Cint(2)
const _NC_STRING = Cint(12)
const _NC_SHORT = Cint(3)
const _NC_INT = Cint(4)
const _NC_FLOAT = Cint(5)
const _NC_DOUBLE = Cint(6)
const _NC_UBYTE = Cint(7)
const _NC_USHORT = Cint(8)
const _NC_UINT = Cint(9)
const _NC_INT64 = Cint(10)
const _NC_UINT64 = Cint(11)
const _NC_ENOTATT = Cint(-43)  # netcdf.h status for a missing attribute
const _NC_FORMATX_NC_HDF4 = Cint(3)  # netcdf.h extended format identifier

function _system_netcdf_lib()
    if !_SYSTEM_NETCDF_CHECKED[]
        lib = Libdl.find_library(["libnetcdf"],
                                 ["/lib64", "/usr/lib64",
                                  "/usr/lib/x86_64-linux-gnu", "/usr/lib"])
        _SYSTEM_NETCDF_LIB[] = isempty(lib) ? nothing : lib
        _SYSTEM_NETCDF_CHECKED[] = true
    end
    _SYSTEM_NETCDF_LIB[]
end

function _system_netcdf_handle()
    lib = _system_netcdf_lib()
    lib === nothing && error("No system libnetcdf found for HDF4 fallback")
    if _SYSTEM_NETCDF_HANDLE[] == C_NULL
        _SYSTEM_NETCDF_HANDLE[] = Libdl.dlopen(lib)
    end
    _SYSTEM_NETCDF_HANDLE[]
end

_nc_sym(name::Symbol) = Libdl.dlsym(_system_netcdf_handle(), name)

function _nc_error(code::Cint)
    f = _nc_sym(:nc_strerror)
    msg = unsafe_string(ccall(f, Cstring, (Cint,), code))
    ErrorException("NetCDF C error $code: $msg")
end

function _nc_check(code::Cint)
    code == 0 || throw(_nc_error(code))
    nothing
end

"""
    read_system_netcdf_variable(path, varname)

Read a raw flat variable through the system `libnetcdf`. This is primarily a fallback
for HDF4/HDF-EOS2 files when the Julia NetCDF_jll build lacks HDF4 support.
"""
function read_system_netcdf_variable(path::String, varname::String)
    _system_netcdf_with_open(path) do ncid
        _read_system_netcdf_var(ncid, varname)
    end
end

"""
    read_system_netcdf_variables(path, varnames)

Read multiple raw flat variables through the system `libnetcdf` with a single
`nc_open`/`nc_close`. Returns a vector of arrays in the same order as `varnames`.
"""
function read_system_netcdf_variables(path::String,
                                      varnames::AbstractVector{<:AbstractString})
    _system_netcdf_with_open(path) do ncid
        Any[_read_system_netcdf_var(ncid, String(v)) for v in varnames]
    end
end

function _system_netcdf_with_open(f, path::String)
    ncid = Ref{Cint}()
    f_open = _nc_sym(:nc_open)
    _nc_check(ccall(f_open, Cint,
                         (Cstring, Cint, Ref{Cint}), path, _NC_NOWRITE, ncid))
    try
        return f(ncid[])
    finally
        f_close = _nc_sym(:nc_close)
        ccall(f_close, Cint, (Cint,), ncid[])
    end
end

function _system_netcdf_is_hdf4(ncid)
    format = Ref{Cint}()
    _nc_check(ccall(_nc_sym(:nc_inq_format_extended), Cint,
                    (Cint, Ref{Cint}, Ptr{Cint}), ncid, format, C_NULL))
    format[] == _NC_FORMATX_NC_HDF4
end

_raw_system_storage(raw, attribute, no_fill) = raw

_read_system_netcdf_var(ncid::Cint, varname::String) =
    _read_system_netcdf_var(_raw_system_storage, ncid, varname, _reshape_c_order)

function _read_system_netcdf_var(decode, ncid::Cint, varname::String, layout)
    occursin("/", varname) && error("System NetCDF fallback only supports flat variable names: $varname")

    varid = Ref{Cint}()
    f_inq_varid = _nc_sym(:nc_inq_varid)
    _nc_check(ccall(f_inq_varid, Cint,
                         (Cint, Cstring, Ref{Cint}), ncid, varname, varid))

    xtype = Ref{Cint}()
    ndims = Ref{Cint}()
    f_inq_var = _nc_sym(:nc_inq_var)
    _nc_check(ccall(f_inq_var, Cint,
                         (Cint, Cint, Ptr{UInt8}, Ref{Cint}, Ref{Cint},
                          Ptr{Cint}, Ptr{Cint}),
                         ncid, varid[], C_NULL, xtype, ndims, C_NULL, C_NULL))

    dimids = Vector{Cint}(undef, ndims[])
    f_inq_vardimid = _nc_sym(:nc_inq_vardimid)
    _nc_check(ccall(f_inq_vardimid, Cint,
                         (Cint, Cint, Ptr{Cint}), ncid, varid[], dimids))

    dims = Vector{Int}(undef, ndims[])
    f_inq_dimlen = _nc_sym(:nc_inq_dimlen)
    for i in eachindex(dimids)
        len = Ref{Csize_t}()
        _nc_check(ccall(f_inq_dimlen, Cint,
                             (Cint, Cint, Ref{Csize_t}), ncid, dimids[i], len))
        dims[i] = Int(len[])
    end

    T = _system_nc_type(xtype[])
    data = _system_nc_values(ncid, varid[], prod(dims), T)
    decode(layout(data, dims), name -> _system_nc_attribute(ncid, varid[], name),
           () -> _system_nc_no_fill(ncid, varid[]))
end

function _system_nc_no_fill(ncid, varid)
    no_fill = Ref{Cint}()
    _nc_check(ccall(_nc_sym(:nc_inq_var_fill), Cint, (Cint, Cint, Ref{Cint}, Ptr{Cvoid}),
                    ncid, varid, no_fill, C_NULL))
    !iszero(no_fill[])
end

function _system_nc_type(xtype)
    xtype == _NC_BYTE && return Int8
    xtype == _NC_UBYTE && return UInt8
    xtype == _NC_SHORT && return Int16
    xtype == _NC_USHORT && return UInt16
    xtype == _NC_INT && return Int32
    xtype == _NC_UINT && return UInt32
    xtype == _NC_INT64 && return Int64
    xtype == _NC_UINT64 && return UInt64
    xtype == _NC_FLOAT && return Float32
    xtype == _NC_DOUBLE && return Float64
    error("Unsupported NetCDF numeric type $xtype")
end

function _system_nc_values(ncid, varid, n, ::Type{T}) where {T}
    data = Vector{T}(undef, n)
    _nc_check(ccall(_nc_sym(:nc_get_var), Cint, (Cint, Cint, Ptr{T}), ncid, varid, data))
    data
end

function _system_nc_attribute(ncid, varid, name)
    xtype = Ref{Cint}()
    len = Ref{Csize_t}()
    status = ccall(_nc_sym(:nc_inq_att), Cint,
                   (Cint, Cint, Cstring, Ref{Cint}, Ref{Csize_t}), ncid, varid, name, xtype, len)
    status == _NC_ENOTATT && return nothing
    _nc_check(status)
    n = Int(len[])
    if xtype[] == _NC_CHAR
        bytes = _system_nc_attribute(ncid, varid, name, n, UInt8)
        # C writers often store a trailing NUL; NCDatasets strips it too.
        return rstrip(String(bytes isa UInt8 ? [bytes] : bytes), '\0')
    end
    xtype[] == _NC_STRING && return _system_nc_string_attribute(ncid, varid, name, n)
    _system_nc_attribute(ncid, varid, name, n, _system_nc_type(xtype[]))
end

function _system_nc_attribute(ncid, varid, name, n, ::Type{T}) where {T}
    values = Vector{T}(undef, n)
    _nc_check(ccall(_nc_sym(:nc_get_att), Cint,
                    (Cint, Cint, Cstring, Ptr{T}), ncid, varid, name, values))
    n == 1 ? only(values) : values
end

function _system_nc_string_attribute(ncid, varid, name, n)
    strings = Vector{Cstring}(undef, n)
    _nc_check(ccall(_nc_sym(:nc_get_att_string), Cint,
                    (Cint, Cint, Cstring, Ptr{Cstring}), ncid, varid, name, strings))
    try
        decode(s) = s == C_NULL ? "" : unsafe_string(s)
        n == 1 ? decode(only(strings)) : map(decode, strings)
    finally
        _nc_check(ccall(_nc_sym(:nc_free_string), Cint, (Csize_t, Ptr{Cstring}), n, strings))
    end
end

_reshape_netcdf_order(data, dims) = reshape(data, Tuple(reverse(dims)))

function _reshape_c_order(data::AbstractVector, dims::Vector{Int})
    if length(dims) <= 1
        return data
    end
    permutedims(reshape(data, Tuple(reverse(dims))))
end
