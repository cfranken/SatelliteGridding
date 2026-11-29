@testset "NetCDF I/O" begin
    @testset "Numeric storage fills precede CF packing" begin
        S = SatelliteGridding
        mktempdir() do dir
            path = joinpath(dir, "fills.nc")
            Dataset(path, "c"; format=:netcdf3_classic) do ds
                defDim(ds, "x", 2)
                defDim(ds, "y", 3)
                dims = ("x", "y")
                default = NCDatasets.fillvalue(Int16)
                packed = defVar(ds, "packed", Int16, dims;
                    attrib=["scale_factor" => 0.5f0, "add_offset" => 2f0,
                            "missing_value" => Int16[-9, -8]])
                packed.var[:, :] = reshape(Int16[2, default, -9, -8, 8, 10], 2, 3)
                declared = defVar(ds, "declared", Int16, dims; fillvalue=Int16(-9))
                declared.var[:, :] = reshape(Int16[2, default, -9, 4, 8, 10], 2, 3)
                plain = defVar(ds, "plain", Float32, dims)
                plain.var[1, 1] = 1f0 # leave the other values at the storage default
            end
            Dataset(path) do ds
                @test !haskey(ds["packed"].attrib, "_FillValue")
                @test isequal(S._read_l2_values(ds, "packed", Float32), Float32[3, Float32(NCDatasets.fillvalue(Int16)) * 0.5f0 + 2f0, NaN, NaN, 6, 7])
                @test isequal(S._read_l2_values(ds, "declared", Float64),
                              Float64[2, NCDatasets.fillvalue(Int16), NaN, 4, 8, 10])
                @test isequal(S._read_l2_values(ds, "plain", Float32), Float32[1, NaN, NaN, NaN, NaN, NaN])
                if S._system_netcdf_lib() !== nothing
                    # Exercise fallback format detection even when the extension is .hdf.
                    routed = cp(path, joinpath(dir, "routed.hdf"))
                    fallback, _ = S._read_numeric_arrays_from_file(routed, ("packed", "declared", "plain"))
                    for (name, data) in zip(("packed", "declared", "plain"), fallback)
                        @test size(data) == (2, 3)
                        @test isequal(data, S._read_numeric_array(ds, name))
                    end
                end
            end
        end
    end

    @testset "Fill mode, unsigned codes, integral packing and HDF4 SDS rules" begin
        S = SatelliteGridding
        mktempdir() do dir
            path = joinpath(dir, "storage.nc")
            Dataset(path, "c") do ds
                defDim(ds, "x", 3)
                for T in (UInt8, UInt16)
                    defVar(ds, string(T), T, ("x",)).var[:] = T[0, 1, typemax(T)]
                end
                flags = defVar(ds, "flags", Int8, ("x",); fillvalue=Int8(-3),
                    attrib=["_Unsigned" => "true", "missing_value" => Int8[-2], "scale_factor" => Int16(2)])
                flags.var[:] = Int8[-1, -2, -3]
                integral = defVar(ds, "integral", Int16, ("x",);
                    attrib=["scale_factor" => Int16(20), "add_offset" => Int16(2000)])
                integral.var[:] = Int16[20_000, -20_000, 100]
                for T in (Float32, Float64)
                    name = "nofill_" * string(T)
                    v = defVar(ds, name, T, ("x",))
                    NCDatasets.nc_def_var_fill(ds.ncid, v.var.varid, true, NCDatasets.fillvalue(T))
                    v.var[:] = T[1, NCDatasets.fillvalue(T), 3]
                    defVar(ds, "fill_" * string(T), T, ("x",)).var[1] = one(T)
                end
            end
            names = ("UInt8", "UInt16", "flags", "integral",
                     "nofill_Float32", "nofill_Float64", "fill_Float32", "fill_Float64")
            expected = (UInt8[0, 1, 255], UInt16[0, 1, 65535],
                        [510.0, NaN, NaN], [402_000.0, -398_000.0, 4000.0],
                        Float32[1, NCDatasets.fillvalue(Float32), 3],
                        Float64[1, NCDatasets.fillvalue(Float64), 3], [1, NaN, NaN], [1, NaN, NaN])
            for input in (S._system_netcdf_lib() === nothing ? (path,) :
                          (path, cp(path, joinpath(dir, "routed.hdf"))))
                arrays, _ = S._read_numeric_arrays_from_file(input, names)
                @test all(isequal.(arrays, expected))
            end

            # The format-specific SDS policy ignores implicit fill and legacy
            # calibration, but still masks declared storage sentinels.
            default_fill = NCDatasets.fillvalue(Float32)
            attrs = Dict("scale_factor" => 2f0, "missing_value" => -999f0)
            data = S._decode_numeric_storage(S._decode_nc_storage, Float32[2, default_fill, -999],
                                            k -> get(attrs, k, nothing), () -> error("SDS fill query"), true)
            @test isequal(data, Float32[2, default_fill, NaN])
        end
    end

    @testset "Mismatched float missing_value and _FillValue types" begin
        S = SatelliteGridding
        mktempdir(mkpath(joinpath(@__DIR__, "..", ".scratch"))) do dir
            path = joinpath(dir, "float_sentinels.nc")
            Dataset(path, "c") do ds
                defDim(ds, "x", 5)
                v_scalar = defVar(ds, "f32_scalar_f64", Float32, ("x",);
                                  attrib=["missing_value" => -9.0e30])
                v_scalar.var[:] = Float32[1.5f0, -9.0f30, 2.5f0, 0.0f0, -1.0f0]
                v_vec = defVar(ds, "f32_vec_f64", Float32, ("x",);
                               attrib=["missing_value" => Float64[-9.0e30, -999.9, 1.0e100, 1.0e-100]])
                v_vec.var[:] = Float32[0.0f0, -9.0f30, -999.9f0, Inf32, 2.5f0]
                v_f64 = defVar(ds, "f64_scalar_f32", Float64, ("x",);
                               attrib=["missing_value" => -9.0f30])
                v_f64.var[:] = Float64[1.0, Float64(-9.0f30), 3.0, 4.0, 5.0]
            end
            names = ("f32_scalar_f64", "f32_vec_f64", "f64_scalar_f32")
            expected = (Float32[1.5f0, NaN32, 2.5f0, 0.0f0, -1.0f0],
                        Float32[0.0f0, NaN32, NaN32, Inf32, 2.5f0],
                        Float64[1.0, NaN, 3.0, 4.0, 5.0])
            inputs = S._system_netcdf_lib() === nothing ? (path,) :
                     (path, cp(path, joinpath(dir, "routed.hdf")))
            for input in inputs
                arrays, filters = S._read_numeric_arrays_from_file(
                    input, names, [FilterRule("f32_scalar_f64", :lt, 10.0)])
                @test all(isequal.(arrays, expected))
                @test filters[1] == Bool[true, false, true, true, true]
            end
            # Mismatched-type float _FillValue and NaN missing_value via direct decoder.
            fill_attrs = Dict("_FillValue" => -9.0e30, "missing_value" => Float64[NaN, -999.9])
            decoded = S._decode_numeric_storage(S._decode_nc_storage,
                                                Float32[1.0f0, -9.0f30, -999.9f0, NaN32, Inf32],
                                                k -> get(fill_attrs, k, nothing), () -> false, false)
            @test isequal(decoded, Float32[1.0f0, NaN32, NaN32, NaN32, Inf32])
            # Integer sentinels beyond Float32's exact range match as stored on a float variable.
            int_attrs = Dict("missing_value" => Int32[-999_999_999, -2147483647])
            decoded = S._decode_numeric_storage(S._decode_nc_storage,
                                                Float32[1.0f0, Float32(-999_999_999), Float32(-2147483647)],
                                                k -> get(int_attrs, k, nothing), () -> false, false)
            @test isequal(decoded, Float32[1.0f0, NaN32, NaN32])
        end
    end

    @testset "Bounds have one canonical orientation, including four soundings" begin
        mktempdir() do dir
            for n in (3, 4, 5), vertex_first in (false, true), grouped in (false, true)
                file = joinpath(dir, "bounds.nc")
                expected = Float32[10i + corner for i in 1:n, corner in (0.1, 0.1, 0.9, 0.9)]
                Dataset(file, "c") do ds
                    defDim(ds, "sounding", n)
                    defDim(ds, "vertex", 4)
                    parent = grouped ? defGroup(ds, "Geolocation") : ds
                    dims = vertex_first ? ("vertex", "sounding") : ("sounding", "vertex")
                    bounds = defVar(parent, "latitude_bounds", Float32, dims)
                    bounds[:, :] = vertex_first ? permutedims(expected) : expected
                end
                Dataset(file) do ds
                    path = grouped ? "Geolocation/latitude_bounds" : "latitude_bounds"
                    @test read_nc_variable(ds, path; bounds=true) == expected
                    @test size(read_nc_variable(ds, path; bounds=true)) == (n, 4)
                    @test SatelliteGridding._read_l2_geolocation(ds, path; bounds=true) == expected
                end
            end

            # Singleton time dimensions and an interior vertex axis also flatten
            # into sounding × vertex, using the same path as ordinary bounds.
            file = joinpath(dir, "nested.nc")
            expected = Float32[10i + corner for i in 1:4, corner in 1:4]
            Dataset(file, "c") do ds
                defDim(ds, "time", 1)
                defDim(ds, "sounding", 4)
                defDim(ds, "vertex", 4)
                group = defGroup(ds, "Geo")
                v = defVar(group, "bounds", Float32, ("time", "vertex", "sounding"))
                v[:, :, :] = reshape(permutedims(expected), 1, 4, 4)
            end
            Dataset(file) do ds
                @test read_nc_variable(ds, "Geo/bounds"; bounds=true) == expected
            end
        end
    end

    @testset "Geolocation packing attributes can be used individually" begin
        mktempdir() do dir
            file = joinpath(dir, "packing.nc")
            Dataset(file, "c") do ds
                defDim(ds, "sounding", 3)
                scaled = defVar(ds, "scaled", Int16, ("sounding",);
                                attrib=["scale_factor" => 0.01f0, "missing_value" => Int16(-500)])
                scaled.var[:] = Int16[150, -500, 350]
                shifted = defVar(ds, "shifted", Int16, ("sounding",);
                                 attrib=["add_offset" => 6.5], fillvalue=Int16(-800))
                shifted.var[:] = Int16[-4, -800, 3]
            end
            Dataset(file) do ds
                scaled = SatelliteGridding._read_l2_geolocation(ds, "scaled")
                shifted = SatelliteGridding._read_l2_geolocation(ds, "shifted")
                @test eltype(scaled) === Float32
                @test eltype(shifted) === Float64
                @test isequal(scaled, Float32[1.5, NaN, 3.5])
                @test isequal(shifted, [2.5, NaN, 9.5])
            end
        end
    end

    @testset "Unpacked geolocation retains its floating-point bits" begin
        mktempdir() do dir
            file = joinpath(dir, "unpacked.nc")
            Dataset(file, "c") do ds
                defDim(ds, "sounding", 3)
                for T in (Float32, Float64)
                    var = defVar(ds, string(T), T, ("sounding",))
                    var.var[:] = T[-zero(T), nextfloat(one(T)), prevfloat(T(90))]
                end
            end
            Dataset(file) do ds
                for (T, U) in ((Float32, UInt32), (Float64, UInt64))
                    path = string(T)
                    decoded = SatelliteGridding._read_l2_geolocation(ds, path)
                    @test eltype(decoded) === T
                    @test reinterpret(U, decoded) == reinterpret(U, ds[path].var[:])
                end
            end
        end
    end

    @testset "Output definition failures close the dataset immediately" begin
        mktempdir() do dir
            opened = Ref{Any}(nothing)
            @test_throws ErrorException SatelliteGridding._with_output_setup(joinpath(dir, "failed.nc")) do ds
                opened[] = ds
                defDim(ds, "x", 1)
                error("synthetic failure while defining output")
            end
            @test !NCDatasets.isopen(opened[])
            # On success, the caller owns the open dataset, as before.
            ds = SatelliteGridding._with_output_setup(identity, joinpath(dir, "ok.nc"))
            @test NCDatasets.isopen(ds)
            close(ds)
        end
    end

    @testset "read_nc_variable — flat variable" begin
        tmpfile = tempname() * ".nc"
        ds = Dataset(tmpfile, "c")
        defDim(ds, "x", 5)
        v = defVar(ds, "temperature", Float32, ("x",))
        v[:] = Float32[1.0, 2.0, 3.0, 4.0, 5.0]
        close(ds)

        ds = Dataset(tmpfile)
        data = read_nc_variable(ds, "temperature")
        @test data ≈ Float32[1.0, 2.0, 3.0, 4.0, 5.0]
        close(ds)
        rm(tmpfile)
    end

    @testset "read_nc_variable — nested groups" begin
        tmpfile = tempname() * ".nc"
        ds = Dataset(tmpfile, "c")
        defDim(ds, "x", 3)
        grp = defGroup(ds, "PRODUCT")
        v = defVar(grp, "methane", Float32, ("x",))
        v[:] = Float32[1800.0, 1850.0, 1900.0]
        close(ds)

        ds = Dataset(tmpfile)
        data = read_nc_variable(ds, "PRODUCT/methane")
        @test data ≈ Float32[1800.0, 1850.0, 1900.0]
        close(ds)
        rm(tmpfile)
    end

    @testset "read_nc_variable — bounds reshaping (4 first)" begin
        tmpfile = tempname() * ".nc"
        ds = Dataset(tmpfile, "c")
        defDim(ds, "nv", 4)
        defDim(ds, "x", 3)
        v = defVar(ds, "lat_bnds", Float32, ("nv", "x"))
        v[:] = Float32[1 4 7; 2 5 8; 3 6 9; 4 7 10]  # 4×3
        close(ds)

        ds = Dataset(tmpfile)
        data = read_nc_variable(ds, "lat_bnds"; bounds=true)
        @test size(data) == (3, 4)  # N×4
        @test data[1, :] ≈ Float32[1, 2, 3, 4]
        close(ds)
        rm(tmpfile)
    end

    @testset "read_nc_variable — bounds reshaping (4 last)" begin
        tmpfile = tempname() * ".nc"
        ds = Dataset(tmpfile, "c")
        defDim(ds, "x", 3)
        defDim(ds, "nv", 4)
        v = defVar(ds, "lon_bnds", Float32, ("x", "nv"))
        v[:] = Float32[1 2 3 4; 5 6 7 8; 9 10 11 12]  # 3×4
        close(ds)

        ds = Dataset(tmpfile)
        data = read_nc_variable(ds, "lon_bnds"; bounds=true)
        @test size(data) == (3, 4)
        @test data[1, :] ≈ Float32[1, 2, 3, 4]
        close(ds)
        rm(tmpfile)
    end

    @testset "read_nc_attribute" begin
        tmpfile = tempname() * ".nc"
        ds = Dataset(tmpfile, "c")
        defDim(ds, "x", 3)
        v = defVar(ds, "sif", Float32, ("x",),
                   attrib=["units" => "mW/m²/sr/nm", "long_name" => "Solar Induced Fluorescence"])
        v[:] = Float32[0.5, 1.0, 1.5]
        close(ds)

        ds = Dataset(tmpfile)
        @test read_nc_attribute(ds, "sif", "units") == "mW/m²/sr/nm"
        @test read_nc_attribute(ds, "sif", "long_name") == "Solar Induced Fluorescence"
        close(ds)
        rm(tmpfile)
    end

    @testset "create_output_dataset" begin
        tmpfile = tempname() * ".nc"
        gs = GridSpec(lat_min=-5.0f0, lat_max=5.0f0,
                      lon_min=-10.0f0, lon_max=10.0f0,
                      dlat=5.0f0, dlon=5.0f0)
        grid_vars = OrderedDict("sif" => "SIF_757nm", "cloud" => "cloud_fraction")

        filters = [FilterRule("qa_value", :gt, 0.5),
                   FilterRule("methane", :between, 1600.0, 2200.0)]
        ds, nc_vars = create_output_dataset(tmpfile, gs, 3, grid_vars, true;
                                            command="julia bin/grid.jl l2 --config data.toml",
                                            filters=filters)

        @test haskey(nc_vars, "sif")
        @test haskey(nc_vars, "sif_std")
        @test haskey(nc_vars, "cloud")
        @test haskey(nc_vars, "cloud_std")
        @test haskey(nc_vars, "n")
        @test size(ds["lat"]) == (2,)
        @test size(ds["lon"]) == (4,)
        @test size(ds["time"]) == (3,)
        @test ds.attrib["command"] == "julia bin/grid.jl l2 --config data.toml"
        @test ds.attrib["software_version"] == "0.1.0"
        @test ds.attrib["julia_version"] == string(VERSION)
        @test haskey(ds.attrib, "git_tag")
        @test haskey(ds.attrib, "git_commit")
        @test haskey(ds.attrib, "git_dirty")
        @test ds.attrib["filters"] ==
              "qa_value: x > 0.5; methane: 1600.0 < x < 2200.0"

        close(ds)
        rm(tmpfile)
    end

    @testset "Payload attribute references and weighted population standard deviation" begin
        mktempdir() do dir
            input = joinpath(dir, "metadata_2020-01-01.nc")
            output = joinpath(dir, "out.nc")
            _accuracy_input(input, [(8.0, 9.0, 3.0, 4.0)], Float32[10])
            source_refs = Dict(
                "coordinates" => "source_lat source_lon",
                "grid_mapping" => "source_mapping",
                "cell_measures" => "area: source_area",
                "bounds" => "source_bounds",
                "ancillary_variables" => "source_qa",
                "formula_terms" => "a: source_a",
                "geometry" => "source_geometry",
                "node_coordinates" => "lat lon",
                "climatology" => "lat_bounds",
            )
            Dataset(input, "a") do ds
                defVar(ds, "source_geometry", Int32, ())
                for (name, value) in source_refs
                    ds["signal"].attrib[name] = value
                end
            end
            basic = Dict("lat" => "lat", "lon" => "lon",
                         "lat_bnd" => "lat_bounds", "lon_bnd" => "lon_bounds")
            options = Dict{String,Any}("metadata" =>
                Dict("variable_attributes" => ["long_name", keys(source_refs)...]))
            config = DataSourceConfig(basic, OrderedDict("signal" => "signal"), FilterRule[],
                                      "metadata_YYYY-MM-DD.nc", dir, options)
            date = DateTime(2020, 1, 1)
            times = TimeSpec(date, date, Day(1))
            for (spec, coordinates, mapping) in (
                (RectangularGridSpec(dlat=5f0, dlon=5f0), nothing, nothing),
                (CubedSphereGridSpec(Nc=4), "lons lats", "cubed_sphere"),
                (HEALPixGridSpec(nside=4), "lat lon cell_ids", "healpix"),
            )
                grid_l2(config, spec, times; compute_std=true, n_oversample=8,
                        outfile=output, progress=false)
                Dataset(output) do ds
                    @test ds["signal"].attrib["long_name"] == "Synthetic signal"
                    @test !haskey(ds["signal"].attrib, "units")
                    for name in ("signal", "signal_std", "n")
                        attrib = ds[name].attrib
                        @test get(attrib, "coordinates", nothing) == coordinates
                        @test get(attrib, "grid_mapping", nothing) == mapping
                        @test get(attrib, "cell_measures", nothing) ==
                            (spec isa CubedSphereGridSpec ? "area: cell_area" : nothing)
                        for ref in keys(source_refs)
                            ref in ("coordinates", "grid_mapping", "cell_measures") && continue
                            @test !haskey(attrib, ref)
                        end
                    end
                    @test ds["n"].attrib["units"] == "1"
                    std = ds["signal_std"]
                    @test std.attrib["units"] == "ppm"
                    @test std.attrib["long_name"] == "Weighted population standard deviation"
                    @test occursin("sqrt(M2/n)", std.attrib["comment"])
                    @test occursin("without Bessel correction", std.attrib["comment"])
                    @test occursin("Zero for a cell touched by a single footprint", std.attrib["comment"])
                    @test occursin("centered daily moments in Float64", std.attrib["comment"])
                    @test sum(ds["n"][:]) == 1
                    @test all(iszero, skipmissing(std[:]))
                end
            end
        end
    end

    @testset "NetCDF storage settings survive reopening" begin
        mktempdir() do dir
            gs = GridSpec(lat_min=0f0, lat_max=2f0, lon_min=0f0, lon_max=3f0, dlat=1f0, dlon=1f0)
            gv = OrderedDict("value" => "value")
            for (name, options, level, shuffled) in (
                ("default", NetCDFOptions(), 4, false),
                ("off", NetCDFOptions(compression="none"), 0, false),
                ("fast", NetCDFOptions(deflate_level=1, shuffle=false, fill_value=-1234), 1, false),
                ("small", NetCDFOptions(deflate_level=9, shuffle=true, fill_value=NaN, chunksizes=[2, 2, 1],
                                         checksum="fletcher32"), 9, true),
            )
                file = joinpath(dir, name * ".nc")
                ds, vars = create_output_dataset(file, gs, 2, gv, true; output_options=options)
                # Include populated, missing, and entirely unwritten time slices.
                vars["value"][:, :, 1] = Float32[1 2; options.fill_value 4; 5 6]
                close(ds)
                Dataset(file) do reopened
                    for key in ("value", "value_std", "n")
                        v = reopened[key]
                        shuf, deflated, lev = NCDatasets.deflate(v.var)
                        @test lev == level
                        @test shuf == shuffled
                        @test deflated == (level > 0)
                        @test isequal(v.attrib["_FillValue"], key == "n" ? -1f0 : options.fill_value)
                        expected_chunks = options.chunksizes === nothing ? (3, 2, 1) : options.chunksizes
                        @test Tuple(NCDatasets.chunking(v.var)[2]) == expected_chunks
                        @test NCDatasets.checksum(v.var) == options.checksum
                    end
                    @test reopened["value"][1, 1, 1] == 1
                    @test ismissing(reopened["value"][2, 1, 1])
                    @test all(ismissing, reopened["value"][:, :, 2])
                    @test all(ismissing, reopened["n"][:, :, 2])
                end
            end

            cube = CubedSphereGridSpec(Nc=4)
            file = joinpath(dir, "cube.nc")
            ds, vars = create_output_dataset(file, cube, 1, gv, true;
                output_options=NetCDFOptions(fill_value=NaN, chunksizes=[2, 2, 1, 1]))
            @test Tuple(NCDatasets.chunking(vars["value"].var)[2]) == (2, 2, 1, 1)
            @test isnan(vars["value_std"].attrib["_FillValue"])
            close(ds)
            @test_throws ArgumentError create_output_dataset(joinpath(dir, "invalid.nc"), gs, 1, gv, false;
                output_options=NetCDFOptions(chunksizes=[3, 2]))
            @test !isfile(joinpath(dir, "invalid.nc"))

            # These chunks take 2 GiB as Float32 and 4 GiB as Float64.
            kwargs = (; chunksizes=[2, 2, 2^27])
            @test SatelliteGridding._storage_kwargs(NetCDFOptions(; kwargs...), gs).chunksizes == [2, 2, 2^27]
            @test_throws ArgumentError SatelliteGridding._storage_kwargs(
                NetCDFOptions(; kwargs..., precision="float64"), gs)
        end
    end

    @testset "Git provenance, including source archives" begin
        mktempdir() do dir
            run(pipeline(`git -C $dir init`; stdout=devnull, stderr=devnull))
            write(joinpath(dir, "code.txt"), "original\n")
            run(`git -C $dir add code.txt`)
            run(pipeline(`git -C $dir -c user.name=Test -c user.email=test@example.invalid commit -m initial`;
                         stdout=devnull, stderr=devnull))
            run(`git -C $dir tag v1.2.3`)
            provenance = SatelliteGridding._software_provenance(; root=dir)
            @test provenance["git_tag"] == "v1.2.3"
            @test length(provenance["git_commit"]) == 40
            @test provenance["git_dirty"] == "false"
            write(joinpath(dir, "code.txt"), "changed\n")
            @test SatelliteGridding._software_provenance(; root=dir)["git_dirty"] == "true"
        end
        mktempdir() do dir
            provenance = SatelliteGridding._software_provenance(; root=dir)
            @test provenance["git_tag"] == "unknown"
            @test provenance["git_commit"] == "unknown"
            @test provenance["git_dirty"] == "unknown"
        end
    end

    @testset "OCO version layouts and metadata selection" begin
        mktempdir() do dir
            file = joinpath(dir, "metadata.nc")
            Dataset(file, "c") do ds
                ds.attrib["BuildId"] = "B11.3.00"
                ds.attrib["institution"] = "JPL"
                group = defGroup(ds, "Metadata")
                group.attrib["version"] = "group-version"
                defVar(group, "BuildId", String, ())[] = "B11.2.17"
            end
            cfg = DataSourceConfig(Dict{String,String}(), OrderedDict("a" => "a"),
                                    FilterRule[], "*.nc", dir)
            metadata = SatelliteGridding.InputMetadata(cfg)
            Dataset(file) do ds
                SatelliteGridding._capture_input_metadata!(metadata, ds)
            end
            @test metadata.product_versions == Set(["B11.3.00"])
            @test metadata.versions["Metadata/BuildId"] == ["B11.2.17"]
            cfg.options["metadata"] = Dict("version_sources" => ["Metadata/@version"],
                "attributes" => ["@institution", "Metadata/BuildId", "@missing"])
            selected = SatelliteGridding.InputMetadata(cfg)
            Dataset(file) do ds
                SatelliteGridding._capture_input_metadata!(selected, ds)
                SatelliteGridding._capture_input_metadata!(selected, ds)
            end
            @test selected.product_versions == Set(["group-version"])
            @test selected.attributes["@institution"] == ["JPL"]
            @test selected.attributes["Metadata/BuildId"] == ["B11.2.17"]
            @test !haskey(selected.attributes, "@missing")
        end
    end
end
