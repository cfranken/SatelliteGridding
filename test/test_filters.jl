@testset "Filters" begin
    @testset "Every comparison at its exact bounds" begin
        S = SatelliteGridding
        for (expr, expected) in (
            ("< 1", (true, false, false)),
            ("<= 1", (true, true, false)),
            ("> 1", (false, false, true)),
            (">= 1", (false, true, true)),
            ("== 1", (false, true, false)),
            (1, (false, true, false)),
        )
            rule = S._parse_filter_expr("qa", expr)
            @test S._passes_quality_filter.((prevfloat(1.0), 1.0, nextfloat(1.0)), Ref(rule)) == expected
            @test !S._passes_quality_filter(NaN, rule)
            @test !S._passes_quality_filter(missing, rule)
        end
        for (left, right) in Iterators.product(("<", "<="), ("<", "<="))
            rule = S._parse_filter_expr("qa", "0 $left x $right 2")
            probes = (prevfloat(0.0), 0.0, 1.0, 2.0, nextfloat(2.0))
            @test S._passes_quality_filter.(probes, Ref(rule)) == (false, left == "<=", true, right == "<=", false)
            @test S._format_filter_rule(rule) == "qa: 0.0 $left x $right 2.0"
        end
    end

    @testset "Decimal boundaries in storage precision" begin
        S = SatelliteGridding
        comparisons = (("<=", <=), (">=", >=), ("<", <), (">", >), ("==", ==))
        mktempdir() do dir
            file = joinpath(dir, "decimal.nc")
            Dataset(file, "c") do ds
                defDim(ds, "codes", 256)
                defDim(ds, "probes", 3)
                qa = defVar(ds, "qa", UInt8, ("codes",); attrib=["scale_factor" => 0.01f0])
                qa.var[:] = UInt8.(0:255)
                neg = defVar(ds, "negative", UInt8, ("codes",);
                             attrib=["scale_factor" => -0.01f0, "add_offset" => 1f0])
                neg.var[:] = UInt8.(0:255)
                for value in (0.2f0, 0.7f0)
                    defVar(ds, string(value), Float32, ("probes",)).var[:] =
                        [prevfloat(value), value, nextfloat(value)]
                end
                large = defVar(ds, "large", Int32, ("probes",); attrib=["scale_factor" => 1f0])
                large.var[:] = Int32[9_999_999, 10_000_000, 10_000_001]
                constant = defVar(ds, "constant", UInt8, ("probes",);
                                  attrib=["scale_factor" => 0f0, "add_offset" => 0.2f0])
                constant.var[:] = UInt8[0, 1, 2]
                defDim(ds, "offset_codes", 1001)
                shifted = defVar(ds, "shifted", Int16, ("offset_codes",);
                                 attrib=["scale_factor" => 0.01, "add_offset" => 100.0])
                shifted.var[:] = Int16.(-500:500)
                psurf = defVar(ds, "psurf", Int32, ("probes",); attrib=["scale_factor" => 0.01f0])
                psurf.var[:] = Int32[10_132_499, 10_132_500, 10_132_501]
                fine = defVar(ds, "fine", Int16, ("probes",);
                              attrib=["scale_factor" => 0.001f0, "add_offset" => 900.1f0])
                fine.var[:] = Int16[-1, 0, 1]
                scaled_float = defVar(ds, "scaled_float", Float32, ("probes",);
                                      attrib=["scale_factor" => 0.01f0])
                scaled_float.var[:] = Float32[20.1f0, 20.2f0, 20.3f0]
                for (name, scale, offset) in (("ppm", 1.0f6, nothing), ("f64scale", 0.01, nothing),
                                              ("f32offset", nothing, 10.0f0))
                    attrib = Pair{String,Any}[]
                    scale === nothing || push!(attrib, "scale_factor" => scale)
                    offset === nothing || push!(attrib, "add_offset" => offset)
                    v = defVar(ds, name, Float32, ("probes",); attrib)
                    v.var[:] = name == "ppm" ? Float32[0.0003f0, 0.0004f0, 0.0005f0] :
                                               Float32[20.1f0, 20.2f0, 20.3f0]
                end
                column = defVar(ds, "column", Int16, ("probes",); attrib=["scale_factor" => 1.0f13])
                column.var[:] = Int16[499, 500, 501]
                big = defVar(ds, "big", Int32, ("probes",); attrib=["scale_factor" => 0.01f0])
                big.var[:] = Int32[11_199_999, 11_200_000, 11_200_001]
            end
            Dataset(file) do ds
                passed(name, expr) = S._read_numeric_array(
                    ds[name], S._quality_decoder(S._parse_filter_expr(name, expr)))
                for code in 0:255, (op, compare) in comparisons
                    @test passed("qa", "$op $(code / 100)") == [compare(raw, code) for raw in 0:255]
                end
                for value in (0.2, 0.7), (op, compare) in comparisons
                    @test passed(string(Float32(value)), "$op $value") == [compare(i, 0) for i in -1:1]
                end
                for (op, compare) in comparisons
                    @test passed("negative", "$op 0.7") == [compare(30, raw) for raw in 0:255]
                end
                @test findall(passed("negative", "0.6 < x <= 0.7")) == collect(31:40)
                @test passed("large", "< 10000000.25") == [true, true, false]
                @test passed("large", "< 10000000.001") == [true, true, false]
                @test all(passed("constant", "== 0.2"))
                @test all(!, passed("qa", "== 0.705"))
                @test findall(passed("qa", ">= 0.705")) == collect(72:256)  # codes 71..255
                for k in (-500, -1, 1, 37, 500)
                    b = 100 + k / 100
                    @test findall(passed("shifted", "== $b")) == [k + 501]
                    @test findall(passed("shifted", ">= $b")) == collect(k + 501:1001)
                    @test findall(passed("shifted", "< $b")) == collect(1:k + 500)
                end
                @test passed("psurf", ">= 101325") == [false, true, true]
                @test passed("psurf", "== 101325") == [false, true, false]
                @test passed("psurf", "< 101325") == [true, false, false]
                @test passed("fine", "== 900.1") == [false, true, false]
                @test passed("scaled_float", "<= 0.202") == [true, true, false]
                @test passed("scaled_float", "== 0.202") == [false, true, false]
                for (name, b) in (("ppm", 400), ("f64scale", 0.202), ("f32offset", 30.2))
                    @test passed(name, "== $b") == [false, true, false]
                    @test passed(name, ">= $b") == [false, true, true]
                    @test passed(name, "< $b") == [true, false, false]
                end
                @test passed("column", "== 5e15") == [false, true, false]
                @test passed("column", "< 5e15") == [true, false, false]
                @test passed("big", "== 112000") == [false, true, false]
                @test passed("big", ">= 112000") == [false, true, true]
            end
        end
        for expr in ("2 <= x <= 1", "1 <= x < 1", "1 < x <= 1", "1 < x < 1")
            @test_throws ArgumentError S._parse_filter_expr("qa", expr)
        end
        @test S._passes_quality_filter(1.0, S._parse_filter_expr("qa", "1 <= x <= 1"))
        @test_throws ArgumentError FilterRule("qa", :between, 1)
        @test_throws ArgumentError FilterRule("qa", :ge, 1, 2)
        @test_throws ArgumentError FilterRule("qa", :between, 2, 1)
    end

    @testset "Missing rectangular footprint corner" begin
        gs = GridSpec(lat_min=0f0, lat_max=1f0, lon_min=0f0, lon_max=1f0, dlat=1f0, dlon=1f0)
        cfg = DataSourceConfig(Dict{String,String}(), OrderedDict("a" => "a"),
                               FilterRule[], "*.nc", "")
        lat_bounds = Union{Missing,Float32}[missing 0.25 0.75 0.75; 0.25 0.25 0.75 0.75]
        lon_bounds = Float32[1.25 1.75 1.75 1.25; 0.25 0.75 0.75 0.25]
        @test_throws TypeError apply_filters(nothing, cfg, lat_bounds, lon_bounds, gs)
        lat_bounds[1, 1] = 0.25f0
        @test apply_filters(nothing, cfg, lat_bounds, lon_bounds, gs) == [2]
    end

    @testset "Packed quality flags and missing values" begin
        mktempdir() do dir
            file = joinpath(dir, "quality.nc")
            Dataset(file, "c") do ds
                defDim(ds, "x", 4)
                qa = defVar(ds, "qa", Int16, ("x",); fillvalue=Int16(32767),
                            attrib=["scale_factor" => 0.01f0])
                qa.var[:] = Int16[40, 60, 32767, 90]
            end
            cfg = DataSourceConfig(Dict{String,String}(), OrderedDict("a" => "a"),
                [FilterRule("qa", :gt, 0.5)], "*.nc", dir)
            lat_bounds = repeat(Float32[0.25 0.25 0.75 0.75], 4, 1)
            lon_bounds = repeat(Float32[0.25 0.75 0.75 0.25], 4, 1)
            gs = GridSpec(lat_min=0f0, lat_max=1f0, lon_min=0f0, lon_max=1f0, dlat=1f0, dlon=1f0)
            Dataset(file) do ds
                @test apply_filters(ds, cfg, lat_bounds, lon_bounds, gs) == [2, 4]
                @test apply_filters(ds, cfg, lat_bounds, lon_bounds, CubedSphereGridSpec(Nc=2)) == [2, 4]
            end
        end
    end

    @testset "Nadir/glint filter through TOML and gridding" begin
        mktempdir() do dir
            file = joinpath(dir, "sif_20200101.nc")
            Dataset(file, "c") do ds
                defDim(ds, "sounding", 5)
                defDim(ds, "nv", 4)
                defDim(ds, "singleton", 1)
                for name in ("lat", "lon")
                    defVar(ds, name, Float32, ("sounding",))[:] = fill(0.5f0, 5)
                end
                defVar(ds, "lat_bounds", Float32, ("sounding", "nv"))[:, :] =
                    repeat(Float32[0.25 0.25 0.75 0.75], 5, 1)
                defVar(ds, "lon_bounds", Float32, ("sounding", "nv"))[:, :] =
                    repeat(Float32[0.25 0.75 0.75 0.25], 5, 1)
                defVar(ds, "signal", Float32, ("sounding",))[:] = [10, 20, 1000, 2000, 3000]
                defVar(ds, "Quality_Flag", Int8, ("sounding",))[:] = [0, 0, 0, 0, 1]
                meta = defGroup(ds, "Metadata")
                defVar(meta, "MeasurementMode", Int8, ("sounding",))[:] = [0, 1, 4, 2, 0]
                defVar(meta, "SingleMode", Int8, ("singleton",))[:] = [0]
            end
            cfg_path = joinpath(dir, "filters.toml")
            prefix = """
            filePattern = "sif_YYYYMMDD.nc"
            folder = "$dir"
            [basic]
            lat = "lat"
            lon = "lon"
            lat_bnd = "lat_bounds"
            lon_bnd = "lon_bounds"
            [grid]
            signal = "signal"
            [center]
            min_count = 1
            [filter]
            Quality_Flag = "<= 0"
            """
            gs = GridSpec(lat_min=0f0, lat_max=1f0, lon_min=0f0, lon_max=1f0, dlat=1f0, dlon=1f0)
            ts = TimeSpec(DateTime(2020, 1, 1), DateTime(2020, 1, 1), Dates.Day(1))
            for expr in ("-1 < x < 2", "0 <= x <= 1", "−1 < x ≤ 1")
                write(cfg_path, prefix * "\"Metadata/MeasurementMode\" = \"$expr\"\n")
                cfg = load_config(cfg_path)
                for (i, grid_fn) in enumerate((grid_l2, grid_center))
                    outfile = joinpath(dir, "filtered$i.nc")
                    grid_fn(cfg, gs, ts; outfile, progress=false, verbose=false)
                    Dataset(outfile) do ds
                        @test ds["n"][1, 1, 1] ≈ 2
                        @test ds["signal"][1, 1, 1] ≈ 15
                    end
                end
            end

            # A singleton field must never broadcast over the whole L2 swath.
            write(cfg_path, prefix * "\"Metadata/SingleMode\" = \"-1 < x < 2\"\n")
            cfg = load_config(cfg_path)
            Dataset(file) do ds
                lat = ds["lat_bounds"][:, :]
                lon = ds["lon_bounds"][:, :]
                @test_throws DimensionMismatch apply_filters(ds, cfg, lat, lon, gs)
            end
            @test_throws DimensionMismatch SatelliteGridding._center_values(
                file, cfg, [CartesianIndex(1)], (5,), false, Float32)
        end
    end

    @testset "Reject named sounding axes in the wrong order" begin
        mktempdir() do dir
            file = joinpath(dir, "swath.nc")
            Dataset(file, "c") do ds
                defDim(ds, "row", 2)
                defDim(ds, "column", 3)
                defDim(ds, "nv", 4)
                for name in ("lat", "lon")
                    defVar(ds, name, Float32, ("row", "column"))[:, :] = fill(0.5f0, 2, 3)
                end
                defVar(ds, "lat_bounds", Float32, ("row", "column", "nv"))[:, :, :] =
                    reshape(repeat(Float32[0.25 0.25 0.75 0.75], 6, 1), 2, 3, 4)
                defVar(ds, "lon_bounds", Float32, ("row", "column", "nv"))[:, :, :] =
                    reshape(repeat(Float32[0.25 0.75 0.75 0.25], 6, 1), 2, 3, 4)
                meta = defGroup(ds, "Metadata")
                defVar(meta, "mode", Int8, ("column", "row"))[:, :] = Int8[4 0; 0 4; 4 4]
            end
            cfg = DataSourceConfig(Dict("lat" => "lat", "lon" => "lon",
                    "lat_bnd" => "lat_bounds", "lon_bnd" => "lon_bounds"),
                OrderedDict("a" => "a"), [FilterRule("Metadata/mode", :between, -1, 2)],
                "*.nc", dir)
            gs = GridSpec(lat_min=0f0, lat_max=1f0, lon_min=0f0, lon_max=1f0, dlat=1f0, dlon=1f0)
            Dataset(file) do ds
                @test_throws DimensionMismatch SatelliteGridding._prepare_l2_observations(
                    ds, cfg, gs, SubpixelGridding(), nothing, file)
            end
        end
    end

    @testset "apply_center_filters" begin
        lat = Float32[5 15 25; 35 45 55]
        lon = Float32[10 20 30; 40 50 60]

        gs = GridSpec(lat_min=10.0f0, lat_max=50.0f0,
                      lon_min=10.0f0, lon_max=50.0f0,
                      dlat=10.0f0, dlon=10.0f0)

        idx = SatelliteGridding.apply_center_filters(lat, lon, gs)

        # Only pixels strictly within (10,50) x (10,50):
        # (15,20), (25,30), (35,40), (45,50) — but 50 is not < 50, so (45,50) excluded
        # Check that boundary pixels are excluded
        for ci in idx
            @test lat[ci] > 10.0f0
            @test lat[ci] < 50.0f0
            @test lon[ci] > 10.0f0
            @test lon[ci] < 50.0f0
        end
    end
end
