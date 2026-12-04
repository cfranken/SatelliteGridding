@testset "Configuration" begin

    @testset "Output and metadata validation" begin
        for kwargs in ((; compression="zstd"), (; deflate_level=10), (; deflate_level=1.5),
                       (; shuffle="yes"), (; fill_value=Inf), (; fill_value=1e100),
                       (; chunksizes=[0, 2, 1]), (; checksum="invalid"),
                       (; precision="float16"), (; significant_digits_mean=0),
                       (; significant_digits_std=2.5), (; significant_digits_center=true),
                       (; significant_digits_mean="off"), (; significant_digits_std=-1))
            @test_throws ArgumentError NetCDFOptions(; kwargs...)
        end
        mktempdir() do dir
            file = joinpath(dir, "config.toml")
            base = """
            filePattern = "*.nc"
            folder = "/data"
            [grid]
            value = "value"
            """
            write(file, base * """
            [output]
            compression = "none"
            fill_value = -32767.0
            [metadata]
            version_sources = ["@BuildId", "Metadata/BuildId"]
            attributes = ["@institution"]
            variable_attributes = ["units"]
            """)
            cfg = load_config(file)
            @test cfg.options["output"]["fill_value"] == -32767
            @test cfg.options["metadata"]["version_sources"] == ["@BuildId", "Metadata/BuildId"]
            for invalid in ("[output]\ndefalte_level = 4\n", "[metadata]\nattributes = true\n",
                            "[metadata]\nvariable_attributes = [\"scale_factor\"]\n")
                write(file, base * invalid)
                @test_throws ArgumentError load_config(file)
            end
        end
    end

    @testset "CLI oversampling override" begin
        args = ["--config", "config.toml"]
        @test parse_l2_args(args)["nOversample"] === nothing
        @test parse_l2_args([args; "--nOversample"; "0"])["nOversample"] === nothing
        @test parse_l2_args([args; "--nOversample"; "7"])["nOversample"] == 7
        @test_throws ArgumentError parse_l2_args([args; "--nOversample"; "1025"])
        @test_throws ArgumentError SubpixelGridding(0)
    end

    @testset "load_config — TOML with string filter expressions" begin
        toml_content = """
        filePattern = "data_YYYY-MM-DD_*.nc"
        folder = "/tmp/test_data/"

        [basic]
        lat = "latitude"
        lon = "longitude"
        lat_bnd = "lat_corners"
        lon_bnd = "lon_corners"

        [grid]
        sif = "SIF_757nm"
        reflectance = "continuum_radiance"

        [filter]
        qa_value = "> 0.5"
        sza = "< 80"
        mode = "== 1"
        ch4 = "1600 < x < 2200"
        """
        tmpfile = tempname() * ".toml"
        write(tmpfile, toml_content)

        config = load_config(tmpfile)

        @test config.basic["lat"] == "latitude"
        @test config.basic["lon_bnd"] == "lon_corners"
        @test length(config.grid_vars) == 2
        @test config.grid_vars["sif"] == "SIF_757nm"
        @test config.file_pattern == "data_YYYY-MM-DD_*.nc"
        @test config.folder == "/tmp/test_data/"

        # Check filter rules
        @test length(config.filters) == 4
        rules = Dict(r.variable => r for r in config.filters)
        @test rules["qa_value"].op == :gt
        @test rules["qa_value"].lo == 0.5
        @test rules["sza"].op == :lt
        @test rules["sza"].lo == 80.0
        @test rules["mode"].op == :eq
        @test rules["mode"].lo == 1.0
        @test rules["ch4"].op == :between
        @test rules["ch4"].lo == 1600.0
        @test rules["ch4"].hi == 2200.0

        rm(tmpfile)
    end

    @testset "load_config — JSON backward compatibility (legacy filters)" begin
        json_content = """
        {
            "basic": {"lat": "lat", "lon": "lon", "lat_bnd": "lat_b", "lon_bnd": "lon_b"},
            "grid": {"var1": "path/to/var1"},
            "filter_gt": {"qa": 0.5},
            "filter_lt": {"sza": 80},
            "filter_eq": {"mode": 1},
            "filePattern": "*.nc",
            "folder": "/data/"
        }
        """
        tmpfile = tempname() * ".json"
        write(tmpfile, json_content)

        config = load_config(tmpfile)

        @test length(config.filters) == 3
        rules = Dict(r.variable => r for r in config.filters)
        @test rules["qa"].op == :gt
        @test rules["qa"].lo == 0.5
        @test rules["sza"].op == :lt
        @test rules["sza"].lo == 80.0
        @test rules["mode"].op == :eq
        @test rules["mode"].lo == 1.0

        rm(tmpfile)
    end

    @testset "load_config — minimal TOML (no filters)" begin
        toml_content = """
        filePattern = "*.nc"
        folder = "/data/"

        [basic]
        lat = "lat"
        lon = "lon"
        lat_bnd = "lat_b"
        lon_bnd = "lon_b"

        [grid]
        var1 = "path/to/var1"
        """
        tmpfile = tempname() * ".toml"
        write(tmpfile, toml_content)

        config = load_config(tmpfile)

        @test isempty(config.filters)
        @test length(config.grid_vars) == 1

        rm(tmpfile)
    end

    @testset "load_config — center config without basic section" begin
        toml_content = """
        filePattern = "*.hdf"
        folder = "/data/"

        [center]
        scale_factor = 0.0001

        [grid]
        var1 = "Nadir_Reflectance_Band1"
        """
        tmpfile = tempname() * ".toml"
        write(tmpfile, toml_content)

        config = load_config(tmpfile)

        @test isempty(config.basic)
        @test config.options["scale_factor"] == 0.0001
        @test config.grid_vars["var1"] == "Nadir_Reflectance_Band1"

        rm(tmpfile)
    end

    @testset "load_config — circular radius options" begin
        toml_content = """
        filePattern = "*.nc"
        folder = "/data/"

        [basic]
        lat = "Latitude"
        lon = "Longitude"

        [circle]
        radius = 5.25
        radius_unit = "km"

        [grid]
        sif = "Daily_Averaged_SIF"
        """
        tmpfile = tempname() * ".toml"
        write(tmpfile, toml_content)

        config = load_config(tmpfile)

        @test config.basic["lat"] == "Latitude"
        @test config.options["radius"] == 5.25
        @test config.options["radius_unit"] == "km"

        rm(tmpfile)
    end

    @testset "load_config — output section requirements" begin
        mktempdir(mkpath(joinpath(@__DIR__, "..", ".scratch"))) do dir
            path = joinpath(dir, "cfg.toml")
            for empty_cfg in (
                "[basic]\nlat = \"lat\"\n",
                "[basic]\nlat = \"lat\"\n[grid]\n",
                "[basic]\nlat = \"lat\"\n[grid]\n[derived]\n",
            )
                write(path, empty_cfg)
                @test_throws ErrorException load_config(path)
            end

            write(path, """
            [basic]
            lat = "lat"
            lon = "lon"
            [derived.sif740]
            operation = "identity"
            inputs = ["SIF_740nm"]
            valid_with = ["SIF_Uncertainty_740nm"]
            """)
            cfg = load_config(path)
            @test isempty(cfg.grid_vars)
            @test SatelliteGridding._output_variables(cfg) == ["sif740"]
            @test cfg.derived["sif740"] == SatelliteGridding.DerivedVariable(
                SatelliteGridding.Identity(), ["SIF_740nm"], ["SIF_Uncertainty_740nm"])
        end
    end

    @testset "filter expression parsing" begin
        parse = SatelliteGridding._parse_filter_expr

        r = parse("sza", "< 80")
        @test r.op == :lt && r.lo == 80.0

        r = parse("qa", "> 0.5")
        @test r.op == :gt && r.lo == 0.5

        r = parse("mode", "== 1")
        @test r.op == :eq && r.lo == 1.0

        r = parse("ch4", "1600 < x < 2200")
        @test r.op == :between && r.lo == 1600.0 && r.hi == 2200.0

        r = parse("ch4", "1.6e3 < x < 2.2e3")
        @test r.op == :between && r.lo ≈ 1600.0 && r.hi ≈ 2200.0

        @test parse("mode", "x ≤ +1e0").op == :le
        @test parse("mode", "≥ .5").op == :ge
        r = parse("mode", "−1<x≤1.")
        @test r.op == :between && r.lo == -1 && r.hi == 1 && r.upper.inclusive
        @test parse("/Metadata/MeasurementMode", 1).op == :eq

        for expr in ("0 < wrong < 2", "0 < 1 < 2", "1+2", "== 1e+", "<= 1e999",
                     "== NaN", "== Inf", "== 1 || x == 4", "== 1\n> 0",
                     true, Inf, [1, 2], Dict("mode" => "== 0"))
            @test_throws ArgumentError parse("mode", expr)
        end
        for path in ("", "/", "Metadata//MeasurementMode", "Metadata/")
            @test_throws ArgumentError parse(path, "== 1")
        end

        mktempdir() do dir
            path = joinpath(dir, "config.toml")
            prefix = "[grid]\nsignal = \"signal\"\n"
            for (body, diagnostic) in (
                ("[filters]\nflag = 0", "use [filter]"),
                ("[fitler]\nflag = 0", "unknown table [fitler]"),
                ("[basic.filter]\n\"Metadata/MeasurementMode\" = \"-1 < x < 2\"", "[basic.filter] is not a filter section"),
                ("[grid.filter]\nflag = 0", "[grid.filter] is not a filter section"),
                ("[basic.filtter]\nflag = 0", "[basic] entry \"filtter\" must be a variable path"),
                ("[[fitler]]\nflag = 0", "unknown array of tables [[fitler]]"),
                ("[[filter]]\nflag = 0", "[filter] must be a table"),
                ("[options.filter]\nflag = 0", "[options.filter] is not a filter section"),
                ("[filter]\nMetadata.MeasurementMode = \"== 0\"", "[filter] \"Metadata\""),
                ("[filter]\n\"Metadata/MeasurementMode\" = \"0 < y < 2\"", "\"Metadata/MeasurementMode\""),
            )
                write(path, prefix * body)
                err = try
                    load_config(path)
                catch e
                    e
                end
                @test err isa ArgumentError
                @test occursin(path, sprint(showerror, err))
                @test occursin(diagnostic, sprint(showerror, err))
            end
            # A valid rule must not mask a second, misplaced rule.
            write(path, prefix * "[filter]\nQuality_Flag = \"== 0\"\n[basic.filter]\n\"Metadata/MeasurementMode\" = \"-1 < x < 2\"")
            @test_throws ArgumentError load_config(path)

            write(path, prefix * "filter = \"signal_filter\"\n")
            @test load_config(path).grid_vars["filter"] == "signal_filter"
            write(path, "filter = 2\n" * prefix)
            @test_throws ArgumentError load_config(path)

            # Quoted and bare simple keys map to the same variable name.
            for key in ("Quality_Flag", "\"Quality_Flag\"")
                write(path, prefix * "[filter]\n$key = \"<= 0\"")
                @test only(load_config(path).filters).variable == "Quality_Flag"
            end
        end

        @test_throws ArgumentError parse("var", "not a filter")
    end

    @testset "Shipped TOML configs" begin
        examples = readdir(joinpath(@__DIR__, "..", "examples"); join=true)
        configs = filter(path -> endswith(path, ".toml"), examples)
        @test !isempty(configs)
        for path in configs
            @testset "$(basename(path))" begin
                @test load_config(path) isa DataSourceConfig
            end
        end
    end

    @testset "GridSpec construction" begin
        gs = GridSpec(lat_min=-10.0f0, lat_max=10.0f0,
                      lon_min=-20.0f0, lon_max=20.0f0,
                      dlat=5.0f0, dlon=10.0f0)

        @test gs.lat ≈ Float32[-7.5, -2.5, 2.5, 7.5]
        @test gs.lon ≈ Float32[-15.0, -5.0, 5.0, 15.0]
        @test length(gs.lat) == 4
        @test length(gs.lon) == 4
    end

    @testset "TimeSpec construction" begin
        ts = TimeSpec(DateTime("2020-01-01"), DateTime("2020-12-31"),
                      Dates.Day(8); oversample_temporal=2.0f0)

        @test ts.start_date == DateTime("2020-01-01")
        @test ts.oversample_temporal == 2.0f0
        @test ts.time_step == Dates.Day(8)
    end

    @testset "CLI argument helpers" begin
        args = Dict(
            "latMin" => -45.0f0, "latMax" => 45.0f0,
            "lonMin" => -90.0f0, "lonMax" => 90.0f0,
            "dLat" => 2.0f0, "dLon" => 2.0f0,
            "startDate" => "2020-06-01", "stopDate" => "2020-06-30",
            "dDays" => 8, "monthly" => false,
            "oversample_temporal" => 1.0f0,
        )

        gs = args_to_grid_spec(args)
        @test length(gs.lat) == 45
        @test length(gs.lon) == 90

        ts = args_to_time_spec(args)
        @test ts.start_date == DateTime("2020-06-01")
        @test ts.time_step == Dates.Day(8)
    end
end
