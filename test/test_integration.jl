@testset "Integration — end-to-end L2 gridding" begin

    @testset "Setup validation preserves output and failures close handles" begin
        mktempdir() do dir
            cfg = DataSourceConfig(Dict("lat" => "lat", "lon" => "lon",
                                        "lat_bnd" => "lat_bounds", "lon_bnd" => "lon_bounds"),
                OrderedDict("signal" => "signal"), FilterRule[], "*.nc", dir)
            gs = GridSpec(lat_min=0f0, lat_max=1f0, lon_min=0f0, lon_max=1f0, dlat=1f0, dlon=1f0)
            ts = TimeSpec(DateTime(2020, 1, 1), DateTime(2020, 1, 1), Dates.Day(1))
            outfile = joinpath(dir, "existing.nc")
            write(outfile, "preserve this file on invalid configuration")
            @test_throws ErrorException grid_center(cfg, gs, ts; outfile=outfile, geo_provider=:invalid)
            @test read(outfile, String) == "preserve this file on invalid configuration"
            @test_throws ErrorException grid_l2(cfg, HEALPixGridSpec(nside=4), ts;
                outfile=outfile, zarr_out=joinpath(dir, "healpix.zarr"))
            @test read(outfile, String) == "preserve this file on invalid configuration"

            # Validate the geolocation lookup before truncating an existing file.
            @test_throws Exception grid_center(cfg, gs, ts; outfile=outfile,
                geo_provider=:lut, geo_table=joinpath(dir, "missing_lookup.nc"))
            @test read(outfile, String) == "preserve this file on invalid configuration"

            # Fail after opening output: a requested vegetation variable collides
            # with a configured science variable. Closure must not wait for GC.
            collision = DataSourceConfig(cfg.basic, OrderedDict("EVI" => "signal"),
                                          cfg.filters, cfg.file_pattern, cfg.folder)
            @test_throws Exception grid_center(collision, gs, ts; outfile=outfile,
                                               geo_provider=:variables, veg_indices=true)
            if isdir("/proc/self/fd")
                open_output_handles = count(readdir("/proc/self/fd"; join=true)) do fd
                    try
                        readlink(fd) == outfile
                    catch
                        false
                    end
                end
                @test open_output_handles == 0
            end
        end
    end

    @testset "Synthetic L2 file → grid_l2 pipeline" begin
        test_dir = mktempdir()

        # --- Create synthetic L2 NetCDF file ---
        # Small 10°×10° domain, 2° resolution → 5×5 grid
        # 20 footprints with known positions and signal values
        n_soundings = 20
        input_file = joinpath(test_dir, "TROPO_SIF_2020-01-01_test.nc")

        ds = Dataset(input_file, "c")
        defDim(ds, "x", n_soundings)
        defDim(ds, "nv", 4)

        # Center coordinates: scattered across the domain
        lats_center = Float32[1, 2, 3, 4, 5, 6, 7, 8, 9, 1,
                              2, 3, 4, 5, 6, 7, 8, 9, 5, 5]
        lons_center = Float32[1, 2, 3, 4, 5, 6, 7, 8, 9, 9,
                              8, 7, 6, 5, 4, 3, 2, 1, 5, 5]

        # Create small footprints (0.5° × 0.5°) around each center
        # All will fit within a single 2° grid cell (fast path)
        lat_bnds = zeros(Float32, n_soundings, 4)
        lon_bnds = zeros(Float32, n_soundings, 4)
        for i in 1:n_soundings
            dx = 0.25f0
            # Corners: SW, SE, NE, NW
            lat_bnds[i, :] = [lats_center[i] - dx, lats_center[i] - dx,
                              lats_center[i] + dx, lats_center[i] + dx]
            lon_bnds[i, :] = [lons_center[i] - dx, lons_center[i] + dx,
                              lons_center[i] + dx, lons_center[i] - dx]
        end

        # Signal = lat + lon (known analytical function)
        signal = lats_center .+ lons_center

        v_lat = defVar(ds, "lat", Float32, ("x",))
        v_lon = defVar(ds, "lon", Float32, ("x",))
        v_lat_bnd = defVar(ds, "lat_bnds", Float32, ("x", "nv"))
        v_lon_bnd = defVar(ds, "lon_bnds", Float32, ("x", "nv"))
        v_sif = defVar(ds, "sif", Float32, ("x",),
                       attrib=["units" => "mW/m²/sr/nm", "long_name" => "SIF"])
        v_sza = defVar(ds, "sza", Float32, ("x",))

        v_lat[:] = lats_center
        v_lon[:] = lons_center
        v_lat_bnd[:, :] = lat_bnds
        v_lon_bnd[:, :] = lon_bnds
        v_sif[:] = signal
        v_sza[:] = fill(Float32(30.0), n_soundings)  # all pass sza < 80 filter

        close(ds)

        # --- Create TOML config ---
        config_file = joinpath(test_dir, "test_config.toml")
        config_toml = """
        filePattern = "TROPO_SIF_YYYY-MM-DD_*.nc"
        folder = "$(replace(test_dir, "\\" => "/"))/"

        [basic]
        lat = "lat"
        lon = "lon"
        lat_bnd = "lat_bnds"
        lon_bnd = "lon_bnds"

        [grid]
        sif = "sif"

        [filter]
        sza = "< 80"
        """
        write(config_file, config_toml)

        # --- Run through dispatch API ---
        output_file = joinpath(test_dir, "output.nc")
        config = load_config(config_file)
        grid_spec = GridSpec(lat_min=0.0f0, lat_max=10.0f0,
                             lon_min=0.0f0, lon_max=10.0f0,
                             dlat=2.0f0, dlon=2.0f0)
        time_spec = TimeSpec(DateTime("2020-01-01"), DateTime("2020-01-01"),
                             Dates.Day(1); oversample_temporal=1.0f0)

        grid(config, grid_spec, time_spec, SubpixelGridding(n_oversample=10);
             compute_std=true, outfile=output_file)

        # --- Verify output ---
        ds_out = Dataset(output_file)

        @test size(ds_out["lat"]) == (5,)
        @test size(ds_out["lon"]) == (5,)
        @test size(ds_out["time"]) == (1,)

        weights = ds_out["n"][:, :, 1]
        sif_grid = ds_out["sif"][:, :, 1]

        # At least some cells should have data
        @test maximum(weights) > 0

        # Cells with data should have reasonable SIF values (between 2 and 18)
        for i in eachindex(sif_grid)
            if weights[i] > 0 && sif_grid[i] > -999
                @test 1.0f0 < sif_grid[i] < 19.0f0
            end
        end

        # The center cell (lon=4-6, lat=4-6, center at 5,5) has footprints 19 and 20
        # both with signal = 5+5 = 10. Check that cell.
        # Grid indices: lon index 3 (covers 4-6°), lat index 3 (covers 4-6°)
        center_lon_idx = 3
        center_lat_idx = 3
        if weights[center_lon_idx, center_lat_idx] > 0
            @test sif_grid[center_lon_idx, center_lat_idx] ≈ 10.0f0 rtol=0.1
        end

        # Check that std was computed (should exist and be non-negative where data exists)
        sif_std = ds_out["sif_std"][:, :, 1]
        for i in eachindex(sif_std)
            if weights[i] > 0 && sif_std[i] > -999
                @test sif_std[i] >= 0
            end
        end

        close(ds_out)

        # Cleanup
        rm(test_dir; recursive=true)
    end

    @testset "Synthetic circular footprint file → grid_l2 pipeline" begin
        test_dir = mktempdir()
        input_file = joinpath(test_dir, "GOSAT_2020-01-01.nc")

        ds = Dataset(input_file, "c")
        defDim(ds, "x", 1)
        defDim(ds, "nv", 4)

        v_lat_bnd = defVar(ds, "Latitude_corners", Float32, ("x", "nv"))
        v_lon_bnd = defVar(ds, "Longitude_corners", Float32, ("x", "nv"))
        v_sif = defVar(ds, "Daily_Averaged_SIF", Float32, ("x",))

        v_lat_bnd[:, :] = Float32[1.0 1.0 3.0 3.0]
        v_lon_bnd[:, :] = Float32[1.0 3.0 3.0 1.0]
        v_sif[:] = Float32[10.0]
        close(ds)

        config_file = joinpath(test_dir, "gosat_config.toml")
        config_toml = """
        filePattern = "GOSAT_YYYY-MM-DD.nc"
        folder = "$(replace(test_dir, "\\" => "/"))/"

        [basic]
        lat_bnd = "Latitude_corners"
        lon_bnd = "Longitude_corners"

        [grid]
        sif = "Daily_Averaged_SIF"
        """
        write(config_file, config_toml)

        output_file = joinpath(test_dir, "gosat_output.nc")
        config = load_config(config_file)
        grid_spec = GridSpec(lat_min=0.0f0, lat_max=4.0f0,
                             lon_min=0.0f0, lon_max=4.0f0,
                             dlat=1.0f0, dlon=1.0f0)
        time_spec = TimeSpec(DateTime("2020-01-01"), DateTime("2020-01-01"),
                             Dates.Day(1))

        grid(config, grid_spec, time_spec, CircularFootprintGridding(n_oversample=100);
             outfile=output_file)

        ds_out = Dataset(output_file)
        weights = ds_out["n"][:, :, 1]
        sif = ds_out["sif"][:, :, 1]

        @test sum(weights) ≈ 1.0f0 rtol=2f-5
        @test weights[2, 2] ≈ 0.25f0 atol=0.01f0
        @test weights[3, 2] ≈ 0.25f0 atol=0.01f0
        @test weights[2, 3] ≈ 0.25f0 atol=0.01f0
        @test weights[3, 3] ≈ 0.25f0 atol=0.01f0

        for idx in CartesianIndices(weights)
            if weights[idx] > 0
                @test sif[idx] ≈ 10.0f0
            end
        end

        close(ds_out)

        output_file_ka = joinpath(test_dir, "gosat_output_ka.nc")
        grid(config, grid_spec, time_spec, CircularFootprintGridding(n_oversample=100);
             backend=CPU(), outfile=output_file_ka)

        ds_out_ka = Dataset(output_file_ka)
        weights_ka = ds_out_ka["n"][:, :, 1]
        sif_ka = ds_out_ka["sif"][:, :, 1]

        @test weights_ka ≈ weights rtol=2f-5
        for idx in CartesianIndices(weights_ka)
            if weights_ka[idx] > 0
                @test sif_ka[idx] ≈ 10.0f0
            end
        end

        close(ds_out_ka)
        rm(test_dir; recursive=true)
    end

    @testset "Synthetic center-radius circular file → grid_l2 pipeline" begin
        test_dir = mktempdir()
        input_file = joinpath(test_dir, "GOSAT_RADIUS_2020-01-01.nc")

        ds = Dataset(input_file, "c")
        defDim(ds, "x", 1)

        v_lat = defVar(ds, "Latitude", Float32, ("x",))
        v_lon = defVar(ds, "Longitude", Float32, ("x",))
        v_radius = defVar(ds, "FootprintRadius", Float32, ("x",))
        v_sif = defVar(ds, "Daily_Averaged_SIF", Float32, ("x",))

        v_lat[:] = Float32[0.0]
        v_lon[:] = Float32[2.0]
        v_radius[:] = Float32[1.0]
        v_sif[:] = Float32[10.0]
        close(ds)

        config_file = joinpath(test_dir, "gosat_radius_config.toml")
        config_toml = """
        filePattern = "GOSAT_RADIUS_YYYY-MM-DD.nc"
        folder = "$(replace(test_dir, "\\" => "/"))/"

        [basic]
        lat = "Latitude"
        lon = "Longitude"
        radius = "FootprintRadius"

        [circle]
        radius_unit = "degrees"

        [grid]
        sif = "Daily_Averaged_SIF"
        """
        write(config_file, config_toml)

        output_file = joinpath(test_dir, "gosat_radius_output.nc")
        config = load_config(config_file)
        grid_spec = GridSpec(lat_min=-2.0f0, lat_max=2.0f0,
                             lon_min=0.0f0, lon_max=4.0f0,
                             dlat=1.0f0, dlon=1.0f0)
        time_spec = TimeSpec(DateTime("2020-01-01"), DateTime("2020-01-01"),
                             Dates.Day(1))

        grid(config, grid_spec, time_spec, CircularFootprintGridding(n_oversample=100);
             outfile=output_file)

        ds_out = Dataset(output_file)
        weights = ds_out["n"][:, :, 1]
        sif = ds_out["sif"][:, :, 1]

        @test sum(weights) ≈ 1.0f0 rtol=2f-5
        @test weights[2, 2] ≈ 0.25f0 atol=0.01f0
        @test weights[3, 2] ≈ 0.25f0 atol=0.01f0
        @test weights[2, 3] ≈ 0.25f0 atol=0.01f0
        @test weights[3, 3] ≈ 0.25f0 atol=0.01f0

        for idx in CartesianIndices(weights)
            if weights[idx] > 0
                @test sif[idx] ≈ 10.0f0
            end
        end

        close(ds_out)

        output_file_ka = joinpath(test_dir, "gosat_radius_output_ka.nc")
        grid(config, grid_spec, time_spec, CircularFootprintGridding(n_oversample=100);
             backend=CPU(), outfile=output_file_ka)

        ds_out_ka = Dataset(output_file_ka)
        weights_ka = ds_out_ka["n"][:, :, 1]
        sif_ka = ds_out_ka["sif"][:, :, 1]

        @test weights_ka ≈ weights rtol=2f-5
        for idx in CartesianIndices(weights_ka)
            if weights_ka[idx] > 0
                @test sif_ka[idx] ≈ 10.0f0
            end
        end

        close(ds_out_ka)
        rm(test_dir; recursive=true)
    end

    @testset "Synthetic center-coordinate file → grid_center pipeline" begin
        test_dir = mktempdir()
        input_file = joinpath(test_dir, "CENTER_2020-01-01.nc")

        ds = Dataset(input_file, "c")
        defDim(ds, "y", 2)
        defDim(ds, "x", 2)
        v_lat = defVar(ds, "lat", Float32, ("y", "x"))
        v_lon = defVar(ds, "lon", Float32, ("y", "x"))
        v_band = defVar(ds, "band", Float32, ("y", "x"))

        v_lat[:, :] = Float32[0.5 0.5; 2.5 2.5]
        v_lon[:, :] = Float32[0.5 2.5; 0.5 2.5]
        v_band[:, :] = Float32[10 20; 30 40]
        close(ds)

        config_file = joinpath(test_dir, "center_config.toml")
        config_toml = """
        filePattern = "CENTER_YYYY-MM-DD.nc"
        folder = "$(replace(test_dir, "\\" => "/"))/"

        [basic]
        lat = "lat"
        lon = "lon"

        [center]
        min_count = 1

        [grid]
        band = "band"
        """
        write(config_file, config_toml)

        output_file = joinpath(test_dir, "center_output.nc")
        config = load_config(config_file)
        grid_spec = GridSpec(lat_min=0.0f0, lat_max=4.0f0,
                             lon_min=0.0f0, lon_max=4.0f0,
                             dlat=2.0f0, dlon=2.0f0)
        time_spec = TimeSpec(DateTime("2020-01-01"), DateTime("2020-01-01"),
                             Dates.Day(1))

        grid(config, grid_spec, time_spec, CenterPointGridding(); outfile=output_file)

        ds_out = Dataset(output_file)
        weights = ds_out["n"][:, :, 1]
        band = ds_out["band"][:, :, 1]

        @test weights ≈ Float32[1 1; 1 1]
        @test band[1, 1] ≈ 10.0f0
        @test band[2, 1] ≈ 20.0f0
        @test band[1, 2] ≈ 30.0f0
        @test band[2, 2] ≈ 40.0f0

        close(ds_out)
        rm(test_dir; recursive=true)
    end

    @testset "Generated MODIS geolocation cache → grid_center pipeline" begin
        test_dir = mktempdir()
        input_file = joinpath(test_dir, "MCD43A4.A2020001.h18v09.test.nc")

        lat_ul, lon_ul = modis_sinusoidal_latlon(8, 4, 1, 1)
        @test lat_ul ≈ 49.997917f0 atol=1f-5
        @test lon_ul ≈ -155.5624f0 atol=1f-4

        ds = Dataset(input_file, "c")
        defDim(ds, "y", 2)
        defDim(ds, "x", 2)
        v_band = defVar(ds, "Nadir_Reflectance_Band1", Float32, ("y", "x"))
        v_band[:, :] = Float32[10 20; 30 40]
        close(ds)

        config_file = joinpath(test_dir, "modis_center_config.toml")
        config_toml = """
        filePattern = "MCD43A4.AYYYYDOY.*.nc"
        folder = "$(replace(test_dir, "\\" => "/"))/"

        [center]
        min_count = 1
        modis_pixels = 2

        [grid]
        band = "Nadir_Reflectance_Band1"
        """
        write(config_file, config_toml)

        output_file = joinpath(test_dir, "modis_center_output.nc")
        geo_cache = joinpath(test_dir, "geo_cache")
        config = load_config(config_file)
        grid_spec = GridSpec(lat_min=-10.0f0, lat_max=0.0f0,
                             lon_min=0.0f0, lon_max=10.0f0,
                             dlat=5.0f0, dlon=5.0f0)
        time_spec = TimeSpec(DateTime("2020-01-01"), DateTime("2020-01-01"),
                             Dates.Day(1))

        grid(config, grid_spec, time_spec, CenterPointGridding();
             geo_cache=geo_cache,
             geo_provider=:modis,
             outfile=output_file)

        @test isfile(modis_tile_cache_path(geo_cache, 18, 9; pixels=2))

        ds_out = Dataset(output_file)
        weights = ds_out["n"][:, :, 1]
        band = ds_out["band"][:, :, 1]

        @test weights ≈ Float32[1 1; 1 1]
        @test band[1, 1] ≈ 30.0f0
        @test band[2, 1] ≈ 40.0f0
        @test band[1, 2] ≈ 10.0f0
        @test band[2, 2] ≈ 20.0f0

        close(ds_out)
        rm(test_dir; recursive=true)
    end

    @testset "File pattern resolution" begin
        @test SatelliteGridding._resolve_date_placeholders(
            "data_YYYY-MM-DD.nc", DateTime("2020-03-15")) == "data_2020-03-15.nc"

        @test SatelliteGridding._resolve_date_placeholders(
            "YYYY/DOY/file.nc", DateTime("2020-02-01")) == "2020/032/file.nc"

        mktempdir() do dir
            literal = joinpath(dir, "literal_DD_MM_YY_DOY")
            mkpath(literal)
            file = joinpath(literal, "input_2020-02-01.nc")
            write(file, "synthetic input")
            @test find_files("input_YYYY-MM-DD.nc", literal, DateTime(2020, 2, 1)) == [file]

            dated = joinpath(literal, "2020", "032")
            mkpath(dated)
            dated_file = joinpath(dated, "input.nc")
            write(dated_file, "synthetic input")
            @test find_files("input.nc", joinpath(literal, "YYYY", "DOY"), DateTime(2020, 2, 1)) == [dated_file]
            mkdir(joinpath(dated, "directory.nc"))
            @test find_files("*.nc", dated, DateTime(2020, 2, 1)) == [dated_file]
        end
    end
end
struct _FallbackDerivedOp <: SatelliteGridding.AbstractDerivedOperation end

@testset "Explicit lists and derived soundings" begin
    S = SatelliteGridding
    mktempdir() do dir
        files = [joinpath(dir, name) for name in ("z-granule.nc", "a-granule.nc")]
        third = joinpath(dir, "third-granule.nc")
        for (file, label) in zip([files; third], ("First listed", "Second listed", "Third listed"))
            _accuracy_input(file, fill((8.1, 8.2, 3.1, 3.2), 4), Float32[2, 8, 50, 999];
                            qa=Float32[1, 1, 1, NCDatasets.fillvalue(Float32)])
            Dataset(file, "a") do ds
                ds["signal"].attrib["long_name"] = label
                science = defGroup(ds, "Science")
                factor = defVar(science, "correction", Int16, ("sounding",);
                                attrib=["scale_factor" => 0.5f0, "units" => "1",
                                        "missing_value" => NCDatasets.fillvalue(Int16)])
                factor.var[:] = Int16[4, 2, NCDatasets.fillvalue(Int16), 10]
                companion = defVar(science, "companion", Float32, ("sounding",);
                                   attrib=["missing_value" => -999.0f0])
                companion.var[:] = Float32[1.0f0, -999.0f0, 1.0f0, 1.0f0]
            end
        end
        config_path = joinpath(dir, "config.toml")
        write(config_path, """
            [basic]
            lat = "lat"
            lon = "lon"
            lat_bnd = "lat_bounds"
            lon_bnd = "lon_bounds"
            [grid]
            signal = "signal"
            [filter]
            qa = ">= 1"
            [derived.daily]
            operation = "product"
            inputs = ["signal", "Science/correction"]
            [derived.three_inputs]
            operation = "product"
            inputs = ["signal", "Science/correction", "Science/correction"]
            [metadata.overrides.daily]
            units = "custom"
            long_name = "Daily signal"
            [center]
            min_count = 1
            """)
        config = load_config(config_path)
        @test isempty(config.file_pattern) && isempty(config.folder)
        @test S._output_variables(config) == ["signal", "daily", "three_inputs"]
        for bad in (Dict("operation" => "sum", "inputs" => ["a", "b"]),
                    Dict("operation" => "product", "inputs" => ["a"]),
                    Dict("operation" => "product", "inputs" => ["a", "b"], "unexpected" => 1),
                    Dict("operation" => "identity", "inputs" => String[]),
                    Dict("operation" => "identity", "inputs" => ["a", "b"]),
                    Dict("operation" => "identity", "inputs" => "a"),
                    Dict("operation" => "identity", "inputs" => [" "]),
                    Dict("operation" => "identity", "inputs" => ["a"], "unexpected" => 1),
                    Dict("operation" => "identity", "inputs" => ["a"], "valid_with" => String[]),
                    Dict("operation" => "identity", "inputs" => ["a"], "valid_with" => [""]),
                    Dict("operation" => "identity", "inputs" => ["a"], "valid_with" => ["   "]),
                    Dict("operation" => "identity", "inputs" => ["a"], "valid_with" => "b"),
                    Dict("operation" => "identity", "inputs" => ["a"], "valid_with" => [1]),
                    Dict("operation" => "product", "inputs" => ["a", "b"], "valid_with" => String[]),
                    Dict("operation" => "product", "inputs" => ["a", "b"], "valid_with" => ["c"], "unexpected" => 1))
            @test_throws ArgumentError S._parse_derived(Dict("bad" => bad), config.grid_vars)
        end
        parsed_valid_with = S._parse_derived(Dict(
            "id_plain" => Dict("operation" => "identity", "inputs" => ["a"]),
            "id_masked" => Dict("operation" => "identity", "inputs" => ["a"], "valid_with" => ["b"]),
            "prod_masked" => Dict("operation" => "product", "inputs" => ["a", "b"], "valid_with" => ["c", "d"]),
        ), config.grid_vars)
        @test parsed_valid_with["id_plain"] == S.DerivedVariable(S.Identity(), ["a"], String[])
        @test parsed_valid_with["id_masked"] == S.DerivedVariable(S.Identity(), ["a"], ["b"])
        @test parsed_valid_with["prod_masked"] == S.DerivedVariable(S.Product(), ["a", "b"], ["c", "d"])
        @test S._derived_units(S.Product(), ["mW/m2/sr/nm", "1"]) == "mW/m2/sr/nm"
        @test S._derived_units(S.Product(), ["W/m^2/sr/µm", "n/a"]) == "W/m^2/sr/µm"
        @test S._derived_units(S.Product(), ["ppm", "m"]) == "ppm m"
        @test S._derived_units(S.Product(), ["mW/m2/sr/nm", "s"]) == "(mW/m2/sr/nm) s"
        @test S._derived_units(S.Product(), ["1", " "]) == "1"
        @test S._derived_units(S.Product(), ["ppm", nothing]) === nothing
        @test S._derived_long_name(S.Product(), ["a", "b"], nothing) == "product of a and b"
        @test !hasmethod(S._derived_long_name, Tuple{S.Product, Vector{String}})
        @test_throws ArgumentError("derived.x.inputs must contain between 2 and 3 input variable path(s)") S._parse_derived_inputs("x", Dict("inputs" => ["a"]), 2, 3)
        @test_throws ArgumentError("derived.x.inputs must contain exactly 1 input variable path(s)") S._parse_derived_inputs("x", Dict("inputs" => ["a", "b"]), 1, 1)
        @test_throws ArgumentError("derived.x.inputs must contain at least 2 input variable path(s)") S._parse_derived_inputs("x", Dict("inputs" => ["a"]), 2, nothing)

        # Fallback metadata methods for a new AbstractDerivedOperation subtype.
        @test S._derived_long_name(_FallbackDerivedOp(), ["a"], nothing) === nothing
        @test S._derived_units(_FallbackDerivedOp(), ["ppm"]) === nothing

        # Every concrete AbstractDerivedOperation subtype provides parsing, deriving, and metadata methods.
        op_types = DataType[
            getfield(S, sym) for sym in names(S; all=true)
            if isdefined(S, sym) && getfield(S, sym) isa DataType &&
               getfield(S, sym) <: S.AbstractDerivedOperation && !isabstracttype(getfield(S, sym))
        ]
        @test S.Identity in op_types && S.Product in op_types
        unknown_parse_method = which(S._parse_derived_operation, Tuple{Val{:__unknown__}, String, Dict{String,Any}})
        for Op in op_types
            op_sym = Symbol(lowercase(string(nameof(Op))))
            @test which(S._parse_derived_operation, Tuple{Val{op_sym}, String, Dict{String,Any}}) !== unknown_parse_method
            @test hasmethod(S._derive!, Tuple{Vector{Float64}, Op, Vector{String}, Function})
            @test hasmethod(S._derived_long_name, Tuple{Op, Vector{String}, Any})
            @test hasmethod(S._derived_units, Tuple{Op, Vector{Union{Nothing,String}}})
            @test hasmethod(S._capture_derived_attributes!,
                            Tuple{Op, S.InputMetadata, Any, String, Vector{String}, Vector{String}})
        end
        mapping = Dict("2021-01-01" => files, "2021-01-03" => [third])
        outside = joinpath(dir, "outside.nc")
        missing_outside = joinpath(dir, "absent.nc")
        touch(outside)
        supplied = merge(mapping, Dict("2021-01-06" => [outside, missing_outside]))
        list_path = joinpath(dir, "files.json")
        write(list_path, S.JSON.json(supplied))
        source = load_file_list(list_path)
        start = DateTime(2021, 1, 1)
        stop = DateTime(2021, 1, 3)
        @test input_files(source, Date(start)) == files
        @test isempty(input_files(source, Date(start) + Day(1)))
        @test input_files(source, start, stop) == [files; third]
        @test_throws ArgumentError FileListInputSource(Dict("2021-1-2" => files))
        @test_throws ArgumentError FileListInputSource(Dict("2021-01-02" => first(files)))

        rect = GridSpec(lat_min=0.0, lat_max=10.0, lon_min=0.0, lon_max=10.0,
                        dlon=10.0, dlat=10.0)
        tiled = TimeSpec(start, stop, Day(1))
        rolled = TimeSpec(start, stop, Day(1); sample_step=Day(1), window_halfwidth_days=1)
        nc = joinpath(dir, "out.nc")
        @test_throws ArgumentError grid_l2(config, rect, tiled; outfile=nc, verbose=false)
        alias_path = joinpath(dir, "alias.nc")
        symlink(first(files), alias_path)
        for duplicate in (Dict(Date(start) => [first(files), alias_path]),
                          Dict(Date(start) => files, Date(stop) + Day(3) => [alias_path]))
            @test_throws ArgumentError FileListInputSource(duplicate)
            @test_throws ArgumentError grid_l2(config, rect, rolled; input_source=duplicate,
                                              outfile=nc, verbose=false)
            @test !ispath(nc)
        end
        no_input = Dict("2021-01-06" => [outside, missing_outside])
        untouched_store = joinpath(dir, "untouched.zarr")
        @test_throws ErrorException grid_l2(config, rect, rolled; input_source=no_input,
                                            outfile=nc, zarr_out=untouched_store, verbose=false)
        @test !ispath(nc) && !ispath(untouched_store)
        write(nc, "existing netCDF sentinel")
        mkpath(untouched_store)
        sentinel = joinpath(untouched_store, "sentinel")
        write(sentinel, "existing Zarr sentinel")
        @test_throws ErrorException grid_l2(config, rect, tiled; input_source=no_input,
                                            outfile=nc, zarr_out=untouched_store, verbose=false)
        @test_throws ErrorException grid_center(config, rect, tiled; input_source=no_input,
                                                outfile=nc, verbose=false)
        @test read(nc, String) == "existing netCDF sentinel"
        @test readdir(untouched_store) == ["sentinel"]
        @test read(sentinel, String) == "existing Zarr sentinel"
        for path in (joinpath(dir, "missing.nc"), joinpath(dir, "empty.nc"))
            endswith(path, "empty.nc") && touch(path)
            bad = FileListInputSource(Dict(Date(start) => [path]))
            @test_throws ArgumentError grid_l2(config, rect, tiled; input_source=bad, outfile=nc,
                                               verbose=false, keep_going=true)
        end

        for (schedule, backend, weights) in ((tiled, nothing, [4, 0, 2]), (rolled, CPU(), [4, 6, 2]))
            config.options["output"] = Dict("statistics" => ["sum_w2", "n_soundings"])
            grid_l2(config, rect, schedule; input_source=source, outfile=nc, verbose=false,
                    compute_std=true, n_oversample=2, backend)
            Dataset(nc) do ds
                @test collect(skipmissing(ds["signal"][:])) == fill(5, count(>(0), weights))
                @test collect(skipmissing(ds["daily"][:])) == fill(6, count(>(0), weights))
                @test collect(skipmissing(ds["daily_std"][:])) == fill(2, count(>(0), weights))
                @test collect(skipmissing(ds["three_inputs"][:])) == fill(8, count(>(0), weights))
                @test ds["n"][:] == ds["n_soundings"][:] == ds["sum_w2"][:] == weights
                @test ds["signal"].attrib["long_name"] == "First listed"
                @test ds["daily"].attrib["long_name"] == "Daily signal"
                @test ds["daily"].attrib["units"] == ds["daily_std"].attrib["units"] == "custom"
                @test ds["three_inputs"].attrib["units"] == "ppm"
                @test ds["three_inputs"].attrib["long_name"] ==
                      "product of signal and Science/correction and Science/correction"
                @test ds.attrib["input_source"] == "file_list"
                @test S.JSON.parse(ds.attrib["input_file_list"]) == mapping
                @test ds.attrib["filters"] == "qa: x >= 1.0"
            end
        end

        delete!(config.options, "output")
        grid(config, rect, tiled, CenterPointGridding(); input_source=supplied, outfile=nc, verbose=false)
        Dataset(nc) do ds
            @test ds.attrib["min_count"] == 1
            @test ds.attrib["variable_masks"] == "shared"
            @test ds["n"][:] == [4, 0, 2]
            @test isequal(ds["signal"][:], [5, missing, 5])
            @test isequal(ds["daily"][:], [6, missing, 6])
        end
        # Attaching valid_with on a companion missing on sounding 2 drops that sounding
        # from every center-gridded field, reducing n and changing the means.
        config.derived["signal_copy"] = S.DerivedVariable(S.Identity(), ["signal"], ["Science/companion"])
        grid(config, rect, tiled, CenterPointGridding(); input_source=supplied, outfile=nc, verbose=false)
        Dataset(nc) do ds
            @test ds.attrib["min_count"] == 1
            @test ds.attrib["variable_masks"] == "shared"
            @test ds["n"][:] == [2, 0, 1]
            @test isequal(ds["signal"][:], [2, missing, 2])
            @test isequal(ds["daily"][:], [4, missing, 4])
            @test isequal(ds["signal_copy"][:], [2, missing, 2])
            @test ds["signal_copy"].attrib["units"] == "ppm"
            @test ds["signal_copy"].attrib["long_name"] == "First listed"
            @test ds["signal_copy"].attrib["satellitegridding_valid_with"] == "Science/companion"
            @test !haskey(ds["daily"].attrib, "satellitegridding_valid_with")
            @test S.JSON.parse(ds.attrib["input_file_list"]) == mapping
        end
        delete!(config.derived, "signal_copy")

        # Derived-only config (no [grid] section) works end-to-end for both L2 and center gridding.
        derived_only_toml = joinpath(dir, "derived_only.toml")
        write(derived_only_toml, """
            [basic]
            lat = "lat"
            lon = "lon"
            lat_bnd = "lat_bounds"
            lon_bnd = "lon_bounds"
            [filter]
            qa = ">= 1"
            [center]
            min_count = 1
            [derived.signal_only]
            operation = "identity"
            inputs = ["signal"]
            valid_with = ["Science/companion"]
            """)
        derived_only_cfg = load_config(derived_only_toml)
        @test isempty(derived_only_cfg.grid_vars)
        grid_l2(derived_only_cfg, rect, tiled; input_source=source, outfile=nc, verbose=false, n_oversample=2)
        Dataset(nc) do ds
            @test ds["n"][:] == [4, 0, 2] # soundings 1 and 3 pass (sounding 2 masked by companion, 4 by qa)
            @test isequal(ds["signal_only"][:], [26, missing, 26])
        end
        grid_center(derived_only_cfg, rect, tiled; input_source=source, outfile=nc, verbose=false)
        Dataset(nc) do ds
            @test ds["n"][:] == [4, 0, 2]
            @test isequal(ds["signal_only"][:], [26, missing, 26])
        end

        cube = CubedSphereGridSpec(Nc=4, T=Float64)
        store = joinpath(dir, "cube.zarr")
        grid_l2(config, cube, tiled; input_source=source, outfile=nc, zarr_out=store, verbose=false,
                compute_std=true, n_oversample=2)
        gz = zopen(store)
        Dataset(nc) do ds
            area = ds["cell_area"]
            @test dimnames(area) == ("Xdim", "Ydim", "nf")
            @test area.attrib["standard_name"] == "cell_area"
            @test area.attrib["units"] == "m2"
            @test area[:, :, :] == gz["cell_area"][:, :, :] == S._cube_cell_areas(cube)
            @test ds["daily"].attrib["cell_measures"] == "area: cell_area"
            @test gz["daily"][:, :, :, 1] ≈ coalesce.(ds["daily"][:, :, :, 1], NaN32) nans=true
        end
        @test gz["cell_area"].attrs["_ARRAY_DIMENSIONS"] == ["nf", "Ydim", "Xdim"]
        @test gz["cell_area"].attrs["standard_name"] == "cell_area"
        @test gz["daily"].attrs["cell_measures"] == "area: cell_area"
        @test gz["daily"].attrs["_ARRAY_DIMENSIONS"] == ["time", "nf", "Ydim", "Xdim"]
        @test gz["daily"].attrs["long_name"] == "Daily signal"
        @test gz["daily_sem"].attrs["units"] == "custom"
        @test gz["signal"].attrs["units"] == "ppm"
        @test gz["signal"].attrs["long_name"] == "First listed"
        @test gz.attrs["variable_masks"] == "shared"
        @test gz["daily"].attrs["processing_provenance"]["input_file_lists"] == [mapping]
        @test init_zarr_store(store, cube, S._output_variables(config)) isa Zarr.ZGroup
    end
end


@testset "Packed metadata, threshold and center quality" begin
    S = SatelliteGridding
    mktempdir() do dir
        input = joinpath(dir, "data.nc")
        footprint = (0.1, 0.4, 0.2, 0.6)
        _accuracy_input(input, fill(footprint, 3), Float32[2, 8, 3])
        Dataset(input, "a") do ds
            packed = ds["packed"]
            packed.attrib["add_offset"] = 100f0
            packed.attrib["valid_range"] = Int16[0, 32]
            packed.attrib["valid_min"] = Int16(0)
            packed.attrib["valid_max"] = Int16(32)
            q = defVar(ds, "packed_qa", UInt8, ("sounding",); attrib=["scale_factor" => 0.01f0])
            q.var[:] = UInt8[69, 70, 71]
            flag = defVar(ds, "center_flag", Int16, ("sounding",); fillvalue=Int16(-1))
            flag.var[:] = Int16[2, 3, -1]
        end
        spec = GridSpec(lat_min=0.0, lat_max=1.0, lon_min=0.0, lon_max=1.0, dlon=1.0, dlat=1.0)
        date = S.ZARR_EPOCH
        time = TimeSpec(DateTime(date), DateTime(date), Day(1))
        source = Dict(date => [input])
        opts = (; input_source=source, progress=false, verbose=false)
        config = DataSourceConfig(Dict("lat" => "lat", "lon" => "lon",
                                       "lat_bnd" => "lat_bounds", "lon_bnd" => "lon_bounds"),
                                  OrderedDict("sif_without_units" => "packed"),
                                  [FilterRule("packed_qa", :ge, 0.7)], "", "")
        config.derived["sif_product"] = S.DerivedVariable(S.Product(), ["packed", "packed"])
        nc = joinpath(dir, "packed.nc")
        for masks in (SharedMasks(), IndependentMasks())
            store = joinpath(dir, S._mask_policy_name(masks) * ".zarr")
            grid_l2(config, spec, time; outfile=nc, zarr_out=store, variable_masks=masks,
                    compute_std=true, n_oversample=2, opts...)
            gz = zopen(store)
            Dataset(nc) do ds
                @test ds.attrib["min_weight"] == gz.attrs["min_weight"] == S._L2_MIN_WEIGHT
                @test ds.attrib["variable_masks"] == gz.attrs["variable_masks"] == S._mask_policy_name(masks)
                for name in ("sif_without_units", "sif_product")
                    for key in ("valid_range", "valid_min", "valid_max", "units")
                        @test !haskey(ds[name].attrib, key)
                        @test !haskey(gz[name].attrs, key)
                    end
                    @test !haskey(gz[S._zarr_deviation_name(masks, name)].attrs, "units")
                end
                @test ds["sif_without_units"][1, 1, 1] == gz["sif_without_units"][1, 1, 1] == 111
            end
        end

        config.options["min_weight"] = 3
        store = joinpath(dir, "shared.zarr")
        grid_l2(config, spec, time; outfile=nc, zarr_out=store, opts..., compute_std=true)
        gz = zopen(store)
        Dataset(nc) do ds
            @test ds.attrib["min_weight"] == gz.attrs["min_weight"] == 3
            @test ds["n"][1, 1, 1] == gz["sif_without_units_n"][1, 1, 1] == 2
            @test ismissing(ds["sif_without_units"][1, 1, 1])
            @test isnan(gz["sif_without_units"][1, 1, 1])
            @test isnan(gz["sif_without_units_sem"][1, 1, 1])
        end

        empty!(config.derived)
        empty!(config.grid_vars)
        config.grid_vars["flag"] = "center_flag"
        config.options["min_count"] = 1
        grid_center(config, spec, time; outfile=nc, opts...)
        Dataset(nc) do ds
            @test ds["n"][1, 1, 1] == 1
            @test ds["flag"][1, 1, 1] == 3
        end
        Dataset(input) do ds
            @test eltype(S._read_numeric_array(ds, "center_flag")) === Float64
        end
        for key in ("valid_range", "valid_min", "valid_max")
            @test_throws ArgumentError S._validate_metadata_options(Dict("variable_attributes" => [key]))
        end
    end
end
