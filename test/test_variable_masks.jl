const _MASK_TEST_DAY = DateTime(2020, 1, 1)
const _MASK_TEST_FIELDS = ("sif757", "sif740", "product")
const _MASK_TEST_STATS = ("sum_w2", "n_soundings")
const _MASK_TEST_SAMPLES = 7

function _write_mask_input(path, footprints, sif757, sif740; qa=ones(length(sif757)))
    Dataset(path, "c") do ds
        defDim(ds, "sounding", length(sif757))
        defDim(ds, "corner", 4)
        for (name, lo, hi) in (("lon", first.(footprints), getindex.(footprints, 2)),
                               ("lat", getindex.(footprints, 3), last.(footprints)))
            corners = name == "lat" ? hcat(lo, lo, hi, hi) : hcat(lo, hi, hi, lo)
            defVar(ds, name, Float64, ("sounding",))[:] = (lo .+ hi) ./ 2
            defVar(ds, name * "_bounds", Float64, ("sounding", "corner"))[:, :] = corners
        end
        # Include stale source metadata and the implicit netCDF fill used in Part A.
        attrs = Dict("units" => "radiance", "satellitegridding_weight" => "stale")
        defVar(ds, "SIF_757nm", Float64, ("sounding",); attrib=attrs).var[:] = sif757
        defVar(ds, "SIF_740nm", Float64, ("sounding",); attrib=attrs).var[:] = sif740
        defVar(ds, "qa", Float64, ("sounding",))[:] = qa
    end
end

function _mask_test_config(dir, prefix; fields=_MASK_TEST_FIELDS, statistics=_MASK_TEST_STATS)
    basic = Dict("lat" => "lat", "lon" => "lon", "lat_bnd" => "lat_bounds", "lon_bnd" => "lon_bounds")
    vars = OrderedDict(v => p for (v, p) in (("sif757", "SIF_757nm"), ("sif740", "SIF_740nm")) if v in fields)
    config = DataSourceConfig(basic, vars, [FilterRule("qa", :eq, 1)], prefix * "_YYYY-MM-DD.nc", dir)
    if "product" in fields
        config.derived["product"] = SatelliteGridding.DerivedVariable(SatelliteGridding.Product(), ["SIF_757nm", "SIF_740nm"])
    end
    config.options["output"] = Dict("precision" => "float64", "fill_value" => NaN,
        "significant_digits_mean" => "none", "significant_digits_std" => "none",
        "compression" => "none", "statistics" => collect(statistics))
    config.options["metadata"] = Dict("variable_attributes" => ["units", "satellitegridding_weight"])
    config
end

function _write_mask_test_days(dir)
    straddle = (0.77, 1.31, 0.75, 1.26)
    footprints = [straddle, (0.1, 0.4, 0.2, 0.6), straddle, (1.3, 1.7, 1.2, 1.7), straddle]
    quality = [1.0, 1.0, 1.0, 1.0, 0.0]
    for (day, gap757, gap740) in (
        (1, [1.5, 2.5, NaN, 5.0, 20.0], fill(NaN, length(footprints))),
        (3, [2.5, Inf, NaN, 6.5, 20.0], [7.5, 6.0, -Inf, 5.5, 25.0]),
        (4, [3.5, 4.5, 6.5, 7.5, 20.0], [NaN, 7.0, 6.5, 5.5, 25.0]),
    )
        date = Date(_MASK_TEST_DAY) + Day(day - 1)
        _write_mask_input(joinpath(dir, "gaps_$date.nc"), footprints, gap757, gap740; qa=quality)
        _write_mask_input(joinpath(dir, "finite_$date.nc"), footprints,
                          [day + 0.5, day + 1.5, day + 2.5, 7.0, 20.0],
                          [7.5, day + 2.0, 6.5, 5.5, 25.0]; qa=quality)
    end
end

function _check_mask_payload(actual, expected, v; std, stats, exact, gpu, precision=Float64)
    for role in ("n", stats...)
        a = actual["$(role)_$v"].var[:]
        b = expected[role].var[:]
        if gpu && role != "n_soundings"
            @test all(isapprox.(a, b; rtol=8eps(precision), atol=8eps(precision)))
        else
            @test isequal(a, b)
        end
    end
    for field in (std ? (v, v * "_std") : (v,))
        a, b = actual[field].var[:], expected[field].var[:]
        if exact
            @test reinterpret(UInt64, vec(a)) == reinterpret(UInt64, vec(b))
        else
            @test isnan.(a) == isnan.(b)
            valid = isfinite.(b)
            @test all(isapprox.(a[valid], b[valid]; rtol=8eps(precision), atol=8eps(precision)))
        end
    end
end

function _test_mask_equivalence(backends; gpu=false)
    mktempdir(joinpath(@__DIR__, "..", ".scratch")) do dir
        _write_mask_test_days(dir)
        rect = GridSpec(lat_min=0.0, lat_max=2.0, lon_min=0.0, lon_max=2.0, dlat=1.0, dlon=1.0)
        cube = CubedSphereGridSpec(Nc=8, T=Float64)
        healpix = HEALPixGridSpec(nside=8, T=Float64)
        first_day = _MASK_TEST_DAY
        daily = TimeSpec(first_day, first_day + Day(4), Day(1))
        tiled = TimeSpec(first_day, first_day + Day(4), Day(2))
        rolling = TimeSpec(first_day, first_day + Day(4), Day(1); sample_step=Day(1), window_halfwidth_days=1)
        paths = (outfile=joinpath(dir, "masks.nc"), ref=joinpath(dir, "reference.nc"))
        for (spec, footprint_method) in ((rect, SubpixelGridding()), (rect, CircularFootprintGridding()),
                                         (cube, SubpixelGridding()), (healpix, SubpixelGridding())),
            (backend, accumulator_precision) in backends,
            (times, compute_std, stats) in ((daily, true, _MASK_TEST_STATS), (tiled, true, _MASK_TEST_STATS),
                                            (rolling, true, _MASK_TEST_STATS), (rolling, false, ()))
            @testset "$(typeof(spec)) $(typeof(footprint_method)) $backend $accumulator_precision std=$compute_std snapshots=$(times.time_step)/$(times.sample_step)" begin
                opts = (; footprint_method, backend, accumulator_precision, compute_std,
                        n_oversample=_MASK_TEST_SAMPLES, progress=false, verbose=false)
                cfg = _mask_test_config(dir, "finite"; statistics=stats)
                grid_l2(cfg, spec, times; outfile=paths.ref, opts...)
                grid_l2(cfg, spec, times; outfile=paths.outfile, variable_masks=IndependentMasks(), opts...)
                Dataset(paths.outfile) do actual
                    Dataset(paths.ref) do expected
                        for v in _MASK_TEST_FIELDS
                            _check_mask_payload(actual, expected, v; std=compute_std, stats, exact=!gpu, gpu,
                                                precision=something(accumulator_precision, Float64))
                        end
                    end
                end

                grid_l2(_mask_test_config(dir, "gaps"; statistics=stats), spec, times;
                        outfile=paths.outfile, variable_masks="independent", opts...)
                Dataset(paths.outfile) do actual
                    for v in _MASK_TEST_FIELDS
                        cfg = _mask_test_config(dir, "gaps"; fields=(v,), statistics=stats)
                        grid_l2(cfg, spec, times; outfile=paths.ref, variable_masks=SharedMasks(), opts...)
                        Dataset(paths.ref) do expected
                            _check_mask_payload(actual, expected, v; std=compute_std, stats,
                                                exact=backend === nothing, gpu, precision=something(accumulator_precision, Float64))
                        end
                    end
                end
            end
        end
    end
end

function _test_mask_float32_overflow(backends)
    mktempdir(joinpath(@__DIR__, "..", ".scratch")) do dir
        date = _MASK_TEST_DAY
        times = TimeSpec(date, date, Day(1))
        footprint = (0.1, 0.4, 0.2, 0.6)
        # A genuine infinity fails science screening. A finite value that
        # overflows after screening still contributes weight and overlap.
        _write_mask_input(joinpath(dir, "overflow_$(Date(date)).nc"), fill(footprint, 3),
                          [2.0 * floatmax(Float32), Inf, 4.0], [2.0, 4.0, 6.0])
        cfg = _mask_test_config(dir, "overflow"; fields=("sif757", "sif740"))
        rect = GridSpec(lat_min=0f0, lat_max=1f0, lon_min=0f0, lon_max=1f0,
                        dlat=1f0, dlon=1f0)
        for (backend, accumulator_precision) in backends,
            spec in (rect, HEALPixGridSpec(nside=1, T=Float32))
            nc = joinpath(dir, "overflow.nc")
            grid_l2(cfg, spec, times; outfile=nc, backend, accumulator_precision,
                    compute_std=true, variable_masks=IndependentMasks(), n_oversample=2,
                    progress=false, verbose=false)
            Dataset(nc) do ds
                @test sum(ds["n_sif757"].var[:]) == 2
                @test sum(ds["sum_w2_sif757"].var[:]) == 2
                @test sum(ds["n_soundings_sif757"].var[:]) == 2
                @test all(isnan, ds["sif757"].var[:])
                @test all(isnan, ds["sif757_std"].var[:])
                @test sum(ds["n_sif740"].var[:]) == 3
                @test only(filter(isfinite, ds["sif740"].var[:])) ≈ 4
                @test only(filter(isfinite, ds["sif740_std"].var[:])) ≈ sqrt(8/3) rtol=8eps(Float32)
            end
        end
    end
end

@testset "Variable mask equivalence" begin
    _test_mask_equivalence(((nothing, nothing), (CPU(), Float64), (CPU(), Float32)))
    _test_mask_float32_overflow(((nothing, nothing), (CPU(), Float32)))
end

@testset "Independent rectangular automatic oversampling" begin
    mktempdir(joinpath(@__DIR__, "..", ".scratch")) do dir
        date = _MASK_TEST_DAY
        small = (1.77, 2.31, 1.75, 2.26)
        wide = (1.1, 9.4, 1.2, 9.6)
        _write_mask_input(joinpath(dir, "auto_$(Date(date)).nc"), [small, wide, wide],
                          [2.0, NaN, NaN], [NaN, 3.0, 4.0])
        spec = GridSpec(lat_min=0.0, lat_max=11.0, lon_min=0.0, lon_max=11.0, dlat=1.0, dlon=1.0)
        times = TimeSpec(date, date, Day(1))
        single = _mask_test_config(dir, "auto"; fields=("sif757",))
        both = _mask_test_config(dir, "auto"; fields=("sif757", "sif740"))
        a, b = joinpath.(dir, ("single.nc", "both.nc"))
        for backend in (nothing, CPU()), method in (SubpixelGridding(), CircularFootprintGridding())
            opts = (; backend, footprint_method=method, variable_masks=IndependentMasks(),
                    verbose=false, progress=false)
            grid_l2(single, spec, times; outfile=a, opts...)
            grid_l2(both, spec, times; outfile=b, opts...)
            Dataset(a) do expected
                Dataset(b) do actual
                    for name in ("sif757", "n_sif757", "sum_w2_sif757", "n_soundings_sif757")
                        @test isequal(expected[name].var[:], actual[name].var[:])
                    end
                end
            end
        end
    end
end

function _test_sif_gaps_writers(backend=nothing)
    mktempdir(joinpath(@__DIR__, "..", ".scratch")) do dir
        first_day = _MASK_TEST_DAY
        date = Date(first_day)
        first_file = joinpath(dir, "sif_$date.nc")
        second_file = joinpath(dir, "sif_$(date + Day(1)).nc")
        footprint = (0.1, 0.4, 0.2, 0.6)
        fill740 = NCDatasets.NC_FILL_DOUBLE
        invalid_geometry = (NaN, NaN, footprint[3], footprint[4])
        _write_mask_input(first_file, [fill(footprint, 4); [invalid_geometry]], [1.0, 3.0, NaN, 100.0, 200.0],
                          [fill740, 2.0, NaN, 100.0, 200.0]; qa=[1, 1, 1, 0, 1])
        straddle = (0.77, 1.31, 0.75, 1.26)
        _write_mask_input(second_file, [straddle], [1.0], [NaN])
        config = _mask_test_config(dir, "sif")
        config.options["variable_masks"] = "independent"
        config.options["min_weight"] = 2.0
        rect = GridSpec(lat_min=0.0, lat_max=2.0, lon_min=0.0, lon_max=2.0, dlat=1.0, dlon=1.0)
        opts = (; backend, compute_std=true, n_oversample=_MASK_TEST_SAMPLES, progress=false, verbose=false)
        for spec in (rect, CubedSphereGridSpec(Nc=4, T=Float64))
            nc = joinpath(dir, "masks.nc")
            store = joinpath(dir, "$(nameof(typeof(spec))).zarr")
            for day in (first_day, first_day + Day(1))
                grid_l2(config, spec, TimeSpec(day, day, Day(1)); outfile=nc,
                        zarr_out=store, zarr_epoch=date, opts...)
            end
            g = zopen(store, "r")
            @test g.attrs["variable_masks"] == "independent"
            @test g.attrs["min_weight"] == 2
            @test eltype(g["n_sif757"]) === Float64
            @test eltype(g["n_soundings_sif757"]) === Int32
            @test sum(selectdim(g["n_sif757"], ndims(g["n_sif757"]), 1)) == 2
            @test sum(selectdim(g["n_sif740"], ndims(g["n_sif740"]), 1)) == 1
            @test sum(selectdim(g["n_product"], ndims(g["n_product"]), 1)) == 1
            fallback_weight = selectdim(g["n_sif757"], ndims(g["n_sif757"]), 2)
            @test sum(fallback_weight) ≈ 1
            @test all(iszero, selectdim(g["n_sif740"], ndims(g["n_sif740"]), 2))
            @test all(iszero, selectdim(g["n_soundings_sif740"], ndims(g["n_soundings_sif740"]), 2))
            if spec === rect
                @test 0 < maximum(fallback_weight) < 1
            end
            @test g["sif757"].attrs["units"] == "radiance"
            @test g["sif757_std"].attrs["units"] == "radiance"
            for v in _MASK_TEST_FIELDS
                expected_ancillary = "n_$v sum_w2_$v n_soundings_$v"
                for field in (v, v * "_std")
                    @test g[field].attrs["satellitegridding_weight"] == "n_$v"
                    @test g[field].attrs["ancillary_variables"] == expected_ancillary
                end
                @test g["n_$v"].attrs["satellitegridding_role"] == "weight_sum"
                for role in _MASK_TEST_STATS
                    @test g["$(role)_$v"].attrs["satellitegridding_role"] == role
                    @test g["$(role)_$v"].attrs["satellitegridding_weight"] == "n_$v"
                end
                @test g["$(v)_std"].attrs["satellitegridding_role"] == "population_std"
                @test g["$(v)_std"].attrs["satellitegridding_mean"] == v
                @test g[v].attrs["satellitegridding_std"] == v * "_std"
            end
            grid_l2(config, spec, TimeSpec(first_day, first_day, Day(1)); outfile=nc, opts...)
            Dataset(nc) do ds
                @test !haskey(ds, "n")
                @test sum(ds["n_sif757"].var[:]) == 2
                @test sum(ds["n_sif740"].var[:]) == sum(ds["n_product"].var[:]) == 1
                @test only(filter(isfinite, ds["sif757"].var[:])) == 2.0
                @test only(filter(isfinite, ds["sif757_std"].var[:])) == 1.0
                @test all(isnan, ds["sif740"].var[:])
                @test all(isnan, ds["product"].var[:])
                for v in _MASK_TEST_FIELDS, field in (v, v * "_std", "n_$v", ("$(role)_$v" for role in _MASK_TEST_STATS)...)
                    z = selectdim(g[field], ndims(g[field]), 1)
                    expected = selectdim(ds[field].var[ntuple(_ -> Colon(), ndims(g[field]))...], ndims(g[field]), 1)
                    # Cube order is unchanged; rectangular Zarr reverses latitude.
                    spec === rect && (expected = reverse(expected; dims=2))
                    @test isequal(z, expected)
                end
                @test ds["sif757"].attrib["satellitegridding_weight"] == "n_sif757"
                @test ds["sif757_std"].attrib["ancillary_variables"] == "n_sif757 sum_w2_sif757 n_soundings_sif757"
            end
            @test_throws ArgumentError init_zarr_store(store, spec, config.grid_vars; epoch=date)
        end
        fallback_day = first_day + Day(1)
        config.options["min_weight"] = 0.0
        fallback = joinpath(dir, "fallback.nc")
        grid_l2(config, rect, TimeSpec(fallback_day, fallback_day, Day(1)); outfile=fallback, opts...)
        Dataset(fallback) do ds
            @test sum(ds["n_sif757"].var[:]) ≈ 1
            @test all(==(1.0), filter(isfinite, ds["sif757"].var[:]))
            @test all(iszero, ds["n_sif740"].var[:])
            @test all(isnan, ds["sif740"].var[:])
        end
        times = TimeSpec(first_day, first_day, Day(1))
        @test_throws ArgumentError grid_center(config, rect, times; progress=false, verbose=false)
        @test_throws ArgumentError grid_center(config, rect, times; variable_masks=IndependentMasks(), veg_indices=true)
        @test_throws ArgumentError grid_l2(config, rect, times; variable_masks="unknown", opts...)

        config_file = joinpath(dir, "masks.toml")
        write(config_file, """
            filePattern = "sif_YYYY-MM-DD.nc"
            folder = "$dir"
            [basic]
            lat = "lat"
            lon = "lon"
            lat_bnd = "lat_bounds"
            lon_bnd = "lon_bounds"
            [grid]
            sif757 = "SIF_757nm"
            sif740 = "SIF_740nm"
            [options]
            variable_masks = "independent"
            """)
        @test load_config(config_file).options["variable_masks"] == "independent"
        @test parse_l2_args(["--config", config_file, "--variable-masks", "shared"])["variable-masks"] == "shared"
        nc = joinpath(dir, "cli.nc")
        args = ["l2", "--config", config_file, "--outFile", nc, "--gridType", "healpix", "--nside", "4",
                "--startDate", string(date), "--stopDate", string(date), "--quiet"]
        ProgressTestCLI.main(args)
        Dataset(nc) do ds
            @test haskey(ds, "n_sif757")
        end
        ProgressTestCLI.main([args; "--variable-masks"; "shared"])
        Dataset(nc) do ds
            @test haskey(ds, "n")
        end
    end
end

@testset "Independent masks, SIF gaps and writers" begin
    _test_sif_gaps_writers()
end

@testset "Variable masks on CUDA" begin
    available = try
        @eval begin
            using CUDA
            CUDA.functional()
        end
    catch
        false
    end
    if available
        @eval CUDA.allowscalar(false)
        backend = Base.invokelatest(resolve_backend, "cuda")
        Base.invokelatest(_test_mask_equivalence, ((backend, Float64), (backend, Float32)); gpu=true)
        Base.invokelatest(_test_mask_float32_overflow, ((backend, Float32),))
        Base.invokelatest(_test_sif_gaps_writers, backend)
    else
        @test_skip available
    end
end

@testset "Coarsen independently masked HEALPix moments" begin
    mktempdir(joinpath(@__DIR__, "..", ".scratch")) do dir
        fine, coarse, direct = joinpath.(dir, ("fine.nc", "coarse.nc", "direct.nc"))
        date = _MASK_TEST_DAY
        footprints = map(280:283) do cell
            lon, lat = pix2ang_nest(8, cell)
            (lon - 0.01, lon + 0.01, lat - 0.01, lat + 0.01)
        end
        _write_mask_input(joinpath(dir, "parent_$(Date(date)).nc"), footprints,
                          [1.0, 3.0, NaN, 7.0], [NaN, 6.0, 8.0, NaN])
        cfg = _mask_test_config(dir, "parent")
        times = TimeSpec(date, date + Day(1), Day(1))
        opts = (; compute_std=true, n_oversample=4, variable_masks=IndependentMasks(), progress=false, verbose=false)
        for backend in (nothing, CPU())
            grid_l2(cfg, HEALPixGridSpec(nside=8, T=Float64), times; outfile=fine, backend, opts...)
            grid_l2(cfg, HEALPixGridSpec(nside=4, T=Float64), times; outfile=direct, backend, opts...)

            # Rename a linked weight and statistic to ensure coarsening uses roles and links.
            Dataset(fine, "a") do ds
                NCDatasets.renameVar(ds, "n_sif757", "arbitrary_weight")
                NCDatasets.renameVar(ds, "sum_w2_sif757", "arbitrary_squared_weight")
                for field in ("sif757", "sif757_std", "arbitrary_squared_weight", "n_soundings_sif757")
                    ds[field].attrib["satellitegridding_weight"] = "arbitrary_weight"
                end
                for field in ("sif757", "sif757_std")
                    ds[field].attrib["ancillary_variables"] = "arbitrary_weight arbitrary_squared_weight n_soundings_sif757"
                end
            end
            @test_logs coarsen_healpix(fine, coarse)
            Dataset(coarse) do actual
                Dataset(direct) do expected
                    for v in _MASK_TEST_FIELDS
                        @test isapprox(actual[v][71, 1], expected[v][71, 1]; rtol=1e-12)
                        @test isapprox(actual[v * "_std"][71, 1], expected[v * "_std"][71, 1]; atol=1e-15)
                        for role in ("n", _MASK_TEST_STATS...)
                            field = "$(role)_$v"
                            renamed = get(Dict("n_sif757" => "arbitrary_weight", "sum_w2_sif757" => "arbitrary_squared_weight"), field, field)
                            @test actual[renamed].var[:] == expected[field].var[:]
                            if role != "n"
                                @test occursin("standard error", actual[renamed].attrib["coarsening_approximation"])
                            end
                        end
                        @test all(ismissing, actual[v][:, 2])
                    end
                    @test actual["sif757_std"].attrib["satellitegridding_weight"] == "arbitrary_weight"
                end
            end
        end

        # One 757-only footprint spans four descendants of the same nside=2 parent.
        straddle = (11.05, 11.45, -0.2, 0.2)
        _write_mask_input(joinpath(dir, "straddle_$(Date(date)).nc"), [straddle], [3.0], [NaN])
        cfg = _mask_test_config(dir, "straddle")
        one_day = TimeSpec(date, date, Day(1))
        grid_l2(cfg, HEALPixGridSpec(nside=8, T=Float64), one_day; outfile=fine, opts...)
        grid_l2(cfg, HEALPixGridSpec(nside=2, T=Float64), one_day; outfile=direct, opts...)
        @test_logs coarsen_healpix(fine, coarse; levels=2)
        Dataset(coarse) do actual
            Dataset(direct) do expected
                parent = 18
                @test actual["n_sif757"][parent, 1] == expected["n_sif757"][parent, 1] == 1
                @test actual["sif757"][parent, 1] == expected["sif757"][parent, 1] == 3
                @test actual["sif757_std"][parent, 1] == expected["sif757_std"][parent, 1] == 0
                @test actual["sum_w2_sif757"][parent, 1] == 5/16
                @test expected["sum_w2_sif757"][parent, 1] == 1
                @test actual["n_soundings_sif757"][parent, 1] == 4
                @test expected["n_soundings_sif757"][parent, 1] == 1
                @test actual["n_sif740"][parent, 1] == actual["sum_w2_sif740"][parent, 1] ==
                      actual["n_soundings_sif740"][parent, 1] == 0
            end
        end
    end
end

@testset "Mask policy and weight layout must agree" begin
    S = SatelliteGridding
    data = zeros(3, 4, 2)
    @test S._check_mask_layout(S.SharedMasks(), data, zeros(3, 4))
    @test S._check_mask_layout(S.IndependentMasks(), data, zeros(3, 4, 2))
    @test_throws ArgumentError S._check_mask_layout(S.SharedMasks(), data, zeros(3, 4, 2))
    @test_throws ArgumentError S._check_mask_layout(S.IndependentMasks(), data, zeros(3, 4))
end
