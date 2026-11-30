using Logging

const _RECT_WIDE_NARROW = (
    (10.125, 10.625, -88.875, -88.375),
    (10.625, 11.25, -88.875, -88.375),
    (11.25, 11.75, -89.25, -88.625),
    (11.125, 11.625, -88.75, -88.25),
    (14.125, 14.625, -88.875, -88.375),
)
const _RECT_WIDE_NARROW_VALUES = (1.5, -4.5, 7.5, 10.5, 2.0)
const _RECT_WIDE_POLAR = (10.25, 14.75, -88.875, -88.125)

function _write_rect_wide_fixture(dir, rectangles, signals)
    _accuracy_input(joinpath(dir, "wide_2020-01-01.nc"), collect(rectangles), collect(signals))
    basic = Dict("lat_bnd" => "lat_bounds", "lon_bnd" => "lon_bounds", "lat" => "lat", "lon" => "lon")
    config = DataSourceConfig(basic, OrderedDict("signal" => "signal"), FilterRule[], "wide_YYYY-MM-DD.nc", dir)
    config.options["output"] = Dict("precision" => "float64")
    spec = GridSpec(lat_min=-90.0, lat_max=-80.0, lon_min=0.0, lon_max=24.0, dlat=1.0, dlon=1.0)
    day = DateTime(2020, 1, 1)
    config, spec, TimeSpec(day, day, Day(1))
end

function _read_rect_wide_result(path)
    Dataset(path) do ds
        (; weights=ds["n"][:, :, 1], signal=ds["signal"][:, :, 1], std=ds["signal_std"][:, :, 1],
           skipped=ds.attrib["rectangular_oversample_skipped"])
    end
end

function _test_rect_wide_parity(backend, config, spec, times, outfile, expected, n_oversample)
    grid_l2(config, spec, times; backend, outfile, n_oversample, compute_std=true, progress=false, verbose=false)
    actual = _read_rect_wide_result(outfile)
    @test actual.skipped == expected.skipped == 0
    @test actual.weights ≈ expected.weights rtol=0 atol=2e-12
    for (result, reference) in ((actual.signal, expected.signal), (actual.std, expected.std))
        @test ismissing.(result) == ismissing.(reference)
        @test collect(skipmissing(result)) ≈ collect(skipmissing(reference)) rtol=0 atol=2e-12
    end
end

function _sequential_rect_test(lat, lon, values, n, shape)
    _sequential_rect_weights!(zeros(shape), lat, lon, values, n)
end

function _sequential_rect_weights!(weights, lat, lon, values, n)
    T = eltype(weights)
    data = zeros(T, size(weights)..., size(values, 2))
    skipped = accumulate_footprint!(data, nothing, weights, false, lat, lon, values, size(values)..., n,
                                    zeros(T, n, n, 2), zeros(Int32, n^2), zeros(Int32, n^2),
                                    zeros(n), zeros(n), zeros(n), zeros(n))
    skipped, weights
end

function _test_rect_batch(backend, to_backend)
    # The base footprint spans two cells. Each expanded row has span = 4
    # and extent = 4.5, so it used to grid at n = 7 and now uses req = 14.
    lat = vcat([1.375 1.125 1.375 1.125], repeat([2.125 2.875 2.875 2.125], 3, 1))
    lon = vcat([2.125 1.625 1.625 2.125], repeat([11.25 11.25 15.75 15.75], 3, 1))
    values = reshape([7.0, 4.0, 6.0, 5.0], :, 1)
    lat_device, lon_device = to_backend(copy(lat)), to_backend(copy(lon))
    weights = to_backend(zeros(16, 2))
    sums = to_backend(zeros(16, 2, 1))
    # Two expanded rows per batch, then one active row in the same buffers.
    @test accumulate_batch!(backend, sums, weights, lat_device, lon_device,
                            to_backend(values), 7, 1; index_bytes=2 * 2 * sizeof(Int32) * 14^2) == 0
    hits = [2, 3, 4, 3, 2] ./ 14
    @test Array(weights)[11:15, 2] == 3 .* hits
    @test Array(sums)[11:15, 2, 1] ≈ 15 .* hits rtol=0 atol=1e-14
    for i in axes(lat, 1)
        expected_lat, expected_lon = sort_corners_ccw(lat[i, :], lon[i, :])
        @test Array(lat_device)[i, :] == expected_lat
        @test Array(lon_device)[i, :] == expected_lon
    end

    # A multi-cell footprint at the base factor still sorts the caller's arrays in place.
    base_lat, base_lon = [1.375 1.125 1.375 1.125], [2.125 1.625 1.625 2.125]
    expected_lat, expected_lon = sort_corners_ccw(vec(base_lat), vec(base_lon))
    base_lat, base_lon = to_backend(base_lat), to_backend(base_lon)
    @test accumulate_batch!(backend, sums, weights, base_lat, base_lon, to_backend(values[1:1, :]), 2, 1) == 0
    @test vec(Array(base_lat)) == expected_lat
    @test vec(Array(base_lon)) == expected_lon
end

function _test_rect_float32_increment(backend, to_backend)
    lat = to_backend(Float32[1.125 1.125 1.875 1.875])
    lon = to_backend(Float32[1.125 86.375 86.375 1.125])
    values = to_backend(ones(Float32, 1, 1))
    # A factor-256 sample is below half an ulp at 1024f0.
    prior = 1024f0
    expected = vcat(fill(3f0 / 256, 85), 1f0 / 256)
    weights = to_backend(fill(prior, 86, 1))
    @test accumulate_batch!(backend, to_backend(zeros(Float32, 86, 1, 1)),
                            weights, lat, lon, values, 2, 1) == 0
    @test vec(Array(weights)) .- prior == expected
end

@testset "Rectangular wide footprints" begin
    @testset "Minimum factor, monotonicity, and automatic base factors" begin
        lat = [1.125 1.125 1.375 1.375; 2.125 2.125 2.625 2.625]
        lon = [1.625 2.125 2.125 1.625; 2.125 2.625 2.625 2.125]
        # The first extent needs ceil(0.5 * 3) == 2 and spans two cells.
        # The second falls in one cell and receives a unit weight.
        expected = [0.5 0.0; 0.5 1.0]
        values = trues(2, 1)
        @test_throws ArgumentError _sequential_rect_test(lat, lon, values, 0, (2, 2))
        @test_throws ArgumentError accumulate_batch!(CPU(), zeros(2, 2, 1), zeros(2, 2),
                                                     lat, lon, values, 0, 1)
        skipped, weights = _sequential_rect_test(lat, lon, values, 1, (2, 2))
        @test skipped == 0
        @test weights ≈ expected rtol=0 atol=1e-14
        fill!(weights, 0)
        @test accumulate_batch!(CPU(), zeros(2, 2, 1), weights, lat, lon, values, 1, 1) == 0
        @test weights ≈ expected rtol=0 atol=1e-14
        # Here the two-cell span requires factor 2 even though ceil(3e) is 1.
        @test SatelliteGridding._rectangular_factors(lat[1:1, :], [1.875 2.125 2.125 1.875], 1) == [2]

        # Main kept this footprint at n = 7 since its span is 4. The
        # continuous extent requires req = 14, giving exact cell weights.
        extent_lat = [1.125 1.125 1.875 1.875]
        extent_lon = [11.25 15.75 15.75 11.25]
        @test SatelliteGridding._rectangular_factors(extent_lat, extent_lon, 7) == [14]
        skipped, weights = _sequential_rect_test(extent_lat, extent_lon, ones(1, 1), 7, (16, 1))
        @test skipped == 0
        @test vec(weights) == vcat(zeros(10), [2, 3, 4, 3, 2] ./ 14, 0)

        wide_lon = [1.125 16.875 16.875 1.125]  # 16 cells, extent 15.75, req 48
        f(n) = only(SatelliteGridding._rectangular_factors(lat[1:1, :], wide_lon, n))
        @test f.(1:64) == max.(48, 1:64)
        for n in 16:20
            median_extent = (n - 0.5) / 3
            typical_lon = [1.125 1.125+median_extent 1.125+median_extent 1.125]
            file_lon = vcat(typical_lon, typical_lon, wide_lon)
            file_lat = repeat(lat[1:1, :], 3, 1)
            auto = SatelliteGridding._l2_oversampling(file_lat, file_lon, nothing)
            @test auto == n
            @test SatelliteGridding._rectangular_factors(file_lat, file_lon, auto) == [n, n, 48]
        end
    end

    @testset "KA byte batches and device input" begin
        lat = fill(1.125, 2, 4)
        lon = repeat([11.25 11.25 15.75 15.75], 2, 1)
        sizes = Tuple{Int,Int}[]
        buffers = []
        SatelliteGridding._foreach_rect_quad_batch(CPU(), lat, lon, ones(2, 1), 2; index_bytes=1) do batch_lat, _, _, factor, indices
            push!(sizes, (size(batch_lat, 1), factor))
            push!(buffers, indices)
        end
        @test sizes == [(1, 14), (1, 14)]
        @test buffers[1].ix === buffers[2].ix
        @test buffers[1].iy === buffers[2].iy
        _test_rect_batch(CPU(), identity)
        _test_rect_float32_increment(CPU(), identity)
        prior = 1024f0
        skipped, weights = _sequential_rect_weights!(fill(prior, 86, 1),
            Float32[1.125 1.125 1.875 1.875], Float32[1.125 86.375 86.375 1.125], ones(Float32, 1, 1), 2)
        @test skipped == 0
        @test vec(weights) .- prior == vcat(fill(3f0 / 256, 85), 1f0 / 256)
        half_weights = zeros(Float16, 86, 1)
        half_lat = Float16[1.125 1.125 1.875 1.875]
        half_lon = Float16[1.125 86.375 86.375 1.125]
        @test accumulate_batch!(CPU(), zeros(Float16, 86, 1, 1), half_weights,
                                half_lat, half_lon, ones(Float16, 1, 1), 2, 1) == 0
        @test vec(half_weights) == vcat(fill(Float16(3 / 256), 85), Float16(1 / 256))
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
            Base.invokelatest(_test_rect_batch, backend, CUDA.CuArray)
            Base.invokelatest(_test_rect_float32_increment, backend, CUDA.CuArray)
        else
            @test_skip available
        end
    end

    @testset "Rotated and sheared polar overlap" begin
        center_lon, center_lat = 17.137, -88.008
        east1, north1 = 15 .* (cosd(35), sind(35))
        east2, north2 = 5.5 .* (-sind(35) + 0.15cosd(35), cosd(35) + 0.15sind(35))
        sin_lon, cos_lon = sincosd(center_lon)
        sin_lat, cos_lat = sincosd(center_lat)
        # Project from a tangent plane at the footprint center onto the sphere.
        function project(u, v)
            east = (u * east1 + v * east2) / 6371
            north = (u * north1 + v * north2) / 6371
            x = (cos_lat - north * sin_lat) * cos_lon - east * sin_lon
            y = (cos_lat - north * sin_lat) * sin_lon + east * cos_lon
            z = sin_lat + north * cos_lat
            atand(y, x) + 1, atand(z, hypot(x, y)) + 91
        end
        corners = map(p -> project(p...), ((-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)))
        lat, lon = sort_corners_ccw(map(last, collect(corners)), map(first, collect(corners)))
        @test minimum(lat) < 3 < maximum(lat)
        lat, lon = reshape(lat, 1, :), reshape(lon, 1, :)
        @test SatelliteGridding._rectangular_factors(lat, lon, 2) == [12]
        shape = (24, 10)
        values = ones(1, 1)
        _, weights = _sequential_rect_test(lat, lon, values, 2, shape)
        ka = zeros(shape)
        @test accumulate_batch!(CPU(), zeros(shape..., 1), ka, lat, lon, values, 2, 1) == 0
        @test ka ≈ weights rtol=0 atol=1e-14

        reference = zeros(shape)
        fine = 1024
        for j in 1:fine, i in 1:fine
            col, row = project((i - 0.5) / fine - 0.5, (j - 0.5) / fine - 0.5)
            reference[floor(Int, col), floor(Int, row)] += 1 / fine^2
        end
        # Doubling the reference resolution changes cell weights by <7e-6.
        # The 12x12 midpoint grid resolves this shape to about 0.013 per cell
        # including the difference between lat/lon and tangent-plane geometry.
        @test sum(weights) ≈ 1.0 rtol=0 atol=1e-14
        @test maximum(abs, weights .- reference) < 0.015
        @test sum(abs, weights .- reference) / 2 < 0.025
    end

    scratch = mkpath(joinpath(@__DIR__, "..", ".scratch"))
    mktempdir(scratch) do dir
        outfile = joinpath(dir, "output.nc")
        @testset "Polar longitude overlap" begin
            config, spec, times = _write_rect_wide_fixture(dir, (_RECT_WIDE_POLAR,), (10.0,))
            expected = zeros(24, 10)
            expected[11:15, 2] = [2, 3, 4, 3, 2] ./ 14
            x0, x1, _, _ = _RECT_WIDE_POLAR
            # The midpoint count differs from 14 times each area's fraction
            # by at most one. Cell area ratios in one latitude band are
            # longitude ratios, including in spherical area.
            for col in 1:24
                fraction = max(0, min(x1, col) - max(x0, col - 1)) / (x1 - x0)
                @test abs(expected[col, 2] - fraction) <= 1 / 14
            end
            for backend in (nothing, CPU())
                grid_l2(config, spec, times; backend, outfile, n_oversample=2, compute_std=true,
                        progress=false, verbose=false)
                result = _read_rect_wide_result(outfile)
                @test result.skipped == 0
                @test result.weights ≈ expected rtol=0 atol=1e-14
            end
        end

        @testset "Base-factor cells match main at 5de85d5 in narrow and mixed input" begin
            config, spec, times = _write_rect_wide_fixture(dir, _RECT_WIDE_NARROW, _RECT_WIDE_NARROW_VALUES)
            expected = "be653a80522dde2025f8388f92dd5dc85976124764a55f7b1a0058e8d9bd7d5e"
            mixedfile = joinpath(dir, "mixed.nc")
            _accuracy_input(mixedfile, [_RECT_WIDE_NARROW..., (1.25, 5.75, -83.875, -83.125)],
                            [_RECT_WIDE_NARROW_VALUES..., 16.0])
            source = FileListInputSource(Dict(Date(2020, 1, 1) => [mixedfile]))
            for backend in (nothing, CPU())
                grid_l2(config, spec, times; backend, outfile, n_oversample=2, compute_std=true,
                        progress=false, verbose=false)
                @test_bitwise _l2_payload_hash(outfile) == expected
                Dataset(outfile) do ds
                    path = joinpath(dir, "mixed_output.nc")
                    grid_l2(config, spec, times; backend, outfile=path, input_source=source, n_oversample=2,
                            compute_std=true, progress=false, verbose=false)
                    Dataset(path) do mixed
                        for name in ("n", "signal", "signal_std")
                            before = vec(ds[name].var[:, 1:6, 1])
                            after = vec(mixed[name].var[:, 1:6, 1])
                            @test reinterpret(UInt64, before) == reinterpret(UInt64, after)
                        end
                    end
                end
            end
        end

        @testset "Latitude expansion, mixed factors, and replay" begin
            lat_wide = (11.125, 11.875, -88.875, -85.375)  # extent 3.5, req 11
            rectangles = (_RECT_WIDE_NARROW..., _RECT_WIDE_POLAR, lat_wide)
            signals = (_RECT_WIDE_NARROW_VALUES..., 16.0, 8.0)
            config, spec, times = _write_rect_wide_fixture(dir, rectangles, signals)
            grid_l2(config, spec, times; outfile, n_oversample=2, compute_std=true, progress=false, verbose=false)
            expected = _read_rect_wide_result(outfile)
            @test expected.skipped == 0
            @test sum(expected.weights) ≈ 7.0 rtol=0 atol=3e-14

            lat_cfg, _, _ = _write_rect_wide_fixture(dir, (lat_wide,), (8.0,))
            exact = zeros(24, 10)
            exact[12, 2:5] = [3, 3, 3, 2] ./ 11
            for backend in (nothing, CPU())
                grid_l2(lat_cfg, spec, times; backend, outfile, n_oversample=2, compute_std=true,
                        progress=false, verbose=false)
                @test _read_rect_wide_result(outfile).weights ≈ exact rtol=0 atol=1e-14
            end

            # The five narrow rows give a file median extent of 0.625 cells.
            _write_rect_wide_fixture(dir, rectangles, signals)
            for n in (nothing, 2)
                _test_rect_wide_parity(CPU(), config, spec, times, outfile, expected, n)
            end
            if isdefined(@__MODULE__, :CUDA) && Base.invokelatest(CUDA.functional)
                backend = Base.invokelatest(resolve_backend, "cuda")
                Base.invokelatest(_test_rect_wide_parity, backend, config, spec, times, outfile, expected, nothing)
            end
        end

        @testset "Exact cap weights and multi-file skip provenance" begin
            # Fractional indices 1.125:86.375 and 1.125:86.625 on a 1/16° grid.
            spec = GridSpec(lat_min=-90.0, lat_max=-80.0, lon_min=0.0, lon_max=8.0, dlat=1.0, dlon=1/16)
            at_cap = (0.125/16, 85.375/16, -83.875, -83.125)  # req = 256
            over_cap = (0.125/16, 85.625/16, -82.875, -82.125)  # req = 257
            day1, day2, day3 = Date(2020, 1, 1), Date(2020, 1, 2), Date(2020, 1, 3)
            config, _, times = _write_rect_wide_fixture(dir, (at_cap, over_cap), (-6.0, 100.0))
            at_cap_weights = vcat(fill(3 / 256, 85), 1 / 256)
            over_cap_weights = vcat(fill(3 / 257, 85), 2 / 257)
            warning = "Skipped rectangular footprints requiring oversampling above the expansion cap"
            for backend in (nothing, CPU())
                @test_logs (:warn, warning) min_level=Logging.Warn grid_l2(
                    config, spec, times; backend, outfile, n_oversample=2, compute_std=true,
                    progress=false, verbose=true)
                result = _read_rect_wide_result(outfile)
                expected = zeros(128, 10)
                expected[1:86, 7] = at_cap_weights
                @test result.skipped == 1
                @test result.weights ≈ expected rtol=0 atol=1e-14

                grid_l2(config, spec, times; backend, outfile, n_oversample=257, compute_std=true,
                        progress=false, verbose=false)
                result = _read_rect_wide_result(outfile)
                @test result.skipped == 0
                @test result.weights[1:86, 8] ≈ over_cap_weights rtol=0 atol=1e-14
            end

            first_file = joinpath(dir, "wide_2020-01-01.nc")
            second_file = joinpath(dir, "wide_2020-01-02.nc")
            third_file = joinpath(dir, "wide_2020-01-03.nc")
            _accuracy_input(second_file, [at_cap, over_cap, over_cap], [3.0, 4.0, 5.0])
            _accuracy_input(third_file, [at_cap], [6.0])
            # On day 1 the skipped footprint has only one finite variable.
            Dataset(first_file, "a") do ds
                ds["signal"][2] = missing
            end
            config.grid_vars["packed"] = "packed"
            config.options["output"] = Dict("precision" => "float32")
            store = joinpath(dir, "output.zarr")
            both = TimeSpec(DateTime(day1), DateTime(day2), Day(1))
            grid_l2(config, spec, both; outfile, zarr_out=store, zarr_epoch=day1, n_oversample=2,
                    variable_masks=IndependentMasks(), backend=CPU(), compute_std=true,
                    progress=false, verbose=false)
            Dataset(outfile) do ds
                @test ds.attrib["rectangular_oversample_skipped"] == 3
            end

            date_run = Dict("start_date" => string(day1), "stop_date" => string(day2), "count" => 3)
            grid_l2(config, spec, both; outfile="", zarr_out=store, zarr_epoch=day1, n_oversample=2,
                    variable_masks=IndependentMasks(), backend=CPU(), compute_std=true,
                    progress=false, verbose=false)

            source = FileListInputSource(Dict(day3 => [third_file]))
            explicit_times = TimeSpec(DateTime(day3), DateTime(day3), Day(1))
            mapping = Dict(string(day3) => [third_file])
            function run_file_list(n)
                grid_l2(config, spec, explicit_times;
                        outfile="", zarr_out=store, zarr_epoch=day1, input_source=source, n_oversample=n,
                        variable_masks=IndependentMasks(), backend=CPU(), compute_std=true,
                        progress=false, verbose=false)
            end
            run_file_list(2)
            for name in ("signal", "packed")
                attrs = SatelliteGridding.JSON.parsefile(joinpath(store, name, ".zattrs"))
                provenance = attrs["processing_provenance"]
                @test provenance["input_file_lists"] == [mapping]
                @test provenance["rectangular_oversample_skip_runs"] == [date_run]
            end

            _accuracy_input(third_file, [at_cap, over_cap], [6.0, 7.0])
            for (n, count) in ((2, 1), (2, 1), (257, 0), (257, 0))
                run_file_list(n)
                consolidated = SatelliteGridding.JSON.parsefile(joinpath(store, ".zmetadata"))["metadata"]
                for name in ("signal", "packed")
                    attrs = SatelliteGridding.JSON.parsefile(joinpath(store, name, ".zattrs"))
                    provenance = attrs["processing_provenance"]
                    @test provenance["input_file_lists"] == [mapping]
                    @test provenance["rectangular_oversample_skip_runs"] == [
                        date_run, Dict("input_file_list_index" => 1, "count" => count),
                    ]
                    @test consolidated["$name/.zattrs"]["processing_provenance"] == provenance
                end
            end
        end
    end
end
