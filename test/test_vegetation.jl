@testset "Vegetation Indices" begin

    @testset "NDVI" begin
        # red=0.1, nir=0.5 → NDVI = (0.5-0.1)/(0.5+0.1) = 0.4/0.6 ≈ 0.6667
        @test compute_ndvi(0.1f0, 0.5f0) ≈ 0.6667f0 rtol=1e-3

        # Equal red and nir → NDVI = 0
        @test compute_ndvi(0.3f0, 0.3f0) ≈ 0.0f0

        # NIR >> RED → NDVI ≈ 1
        @test compute_ndvi(0.01f0, 1.0f0) > 0.95f0
    end

    @testset "EVI" begin
        red = 0.1f0
        nir = 0.5f0
        blue = 0.05f0
        evi = compute_evi(red, nir, blue)

        # EVI = 2.5 * (0.5-0.1) / (0.5 + 6*0.1 - 7.5*0.05 + 10000)
        expected = 2.5f0 * 0.4f0 / (0.5f0 + 0.6f0 - 0.375f0 + 10000.0f0)
        @test evi ≈ expected rtol=1e-4
    end

    @testset "NIRv" begin
        red = 0.1f0
        nir = 0.5f0
        nirv = compute_nirv(red, nir)
        expected_ndvi = (0.5f0 - 0.1f0) / (0.5f0 + 0.1f0)
        @test nirv ≈ expected_ndvi * nir rtol=1e-5
    end

    @testset "NDWI" begin
        nir = 0.5f0
        swir = 0.2f0
        ndwi = compute_ndwi(nir, swir)
        @test ndwi ≈ (0.5f0 - 0.2f0) / (0.5f0 + 0.2f0) rtol=1e-5
    end
end
@testset "Center vegetation excludes declared band and coordinate fills" begin
    mktempdir() do dir
        granule = joinpath(dir, "reflectance.nc")
        Dataset(granule, "c") do ds
            defDim(ds, "pixel", 3)
            defVar(ds, "lat", Int8, ("pixel",)).var[:] = Int8[1, 1, 1]
            defVar(ds, "lon", Int8, ("pixel",); fillvalue=NCDatasets.fillvalue(Int8)).var[:] = Int8[1, 1, NCDatasets.fillvalue(Int8)]
            defVar(ds, "red", Int16, ("pixel",); fillvalue=NCDatasets.fillvalue(Int16)).var[:] = Int16[2000, NCDatasets.fillvalue(Int16), 500]
            defVar(ds, "nir", Int16, ("pixel",)).var[:] = Int16[6000, 8000, 7000]
            defVar(ds, "blue", Int16, ("pixel",)).var[:] = Int16[1000, 500, 1000]
            defVar(ds, "swir", Int16, ("pixel",)).var[:] = Int16[3000, 4000, 5000]
        end
        bands = OrderedDict("red" => "red", "nir" => "nir", "blue" => "blue", "swir" => "swir")
        options = Dict{String,Any}("min_count" => 1, "scale_factor" => 0.0001, "vegetation_swir" => "swir")
        config = DataSourceConfig(Dict("lat" => "lat", "lon" => "lon"), bands, FilterRule[], "", "", options)
        spec = GridSpec(lat_min=0.0, lat_max=10.0, lon_min=-180.0, lon_max=180.0, dlon=360.0, dlat=10.0)
        day = DateTime(2021, 1, 1)
        out = joinpath(dir, "vegetation.nc")
        grid_center(config, spec, TimeSpec(day, day, Day(1)); input_source=Dict(Date(day) => [granule]),
                    outfile=out, veg_indices=true, verbose=false)
        Dataset(out) do ds
            @test only(ds["n"][:]) == 1
            @test only(ds["red"][:]) ≈ 0.2
            @test only(ds["NDVI"][:]) ≈ 0.5
            @test only(ds["NIRv"][:]) ≈ 0.3
        end
    end
end
