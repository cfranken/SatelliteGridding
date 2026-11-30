# Algorithm

## Footprint Oversampling

Satellite instruments observe the atmosphere or surface through irregularly shaped
footprints. Each footprint is a quadrilateral defined by 4 corner coordinates
(latitude/longitude pairs). These quadrilaterals can overlap multiple output grid
cells, so simply assigning each observation to its center coordinate would lose
spatial information.

`SatelliteGridding.jl` uses **sub-pixel oversampling** to properly distribute each
observation across the grid cells it covers. The default path treats footprints as
quadrilaterals. `CircularFootprintGridding` treats the four coordinates as a
circular-footprint bounding box or edge points.

The following three steps describe quadrilateral subdivision on rectangular grids.

### Step 1: Corner Sorting (CCW)

Different satellite products store corner coordinates in different orders. TROPOMI
uses counter-clockwise (CCW) order, while OCO-2 uses a different convention. Before
any geometric computation, corners are sorted into CCW order based on their angle
from the footprint centroid:

```
        3 ──── 2          Sorted CCW:
       /      /           1 = smallest angle from centroid
      /      /            2 = next angle
     4 ──── 1             Edges 1→2 and 4→3 are opposite sides
```

The sorting uses a 5-comparator sorting network (optimal for 4 elements), which
avoids allocations and works efficiently in GPU kernels.

### Step 2: Sub-Pixel Computation

The quadrilateral is subdivided into `n_fp × n_fp` sub-pixels:

1. Dividing edge 1→2 into `n_fp` equally spaced points
2. Dividing edge 4→3 into `n_fp` equally spaced points
3. Connecting corresponding points across the two edges
4. Subdividing each connecting line into `n_fp` interior points

Each retained sample contributes `1/n_fp²`, summing to 1 when all samples are
inside the grid.

```
    4 ────────────── 3
    |  ·  ·  ·  ·  |     n = 4
    |  ·  ·  ·  ·  |     16 sub-pixels
    |  ·  ·  ·  ·  |     Each has weight 1/16
    |  ·  ·  ·  ·  |
    1 ────────────── 2
```

### Step 3: Accumulation

Each sub-pixel is assigned to the grid cell it falls in (via `floor` of its
fractional grid index). The observation value is accumulated into that cell
with the sub-pixel's weight on both the sequential and rectangular KA paths.
Expanded footprints count hits first and apply one weight of `hits/n_fp²`
per occupied cell.

**Fast path**: If all 4 corners fall in the same grid cell, the footprint is
entirely within one cell. The full observation is assigned with weight 1 (no
sub-pixel computation needed).

Rectangular input screening requires all four corners strictly inside the domain
and a longitude span below 50°. On global grids with longitude bounds of ±180°,
this excludes footprints crossing that seam.

Rectangular subdivision is linear in latitude and longitude. In the near-pole
approximation, physical length per degree of longitude along an edge grows as `sec²(λ)`,
where `λ` is measured from the edge centre. Uniform longitude sampling
underweights the outer longitude cells relative to the footprint centre.
The edge-to-centre length excess `sec²(Δλ/2) − 1` is about 2% at
`Δλ = 16°` and 17% at `Δλ = 45°`. Separately, the interpolated edge sags
equatorward relative to the geodesic by `O(Δλ²)`, shifting weight toward the
equatorward latitude row. Use HEALPix or cubed-sphere grids for polar analyses.

### Spherical Footprints

Cubed-sphere and HEALPix grids convert the corners to unit vectors and order
them in a local tangent plane. Every footprint is sampled at the midpoints of a
bilinear `n × n` grid, and each interpolated vector is normalized and located on
the sphere. A cell hit by `k` samples gets one update with weight `k/n²`.
Automatic subdivision uses `n = clamp(ceil(4 L_max / Δ), 4, 24)`, where
`L_max` is the longest great-circle span between corners and `Δ` is the mean
cell spacing. See the [cubed-sphere](cubed_sphere.md) and [HEALPix](healpix.md)
pages for geometry and weighting details.

### Circular Footprints

For circular products such as GOSAT, the footprint extent can come from four
bounding coordinates or from center latitude/longitude plus a radius. If a
corner-based product does not provide explicit center latitude/longitude
variables, the center is derived from the four coordinates.

The circular path samples an `n×n` grid over the inferred bounding box and keeps
only points inside the circle. In fractional grid-index space this can become an
ellipse when `dLat != dLon`, which is the right representation for a circular
footprint on a grid whose latitude and longitude cell sizes differ.

For center-plus-radius products, set `[basic] lat` and `[basic] lon`, then either
provide a per-sounding `[basic] radius` variable or a scalar `[circle] radius`.
`[circle] radius_unit` can be `degrees`, `km`, or `m`.

Use this method from Julia:

```julia
grid(config, grid_spec, time_spec,
     CircularFootprintGridding(n_oversample=80);
     outfile="gosat_sif.nc")
```

or from the CLI:

```bash
julia --project=. bin/grid.jl l2 \
    --config examples/gosat_sif_center_radius.toml \
    --footprint circle --nOversample 80 \
    --backend cpu \
    -o gosat_sif.nc
```

This method works with the sequential backend and the KA CPU/CUDA/Metal
backends. A footprint contributes `k / inside_count` to a cell with `k` hits.
The denominator counts all samples inside the inferred circle or ellipse.
Out-of-grid samples are dropped without renormalizing the remaining weights.

### Choosing `n` on Rectangular Grids

With automatic oversampling, each input file uses the median of its footprints'
larger latitude or longitude extent measured in grid cells.

```
n = clamp(ceil(3 × median_extent), 2, 20)
```

An explicit `n_oversample` or CLI `--nOversample` sets the base factor `n`,
which is the minimum for multi-cell footprints. Let `e` be the larger continuous
extent in cell units, and let `span` be the larger difference between maximum
and minimum floored corner indices along the two axes.

```
req = max(span + 1, ceil(3 × e))
```

A zero span takes the single-cell fast path. Otherwise use `n_fp = n` when
`req ≤ n`, or `n_fp = req` when expanding and `req ≤ 256`. A footprint that
requires an expansion above 256 is skipped and counted. An explicit base
factor above 256 still applies when it meets the requirement. Both sequential
and KernelAbstractions gridding use this rule.

Compared with the previous fixed-factor rule, single-cell footprints and
multi-cell footprints with `req ≤ n` contribute bit-identical updates.
Cells touched exclusively by those footprints retain bit-identical results
at the same accumulation order. Footprints with `req > n` can change weights or
coverage, including footprints the old longitude-span check dropped. With
automatic `n` on fine grids, expansion can affect roughly the larger half of
the extent distribution, including larger TROPOMI footprints on 0.05° grids.
At 1° the TROPOMI changes are confined to polar regions. With
`n_oversample=1`, boundary-straddling footprints now use at least two samples
per side, and the single-cell fast path still assigns unit weight.

The global NetCDF attribute `rectangular_oversample_skipped` counts skips for
every rectangular quad run, including zero. Zarr records nonzero counts in each
science variable's `processing_provenance.rectangular_oversample_skip_runs`,
keyed by input date range or a one-based index into `input_file_lists`. A
rerun replaces the count for that window, including with zero. With independent
masks, the per-variable skip count includes footprints missing that variable if another
variable is finite. Verbose runs warn when skips occur. Each occurrence counts
if tiled windows include a file more than once. KA replay is excluded.

## Averaging Methods

### Sequential Path (Welford)

The default sequential path uses **Welford's online algorithm** for computing the
running mean and variance in a single pass:

```
for each observation x with weight w:
    total_weight += w
    delta = x - mean
    mean += (w / total_weight) * delta
    M2 += w * delta * (x - mean)    # only if compute_std=true
```

This is numerically stable even for values with large magnitudes, as it never
computes large sums. The standard deviation is: `std = sqrt(M2 / total_weight)`.

### KA Path (Shifted Sums)

The KernelAbstractions path accumulates weights and shifted values in parallel.
For each variable, the reference is the median of the values finite in
accumulator precision in the first nonempty batch. A variable with no finite
values in that batch uses zero. Tiled runs choose a reference per tile.
Rolling runs share one reference across days.

```
for each observation x with weight w:
    shifted_sum += w * (x - reference)
    W += w

preliminary_mean = reference + shifted_sum / W
```

With Float32 accumulators or when standard deviation is requested, the first
pass also records the observed cell minimum and maximum. The driver clamps the
finite preliminary cell mean to those bounds, then replays the input files.
For each cell with preliminary mean `m`, replay accumulates the linear
residual `r` and, when computing standard deviation, the squared residual `q`.

```
r = sum(w * (x - m))
q = sum(w * (x - m)^2)
mean = m + r / W
M2 = max(q - r^2 / W, 0)
std = sqrt(M2 / W)
```

With Float32 accumulators, the driver also clamps the refined mean to the
observed bounds.

Mean-only Float64 runs use the first pass alone. Rolling windows merge
centered daily moments in Float64 with Chan's formula. Mean-only Float64 KA
windows add the daily shifted sums in Float64 before restoring the reference.

## Pipeline Architecture

```
Input files (NetCDF)
    │
    ▼
┌─────────────────────────┐
│  File Discovery         │  Date-based pattern matching (YYYY/MM/DD)
│  (filepatterns.jl)      │
└──────────┬──────────────┘
           │
           ▼
┌─────────────────────────┐
│  Quality Filtering      │  Apply filter rules from [filter] section
│  (filters.jl)           │
└──────────┬──────────────┘
           │
           ▼
┌─────────────────────────┐
│  Corner Sorting (CCW)   │  Normalize corner order
│  (oversampling.jl)      │
└──────────┬──────────────┘
           │
           ▼
┌─────────────────────────┐
│  Sub-Pixel Indices      │  Compute n×n grid cell indices per footprint
│  (oversampling.jl)      │
└──────────┬──────────────┘
           │
           ▼
┌─────────────────────────┐
│  Accumulation           │  Welford (sequential) or sum-based (KA)
│  (averaging.jl)         │
└──────────┬──────────────┘
           │
           ▼
┌─────────────────────────┐
│  Output (NetCDF)        │  Write gridded means, counts, optional std
│  (ncio.jl)              │
└──────────────────────────┘
```
