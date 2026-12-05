# GeoAACGM

[![DOI](https://zenodo.org/badge/992753544.svg)](https://doi.org/10.5281/zenodo.15588522)
[![Coverage](https://codecov.io/gh/JuliaSpacePhysics/GeoAACGM.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaSpacePhysics/GeoAACGM.jl)

Pure Julia implementation of Altitude-Adjusted Corrected Geomagnetic (AACGM) coordinate system. Useful for organizing ionospheric and magnetospheric phenomena by magnetic connectivity.

## Quick Start

```julia
using Pkg; Pkg.add("GeoAACGM")
using GeoAACGM
using Dates

dt = DateTime(2029, 3, 22, 3, 11)
glat, glon, height = 45.5, -23.5, 1000

# Convert geocentric / geodetic to AACGM
mlat, mlon, r = geoc2aacgm(glat, glon, height, dt)
mlat, mlon, r = geod2aacgm(glat, glon, height, dt)
```

## Many samples

Matrix inputs need `dim`, the dimension along which samples are stacked, with one time per sample or a single time for all:

```julia
A = [4836.3 4900.0; -2102.9 -2000.0; 5336.0 5300.0]  # GEO [km], one sample per column
ts = [DateTime(1990), DateTime(2000)]

geo2aacgm(A, ts; dim = 2)  # 3×2 matrix, rows mlat, mlon, r
```

Containers that carry their times (e.g. `DimArray`) need neither: `geo2aacgm(A)`.

## Magnetic local time

MLT depends on the magnetic coordinate system, not just on position and time:

```julia
using GeoCotrans: GEO, magnetic_local_time

t = DateTime(2021, 4, 20, 0, 56)
r = [1359.9, 2960.5, -5988.8]  # GEO [km], L≈7.2 nightside

aacgm_mlt(r, t)  # 3.29 h, AACGM
magnetic_local_time(GEO(r), t)  # 4.39 h, centered dipole
```

## What is AACGM?

AACGM labels positions by magnetic field lines. Its reference definition traces field lines to dipole magnetic equator and uses corresponding dipole field-line label as magnetic latitude and longitude.

GeoAACGM implements fast Shepherd (2014) spherical harmonic coefficient approximation, intended mainly below about 2000 km and outside the forbidden/undefined regions.

## Notes

Check [`shepherd2014_comparison.jl`](examples/shepherd2014_comparison.jl) for Shepherd-style comparison plots between coefficient approximation and direct `GeoCotrans.trace` field-line tracing.

Full API map `@doc(GeoAACGM)` or [documentation](https://juliaspacephysics.github.io/GeoAACGM.jl). 
A Julia wrapper `LibAACGM` for the [AACGM-v2 C library](https://superdarn.thayer.dartmouth.edu/aacgm.html) is available under the [`LibAACGM`](./LibAACGM) directory.
