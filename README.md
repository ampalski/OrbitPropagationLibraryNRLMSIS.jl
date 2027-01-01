# OrbitPropagationLibraryNRLMSIS

[![Build Status](https://github.com/ampalski/OrbitPropagationLibraryNRLMSIS.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ampalski/OrbitPropagationLibraryNRLMSIS.jl/actions/workflows/CI.yml?query=branch%3Amain)

**OrbitPropagationLibraryNRLMSIS.jl** is a pure-Julia implementation of the U.S. Naval Research Laboratory's **NRLMSISE-00** empirical neutral atmosphere model (translated from the reference Fortran `GTD7` / `GTD7D` routines). Designed for satellite drag modeling and orbit propagation as part of the Orbit Propagation Library (OPL) ecosystem, it integrates directly with `OrbitPropagationLibrarySOFA.jl` for epoch and time-scale handling and computes atmospheric temperatures, constituent number densities, and total mass density from Earth's surface up to the lower exosphere (0–1000 km).

## Key Features
* **Full NRLMSISE-00 outputs:** Computes exospheric and local temperatures (`T`), total mass density (with anomalous oxygen via `gtd7d!` / `getDensity` for satellite drag, or neutral-only via `gtd7!`), and number densities for He, O, N₂, O₂, Ar, H, N, and anomalous O in SI (default) or CGS units.
* **Bundled space-weather data:** Includes historical daily observed solar radio flux (F10.7 and 81-day centered average F10.7a) and 3-hour geomagnetic Ap indices starting from October 1957, accessible directly via `getF107`, `getF107a`, `getAp`, `getApAvg`, and `getApInput`.
* **Zero-allocation hot paths:** Supports reusable workspace buffers (`getMsisWorkspace`) for allocation-free evaluations inside ODE right-hand sides and orbit propagation loops.
* **Automatic differentiation:** Written with generic numeric types compatible with `ForwardDiff.jl` for computing derivatives with respect to latitude, longitude, altitude, epoch, and space-weather inputs.

## Example Usage

### Atmospheric Mass Density
```julia
using OrbitPropagationLibraryNRLMSIS
using OrbitPropagationLibrarySOFA

jd0, _ = datevec2jdate([2020.0, 2, 23, 0, 0, 0])
lat = 55.0  # geodetic latitude [deg]
lon = 45.0  # longitude [deg]
alt = 100.0 # altitude [km]

# Effective total atmospheric mass density (including anomalous oxygen) [kg/m³]
density = getDensity(jd0, lat, lon, alt)

# Reuse a preallocated workspace in tight loops
ws = getMsisWorkspace()
density_ws = getDensity(jd0, lat, lon, alt, ws)
```

### Full Species Densities and Temperatures
```julia
input = getMsisInput(jd0, alt, lat, lon)
output = getMsisOutput()
gtd7d!(output, input, ws)

# output.D -> [He, O, N₂, O₂, Ar, total mass density, H, N, anomalous O] (m⁻³ and kg/m³)
# output.T -> [exospheric temperature, local temperature] (K)
```

## Planned Improvements
* Predictive space weather values

## Reference
* Picone, J. M., Hedin, A. E., Drob, D. P., & Aikin, A. C. (2002). NRLMSISE-00 empirical model of the atmosphere: Statistical comparisons and scientific issues. *Journal of Geophysical Research: Space Physics*, 107(A12), 1468. https://doi.org/10.1029/2002JA009430
