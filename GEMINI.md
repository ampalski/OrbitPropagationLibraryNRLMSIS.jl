# Project Context & Guidelines (Julia)

## Environment & Execution
- This package (`OrbitPropagationLibraryNRLMSIS`) targets **Julia 1.12** and later and uses a Pkg workspace (`[workspace] projects = ["test"]` in `Project.toml`).
- Activate `--project=.` when running package code from the shell, and **`--project=test`** when running tests (`test/Project.toml` is the workspace test subproject with `Aqua`, `ForwardDiff`, `OrbitPropagationLibraryNRLMSIS`, `OrbitPropagationLibrarySOFA`, and `Test`; root `Project.toml` also retains `[extras]`/`[targets]`).
- **Never run `Pkg.test()`** for iterative development—it spawns a fresh process and pays full precompilation overhead. Instead, run the full suite with `julia --project=test test/runtests.jl`, or run individual test files in a persistent/Revise-enabled `--project=test` session.
- **Do not add or modify dependencies** in `Project.toml` or `test/Project.toml`, and **do not modify `Manifest*.toml` directly**, without explicit approval. Prefer `Base` and existing package dependencies (`StaticArrays`, `FileIO`, `JLD2`, `OrbitPropagationLibrarySOFA`).

## Codebase Overview
`OrbitPropagationLibraryNRLMSIS` is a Julia port of the **NRLMSISE-00** empirical neutral atmosphere model (translated from the reference Fortran in `original_fortran.FOR`), bundled with historical space-weather data (`data/SW.jld2`, generated from `SW-All.csv` via `parse_SW.jl`).

Module entry point and include order in `src/OrbitPropagationLibraryNRLMSIS.jl`:
- `src/Constants.jl`: Loads the space-weather table `SW` (`data/SW.jld2`, MJD range `MIN_SW = 36111` to `MAX_SW = 61192`) at module load time, physical/angle constants (`RGAS`, `DGTR`, `DR`), and NRLMSISE-00 empirical parameter arrays (`PT`, `PD`, `PS`, `PDL`, `PTM`, `PDM`, `PTL`, `PMA`, `SAM`, `PAVGM`).
- `src/CommonBlocks.jl`: Mutable working structs mirroring the Fortran `COMMON` blocks (`GTS3C`, `MESO7`, `DMIX`, `LPOLY`, `PARMB`).
- `src/Interfaces.jl`: `OplMsis_Output`, `getMsisOutput`, and the high-level `getDensity(jd, lat, lon, alt)` entry point (computes total mass density in kg/m³ via `gtd7d!`, returning `0.0` for `alt > 1000.0` km).
- `src/Utils.jl`: Internal helpers—MJD extraction (`_get_base_mjd`), `mean`, cubic spline routines (`_spline!`, `_splint`, `_splini`), MSIS chemistry/turbopause corrections (`_ccor`, `_ccor2`, `_dnet`), scale height (`_scalh`), and latitude-dependent gravity/effective radius (`_glatf!`).
- `src/Core.jl`: Model switches/input types and constructors (`OplMsis_Switches`, `getMsisSwitches`, `OplMsis_Input`, `getMsisInput`) and core model drivers (`gtd7d!`, `gtd7!`, `gts7!`).
- `src/AtmosphericData.jl`: Space-weather index lookups (`getF107`, `getF107a`, `getApAvg`, `getAp`, `getApInput`) taking `OrbitPropagationLibrarySOFA.JulianDate`.
- `src/AtmosphericPhysics.jl`: Lower/upper atmosphere temperature and density profile solvers (`_densm`, `_densu!`), Legendre polynomial evaluation (`_setLpoly!`), and spherical harmonic variation functions (`_glob7s`, `_globe7!`).

## Code Style & Architecture
- Follow the [BlueStyle](https://github.com/JuliaDiff/BlueStyle) convention (4-space indentation, `snake_case` functions/variables, `CamelCase` types/modules, `SCREAMING_SNAKE_CASE` constants) for new code, but **preserve existing exported names and signatures** (e.g., `getDensity`, `getMsisInput`, `getMsisSwitches`, `getF107`, `getF107a`, `getAp`, `getApAvg`, `getApInput`, `OplMsis_*`, `gtd7!`, `gtd7d!`) unless explicitly asked to change the API.
- Keep public `export` statements centralized in `src/OrbitPropagationLibraryNRLMSIS.jl` and prefix internal helpers with `_`.
- Preserve NRLMSISE-00 Fortran subroutine/function provenance comments (e.g., `SUBROUTINE GTD7`, `FUNCTION GLOBE7`) and Numerical Recipes attribution comments on translated routines.
- Keep functions small, pure, and composable; prefer multiple dispatch over large `if/else` chains or type-checking branches.
- Add concise docstrings (using `"""`) for all exported functions and public structs, including units (km, degrees, kg/m³ vs. g/cm³, m⁻³ vs. cm⁻³), expected time scales (`JulianDate` / `:UT1`), and input/output types where applicable.
- Keep experimental, plotting, and data-prep scripts (such as `parse_SW.jl` and `test.jl`) out of `src/`.

## Performance & Numerical Discipline
- **Type stability:** Write functions that are type-stable (avoid abstractly typed struct fields, untyped non-`const` globals, or containers like `Vector{Any}`). Verify hot paths with `@code_warntype` when relevant.
- **Allocations:** Atmospheric density is evaluated in tight loops inside ODE right-hand sides by downstream orbit propagators—avoid unnecessary heap allocations. Prefer `StaticArrays` (`SVector`/`MVector`), views (`view(...)`), and reusable preallocated workspace structs over per-call `zeros(...)` or temporary vectors.
- **Automatic Differentiation (`ForwardDiff.jl`):** Desired across the package—do not overly constrain function signatures or struct fields to `Float64` (use `Real` or parameterized numeric types) so `Dual` numbers propagate cleanly. Avoid `Float64`-hardcoded constructors (`zeros(Float64, ...)`, `MVector{N, Float64}(...)`) in favor of type-preserving equivalents. Keep `ForwardDiff` as a test-only dependency (do not import it in `src/`).
- **Numerical Fidelity:** Use standard library routines (`sincos`, `muladd`, `hypot`, `rem2pi`/`mod2pi`) for new code where appropriate, but **preserve the NRLMSISE-00 empirical constants** (`DGTR`, `DR`, `HR`, `SR`, `RGAS`, `1.66e-24`, and the tables in `Constants.jl`) unless explicitly tasked with changing model precision, to maintain parity with `original_fortran.FOR`.

## Verification & Testing
- Every bug fix or new feature must include corresponding unit tests under `test/` using `Test` and registered in `test/runtests.jl`.
- When modifying NRLMSISE-00 translations or space-weather lookups, include regression tests comparing against NASA/NRLMSISE-00 reference outputs or `original_fortran.FOR` (as in `test/nasa.jl`) with explicit tolerances (`isapprox` / `≈` with justified `atol`/`rtol`).
- Keep the package `Aqua`-clean (`test/aqua.jl` runs `Aqua.test_all(OrbitPropagationLibraryNRLMSIS; stale_deps = false, deps_compat = false)` and `Aqua.test_deps_compat(OrbitPropagationLibraryNRLMSIS; check_extras = false)` as part of `test/runtests.jl`).
- Before finishing, report which test files were actually run and whether any checks were skipped.

## Agent Behavior
- Ask before staging, committing, or pushing git changes.
- Keep edits minimal and scoped to the request—do not opportunistically refactor unrelated modules.
- If a test or precompilation fails 3 times consecutively on the same root cause, stop, summarize the error, and ask for direction rather than guessing.

## Conventions
- **Coordinates & Units:**
  - Geodetic latitude (`lat`, `[-90, 90]`) and longitude (`lon`) are in **degrees** throughout the API and internal NRLMSISE-00 kernels (converted internally via `DGTR`).
  - Altitude (`alt`) is in **km** (`alt >= 0`; `getDensity` returns `0.0` above `1000.0` km).
  - Temperatures (`T[1]` exospheric, `T[2]` local at altitude) are in **K**.
- **Output Layout & CGS/SI Scaling (`IMR`):**
  - `OplMsis_Output.D` indices: `1`=He, `2`=O, `3`=N₂, `4`=O₂, `5`=Ar, `6`=total mass density, `7`=H, `8`=N, `9`=anomalous O.
  - `gtd7!` computes neutral total mass density (`D[6]`, excluding anomalous O); `gtd7d!` computes effective total mass density for satellite drag (`D[6]`, including anomalous O, significant above ~500 km).
  - Internal formulas use CGS (`cm⁻³`, `g/cm³`). When `switches.IMR == true` (default), outputs are scaled to SI (`m⁻³` for number densities, `kg/m³` for `D[6]`).
- **Switches & `mass` Selector:**
  - `OplMsis_Switches.SW` / `SWC` (`MVector{25, Int}`) mirror NRLMSISE-00 `TSELEC` switches; `SW[9] == -1` selects the 7-element 3-hour `Ap` history vector from `getApInput` instead of the scalar daily/3-hr `Ap`.
  - `mass` selects species (`48` = all species + total density, `0` = temperature only, `17` = anomalous O only, or species mass number).
- **Time Scales & Space Weather (`data/SW.jld2`):**
  - Public entry points accept `OrbitPropagationLibrarySOFA.JulianDate` (`JDate` or `MJDate`). `getMsisInput` converts epochs to `:UT1` to compute day-of-year (`iyd`), UT seconds of day (`sec`), and local apparent solar time (`stl = sec / 3600 + long / 15`).
  - `SW` is keyed by integer MJD (`MIN_SW = 36111` to `MAX_SW = 61192`) with fields `(ap, ap_avg, f107, f107a, type)`. Epochs before `MIN_SW` (or `MIN_SW + 3` for `getApInput`) error; epochs past `MAX_SW` currently clamp to `MAX_SW`. `F10.7` and `F10.7a` are observed fluxes at actual Earth–Sun distance (not 1 AU-adjusted).
- **Fortran Reference Parity:** Treat `original_fortran.FOR` as the authoritative reference when verifying or debugging translated model logic.

## Safety
- Never modify `src/` when prompted to analyze or plan.
