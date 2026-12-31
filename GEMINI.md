# Project Context & Guidelines (Julia)

## Environment & Execution
- This package targets **Julia 1.12** and later and uses a Pkg workspace (`[workspace] projects = ["test"]` in `Project.toml`).
- Activate `--project=.` when running package code from the shell, and **`--project=test`** when running tests (`test/Project.toml` is the workspace test subproject with `Aqua`, `ForwardDiff`, `StaticArrays`, `Test`, and a local path source to `..`; root `Project.toml` also retains `[extras]`/`[targets]`).
- **Never run `Pkg.test()`** for iterative development—it spawns a fresh process and pays full precompilation overhead. Instead, run the full suite with `julia --project=test test/runtests.jl`, or run individual test files in a persistent/Revise-enabled `--project=test` session.
- **Do not add or modify dependencies** in `Project.toml` or `test/Project.toml`, and **do not modify `Manifest.toml` / `test/Manifest.toml` directly**, without explicit approval. Prefer `Base`, `LinearAlgebra`, and existing package dependencies (`StaticArrays`, `FileIO`, `JLD2`).

## Codebase Overview

## Code Style & Architecture
- Follow the [BlueStyle](https://github.com/JuliaDiff/BlueStyle) convention (4-space indentation, `snake_case` functions/variables, `CamelCase` types/modules, `SCREAMING_SNAKE_CASE` constants) for new code, but **preserve existing exported names and signatures** unless explicitly asked to change the API.
- Keep public `export` statements centralized in `src/OrbitPropagationLibraryNRLMSIS.jl` and prefix internal helpers with `_`.
- Preserve the SOFA license attribution comment at the top of files derived from SOFA routines.
- Keep functions small, pure, and composable; prefer multiple dispatch over large `if/else` chains or type-checking branches.
- Add concise docstrings (using `"""`) for all exported functions and public structs, including units, coordinate frames, expected time scales, and input/output types where applicable.
- Keep experimental or data-prep scripts out of `src/`.

## Performance & Numerical Discipline
- **Type stability:** Write functions that are type-stable (avoid abstractly typed struct fields, untyped non-`const` globals, or containers like `Vector{Any}`). Verify hot paths with `@code_warntype` when relevant.
- **Allocations:** These routines are called in tight loops and inside ODE right-hand sides by downstream propagators—avoid unnecessary heap allocations. Prefer `StaticArrays` (`SVector`/`SMatrix`) and direct `SMatrix` construction over allocating intermediate mutable arrays (e.g., avoid `zeros(3, 3)` before wrapping in `SMatrix`).
- **Automatic Differentiation (`ForwardDiff.jl`):** Desired across the package—do not overly constrain function signatures or struct fields to `Float64` (use `Real` or parameterized numeric types) so `Dual` numbers propagate cleanly. Avoid `Float64`-hardcoded constructors (`zeros(Float64, ...)`, `SMatrix{3, 3, Float64}(...)`) in favor of type-preserving equivalents. Keep `ForwardDiff` as a test-only dependency (do not import it in `src/`).
- **Angles & Numerics:** Use `rem2pi` / `mod2pi` for angle wrapping and standard library routines (`sincos`, `muladd`, `hypot`) rather than manual equivalents where precision matters.

## Verification & Testing
- Every bug fix or new feature must include corresponding unit tests under `test/` (`test/Timing/`, `test/Coordinates/`, etc.) using `Test`.
- When modifying numerical algorithms or SOFA/Vallado translations, include regression tests comparing against known analytical solutions or reference outputs with explicit tolerances (`isapprox` / `≈` with justified `atol`/`rtol`).
- Keep the package `Aqua`-clean (`test/Extras/aqua.jl` runs `Aqua.test_all(OrbitPropagationLibrarySOFA)` as part of `test/runtests.jl`).
- Before finishing, report which test files were actually run and whether any checks were skipped.

## Agent Behavior
- Ask before staging, committing, or pushing git changes.
- Keep edits minimal and scoped to the request—do not opportunistically refactor unrelated modules.
- If a test or precompilation fails 3 times consecutively on the same root cause, stop, summarize the error, and ask for direction rather than guessing.

## Conventions
- **Time scales & naming:** Supported time systems are `:UT1`, `:UTC`, `:TAI`, `:TT`, and `:TDB` (conversion *from* `:TDB` is currently unsupported). Include the time scale (`TT`, `UTC`, `UT1`, `TAI`, `TDB`) in variable names for converted or scalar JD values where ambiguity exists; simple durations do not need a time scale.
- **Two-part Julian Dates:** Follow the SOFA two-part JulianDate convention (`epoch[1]` holds the base day—integer MJD or `.5`-aligned JD—and `epoch[2]` holds the fractional day/offset). Preserve two-part arithmetic rather than collapsing `epoch[1] + epoch[2]` before differencing or offsetting.
- **Rotations & frames:** Unless explicitly stated otherwise, coordinate frame rotations are passive and internal angles are in radians. Supported frames are `:ITRF`, `:PEF`, `:TOD`, `:TEME`, `:MOD`, and `:J2000`.
  - The IAU-76/FK-5 rotation chain `P * N * R * W` maps `ITRF` → `J2000` (`W' * R' * N' * P'` maps `J2000` → `ITRF`), with `:TEME` branching off `:TOD` (`T = teme2tod_matrix`):
    - `W` (`ITRF ↔ PEF`): `UTC` (EOP `xp`, `yp`)
    - `R` (`PEF ↔ TOD`, velocity adds/subtracts `ω × r` using EOP `LOD` with `ω` in rad/s): `UT1`
    - `T` (`TEME ↔ TOD`), `N` (`TOD ↔ MOD`), `P` (`MOD ↔ J2000`): `TT`
  - Downstream orbit propagators using this package propagate in `J2000`, rotating initial states into `J2000` and outputs into the requested frame.

## Safety
- Never modify `src/` when prompted to analyze or plan.
