# Agent instructions for OpenGeoSys-6

**Project**: Scientific THMC simulation framework in modern C++. See
[README.md](./README.md) for overview.

## Mandatory code standards

**C++**: C++23 standard (required). Use `ranges-v3` (not `std::ranges`), Eigen
(not raw loops). Follow
[style guide](https://ufz.github.io/styleguide/cppguide.xml).

**CMake**: 4.2+, target-based commands, no global variables.

**Python**: black-based formatting. ruff check linter.

**Documentation**: British English spelling (colour, behaviour).

**Markdown**: wrap prose at 80 columns; tables, long links, and code may exceed.

## Architecture layers

Foundation:  BaseLib → MathLib → NumLib
Geometry:    GeoLib, MeshLib, MeshGeoToolsLib, MeshToolsLib
Materials:   MaterialLib (MPL), ParameterLib
Processes:   ProcessLib (20+ process implementations)
Apps:        CLI, ApplicationsLib, FileIO, Utils, DataExplorer(Qt)

## Process implementation pattern (REQUIRED)

Every process must have:

1. `{Name}Process.h` - Inherits Process, manages assembly/timestepping
2. `{Name}ProcessData.h` - Material properties, parameters, solver configuration
3. `{Name}LocalAssembler.h` - Element-level assembly (M, K, b matrices)
4. `Create{Name}Process.h` - Factory from XML configuration

## Testing & validation

- Build configuration via cmake presets, e.g. `release`, `release-petsc` for
  parallelised runs, build directory then in `../build/[preset]`
- Build with `ninja`
- Unit tests: `Tests/{LibName}/` (Google Test), `test`-target
- Integration tests: `Tests/Data/{ProcessName}/` (`.prj` files with reference
  outputs or `.xml`-patch files referencing `.prj`-files), typical test command
  in build directory: `ctest -LE large --output-on-failure`, full logs in
  [build-dir]/logs
- Scope tests to the change: build the `testrunner` target and run
  `bin/testrunner --gtest_filter='<Suite>*'` for the touched libraries, plus
  `ctest -R <name>` for the benchmarks that exercise them. The full
  `ctest -LE large` takes hours; run it for changes to processes or shared
  infrastructure.
- Always run ctests from release build.
- Build: `cmake --build ../build/<preset> --target <t> -j N -- -l <load>`;
  ninja's own options go after `--`. Building `testrunner` also builds
  `vtkdiff`, `xdmfdiff` and `ogs_test_dlopen`, which the ctests call.
- Benchmark ctests are named after the project file's path below `Tests/Data`,
  not after the process: `ogs-<path>/<prj>[-omp]`, e.g. SmallDeformation's are
  under `ogs-Mechanics/`. Registered by `OgsTest()`, `AddTest()` and
  `NotebookTest()` (`scripts/cmake/test/`) in `ProcessLib/<X>/Tests.cmake`.
- `ctest -N` lists about 1000 tests in a `release` tree, about 1200 with
  `OGS_USE_PIP=ON`. About 300 means the tree was configured without the
  benchmarks: run `cmake --preset <preset>` again before trusting a `-R`
  selection.
- `testrunner` without a filter runs all unit tests in under a minute.
  `--gtest_filter` patterns are separated by `:`. A filter that matches
  nothing prints `PASSED 0 tests` and exits 0: check the count.
- Python-based (`.py`) notebook tests are ctests prefixed with `nb-`; they and
  the `pytest` ctest need `OGS_USE_PIP=ON` (`release-all` preset, or `release`
  with `-DOGS_USE_PIP=ON` to skip MFront). Without it `NotebookTest()`
  registers nothing.
- `web/` changes: `cmake --build ../build/<preset> -t web` builds the site
  (yarn, no C++ build) into `../build/<preset>/web/public`.
- Check `.clang-format`, `.clang-tidy` for linting rules
- Lint as CI does (`scripts/ci/jobs/pre-commit.yml`; CI jobs live in
  `scripts/ci/jobs/*.yml`, included from `.gitlab-ci.yml` and
  `scripts/ci/pipelines/*.yml`):
  `python3 scripts/ci/check-configuration.py`;
  `SKIP=git-diff-check pre-commit run --from-ref <base> --to-ref HEAD`;
  `CI_MERGE_REQUEST_DIFF_BASE_SHA=<base> pre-commit run --hook-stage manual
  clang-format`; `scripts/ci/check-merge-request-commits.sh <base>`. CI pins
  `uvx pre-commit==$PRE_COMMIT_VERSION`.

## Documentation

- Doxygen C++ documentation, `doc`-target
- Hugo-based documentation web site, `web`-target, `preview-web`-target for
  local preview

## Commit messages

Conventional commits: `type(scope): subject` — imperative, lower-case subject,
no trailing period; body explains *why*.
`pre-commit install` adds a `commit-msg` hook that checks this format; CI
checks every commit of an MR. The MR title is free form: it goes only into the
body of the merge commit.

**Types**: `feat`, `fix`, `refactor`, `perf`, `test`, `docs`, `build`, `ci`,
`style` (formatting only), `chore`.

**Scope**: library or process abbreviation; sub-paths with `/`
(`NL/TimeStepping`, `MeL/IO`, `T/THM`); several scopes with `,`. The list below
is not exhaustive; extend it when needed.

- Libraries: `BL` BaseLib, `MaL` MathLib, `NL` NumLib, `GL` GeoLib, `MeL`
  MeshLib, `MGTL` MeshGeoToolsLib, `MTL` MeshToolsLib, `MatL` MaterialLib, `MPL`
  MaterialLib/MPL, `ParL` ParameterLib, `CL` ChemistryLib, `PL` ProcessLib,
  `AppL` ApplicationsLib, `App` Applications (`App/U` Utils, `App/DE`
  DataExplorer, `App/IO`), `T` Tests. Not `ML` (MeshLib or MathLib) nor `HC`
  (HeatConduction or ComponentTransport).
- Processes: `LF` LiquidFlow, `HT`, `CT` ComponentTransport, `RCT`
  RichardsComponentTransport, `RF` RichardsFlow, `RM` RichardsMechanics, `TRF`
  ThermoRichardsFlow, `TRM` ThermoRichardsMechanics, `SD` SmallDeformation, `LD`
  LargeDeformation, `HM`, `TM` ThermoMechanics, `THM`, `TH2M`, `LIE`, `BHE`
  HeatTransportBHE, `T2PF` TwoPhaseFlowWithPP, `TH2PP`
  ThermalTwoPhaseFlowWithPP, `PhF` PhaseField, `HMPhF` HMPhaseField, `SSD`
  SteadyStateDiffusion, `HeatConduction`, `WellboreSimulator`.
- ProcessLib parts: `PL/BC`, `PL/ST`, `PL/DS` DeactivatedSubdomain, `PL/Output`,
  `PL/TimeLoop`.
- Other: `CTest` test registration, `nb` notebooks, `py` Python, `web`, `doc`
  Documentation/ProjectFile (prj docs), `cmake`, `scr` scripts, `guix`,
  `pre-commit`, `agents` AGENTS.md and agent instructions, `wheel` Python
  wheels.

Examples: `fix(THM): ...`, `refactor(NL/DOF): ...`, `test(T/TRM): ...`.
