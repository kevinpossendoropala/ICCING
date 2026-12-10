# ICCING

ICCING (Initial Conserved Charges In Nuclear Geometry) samples gluon splittings into
quark–antiquark pairs on top of an initial energy-density profile, such as TRENTo output.
It produces initial baryon, strangeness and electric-charge densities for hydrodynamics.

## Requirements

- A C++17 compiler. Tested with GCC 13.3 (conda-forge).
- CMake 3.16 or newer.
- GSL 2.0 or newer.
- OpenMP.

## Build

```bash
cmake -S . -B build
cmake --build build -j
```

The executable is `build/iccing`. `cmake --install build --prefix <dir>` copies it to
`<dir>/bin`.

| Option | Default | Effect |
|---|---|---|
| `CMAKE_BUILD_TYPE` | `Release` | `Debug` gives `-g -O0`, the flags of the old Makefile. |
| `ICCING_ARCH` | empty | Passed to `-march` (for example `native`). Leave it empty if results must not depend on the CPU type. |
| `ICCING_LTO` | `OFF` | Link-time optimisation. |
| `GSL_ROOT_DIR` | unset | Prefix of a GSL install that CMake does not find on its own. |

Inside a conda environment, activate it before running `cmake` so that the environment's
compiler and GSL are used.

## Run

```bash
build/iccing <config file>
```

The config file is a list of `key value` pairs. `template_config.dat` lists the keys used by
the simulation chain. Notes on the current format:

- Paths are used as written. Relative paths resolve against the working directory.
- `trento_input_dir` and `output_dir` must end with `/`.
- The output directory must already exist.
- For each event N, ICCING reads `ic<N>.dat` and `TB<N>.dat` (plus `TA<N>.dat` when
  `t_a 1`) from `trento_input_dir`. It writes `densities<N>.dat`, the eccentricity files and
  `run_parameters<N>.dat` to `output_dir`.

## Random seed

ICCING draws all its random numbers from one `std::mt19937_64` engine. The engine is seeded
from `seed_`:

- `seed_ 0` (the default) seeds from the current time. The value used is written to
  `run_parameters<N>.dat`, and passing it back as `seed_` repeats the run.
- Any other value gives a reproducible run. Different values give independent samples.

Builds before December 2026 ignored every non-zero `seed_` and used a fixed default seed. As a
result, all runs with a non-zero seed drew the same random numbers. To reproduce an output from
those builds, build the commit that produced it. No `seed_` value reproduces it with the
current engine.
