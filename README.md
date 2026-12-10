# ICCING

ICCING (Initial Conserved Charges In Nuclear Geometry) samples gluon splittings into
quark–antiquark pairs on top of an initial energy-density profile, such as TRENTo output.
It produces initial baryon, strangeness and electric-charge densities for hydrodynamics.

The physics and the algorithm are described in:

- M. Martinez, M. D. Sievert, D. E. Wertepny, J. Noronha-Hostler, *Toward initial conditions of
  conserved charges part I: spatial correlations of quarks and antiquarks*,
  [arXiv:1911.10272](https://arxiv.org/abs/1911.10272).
- P. Carzon, M. Martinez, M. D. Sievert, D. E. Wertepny, J. Noronha-Hostler, *Toward initial
  conditions of conserved charges part II: the ICCING Monte Carlo algorithm*,
  [arXiv:1911.12454](https://arxiv.org/abs/1911.12454).
- *Pre-equilibrium evolution of conserved charges with ICCING initial conditions*,
  [arXiv:2301.04572](https://arxiv.org/abs/2301.04572): the Green's-function evolution
  (`greens_evolution` 1 and 2).
- *BSQ conserved charges in relativistic viscous hydrodynamics solved with smoothed particle
  hydrodynamics*, [arXiv:2405.09648](https://arxiv.org/abs/2405.09648): ICCING with TRENTo and
  CCAKE, the settings of the simulation chain and of `examples/`.

## Requirements

- A C++17 compiler. Tested with GCC 13.3 (conda-forge) and Clang 19.
- CMake 3.16 or newer.
- GSL 2.0 or newer.
- OpenMP (optional, see `ICCING_OPENMP`).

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
| `ICCING_ARCH` | empty | Passed to `-march` (for example `native`). The build turns off fused multiply-adds (`-ffp-contract=off`), so results do not depend on it; on an AMD EPYC 7763 `native` was no faster. |
| `ICCING_OPENMP` | `ON` | Build with OpenMP. Nothing in ICCING runs in parallel, so `OFF` (for a compiler without OpenMP, such as Apple Clang) gives the same results. |
| `ICCING_LTO` | `OFF` | Link-time optimisation; about 3% faster on a production event, same results. |
| `GSL_ROOT_DIR` | unset | Prefix of a GSL install that CMake does not find on its own. |
| `ICCING_BUILD_TESTS` | `OFF` | Build the tests (see [Tests](#tests)). |
| `ICCING_WERROR` | `OFF` | Treat compiler warnings as errors. CI turns it on. |
| `ICCING_SANITIZE` | empty | Sanitizers to build with, for example `address,undefined`. |

Inside a conda environment, activate it before running `cmake` so that the environment's
compiler and GSL are used.

## Run

```bash
build/iccing <config file>
```

The config file has one `name value` pair per line. A `#` at the start of a word starts a
comment, and `""` is an empty value. An unknown name, a missing or extra value, a value of the
wrong type, or a value outside the parameter's allowed values or range stops the run, naming
the file and line.
A name set twice keeps the later value, with a warning. `template_config.dat` lists the names
the simulation chain uses.

Some parameters have a newer name and an older one. Both are read; the table under
[Parameters](#parameters) gives the older name in parentheses.

`event_label`, `background_points`, `up_chop`, `down_chop`, `strange_chop` and `charm_chop` have
no effect. ICCING still reads them, so older configs run, and warns that they are ignored.

- Paths are used as written. Relative paths resolve against the working directory.
- `trento_input_dir` and `output_dir` are directories, with or without a trailing `/`.
  ICCING creates `output_dir` if it does not exist.
- For each event N, ICCING reads `ic<N>.dat` and `TB<N>.dat` (plus `TA<N>.dat` when
  `t_a 1`) from `trento_input_dir`. It writes `densities<N>.dat`, the eccentricity files and
  `run_parameters<N>.dat` to `output_dir`.
- `run_parameters<N>.dat` starts with the ICCING version and git commit (as `--version` prints
  them; `-dirty` means the build had uncommitted changes), then lists every parameter that has
  an effect, with the value the run used, under the newer names. It is itself a config:
  passing it back repeats the run (change its `output_dir` to keep the first run's files).

## Example

```bash
build/iccing examples/iccing.conf
```

This runs one Pb+Pb event from TRENTo (impact parameter 10 fm, nucleon width 0.3 fm, 0.1 fm
grid) with the simulation chain's settings, in a few seconds, and writes to `examples/output/`.
Paths in the config are relative to the top of the repository. `examples/trento/trento.conf`
records how the event was made.

## Input files

All numbers are whitespace separated.

- **`ic<N>.dat`, `TB<N>.dat`, `TA<N>.dat`** in `trento_input_dir`: TRENTo's reduced thickness
  T_R and the nuclear thicknesses T_B and T_A (fm⁻²) of event N, on ICCING's grid
  (`grid_max`, `grid_step` must match TRENTo's `grid-max` and `grid-step`). The first line is
  TRENTo's header and is skipped. With `input_type 1` (sparse, TRENTo's `sparse-output`), each
  further line is `y x value`, positions in fm; with `input_type 0` each line is one row of
  the grid. ICCING takes the entropy density as s = `a_trento` × T_R (fm⁻³) and the saturation
  scale of a gluon as Q_s = `kappa` × √T_B, averaged over the gluon.
- **`eos_file`** (`Input/derv21.dat`): the first line is the number of rows, then each row is
  energy density (GeV/fm³), a column ICCING does not use, entropy density (fm⁻³) and another
  unused column. The entropy density must increase from row to row; a cubic spline through
  it converts s to energy density.
- **`quark_input_file`** (`Input/GBW_Chemistry.dat`; `Input/MV_Chemistry_*.dat` for the MV
  model): each row is Q_s followed by the probabilities, divided by α_s, that a gluon splits
  into a u, d, s or c pair. They are interpolated in Q_s with cubic splines.
- **`background_attractor_file`**, **`greens_functions_file`**: tables for `greens_evolution`
  1 and 2, in `Greens_Function/`.

## Output files

For event N in `output_dir` (`<N>_<k>` instead of `<N>` with `repeat_event`):

- **`densities<N>.dat`**: the result. The first line is `N grid_step grid_step E -grid_max
  -grid_max`, with E the sum of the energy densities. Then one line per cell with energy:
  `x y e ρ_B ρ_S ρ_Q`, x and y in fm, e in GeV/fm³, the charge densities in fm⁻³ (with
  `charge_type UDS`, the u, d and s densities). Energy is conserved and every charge sums to
  zero over the grid, up to rounding.
- **`ic_converted<N>.dat`**: `x y e`, the energy density converted from TRENTo, before any
  pair is placed.
- **`tb<N>.dat`** (and **`ta<N>.dat`** with `t_a 1`): `x y T`, the thickness read in.
- With `output_type 0` the grids are written in full instead, one grid row per line:
  `energy_density_<N>.dat`, `baryon_density_<N>.dat`, `strange_density_<N>.dat`,
  `charge_density_<N>.dat` (no `densities` and `ic_converted` files).
- **`run_parameters<N>.dat`**: the version and every parameter of the run (see [Run](#run)).

One line per event is appended to these files, so a run over several events adds up its
events, and a second run into the same directory adds its lines to the first run's:

- **`quark_counts.dat`**: `N S gluons u d s c`, with the number of gluons that made no pair
  and the number of pairs of each flavour. S is `a_trento` times the mean of T_R over the
  points of `ic<N>.dat`; the eccentricity files repeat it.
- **`initial_eccentricities.dat`**, **`energy_eccentricities.dat`**: `N S`, then for
  n = 2, 3, 4, 5 the eccentricity ε_n, its angle ψ_n and ⟨r^n⟩ of the energy density, before
  and after the pairs are placed.
- **`baryon_`, `strange_`, `charge_eccentricities_pos.dat`** and **`_neg.dat`**: the same for
  the positive and the negative part of each charge density.
- **`baryon_`, `strange_`, `charge_estimator_integrals.dat`**: `N S`, the charge's dipole
  (x, y) and the total energy, then the integrals behind the charge's ε_2 and ε_3 and the
  energy's ε_2, each as ε, ψ and normalisation.

## Random seed

ICCING draws all its random numbers from one `std::mt19937_64` engine. The engine is seeded
from `seed` (`seed_` in older configs):

- `seed 0` (the default) seeds from the current time. The value used is written to
  `run_parameters<N>.dat`, and passing it back as `seed` repeats the run.
- Any other value gives a reproducible run. Different values give independent samples.

Builds before December 2026 ignored every non-zero seed and used a fixed default seed. As a
result, all runs with a non-zero seed drew the same random numbers. To reproduce an output from
those builds, build the commit that produced it. No seed value reproduces it with the current
engine.

## Tests

```bash
cmake -S . -B build-dev -DICCING_BUILD_TESTS=ON
cmake --build build-dev -j
ctest --test-dir build-dev --output-on-failure
```

An installed GoogleTest is used if CMake finds one; otherwise version 1.15.2 is downloaded
when configuring. `ctest -L <label>` runs one group:

| Label | What it checks |
|---|---|
| `unit` | Reading tables and configs (including every error a config can stop the run with), the splines, the deposit profiles and their normalisation, and the clipping of a deposit at the grid edges. |
| `cli` | `--help`, `--version`, `--print-defaults`, and that a missing config, an unknown parameter or a missing table stops the run with exit status 1. |
| `example` | `examples/iccing.conf`, run twice: the two runs are identical, energy and every charge are conserved, and the outputs match `tests/reference/example`. |

The reference comparison allows a relative difference of 1e-5, since outputs are written with
six digits. Large files are compared through a summary (row count, then per column the sum, sum
of absolute values, minimum and maximum). After a change that is meant to change the outputs,
check the new outputs and then update the reference:

```bash
build-dev/tests/iccing_check snapshot build-dev/tests/example/run1 tests/reference/example
```

With CMake 3.21 or newer, `CMakePresets.json` gives the usual builds:

| Preset | Build directory | Build |
|---|---|---|
| `release` | `build/` | Release, the build the simulation chain uses |
| `dev` | `build-dev/` | Release with tests and warnings as errors |
| `debug` | `build-debug/` | Debug (`-g -O0`) with tests |
| `asan` | `build-asan/` | AddressSanitizer and UndefinedBehaviorSanitizer with tests |

```bash
cmake --preset dev && cmake --build --preset dev && ctest --preset dev
```

## Parameters

`build/iccing --print-defaults` writes every parameter at its default, with what it does, as a
config file. The same list:

### Input and output files

| Name | Default | Description |
|---|---|---|
| `trento_input_dir` | `""` | directory holding TRENTo's `ic<N>.dat`, `TA<N>.dat` and `TB<N>.dat` |
| `quark_input_file` | `""` | quark chemistry table (`GBW_Chemistry.dat`) |
| `eos_file` | `""` | equation of state table (`derv21.dat`) |
| `background_attractor_file` | `""` | background attractor table (`BackgroundAttractorRTA.txt`); greens_evolution 1 and 2 |
| `greens_functions_file` | `""` | Green's function table (`GreensFunctionsRTA_New.txt`); greens_evolution 1 and 2 |
| `output_dir` | `""` | directory the outputs are written to; created if missing |
| `input_type` | `1` | TRENTo files: 0 full grid, 1 sparse; one of `0`, `1` |
| `output_type` | `1` | output grids: 0 full grid, 1 sparse; one of `0`, `1` |

### Run

| Name | Default | Description |
|---|---|---|
| `seed` (`seed_`) | `0` | random seed; 0 seeds from the clock, and `run_parameters<N>.dat` records the seed used |
| `test` (`test_`) | `""` | diagnostic run instead of a normal one; "" for a normal run; one of `""`, `GluonEnergyDist`, `CorrelationFunction`, `SingleQuark`, `QuarkRatio`, `ConvertEvent`, `hotspots`, `SChop`, `AllGlue` |
| `sub_test` | `""` | variant of a diagnostic run; one of `""`, `SmoothProfile`, `SingleChemistry` |
| `density_profile_type` | `Gaussian` | spatial profile of a quark's deposit; Greens needs greens_evolution 1 or 2; one of `Uniform`, `Gaussian`, `Kernel`, `Greens` |
| `greens_evolution` | `0` | 0 none, 1 evolve the background to tau_hydro, 2 also spread the quarks with Green's functions; one of `0`, `1`, `2` |

### Events

| Name | Default | Description |
|---|---|---|
| `first_event` | `0` | number of the first TRENTo event read |
| `last_event` | `0` | number of the last TRENTo event read |
| `repeat_event` | `0` | samples every event this many extra times (outputs `<N>_<k>` instead of `<N>`) |
| `t_a` | `0` | 1: read `TA<N>.dat` and write it out; one of `0`, `1` |
| `t_b` | `1` | `TB<N>.dat` is always read, since the saturation scale Q_s is computed from T_B; one of `1` |

### Gluons and quark pairs

| Name | Default | Description |
|---|---|---|
| `kappa` (`kappa_`) | `1` | saturation scale Q_s = kappa*sqrt(T_B) |
| `gluon_radius` (`rad_`) | `0.5` | gluon radius (fm) |
| `quark_radius` (`qrad_`) | `0.5` | quark radius (fm) of the Uniform, Gaussian and Kernel profiles |
| `lambda` (`lambda_`) | `1` | gluon energies E are sampled from 1/E^lambda |
| `perturbative_regime` | `1` | a pair is placed only where each deposit is below perturbative_regime times the local energy; 0: no pairs (no charge), 1: no check |
| `max_charge_to_energy` | `0` | largest \|charge density\|/energy density (1/GeV) a pair may leave in a cell; 0: no limit (1 keeps CCAKE from failing in dilute cells) |

### Quark pair splitting

| Name | Default | Description |
|---|---|---|
| `dipole_model` | `GBW` | dipole model of the pair correlation; one of `GBW`, `MV` |
| `alpha_s` | `0.3` | strong coupling |
| `alpha_min` | `0.01` | the quark's momentum fraction is sampled in [alpha_min, 1 - alpha_min] |
| `r_max` | `1` | the pair's separation is sampled in [0, r_max] |
| `lambda_bym` | `0` | Lambda of the MV model |
| `up_chem` | `0` | fixed probability of a u pair; if all four *_chem are 0 they come from quark_input_file |
| `down_chem` | `0` | fixed probability of a d pair (see up_chem) |
| `strange_chem` | `0` | fixed probability of an s pair (see up_chem) |
| `charm_chem` | `0` | fixed probability of a c pair (see up_chem) |

### Entropy to energy

| Name | Default | Description |
|---|---|---|
| `a_trento` | `119` | entropy density = a_trento * TRENTo density |
| `s_chop` | `1e-19` | cells with entropy density at or below s_chop get no energy |

### Green's function evolution

| Name | Default | Description |
|---|---|---|
| `greens_functions_points` | `0` | rows in each w-tilde block of greens_functions_file |
| `greens_functions_chunks` (`greens_functions_chuncks`) | `0` | number of w-tilde blocks in greens_functions_file |
| `c_infinity` | `0` | C_infinity of the attractor |
| `eta_over_s` | `0` | shear viscosity over entropy density of the evolution |
| `omega_tilde` | `-1` | w-tilde used for every cell; negative: computed for each cell |
| `tau_hydro` | `0` | time (fm/c) the evolution runs to |

### Grid and thresholds

| Name | Default | Description |
|---|---|---|
| `grid_max` | `12` | the grid spans [-grid_max, grid_max] in x and y (fm) |
| `grid_step` | `0.06` | grid spacing (fm) |
| `tau_0` | `0.6` | initial time (fm/c) |
| `e_thresh` | `0.25` | smallest gluon energy (GeV) that makes a quark pair |
| `freezeout_thresh` | `0` | if not 0, e_thresh = freezeout_thresh*pi*gluon_radius^2*tau_0 |
| `charge_type` | `BSQ` | charges tracked: BSQ (baryon, strangeness, electric) or UDS (quark flavours); one of `BSQ`, `UDS` |
| `eccentricity_type` | `COM` | eccentricity reference: COM centre of mass, COC centre of each sign of charge; one of `COM`, `COC` |

## Repository layout

| Path | Contents |
|---|---|
| `*.cpp`, `*.h` | The program: `main.cpp` and the `iccing_core` library. |
| `Input/` | The equation of state and quark chemistry tables. |
| `Greens_Function/` | The Green's-function tables for `greens_evolution` 1 and 2, and the research code that made them (not part of the build). |
| `examples/` | One TRENTo event and the config that runs it. |
| `tests/` | The tests and the reference outputs of the example. |
| `template_config.dat` | The parameter names the simulation chain writes. |
| `Analysis/` | An older eccentricity analysis of TRENTo events; it does not build with current compilers. |
| `DOCUMENTATION/` | The version history of the early (Mathematica) versions. |

`Input/` and `Greens_Function/` each hold a `BackgroundAttractorRTA.txt`, and the two differ
(881 and 10145 rows); the simulation chain uses the one in `Greens_Function/`.
