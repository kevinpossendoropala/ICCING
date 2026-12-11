# Tests

```bash
cmake -S . -B build -DICCING_BUILD_TESTS=ON
cmake --build build -j
ctest --test-dir build -LE quarantine     # must all pass
ctest --test-dir build -L quarantine      # known issues: expected to fail
```

Needs CMake 3.22 or newer. GoogleTest is taken from the system if CMake finds it, otherwise
downloaded. The Python tests need pytest, numpy, scipy and PyYAML and are skipped without them.

| Label | Tests | What they check |
|---|---|---|
| `unit` | 32 GoogleTest tests | tables and splines, the masks, the integration bounds, reading and checking configs |
| `cli` | 7 | options of the command line, and errors that must stop the run |
| `example` | 5 | `examples/iccing.conf`: runs without warnings, repeats byte for byte with the same seed, conserves energy and charge, matches `tests/reference/example` within 1e-5 |
| `modes` | 11 | the example event with other settings: Green's-function evolution 1 and 2, Gaussian and Uniform profiles, UDS charges, full-grid output, repeated sampling, the charge limit, the MV dipole, COC eccentricities, fixed chemistry. Each must run to the end |
| `python` | pytest on `tests/python` | the helpers of the physics checks |
| `quarantine` | 3 (5 with sanitizers) | known issues, see below |

`example.reference` compares with stored outputs. It passes with GCC and Clang today; if a
compiler ever gives a different event, regenerate the reference only after checking that
`example.conservation` and the physics checks still hold.

## Known issues

A test of the GoogleTest suite `KnownIssue`, or a CTest test named `known_issue.*`, states the
behaviour expected where the code does something else. These problems are reported, not
fixed; CI runs them without blocking. When one is fixed, rename it so it joins the others.

- `KnownIssue.MaskDiscIsSymmetricUnderSwappingXAndY`: the disc of the Uniform, Gaussian and
  Greens masks is longer along y (89 cells instead of 81 at 0.5 fm on a 0.1 fm grid).
- `known_issue.uniform_profile_conserves_energy`: a Uniform quark profile is a disc of ones,
  not a normalised profile; the total energy changes (3.7% in the example).
- `known_issue.greens_evolution_2_net_charge_is_zero`: with `greens_evolution 2` the quark and
  the antiquark of a pair are spread at different w-tilde, so the net charge cancels only to
  3e-6 of the total, against 3e-8 without.
- In a build with the address sanitizer, `modes.greens_evolution_1` and `_2`: the Green's
  function tables are never freed.

## Physics checks

`tests/physics/README.md`.
