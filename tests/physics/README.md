# Physics checks

Runs of ICCING on the example event (`examples/trento`), each compared with something that
does not come from ICCING. `.github/workflows/physics.yml` runs them nightly, by hand, and on
pull requests that change the code or the tables.

```bash
python3 tests/physics/run_check.py --iccing build/iccing --work /tmp/iccing-physics --all
python3 tests/physics/run_check.py --iccing build/iccing --work /tmp/iccing-physics null_runs
```

Python needs numpy, scipy and PyYAML. The report is Markdown; the numbers of each check are in
`<work>/<check>/result.json`. `checks.yaml` lists the checks and the parameters each run changes.

| Check | What is compared |
|---|---|
| `null_runs` | Runs in which no gluon can split (`e_thresh` above every gluon; `alpha_s 0`): the output energy equals the input in every cell and no charge appears. Exact: a difference fails the check. |
| `conservation` | Total energy and net B, S, Q over the grid for the Gaussian, Kernel and Uniform profiles and for `greens_evolution` 1 and 2. |
| `multiplicities` | With fixed splitting probabilities and no pair rejected, the counts of gluons and of u, d, s pairs against the multinomial expectation (about 76,000 gluons). |
| `correlation` | 100,000 accepted (r, alpha) pairs of `test CorrelationFunction` against the GBW correlation function, computed here with scipy. |
| `eccentricities` | epsilon_2..5 of the input and output energy density, recomputed from the grids ICCING writes. |

**What fails a check:** a run that fails, a missing or malformed output, a broken exact
identity (`null_runs`), and a quantity above its limit in `tolerances.yaml`. That file is
empty: the other comparisons are measured and shown, none is judged until limits are chosen.

The seed of the example is fixed, so one build gives the same numbers each time. Another
compiler or standard library may draw other random numbers; the statistical comparisons then
move within their errors.

`--capped` uses fewer samples and judges nothing; the coverage workflow uses it.
