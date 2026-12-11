#!/usr/bin/env python3
"""Run the physics checks of ICCING (tests/physics/README.md).

    run_check.py --iccing build/iccing --work /tmp/iccing-physics --all
    run_check.py --iccing build/iccing --work /tmp/iccing-physics null conservation
    run_check.py --iccing build/iccing --work /tmp/iccing-physics --all --capped   (coverage)

Every check runs ICCING on the example event (examples/trento) with a few parameters of
examples/iccing.conf changed, and compares the outputs with something that does not come
from ICCING. The numbers go to <work>/<check>/result.json, a Markdown report to --report
(default: standard output).

A check fails only if ICCING fails, an output is missing or malformed, an exact identity is
broken (the null runs), or a quantity is outside a tolerance of tests/physics/tolerances.yaml.
That file is empty: every other comparison is measured and shown, not judged.

--capped does every run with fewer samples and judges nothing; the coverage build uses it.
"""

import argparse
import json
import math
import os
import pathlib
import shutil
import subprocess
import sys
import time

import numpy as np
import yaml

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent.parent
GEV_FM = 1 / 0.19732687  # src/correlation.h


class CheckFailed(Exception):
    pass


# ---------------------------------------------------------------------------- running
def example_config():
    """examples/iccing.conf as a dict (key -> value text)."""
    cfg = {}
    for line in (REPO / "examples" / "iccing.conf").read_text().splitlines():
        key, _, value = line.split("#")[0].strip().partition(" ")
        if key:
            cfg[key] = value.strip()
    return cfg


def run_iccing(iccing, run_dir, changes):
    """Run ICCING from the repository root with the example config plus `changes`."""
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    cfg = example_config()
    cfg.update({k: str(v) for k, v in changes.items()})
    cfg["output_dir"] = str(run_dir / "out")
    conf = run_dir / "iccing.conf"
    conf.write_text("".join(f"{k} {v}\n" for k, v in cfg.items()))
    t0 = time.time()
    with open(run_dir / "iccing.log", "w") as log:
        # one thread: OpenMP only sizes work arrays here, the results do not depend on it
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        rc = subprocess.run(
            [str(iccing), str(conf)], cwd=REPO, stdout=log, stderr=subprocess.STDOUT, env=env
        ).returncode
    if rc != 0:
        raise CheckFailed(f"iccing exited with {rc} (see {run_dir / 'iccing.log'})")
    return run_dir / "out", time.time() - t0


def read_grid(path, skip):
    """Rows of a sparse grid file as an array; raises CheckFailed if missing or not finite."""
    if not path.exists():
        raise CheckFailed(f"{path.name} was not written")
    data = np.loadtxt(path, skiprows=skip, ndmin=2)
    if data.size == 0 or not np.all(np.isfinite(data)):
        raise CheckFailed(f"{path.name} is empty or holds a non-finite number")
    return data


def densities(out, tag="0"):
    """x y e rhoB rhoS rhoQ of densities<tag>.dat and x y e of ic_converted<tag>.dat."""
    return read_grid(out / f"densities{tag}.dat", 1), read_grid(out / f"ic_converted{tag}.dat", 0)


def conservation(out, tag="0"):
    """Relative energy change and, per charge, net / sum of |x| over the grid."""
    d, ic = densities(out, tag)
    e_in, e_out = ic[:, 2].sum(), d[:, 2].sum()
    result = {
        "energy_in": float(e_in),
        "energy_out": float(e_out),
        "energy_relative_change": float(abs(e_out - e_in) / e_in),
    }
    for name, col in (("baryon", 3), ("strangeness", 4), ("electric", 5)):
        total = np.abs(d[:, col]).sum()
        result[f"{name}_net_over_abs"] = float(abs(d[:, col].sum()) / total) if total > 0 else 0.0
        result[f"{name}_abs"] = float(total)
    return result


# ---------------------------------------------------------------------------- checks
def check_null(iccing, work, spec, capped):
    """No gluon may split: the output energy is the input, cell by cell, and no charge appears."""
    rows, lines = (
        {},
        ["| run | cells | largest energy difference | sum of abs charge |", "|---|---|---|---|"],
    )
    for name, changes in spec["runs"].items():
        out, _ = run_iccing(iccing, work / name, changes)
        d, ic = densities(out)
        if d.shape[0] != ic.shape[0] or not np.array_equal(d[:, :2], ic[:, :2]):
            raise CheckFailed(f"{name}: the output grid is not the input grid")
        diff = float(np.abs(d[:, 2] - ic[:, 2]).max())
        charge = float(np.abs(d[:, 3:6]).sum())
        rows[name] = {
            "cells": int(d.shape[0]),
            "largest_energy_difference": diff,
            "sum_abs_charge": charge,
        }
        lines.append(f"| `{name}` | {d.shape[0]} | {diff:g} | {charge:g} |")
        if diff != 0.0 or charge != 0.0:
            raise CheckFailed(f"{name}: energy changed by {diff:g} or charge {charge:g} appeared")
    return rows, "\n".join(lines) + "\n"


def check_conservation(iccing, work, spec, capped):
    """Energy and net charge over the grid for every profile and evolution mode (measured)."""
    rows = {}
    lines = [
        "| run | energy change | net B / sum abs | net S / sum abs | net Q / sum abs |",
        "|---|---|---|---|---|",
    ]
    for name, changes in spec["runs"].items():
        out, _ = run_iccing(iccing, work / name, changes)
        c = conservation(out)
        rows[name] = c
        lines.append(
            f"| `{name}` | {c['energy_relative_change']:.2e} | {c['baryon_net_over_abs']:.2e} | "
            f"{c['strangeness_net_over_abs']:.2e} | {c['electric_net_over_abs']:.2e} |"
        )
    return rows, "\n".join(lines) + "\n"


def check_multiplicities(iccing, work, spec, capped):
    """With fixed splitting probabilities the gluon, u, d, s counts are multinomial."""
    repeats = 3 if capped else spec["repeat_event"]
    changes = dict(spec["config"], repeat_event=repeats)
    out, _ = run_iccing(iccing, work / "run", changes)
    counts = read_grid(out / "quark_counts.dat", 0)[:, 2:6].sum(axis=0)  # gluons u d s
    n = counts.sum()
    p = [float(spec["config"][k]) for k in ("up_chem", "down_chem", "strange_chem")]
    expected = n * np.array([1 - sum(p)] + p)
    pulls = (counts - expected) / np.sqrt(expected * (1 - expected / n))
    chi2 = float(((counts - expected) ** 2 / expected).sum())
    from scipy.stats import chi2 as chi2_dist

    result = {
        "samples": int(n),
        "counts": counts.tolist(),
        "expected": expected.tolist(),
        "pulls": pulls.tolist(),
        "chi2": chi2,
        "ndf": 3,
        "p": float(chi2_dist.sf(chi2, 3)),
        "largest_abs_pull": float(np.abs(pulls).max()),
    }
    lines = [
        "| | gluons | u | d | s |",
        "|---|---|---|---|---|",
        "| counted | " + " | ".join(f"{c:.0f}" for c in counts) + " |",
        "| expected | " + " | ".join(f"{e:.1f}" for e in expected) + " |",
        "| pull | " + " | ".join(f"{x:.2f}" for x in pulls) + " |",
        "",
        f"{n:.0f} gluons; chi2 = {chi2:.2f} for 3 degrees of freedom, p = {result['p']:.3g}.",
    ]
    return result, "\n".join(lines) + "\n"


def gbw(r, alpha, m, qs):
    """The GBW pair correlation of src/correlation.cpp, without its constant alpha_s."""
    from scipy.special import kv

    a2 = alpha**2 + (1 - alpha) ** 2
    x = GEV_FM * m * r
    return (
        r * (1 - np.exp(-0.25 * a2 * (GEV_FM * r * qs) ** 2)) * (a2 * kv(1, x) ** 2 + kv(0, x) ** 2)
    )


def check_correlation(iccing, work, spec, capped):
    """The (r, alpha) samples of `test CorrelationFunction` against the GBW distribution."""
    out, _ = run_iccing(iccing, work / "run", {"test": "CorrelationFunction"})
    samples = read_grid(out / "correlation_function_test.dat", 0)
    r, alpha = samples[:, 0], samples[:, 1]
    cfg = {"r_max": 1.0, "alpha_min": 0.01, "mass": 0.095, "qs": 2.0}  # the diagnostic's own values
    nr, na = spec["bins_r"], spec["bins_alpha"]
    r_edges = np.linspace(0, cfg["r_max"], nr + 1)
    a_edges = np.linspace(cfg["alpha_min"], 1 - cfg["alpha_min"], na + 1)
    observed, _, _ = np.histogram2d(r, alpha, bins=[r_edges, a_edges])
    # the density integrated over each bin with a 16 x 16 midpoint rule
    sub = 16
    expected = np.zeros((nr, na))
    for i in range(nr):
        rr = r_edges[i] + (np.arange(sub) + 0.5) * (r_edges[i + 1] - r_edges[i]) / sub
        for j in range(na):
            aa = a_edges[j] + (np.arange(sub) + 0.5) * (a_edges[j + 1] - a_edges[j]) / sub
            expected[i, j] = gbw(rr[:, None], aa[None, :], cfg["mass"], cfg["qs"]).mean()
    expected *= len(r) / expected.sum()
    ok = expected >= 10
    chi2 = float(((observed[ok] - expected[ok]) ** 2 / expected[ok]).sum())
    ndf = int(ok.sum()) - 1
    from scipy.stats import chi2 as chi2_dist

    pulls = (observed[ok] - expected[ok]) / np.sqrt(expected[ok])
    result = {
        "samples": int(len(r)),
        "chi2": chi2,
        "ndf": ndf,
        "p": float(chi2_dist.sf(chi2, ndf)),
        "largest_abs_pull": float(np.abs(pulls).max()),
        "mean_r": float(r.mean()),
        "mean_alpha": float(alpha.mean()),
    }
    text = (
        f"{len(r)} accepted (r, alpha) pairs at m = {cfg['mass']} GeV, Q_s = {cfg['qs']} GeV, in "
        f"{nr} x {na} bins: chi2 = {chi2:.1f} for {ndf} degrees of freedom (p = {result['p']:.3g}); "
        f"largest bin pull {result['largest_abs_pull']:.2f}.\n"
    )
    return result, text


def eccentricity(x, y, w, n):
    """epsilon_n and <r^n> about the centre of mass, with weight r^n (src/ecc.cpp)."""
    x0, y0 = (w * x).sum() / w.sum(), (w * y).sum() / w.sum()
    dx, dy = x - x0, y - y0
    rn = (dx * dx + dy * dy) ** (n / 2)
    phi = np.arctan2(dy, dx)
    c, s = (w * rn * np.cos(n * phi)).sum(), (w * rn * np.sin(n * phi)).sum()
    return math.hypot(c, s) / (w * rn).sum(), (w * rn).sum() / w.sum()


def check_eccentricities(iccing, work, spec, capped):
    """The eccentricities ICCING writes, recomputed here from its own output grids."""
    out, _ = run_iccing(iccing, work / "run", {})
    d, ic = densities(out)
    rows, lines = (
        {},
        [
            "| file | n | epsilon_n written | recomputed | relative difference |",
            "|---|---|---|---|---|",
        ],
    )
    worst = 0.0
    for name, grid in (("initial_eccentricities.dat", ic), ("energy_eccentricities.dat", d)):
        written = read_grid(out / name, 0)[0]
        for k, n in enumerate((2, 3, 4, 5)):
            eps_file = abs(written[2 + 3 * k])
            eps, _ = eccentricity(grid[:, 0], grid[:, 1], grid[:, 2], n)
            rel = abs(eps - eps_file) / eps_file if eps_file else abs(eps)
            worst = max(worst, rel)
            rows[f"{name}:eps{n}"] = {
                "written": float(eps_file),
                "recomputed": float(eps),
                "relative": float(rel),
            }
            lines.append(f"| `{name}` | {n} | {eps_file:.6g} | {eps:.6g} | {rel:.1e} |")
    rows["largest_relative_difference"] = worst
    lines += [
        "",
        "The grids are written with 6 significant digits, so agreement to about 1e-5 is the most "
        "that can be expected.",
    ]
    return rows, "\n".join(lines) + "\n"


KINDS = {
    "null": check_null,
    "conservation": check_conservation,
    "multiplicities": check_multiplicities,
    "correlation": check_correlation,
    "eccentricities": check_eccentricities,
}


def judge(name, result, tolerances):
    """Apply tests/physics/tolerances.yaml: <check>: {<quantity>: <largest allowed value>}."""
    failures = []
    for quantity, limit in (tolerances or {}).get(name, {}).items():
        value = result.get(quantity)
        if value is None:
            failures.append(f"{quantity}: not measured")
        elif value > limit:
            failures.append(f"{quantity} = {value:.3g} > {limit}")
    return failures


def to_json(obj):
    if isinstance(obj, dict):
        return {k: to_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_json(v) for v in obj]
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return obj


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("checks", nargs="*")
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--iccing", required=True, help="the iccing executable")
    parser.add_argument("--work", required=True, help="directory for the runs")
    parser.add_argument("--capped", action="store_true", help="fewer samples, nothing judged")
    parser.add_argument("--report", help="write the Markdown report here (appended)")
    args = parser.parse_args(argv)

    settings = yaml.safe_load((HERE / "checks.yaml").read_text())
    tolerances = yaml.safe_load((HERE / "tolerances.yaml").read_text()) or {}
    names = list(settings["checks"]) if args.all else args.checks
    unknown = [n for n in names if n not in settings["checks"]]
    if unknown or not names:
        parser.error(f"unknown or no checks: {unknown}; known: {list(settings['checks'])}")
    iccing = pathlib.Path(args.iccing).resolve()
    work = pathlib.Path(args.work).resolve()
    commit = subprocess.run(
        ["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout.strip()
    version = subprocess.run(
        [str(iccing), "--version"], capture_output=True, text=True
    ).stdout.strip()

    report = [f"## ICCING physics checks{' (capped)' if args.capped else ''}", ""]
    failed = []
    for name in names:
        spec = settings["checks"][name]
        t0 = time.time()
        try:
            result, text = KINDS[spec["kind"]](iccing, work / name, spec, args.capped)
            problems = [] if args.capped else judge(name, result, tolerances)
            status = "failed: " + "; ".join(problems) if problems else "measured"
            if spec["kind"] == "null" and not problems:
                status = "passed"
        except CheckFailed as e:
            result, text, status = {}, None, f"failed: {e}"
        if status.startswith("failed"):
            failed.append(name)
        (work / name).mkdir(parents=True, exist_ok=True)
        record = {
            "check": name,
            "status": status,
            "seconds": time.time() - t0,
            "commit": commit,
            "iccing_version": version,
            "capped": args.capped,
            "result": result,
        }
        (work / name / "result.json").write_text(json.dumps(to_json(record), indent=1))
        report += [f"### {name}: {status}", "", spec.get("about", ""), ""]
        if text:
            report += [text]
        print(f"{name}: {status} ({time.time() - t0:.0f} s)", file=sys.stderr)

    text = "\n".join(report) + "\n"
    if args.report:
        with open(args.report, "a") as f:
            f.write(text)
    else:
        print(text)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
