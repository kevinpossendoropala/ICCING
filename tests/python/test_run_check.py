"""The helpers of tests/physics/run_check.py on inputs with known answers."""

import math
import pathlib
import sys

import numpy as np
import pytest
import yaml

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "physics"))
import run_check  # noqa: E402

PHYSICS = pathlib.Path(run_check.__file__).parent


def test_example_config_is_read():
    cfg = run_check.example_config()
    assert cfg["seed"] == "1"
    assert cfg["trento_input_dir"] == "examples/trento"
    assert "#" not in cfg["grid_step"]


def test_checks_file():
    settings = yaml.safe_load((PHYSICS / "checks.yaml").read_text())
    assert settings["checks"], "no checks"
    for name, spec in settings["checks"].items():
        assert spec["kind"] in run_check.KINDS, name
        assert spec.get("about"), name
    assert (yaml.safe_load((PHYSICS / "tolerances.yaml").read_text()) or {}) == {}


def test_eccentricity_of_an_elliptic_gaussian():
    # epsilon_2 with weight r^2 of exp(-x^2/2sx^2 - y^2/2sy^2) is (sx^2 - sy^2)/(sx^2 + sy^2)
    sx, sy = 2.0, 1.0
    x, y = np.meshgrid(np.linspace(-14, 14, 561), np.linspace(-14, 14, 561))
    w = np.exp(-(x**2) / (2 * sx**2) - y**2 / (2 * sy**2))
    eps2, r2 = run_check.eccentricity(x.ravel(), y.ravel(), w.ravel(), 2)
    assert eps2 == pytest.approx((sx**2 - sy**2) / (sx**2 + sy**2), rel=1e-6)
    assert r2 == pytest.approx(sx**2 + sy**2, rel=1e-6)
    eps3, _ = run_check.eccentricity(x.ravel(), y.ravel(), w.ravel(), 3)
    assert eps3 == pytest.approx(0.0, abs=1e-9)


def test_conservation_numbers(tmp_path):
    (tmp_path / "ic_converted0.dat").write_text("0 0 2\n1 0 6\n")
    (tmp_path / "densities0.dat").write_text("header\n0 0 3 1 0 -2\n1 0 5 -1 0 1\n")
    c = run_check.conservation(tmp_path)
    assert c["energy_relative_change"] == 0.0
    assert c["baryon_net_over_abs"] == 0.0
    assert c["strangeness_net_over_abs"] == 0.0
    assert c["electric_net_over_abs"] == pytest.approx(1 / 3)


def test_missing_or_bad_grid_fails(tmp_path):
    with pytest.raises(run_check.CheckFailed):
        run_check.read_grid(tmp_path / "none.dat", 0)
    (tmp_path / "nan.dat").write_text("0 0 nan\n")
    with pytest.raises(run_check.CheckFailed):
        run_check.read_grid(tmp_path / "nan.dat", 0)


def test_gbw_small_dipole_limit():
    # for r -> 0: K1(x) ~ 1/x dominates, so F ~ r * (a2 (r Qs)^2 / 4) * a2 / (m r)^2: linear in r
    a = 0.3
    f1, f2 = run_check.gbw(1e-4, a, 0.095, 2.0), run_check.gbw(2e-4, a, 0.095, 2.0)
    assert f2 / f1 == pytest.approx(2.0, rel=1e-3)
    assert run_check.gbw(0.5, a, 0.095, 2.0) == pytest.approx(run_check.gbw(0.5, 1 - a, 0.095, 2.0))


def test_judge():
    assert run_check.judge("x", {"q": 2.0}, {}) == []
    assert run_check.judge("x", {"q": 2.0}, {"x": {"q": 3.0}}) == []
    assert run_check.judge("x", {"q": 2.0}, {"x": {"q": 1.0}}) != []
    assert run_check.judge("x", {}, {"x": {"q": 1.0}}) != []


def test_to_json():
    assert run_check.to_json({"a": np.float64(1.5), "b": [np.int64(2), math.inf]}) == {
        "a": 1.5,
        "b": [2, None],
    }
