"""Measured patterns (protocol 9) and refusal of non-oxides."""
import math
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import predict  # noqa: E402
import validate_xrd_real as real  # noqa: E402
import xrdfit  # noqa: E402

P = predict.Predictor()


def index(name, frac):
    tt, counts = xrdfit.read_pattern(os.path.join(real.DATA, name))
    return xrdfit.compare_measured(P, tt, counts, frac)[1]


def test_sample_displacement_is_recognised_on_a_measured_mixture():
    best = index("NiO_0p6007-Bi2O3_0p4008--8min.xrdml", {"Ni": 1.0})[0]
    assert best["proto"] == "rocksalt" and best["shift_mode"] == "displacement"
    assert abs(best["a"] / 4.178 - 1) < 5e-4 and best["zero"] > 0.3


def test_phase_hidden_by_a_heavy_one_is_said_present_in_a_mixture():
    best = index("NiO_0p6007-Bi2O3_0p4008--2min.xrdml", {"Ni": 1.0})[0]
    assert best["score"] < 0.5 and best["status"] == "mixture"


def test_rocksalt_lines_inside_a_spinel_are_not_a_second_phase():
    fits = index(os.path.join("vierge", "Fe3O4-3ZnO_1000C_60min.xrdml"), {"Fe": 2 / 3, "Zn": 1 / 3})
    assert [f["proto"] for f in fits if f["a"] and f["status"] != "none"] == ["spinel"]


@pytest.mark.parametrize("seed", [1, 2, 307])
def test_quoted_uncertainty_covers_a_displaced_sample(seed):
    """Noise can make a constant shift fit as well (seed 307): the uncertainty says so."""
    frac = {e: 0.2 for e in ("Co", "Cr", "Fe", "Mn", "Ni")}
    tt, counts = xrdfit.synthetic_pattern(P, "spinel", frac, 8.35, seed=seed)
    moved = [t + 0.3 * math.cos(math.radians(t / 2)) for t in tt]
    n = len(tt)
    grid = [moved[0] + (moved[-1] - moved[0]) * i / (n - 1) for i in range(n)]
    best = xrdfit.compare_measured(P, grid, xrdfit_interp(moved, counts, grid), frac)[1][0]
    assert abs(best["a"] - 8.35) <= best["a_uncertainty"] < 0.0025 * 8.35
    assert seed == 307 or best["shift_mode"] == "displacement"


def xrdfit_interp(x, y, grid):
    out, j = [], 0
    for g in grid:
        while j < len(x) - 2 and x[j + 1] < g:
            j += 1
        out.append(y[j] + (y[j + 1] - y[j]) * (g - x[j]) / (x[j + 1] - x[j]))
    return out


@pytest.mark.parametrize("text", ["(FeCoNiCrMn)3S4", "K(CuMgCoZnNi)F3", "(YYbSmNdEu)B6"])
def test_non_oxides_are_refused(text):
    with pytest.raises(predict.PredictionError, match="pas un oxyde"):
        P.predict(text)


@pytest.mark.parametrize("text", ["(FeCoNiCrMn)3O4", "Co-Cr-Fe-Mn-Ni", "(CoCrFeMnNi)3O4/C",
                                  "CeCoNiAlGa-OOH", "(FeCoNiCrMn)3O4:P"])
def test_oxides_are_still_read(text):
    assert P.predict(text)["family"]
