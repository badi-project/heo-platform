"""External sets, radius rule, broad peaks and free wavelength (protocols 10 to 12)."""
import csv
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import formula  # noqa: E402
import predict  # noqa: E402
import radius_rule  # noqa: E402
import validate_kit2021 as kit  # noqa: E402
import xrdfit  # noqa: E402

P = predict.Predictor()
SETS = ["heo_externe.csv", "fluorine_pyrochlore_2.csv", "fluorine_pyrochlore_3.csv"]


def rows(name):
    return list(csv.DictReader(open(os.path.join(ROOT, "data", "external", name), encoding="utf-8")))


def test_external_systems_are_new_and_unique():
    known = {r["sysk"] for r in csv.DictReader(open(os.path.join(ROOT, "data", "heo_database.csv"), encoding="utf-8"))}
    systems = [r["system"] for name in SETS for r in rows(name)]
    assert len(systems) == len(set(systems)) == 161 and not set(systems) & known
    for name in SETS:
        for r in rows(name):
            assert "-".join(sorted(formula.cation_fractions(r["formula_text"], P.elements))) == r["system"]


@pytest.mark.parametrize("text,family", [
    ("(La0.2Nd0.2Sm0.2Eu0.2Gd0.2)2Zr2O7", "pyrochlore"),
    ("(Dy0.2Ho0.2Er0.2Tm0.2Lu0.2)2Hf2O7", "fluorite"),       # radius ratio below 1.46
    ("(Zr0.2Ti0.2Y0.2Nd0.2La0.2)O2", "fluorite"),            # above, but not an A2B2O7
])
def test_radius_rule(text, family):
    frac = formula.cation_fractions(text, P.elements)
    assert radius_rule.arbitrate("fluorite", frac, P.elements)[0] == family
    assert radius_rule.arbitrate("spinel", frac, P.elements) == ("spinel", None)


def test_second_opinion_does_not_change_the_prediction():
    r = P.predict("(La0.2Nd0.2Sm0.2Gd0.2Yb0.2)2Ce2O7")
    assert r["family"] == "pyrochlore" and r["radius_rule"]["family"] == "fluorite"
    assert any(w.startswith("règle des rayons") for w in r["warnings"])


def test_measured_high_entropy_oxide_at_a_synchrotron_wavelength():
    frac, _sg, a = kit.samples()[106]
    best = xrdfit.compare_measured(P, *kit.patterns()[106], frac, 1.2068)[1][0]
    assert best["proto"] == "fluorite" and best["status"] == "main"
    assert abs(best["a"] / a - 1) < 0.005


@pytest.mark.parametrize("bad", ["Xx", 0, 12, "nan"])
def test_impossible_wavelength_is_refused(bad):
    with pytest.raises(ValueError):
        xrdfit.radiation_lines(bad)


def test_every_pyrochlore_label_was_reread_with_a_source():
    path = os.path.join(ROOT, "QC", "%s.csv")
    review = list(csv.DictReader(open(path % "relecture_pyrochlores", encoding="utf-8")))
    audit = [r for r in csv.DictReader(open(path % "audit_etiquettes", encoding="utf-8")) if r["proto"] == "pyrochlore"]
    mine = [r for r in review if r["etiquette_base"] == "pyrochlore"]
    assert [(r["doi"], r["formula_text"]) for r in mine] == [(r["doi"], r["formula_text"]) for r in audit]
    for r in review:
        assert r["source"].startswith("https://") and r["constat"] and r["lecture"]
        assert r["niveau"] in "ABC" and (r["niveau"] != "C" or r["verdict_relecture"] == "inverifiable")
