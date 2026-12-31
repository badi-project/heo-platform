#!/usr/bin/env python3
"""Test of the fluorite / pyrochlore radius rule (src/radius_rule.py).

Protocol: docs/protocoles/12_regle_rayons.md, written before the rule was computed.

    python tools/radius_rule_test.py            # rewrite QC/radius_rule_test.txt
    python tools/radius_rule_test.py --check    # exit 1 if not up to date

Requires numpy and scikit-learn (requirements-train.txt).
"""
import csv
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(ROOT, "src"), os.path.join(ROOT, "tools")]
import external_test as et  # noqa: E402
import features  # noqa: E402
import formula  # noqa: E402
import predict  # noqa: E402
import radius_rule as rr  # noqa: E402
import train_model as tm  # noqa: E402

BLIND2 = os.path.join(ROOT, "data", "external", "fluorine_pyrochlore_2.csv")
BLIND3 = os.path.join(ROOT, "data", "external", "fluorine_pyrochlore_3.csv")
REPORT = os.path.join(ROOT, "QC", "radius_rule_test.txt")


def line(name, before, after, groups):
    lo, hi = et.boot(after.astype(float) - before, groups)
    return (f"   {name:<46s} n = {len(before):3d}   modele {before.mean():.3f}   avec la regle "
            f"{after.mean():.3f}   difference {after.mean() - before.mean():+.3f} [{lo:+.3f} ; {hi:+.3f}]"), lo


def build():
    P = predict.Predictor()
    E = P.elements

    def external(path):
        rows = list(csv.DictReader(open(path, encoding="utf-8")))
        fr = [formula.cation_fractions(r["formula_text"], E) for r in rows]
        # the classifier alone: argument of the exported trees, before any rule
        fam = []
        for f in fr:
            p = P.predict(f, pattern=False)["probabilities"]
            fam.append(max(p, key=p.get))
        return rows, fr, np.array(fam), np.array([rr.arbitrate(a, f, E)[0] for a, f in zip(fam, fr)])
    base = tm.load_rows()
    onehot = tm.onehot_elements(base)
    _names, Xall = tm.featurize_rows(base, E, onehot)
    lab = np.array([r["proto"] in tm.CLASSES for r in base])
    X, y = Xall[lab], np.array([r["proto"] for r in base])[lab]
    kept = [r for r in base if r["proto"] in tm.CLASSES]
    comp = np.array(tm.system_publication_components(
        np.array([r["sysk"] for r in kept]), np.array([r["doi"] or ("sans-doi:" + r["title"]) for r in kept])))
    oof = np.array(tm.CLASSES)[et.oof_raw(tm.hgb, X, y, comp).argmax(1)]
    fixed = np.array([rr.arbitrate(a, json.loads(r["frac"]), E)[0] for a, r in zip(oof, kept)])

    sets = {k: external(p) for k, p in (("X", et.EXTERNAL), ("Z", BLIND2), ("W", BLIND3))}
    systems = [r["system"] for s in sets.values() for r in s[0]]
    assert len(systems) == len(set(systems)) and not set(systems) & {r["sysk"] for r in base}
    fp = np.isin(y, rr.PAIR)
    L = ["Fluorine ou pyrochlore : r(A, VIII) / r(B, VI) >= 1,46 dans un A2B2O7, sans parametre ajuste",
         "protocole et criteres : docs/protocoles/12_regle_rayons.md (amendement A1)", "",
         "Exactitude, bootstrap par groupe de publications"]
    ok, acc, pooled = {}, {}, [[], [], []]
    for k, text in (("W", "W, aveugle"), ("Z", "Z, vu avant A1"), ("X", "X, fluorines et pyrochlores, vu avant A1")):
        rows, _fr, m, ru = sets[k]
        truth, group = np.array([r["family"] for r in rows]), np.array([r["consensus_url"] for r in rows])
        pair = np.isin(truth, rr.PAIR)
        L.append(line(text, m[pair] == truth[pair], ru[pair] == truth[pair], group[pair])[0])
        acc[k] = ((m[pair] == truth[pair]).mean(), (ru[pair] == truth[pair]).mean())
        for store, v in zip(pooled, (m == truth, ru == truth, group)):
            store.append(v[pair])
        if k == "X":
            allx = line("X, toutes familles", m == truth, ru == truth, group)[0]
    text, lo = line("W + Z + X", *(np.concatenate(v) for v in pooled))
    L += [text, allx, line("B base, fluorines et pyrochlores, hors pli", oof[fp] == y[fp], fixed[fp] == y[fp], comp[fp])[0],
          line("B base, toutes familles, hors pli", oof == y, fixed == y, comp)[0], ""]
    drop = (oof == y).mean() - (fixed == y).mean()
    crit = [("1 W : au moins egale au modele seul, et >= 0,80", acc["W"][1] >= acc["W"][0] and acc["W"][1] >= 0.80),
            ("2 B : perte d'au plus un point, toutes familles", drop <= 0.01),
            ("3 W + Z + X : amelioration, intervalle > 0", lo > 0)]
    L += ["Criteres"] + [f"   {t:<52s} -> {'atteint' if v else 'NON ATTEINT'}" for t, v in crit]
    for k in ("W", "Z"):
        rows, fr, m, ru = sets[k]
        L += ["", f"Jeu {k}, composition par composition"]
        for r, f, a, b in zip(rows, fr, m, ru):
            L.append(f"   {r['id']}  {r['formula_text'][:62]:<62s} rA/rB {rr.ratio(f, E):.3f}  charge {rr.site_charge(f, E):.2f}"
                     f"  article {r['family']:<10s} modele {a:<11s} regle {b:<11s}{'' if b == r['family'] else '  ERREUR'}")
    return "\n".join(L + ["", "genere par tools/radius_rule_test.py"]) + "\n"


def main(check=False):
    report = build()
    if check:
        ok = os.path.exists(REPORT) and open(REPORT, encoding="utf-8").read() == report
        print("QC/radius_rule_test.txt is up to date" if ok else "not up to date: run tools/radius_rule_test.py")
        return 0 if ok else 1
    with open(REPORT, "w", encoding="utf-8") as fh:
        fh.write(report)
    print(report, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main(check="--check" in sys.argv[1:]))
