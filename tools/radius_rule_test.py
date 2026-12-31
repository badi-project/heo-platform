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

BLIND = os.path.join(ROOT, "data", "external", "fluorine_pyrochlore_2.csv")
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

    rows, fr, mz, rz = external(BLIND)
    ez = list(csv.DictReader(open(et.EXTERNAL, encoding="utf-8")))
    assert not {r["system"] for r in rows} & ({r["sysk"] for r in base} | {r["system"] for r in ez})
    yz, gz = np.array([r["family"] for r in rows]), np.array([r["consensus_url"] for r in rows])
    xrows, _xf, mx, rx = external(et.EXTERNAL)
    yx, gx = np.array([r["family"] for r in xrows]), np.array([r["consensus_url"] for r in xrows])
    pair = np.isin(yx, rr.PAIR)
    fp = np.isin(y, rr.PAIR)
    L = ["Fluorine ou pyrochlore : regle des rayons r(A, VIII) / r(B, VI) >= 1,46, sans parametre ajuste",
         "protocole et criteres : docs/protocoles/12_regle_rayons.md", "",
         "Exactitude, bootstrap par groupe de publications"]
    t1, zlo = line("Z aveugle (fluorines et pyrochlores)", mz == yz, rz == yz, gz)
    L += [t1, line("X fluorines et pyrochlores (non aveugle)", mx[pair] == yx[pair], rx[pair] == yx[pair], gx[pair])[0],
          line("X toutes familles (non aveugle)", mx == yx, rx == yx, gx)[0],
          line("B base, fluorines et pyrochlores, hors pli", oof[fp] == y[fp], fixed[fp] == y[fp], comp[fp])[0],
          line("B base, toutes familles, hors pli", oof == y, fixed == y, comp)[0], ""]
    drop = (oof == y).mean() - (fixed == y).mean()
    crit = [("1 Z : la regle ameliore, intervalle excluant zero", zlo > 0),
            ("2 Z : exactitude avec la regle >= 0,85", (rz == yz).mean() >= 0.85),
            ("3 B : perte d'au plus un point hors pli", drop <= 0.01)]
    L += ["Criteres"] + [f"   {t:<52s} -> {'atteint' if ok else 'NON ATTEINT'}" for t, ok in crit]
    L += ["", "Jeu aveugle Z, composition par composition"]
    for r, f, a, b in zip(rows, fr, mz, rz):
        t = rr.ratio(f, E)
        L.append(f"   {r['id']}  {r['formula_text'][:62]:<62s} rA/rB {t:.3f}  article {r['family']:<10s} "
                 f"modele {a:<11s} regle {b:<11s}{'' if b == r['family'] else '  ERREUR'}")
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
