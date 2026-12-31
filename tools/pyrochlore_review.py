#!/usr/bin/env python3
"""Effect of the source re-reading of the pyrochlore labels on the family classifier.

Protocol: docs/protocoles/13_relecture_pyrochlores.md, written before any paper was opened.
Verdicts: QC/relecture_pyrochlores.csv, one line per composition with its source.
The published database and model are frozen (protocol 7) and are not modified here.

    python tools/pyrochlore_review.py            # rewrite QC/relecture_pyrochlores.txt
    python tools/pyrochlore_review.py --check    # exit 1 if not up to date
    python tools/pyrochlore_review.py --control  # random relabelling control (4 min, prints only)

Requires numpy and scikit-learn (requirements-train.txt).
"""
import csv
import json
import os
import sys
from collections import Counter

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(ROOT, "src"), os.path.join(ROOT, "tools")]
import external_test as et  # noqa: E402
import features  # noqa: E402
import formula  # noqa: E402
import radius_rule as rr  # noqa: E402
import train_model as tm  # noqa: E402
from radius_rule_test import BLIND2, BLIND3  # noqa: E402

REVIEW = os.path.join(ROOT, "QC", "relecture_pyrochlores.csv")
REPORT = os.path.join(ROOT, "QC", "relecture_pyrochlores.txt")
NEW = {"pyrochlore": "pyrochlore", "fluorite": "fluorite", "multiphase": "unk", "autre": "unk"}


def review():
    with open(REVIEW, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def relabel(rows, verdicts, drop_unverifiable):
    """Labels of the database after the re-reading, rows in the same order."""
    v = {(r["doi"], r["formula_text"]): r["verdict_relecture"] for r in verdicts}
    out = []
    for r in rows:
        w = v.get((r["doi"], r["formula_text"]))
        if w == "inverifiable" and drop_unverifiable:
            out.append("unk")
        else:
            out.append(NEW.get(w, r["proto"]))
    return np.array(out)


def data():
    E = features.load_elements()
    rows, verdicts = tm.load_rows(), review()
    onehot = tm.onehot_elements(rows)
    X = tm.featurize_rows(rows, E, onehot)[1]
    old = np.array([r["proto"] for r in rows])
    labels = {"M0": old, "M1": relabel(rows, verdicts, False), "M2": relabel(rows, verdicts, True)}

    ext = [r for p in (et.EXTERNAL, BLIND2, BLIND3) for r in csv.DictReader(open(p, encoding="utf-8"))]
    assert not {r["system"] for r in ext} & {r["sysk"] for r in rows}
    fr = [formula.cation_fractions(r["formula_text"], E) for r in ext]
    Xe = np.array([features.featurize(f, E, onehot)[1] for f in fr], float)
    ye, papers = np.array([r["family"] for r in ext]), np.array([r["consensus_url"] for r in ext])
    return E, rows, verdicts, X, labels, ext, fr, Xe, ye, papers


def fit_predict(X, y, Xe):
    use = np.isin(y, tm.CLASSES)
    return tm.hgb().fit(X[use], y[use]).predict(Xe)


def control(draws=60):
    """Same number of pyrochlore labels moved to fluorite, but drawn at random among those the
    papers confirm or do not settle: is the gain due to the right labels, or to the balance?"""
    _E, _rows, _v, X, labels, _ext, _fr, Xe, ye, _p = data()
    pair, old, new = np.isin(ye, rr.PAIR), labels["M0"], labels["M1"]
    pool = np.flatnonzero((old == "pyrochlore") & (new == "pyrochlore"))
    n = int(((old == "pyrochlore") & (new == "fluorite")).sum())
    rng, acc = np.random.default_rng(0), []
    for _ in range(draws):
        y = old.copy()
        y[rng.choice(pool, n, replace=False)] = "fluorite"
        acc.append((fit_predict(X, y, Xe) == ye)[pair].mean())
    print(f"{draws} tirages de {n} etiquettes : exactitude fluorines et pyrochlores moyenne "
          f"{np.mean(acc):.3f}, minimum {min(acc):.3f}, maximum {max(acc):.3f}")


def build():
    E, rows, verdicts, X, labels, ext, fr, Xe, ye, papers = data()
    old, pair = labels["M0"], np.isin(ye, rr.PAIR)
    pred = {k: fit_predict(X, y, Xe) for k, y in labels.items()}
    ruled = {k: np.array([rr.arbitrate(a, f, E)[0] for a, f in zip(pred[k], fr)]) for k in ("M0", "M1")}

    py = [r for r in verdicts if r["etiquette_base"] == "pyrochlore"]
    fl = [r for r in verdicts if r["etiquette_base"] == "fluorite"]
    was = [r for r in py if r["verdict_protocole_1"] == "inverifiable"]

    def count(rs):
        c = Counter(r["verdict_relecture"] for r in rs)
        return ", ".join(f"{k} {v}" for k, v in sorted(c.items(), key=lambda t: (-t[1], t[0])))
    L = ["Relecture a la source des etiquettes « pyrochlore »",
         "protocole et criteres : docs/protocoles/13_relecture_pyrochlores.md ; verdicts : QC/relecture_pyrochlores.csv",
         "relecteur : Claude (modele de langue), a faire valider par un chimiste", "",
         f"pyrochlores de la base avant audit : {len(py)} lignes -> {count(py)}",
         f"  dont invérifiables au protocole 1 : {len(was)} -> {count(was)}",
         f"fluorines de formule A2B2O7 ou RE3BO7, relues par symetrie : {len(fl)} -> {count(fl)}",
         "niveaux de preuve : " + ", ".join(f"{k} {v}" for k, v in sorted(Counter(r['niveau'] for r in py + fl).items())), "",
         "Lignes presentes dans la base publiee dont l'etiquette change"]
    for r, a, b in zip(rows, old, labels["M1"]):
        if a != b:
            L.append(f"   {r['formula_text'][:62]:<62s} {a} -> {'hors apprentissage' if b == 'unk' else b}")

    sure = [r for r in py + fl if r["verdict_relecture"] in rr.PAIR]
    seen, uniq = set(), []
    for r in sure:
        f = formula.cation_fractions(r["formula_text"], E)
        key = json.dumps({e: round(v, 4) for e, v in sorted(f.items())})
        if key not in seen:
            seen.add(key)
            uniq.append((r, f))
    rule = [(r, f, rr.arbitrate("pyrochlore", f, E)[0]) for r, f in uniq]
    good = sum(a == r["verdict_relecture"] for r, _f, a in rule)
    L += ["", "Regle des rayons (protocole 12) contre les verdicts relus, compositions distinctes",
          f"   accord : {good} / {len(rule)}"]
    for r, f, a in rule:
        if a != r["verdict_relecture"]:
            t, q = rr.ratio(f, E), rr.site_charge(f, E)
            L.append(f"   ecart : {r['formula_text'][:58]:<58s} article {r['verdict_relecture']}, regle {a}"
                     f" (rA/rB {t:.3f}, charge {q:.2f})")

    L += ["", f"Effet sur le modele : {len(ext)} compositions externes, systemes absents de la base",
          "                                        fluorines et pyrochlores   autres familles   ensemble"]
    names = {"M0": "M0 etiquettes actuelles", "M1": "M1 etiquettes relues",
             "M2": "M2 relues, invérifiables retires"}

    def show(name, p):
        ok = p == ye
        return (f"   {name:<38s} {ok[pair].mean():.3f} (n = {pair.sum()})          "
                f"{ok[~pair].mean():.3f} (n = {(~pair).sum()})    {ok.mean():.3f}")
    L += [show(names[k], pred[k]) for k in names]
    L += [show("M0 puis regle des rayons", ruled["M0"]), show("M1 puis regle des rayons", ruled["M1"]), ""]

    first = np.array([r["id"].startswith("X") for r in ext])
    lo, hi = et.boot((pred["M1"] == ye)[first].astype(float), papers[first])
    L += ["Detail",
          f"   98 compositions du protocole 11, toutes familles : M0 {(pred['M0'] == ye)[first].mean():.3f}, "
          f"M1 {(pred['M1'] == ye)[first].mean():.3f} [{lo:.3f}-{hi:.3f}]"]
    for c in rr.PAIR:
        m = ye == c
        went = Counter(str(p) for p in pred["M1"][m] if p != c)
        L.append(f"   {c:<11s} n = {m.sum()} : M0 {(pred['M0'] == ye)[m].mean():.3f}, M1 {(pred['M1'] == ye)[m].mean():.3f}"
                 f" ; erreurs de M1 : {', '.join(f'{k} {v}' for k, v in went.most_common())}")

    def gain(a, b, m):
        d = (b[m] == ye[m]).astype(float) - (a[m] == ye[m])
        lo, hi = et.boot(d, papers[m])
        return d.mean(), lo, hi
    g1 = gain(pred["M0"], pred["M1"], pair)
    g2 = gain(pred["M0"], pred["M2"], pair)
    loss = (pred["M0"] == ye)[~pair].mean() - (pred["M1"] == ye)[~pair].mean()
    L.append(f"   M2 contre M0, fluorines et pyrochlores : {g2[0]:+.3f} [{g2[1]:+.3f} ; {g2[2]:+.3f}]")
    crit = [(f"1 M1 contre M0, fluorines et pyrochlores : {g1[0]:+.3f} [{g1[1]:+.3f} ; {g1[2]:+.3f}]", g1[1] > 0),
            (f"2 autres familles : perte de {100 * loss:.1f} point(s), au plus 1", loss <= 0.01)]
    L += ["", "Criteres"] + [f"   {t:<78s} -> {'atteint' if ok else 'NON ATTEINT'}" for t, ok in crit]
    return "\n".join(L + ["", "genere par tools/pyrochlore_review.py"]) + "\n"


def main(check=False):
    report = build()
    if check:
        ok = os.path.exists(REPORT) and et.same(open(REPORT, encoding="utf-8").read(), report)
        print("QC/relecture_pyrochlores.txt is up to date" if ok else "not up to date: run tools/pyrochlore_review.py")
        return 0 if ok else 1
    with open(REPORT, "w", encoding="utf-8") as fh:
        fh.write(report)
    print(report, end="")
    return 0


if __name__ == "__main__":
    if "--control" in sys.argv[1:]:
        sys.exit(control())
    sys.exit(main(check="--check" in sys.argv[1:]))
