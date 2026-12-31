#!/usr/bin/env python3
"""External test of the structure-family classifier, rival models and conformal sets.

Protocol: docs/protocoles/11_test_externe.md, written after labelling and before any
prediction. Data: data/external/heo_externe.csv, published compositions whose cation system
is absent from the database.

    python tools/external_test.py            # rewrite QC/external_test.txt and its JSON
    python tools/external_test.py --check    # exit 1 if the report is not up to date

Requires numpy and scikit-learn (requirements-train.txt).
"""
import csv
import json
import os
import re
import sys

import numpy as np
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(ROOT, "src"), os.path.join(ROOT, "tools")]
import features  # noqa: E402
import formula  # noqa: E402
import predict  # noqa: E402
import train_model as tm  # noqa: E402

EXTERNAL = os.path.join(ROOT, "data", "external", "heo_externe.csv")
REPORT = os.path.join(ROOT, "QC", "external_test.txt")
SUMMARY = os.path.join(ROOT, "data", "external", "external_test.json")
C, N_BOOT, LEVEL, CLAIMED = tm.CLASSES, 2000, 0.90, 0.924


def logistic():
    return make_pipeline(StandardScaler(), LogisticRegression(max_iter=4000, class_weight="balanced"))


def extra():
    return ExtraTreesClassifier(n_estimators=1000, class_weight="balanced",
                                random_state=tm.SEED, n_jobs=-1)


def raw_scores(clf, X):
    """Scores to be tempered by softmax: logits, or logarithms of the forest's frequencies."""
    order = [list(clf.classes_).index(c) for c in C]
    if hasattr(clf, "decision_function"):
        return clf.decision_function(X)[:, order]
    p = clf.predict_proba(X)[:, order]
    return np.log((p * 1000 + 0.5) / (1000 + 0.5 * len(C)))


def oof_raw(make, X, y, groups):
    out = np.zeros((len(y), len(C)))
    for tr, te in GroupKFold(n_splits=20).split(X, y, groups):
        out[te] = raw_scores(make().fit(X[tr], y[tr]), X[te])
    return out


def losses(p, y_idx):
    return -np.log(np.clip(p[np.arange(len(y_idx)), y_idx], 1e-12, 1))


def boot(values, groups, seed=0):
    """95 % interval of a mean, by bootstrap over groups."""
    rng, G = np.random.default_rng(seed), sorted(set(groups))
    where = [np.flatnonzero(groups == g) for g in G]
    s = np.array([values[w].sum() for w in where], float)
    n = np.array([len(w) for w in where], float)
    draws = rng.integers(0, len(G), (N_BOOT, len(G)))
    m = s[draws].sum(1) / n[draws].sum(1)
    return np.percentile(m, 2.5), np.percentile(m, 97.5)


def build():
    rows = tm.load_rows()
    E = features.load_elements()
    onehot = tm.onehot_elements(rows)
    names, Xall = tm.featurize_rows(rows, E, onehot)
    lab = np.array([r["proto"] in C for r in rows])
    X, y = Xall[lab], np.array([r["proto"] for r in rows])[lab]
    y_idx = np.array([C.index(c) for c in y])
    systems = np.array([r["sysk"] for r in rows])[lab]
    dois = np.array([r["doi"] or ("sans-doi:" + r["title"]) for r in rows])[lab]
    comp = np.array(tm.system_publication_components(systems, dois))
    cats = [set(s.split("-")) for s in systems]

    ext = list(csv.DictReader(open(EXTERNAL, encoding="utf-8")))
    assert not {r["system"] for r in ext} & {r["sysk"] for r in rows}, "a system is in the database"
    fr = [formula.cation_fractions(r["formula_text"], E) for r in ext]
    assert ["-".join(sorted(f)) for f in fr] == [r["system"] for r in ext]
    Xe = np.array([features.featurize(f, E, onehot)[1] for f in fr], float)
    ye = np.array([r["family"] for r in ext])
    ye_idx = np.array([C.index(c) for c in ye])
    papers = np.array([r["consensus_url"] for r in ext])

    # published model: exported trees, through the same code as the command line
    P = predict.Predictor()
    pub = [P.predict(f, pattern=False) for f in fr]
    pA = np.array([[r["probabilities"][c] for c in C] for r in pub])
    dom = np.array([r["in_domain"] for r in pub])

    cv, te = {}, {}
    for name, make in (("A", tm.hgb), ("B", logistic), ("C", extra)):
        raw = oof_raw(make, X, y, comp)
        T = tm.fit_temperature(raw, y_idx)
        cv[name] = tm.softmax(raw / T)
        te[name] = pA if name == "A" else tm.softmax(raw_scores(make().fit(X, y), Xe) / T)
    cv["D"] = (cv["A"] + cv["B"] + cv["C"]) / 3
    te["D"] = (te["A"] + te["B"] + te["C"]) / 3
    label = {"A": "modele publie (arbres boostes)", "B": "regression logistique",
             "C": "extra-trees", "D": "moyenne A + B + C"}
    L = ["Test externe : compositions publiees dont le systeme cationique est absent de la base",
         "protocole et criteres : docs/protocoles/11_test_externe.md ; donnees : data/external/heo_externe.csv", "",
         f"{len(ext)} compositions de {len(set(papers))} articles : "
         + ", ".join(f"{c} {int((ye == c).sum())}" for c in tm.CLASSES_ORDER),
         f"dans le domaine d'applicabilite : {int(dom.sum())}", "",
         "                                    validation croisee (20 plis, systeme + publication)      jeu externe",
         "   modele                           exactitude  log-perte                                   exactitude [IC 95 %]     log-perte"]
    out = {"n": len(ext), "papers": len(set(papers)), "models": {}}
    for k in "ABCD":
        hc, he = cv[k].argmax(1) == y_idx, te[k].argmax(1) == ye_idx
        lo, hi = boot(he.astype(float), papers)
        L.append(f"   {k} {label[k]:<31s}   {hc.mean():.3f}       {losses(cv[k], y_idx).mean():.3f}"
                 f"                                       {he.mean():.3f} [{lo:.3f}-{hi:.3f}]      {losses(te[k], ye_idx).mean():.3f}")
        out["models"][k] = {"cv_accuracy": float(hc.mean()), "cv_nll": float(losses(cv[k], y_idx).mean()),
                            "accuracy": float(he.mean()), "ci": [float(lo), float(hi)],
                            "nll": float(losses(te[k], ye_idx).mean())}
    near = []
    for s in (set(r["system"].split("-")) for r in ext):
        sim = np.array([len(s & c) / len(s | c) for c in cats])
        v, n = np.unique(y[sim == sim.max()], return_counts=True)
        near.append(v[n.argmax()])
    near = np.array(near)
    oh = [names.index("has_" + e) for e in onehot]
    pres = tm.hgb().fit(X[:, oh], y).predict(Xe[:, oh])
    L += [f"     systeme publie le plus proche                                                                 {np.mean(near == ye):.3f}",
          f"     arbres, presence des cations seule                                                            {np.mean(pres == ye):.3f}", ""]
    hA = te["A"].argmax(1) == ye_idx
    L.append("Par famille (exactitude de A, B, C, D sur le jeu externe)")
    for c in tm.CLASSES_ORDER:
        m = ye == c
        L.append(f"   {c:<11s} n = {int(m.sum()):2d}   " + "   ".join(f"{np.mean(te[k].argmax(1)[m] == ye_idx[m]):.2f}" for k in "ABCD"))
    L += ["", "Confusions du modele publie (vrai -> predit)"]
    conf = {}
    for t, p in zip(ye, te["A"].argmax(1)):
        if t != C[p]:
            conf[f"{t} -> {C[p]}"] = conf.get(f"{t} -> {C[p]}", 0) + 1
    L += [f"   {k} : {v}" for k, v in sorted(conf.items(), key=lambda kv: (-kv[1], kv[0]))]
    L += [f"   exactitude dans le domaine {hA[dom].mean():.3f} (n = {int(dom.sum())})"
          + (f", hors du domaine {hA[~dom].mean():.3f} (n = {int((~dom).sum())})" if (~dom).any() else "")]

    # criteria
    cand = min("BCD", key=lambda k: losses(cv[k], y_idx).mean())
    d_cv = losses(cv["A"], y_idx) - losses(cv[cand], y_idx)
    d_ex = losses(te["A"], ye_idx) - losses(te[cand], ye_idx)
    cvlo, cvhi = boot(d_cv, comp)
    exlo, exhi = boot(d_ex, papers)
    diff = hA.astype(float) - (near == ye)
    nlo, nhi = boot(diff, papers)
    lo, hi = out["models"]["A"]["ci"]
    # conformal: threshold on the out-of-fold score 1 - p(true) of the database
    L += ["", f"Ensembles garantis a {LEVEL:.0%} (prediction conforme, seuil lu sur les plis de la base)",
          "   modele   couverture externe   taille moyenne   ensembles d'une seule famille (exactitude)"]
    out["conformal"] = {}
    for k in ("A", cand):
        s = np.sort(1 - cv[k][np.arange(len(y)), y_idx])
        q = float(s[min(len(s), int(np.ceil((len(s) + 1) * LEVEL))) - 1])
        sets = te[k] >= 1 - q
        sets[np.arange(len(ye)), te[k].argmax(1)] = True
        covd = sets[np.arange(len(ye)), ye_idx]
        one = sets.sum(1) == 1
        out["conformal"][k] = {"threshold": 1 - q, "coverage": float(covd.mean()), "size": float(sets.sum(1).mean())}
        L.append(f"   {k}        {covd.mean():.3f}                {sets.sum(1).mean():.2f}             {int(one.sum())} / {len(ye)} ({covd[one].mean():.3f})")
    crit = [(f"1 le chiffre annonce ({100 * CLAIMED:.1f} %) est dans l'intervalle externe", lo <= CLAIMED <= hi),
            (f"2 A bat le systeme le plus proche : {diff.mean():+.3f} [{nlo:+.3f} ; {nhi:+.3f}]", nlo > 0),
            (f"3a candidat {cand}, log-perte en validation croisee : gain {d_cv.mean():+.3f} [{cvlo:+.3f} ; {cvhi:+.3f}]", cvlo > 0),
            (f"3b candidat {cand}, log-perte externe : gain {d_ex.mean():+.3f} [{exlo:+.3f} ; {exhi:+.3f}]", d_ex.mean() > 0),
            (f"4 ensembles garantis de A, couverture externe >= {LEVEL:.0%}", out["conformal"]["A"]["coverage"] >= LEVEL)]
    out["candidate"] = cand
    out["criteria"] = {c[0]: bool(c[1]) for c in crit}
    L += ["", "Criteres"] + [f"   {t:<98s} -> {'atteint' if ok else 'NON ATTEINT'}" for t, ok in crit]
    L += ["", "Erreurs du modele publie"]
    for i in np.flatnonzero(~hA):
        L.append(f"   {ext[i]['id']}  {ext[i]['formula_text'][:58]:<58s} {ye[i]:<11s} predit {C[te['A'][i].argmax()]:<11s}"
                 f" p = {te['A'][i].max():.2f}{'' if dom[i] else '  hors domaine'}")
    L += ["", "genere par tools/external_test.py"]
    return "\n".join(L) + "\n", json.dumps(out, indent=1, ensure_ascii=False) + "\n"


def same(a, b, tol=0.005):
    """Same report, numbers within tol: the logistic solver moves the third decimal of a loss
    with the number of threads."""
    number = r"[-+]?\d+\.\d+"
    x, y = (list(map(float, re.findall(number, t))) for t in (a, b))
    return (re.sub(r"\s+", " ", re.sub(number, "#", a)) == re.sub(r"\s+", " ", re.sub(number, "#", b))
            and all(abs(u - v) <= tol + 1e-9 for u, v in zip(x, y)))


def main(check=False):
    report, summary = build()
    if check:
        ok = os.path.exists(REPORT) and same(open(REPORT, encoding="utf-8").read(), report)
        print("QC/external_test.txt is up to date" if ok else "not up to date: run tools/external_test.py")
        return 0 if ok else 1
    for p, t in ((REPORT, report), (SUMMARY, summary)):
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(t)
    print(report, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main(check="--check" in sys.argv[1:]))
