"""Domain-of-application model (protocol docs/protocoles/03_modele_domaines.md, A1).

For each application domain with at least 20 positive cation systems, a boosted-tree
classifier on the 134 descriptors predicts whether a system has been published as useful
in that domain. Evaluation: 20 folds grouped by system+publication components, ROC-AUC
and PR-AUC with bootstrap intervals over components, compared with three references
(domain frequency, nearest published system by Jaccard, logistic regression on cation
presence). Pre-registered criterion: PR-AUC above the nearest-system reference with a
paired 95 % interval excluding zero.

    python tools/domain_model.py            # writes QC/domain_model.txt, data/domain_oof.csv
    python tools/domain_model.py --check    # recomputes and compares
"""
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
import train_model as tm  # noqa: E402

DOMAINS = ["battery", "oxygen_electrocatalysis", "other_electrocatalysis",
           "thermal_catalysis", "photocatalysis", "magnetic", "dielectric",
           "thermal_protection", "fuel_cell", "supercapacitor", "electromagnetic",
           "sensing", "other"]
MIN_POS = 20
N_SPLITS = 20
REPORT = os.path.join(ROOT, "QC", "domain_model.txt")
OOF = os.path.join(ROOT, "data", "domain_oof.csv")


def load_systems():
    rows = tm.load_rows()
    with open(os.path.join(ROOT, "data", "heo_features.csv"), encoding="utf-8") as fh:
        frows = list(csv.DictReader(fh))
    assert len(frows) == len(rows)
    names = [k for k in frows[0] if k not in ("doi", "sysk", "proto", "phase", "tier")]
    assert len(names) == 134, len(names)
    for r, f in zip(rows, frows):
        assert r["doi"] == f["doi"] and r["sysk"] == f["sysk"]
    systems = sorted({r["sysk"] for r in rows})
    idx = {s: i for i, s in enumerate(systems)}
    n = len(systems)
    X = np.zeros((n, len(names)))
    cnt = np.zeros(n)
    Y = {d: np.zeros(n, dtype=int) for d in DOMAINS}
    for r, f in zip(rows, frows):
        i = idx[r["sysk"]]
        X[i] += np.array([float(f[k]) for k in names])
        cnt[i] += 1
        if r["domain"] in Y:
            Y[r["domain"]][i] = 1
    X /= cnt[:, None]
    groups_rows = tm.system_publication_components([r["sysk"] for r in rows],
                                                   [r["doi"] for r in rows])
    comp = {}
    for r, g in zip(rows, groups_rows):
        comp[r["sysk"]] = g
    groups = np.array([comp[s] for s in systems])
    cats = [frozenset(s.split("-")) for s in systems]
    return systems, names, X, Y, groups, cats


def presence_matrix(cats):
    elems = sorted(set().union(*cats))
    return np.array([[1.0 if e in c else 0.0 for e in elems] for c in cats]), elems


def jaccard_matrix(cats):
    n = len(cats)
    J = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            J[i, j] = len(cats[i] & cats[j]) / len(cats[i] | cats[j])
    return J


def oof_scores(X, P, J, y, groups):
    """Out-of-fold scores of the model and of the references."""
    n = len(y)
    s = {k: np.zeros(n) for k in ("model", "nearest_pos", "nearest_label", "presence",
                                  "prior")}
    for tr, te in GroupKFold(n_splits=N_SPLITS).split(X, y, groups):
        clf = tm.hgb()
        clf.fit(X[tr], y[tr])
        s["model"][te] = clf.predict_proba(X[te])[:, 1]
        lr = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000)
        lr.fit(P[tr], y[tr])
        s["presence"][te] = lr.predict_proba(P[te])[:, 1]
        pos = tr[y[tr] == 1]
        for i in te:
            s["nearest_pos"][i] = J[i, pos].max() if len(pos) else 0.0
            sims = J[i, tr]
            best = tr[sims == sims.max()]
            s["nearest_label"][i] = y[best].mean()
        s["prior"][te] = y[tr].mean()
    return s


def boot(y, scores, groups, ref_keys):
    """PR-AUC / ROC-AUC intervals for each score, paired differences model - reference."""
    rng = np.random.default_rng(tm.SEED)
    G = np.unique(groups)
    where = {g: np.flatnonzero(groups == g) for g in G}
    pr = {k: [] for k in scores}
    roc = {k: [] for k in scores}
    diff = {k: [] for k in ref_keys}
    kept = 0
    while kept < tm.N_BOOT:
        i = np.concatenate([where[g] for g in rng.choice(G, len(G))])
        yi = y[i]
        if yi.sum() == 0 or yi.sum() == len(yi):
            continue
        kept += 1
        a = {k: average_precision_score(yi, v[i]) for k, v in scores.items()}
        for k in scores:
            pr[k].append(a[k])
            roc[k].append(roc_auc_score(yi, scores[k][i]))
        for k in ref_keys:
            diff[k].append(a["model"] - a[k])
    q = lambda v: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))  # noqa
    return ({k: q(v) for k, v in pr.items()}, {k: q(v) for k, v in roc.items()},
            {k: q(v) for k, v in diff.items()})


_DATA = {}


def _init():
    from threadpoolctl import threadpool_limits
    threadpool_limits(1)
    systems, names, X, Y, groups, cats = load_systems()
    P, _ = presence_matrix(cats)
    _DATA.update(X=X, Y=Y, groups=groups, P=P, J=jaccard_matrix(cats))


def _evaluate_domain(d):
    """Out-of-fold scores and bootstrap intervals for one domain (worker process)."""
    D = _DATA
    y = D["Y"][d]
    s = oof_scores(D["X"], D["P"], D["J"], y, D["groups"])
    return s, boot(y, s, D["groups"], ["nearest_pos", "nearest_label", "presence"])


def run():
    systems, names, X, Y, groups, cats = load_systems()
    P, elems = presence_matrix(cats)
    todo = [d for d in DOMAINS if Y[d].sum() >= MIN_POS]
    with ProcessPoolExecutor(max_workers=min(4, os.cpu_count() or 1),
                             initializer=_init) as ex:
        results = dict(zip(todo, ex.map(_evaluate_domain, todo)))
    out = []
    line = out.append
    line("Modele de domaine d'application (protocole 3, amendement A1)")
    line("=" * 62)
    line(f"systemes : {len(systems)} ; composantes systeme+publication : "
         f"{len(np.unique(groups))} ; cations : {len(elems)} ; plis : {N_SPLITS}")
    line("unite : systeme cationique ; positif = au moins un article dans le domaine")
    line("")
    oof_cols = {}
    summary = []
    for d in DOMAINS:
        y = Y[d]
        npos = int(y.sum())
        if npos < MIN_POS:
            line(f"{d} : {npos} systemes positifs < {MIN_POS}, non modelise")
            line("")
            summary.append((d, npos, None))
            continue
        s, (pr_ci, roc_ci, dif) = results[d]
        pr = {k: average_precision_score(y, v) for k, v in s.items()}
        roc = {k: roc_auc_score(y, v) for k, v in s.items()}
        ok = dif["nearest_pos"][0] > 0
        line(f"{d} : {npos} systemes positifs sur {len(y)} (frequence {y.mean():.3f})")
        lab = {"model": "arbres boostes, 134 descripteurs",
               "nearest_pos": "systeme positif le plus proche (Jaccard)",
               "nearest_label": "etiquette des plus proches voisins",
               "presence": "logistique, presence des cations",
               "prior": "frequence du domaine"}
        for k in ("model", "nearest_pos", "nearest_label", "presence", "prior"):
            line(f"   {lab[k]:<42} PR-AUC {pr[k]:.3f} [{pr_ci[k][0]:.3f}-{pr_ci[k][1]:.3f}]"
                 f"  ROC-AUC {roc[k]:.3f} [{roc_ci[k][0]:.3f}-{roc_ci[k][1]:.3f}]")
        for k in ("nearest_pos", "nearest_label", "presence"):
            line(f"   PR-AUC modele - {lab[k]:<40} {pr['model'] - pr[k]:+.3f} "
                 f"[{dif[k][0]:+.3f} ; {dif[k][1]:+.3f}]")
        line(f"   critere pre-enregistre (vs systeme positif le plus proche) : "
             f"{'ATTEINT' if ok else 'non atteint'}")
        line("")
        oof_cols[d] = s["model"]
        summary.append((d, npos, (ok, pr["model"], pr["nearest_pos"], pr["presence"],
                                  dif["presence"][0] > 0)))
    line("Resume")
    line("-" * 62)
    line(f"{'domaine':<26}{'pos':>5}{'PR mod':>9}{'PR proche':>11}{'PR cat':>9}"
         f"{'critere':>10}{'>cat':>6}")
    for d, npos, r in summary:
        if r is None:
            line(f"{d:<26}{npos:>5}{'non modelise':>44}")
        else:
            ok, a, b, c, okc = r
            line(f"{d:<26}{npos:>5}{a:>9.3f}{b:>11.3f}{c:>9.3f}"
                 f"{'oui' if ok else 'non':>10}{'oui' if okc else 'non':>6}")
    line("")
    line("'>cat' : PR-AUC du modele au-dessus de la logistique sur la presence des cations,")
    line("intervalle apparie a 95 % excluant zero (rapporte, hors critere).")
    line("Le modele apprend ou la communaute a publie un usage, pas une performance.")
    line("")
    line("genere par tools/domain_model.py")
    text = "\n".join(out) + "\n"
    oof_lines = ["sysk," + ",".join(oof_cols)]
    for i, sname in enumerate(systems):
        oof_lines.append(sname + "," + ",".join(f"{oof_cols[d][i]:.6f}" for d in oof_cols))
    return text, "\n".join(oof_lines) + "\n"


def main():
    text, oof = run()
    if "--check" in sys.argv:
        bad = []
        for path, new in ((REPORT, text), (OOF, oof)):
            old = open(path, encoding="utf-8").read() if os.path.exists(path) else ""
            if old != new:
                bad.append(os.path.relpath(path, ROOT))
        if bad:
            print("pas a jour : " + ", ".join(bad))
            sys.exit(1)
        print("QC/domain_model.txt a jour")
        return
    with open(REPORT, "w", encoding="utf-8") as fh:
        fh.write(text)
    with open(OOF, "w", encoding="utf-8") as fh:
        fh.write(oof)
    print(text)


if __name__ == "__main__":
    main()
