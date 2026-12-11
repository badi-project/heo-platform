"""Retrospective discovery test (protocol docs/protocoles/04_decouverte_retrospective.md).

Every model is trained on papers published up to 2024 only. Test A ranks the cation
systems that first appear in 2025 or later; test B ranks systems known by 2024 for a
domain they had not yet been published in. Pre-registered criterion: macro PR-AUC of the
model above the nearest-positive-system reference on test A, paired 95 % interval > 0.

    python tools/retro_discovery.py           # writes QC/retro_discovery.txt
    python tools/retro_discovery.py --check
"""
import json
import os
import sys

import numpy as np
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
import train_model as tm  # noqa: E402
from domain_model import DOMAINS  # noqa: E402

CUT = 2024
MIN_TRAIN, MIN_TEST = 10, 5
REPORT = os.path.join(ROOT, "QC", "retro_discovery.txt")
KEYS = ("model", "nearest_pos", "presence", "prior")
LAB = {"model": "arbres boostes, 134 descripteurs",
       "nearest_pos": "systeme positif le plus proche (Jaccard)",
       "presence": "logistique, presence des cations",
       "prior": "frequence du domaine"}


def time_rows(rows, cut):
    """Use prior fractions only. Unseen systems get one equimolar query each."""
    known = [r for r in rows if int(r["year"]) <= cut]
    unseen = sorted({r["sysk"] for r in rows} - {r["sysk"] for r in known})
    queries = []
    for system in unseen:
        ions = system.split("-")
        queries.append({"sysk": system, "frac": json.dumps(dict.fromkeys(ions, 1 / len(ions)))})
    return known, queries


def load(extra_features=None):
    rows = tm.load_rows()
    history, queries = time_rows(rows, CUT)
    inputs = history + queries
    names, F = tm.featurize_rows(inputs, tm.features.load_elements(), tm.onehot_elements(history))
    if extra_features is not None:
        en, E = extra_features(inputs)
        names = names + en
        F = np.hstack([F, E])
    systems = sorted({r["sysk"] for r in rows})
    idx = {s: i for i, s in enumerate(systems)}
    n = len(systems)
    X = np.zeros((n, F.shape[1]))
    cnt = np.zeros(n)
    for r, x in zip(inputs, F, strict=True):
        i = idx[r["sysk"]]
        X[i] += x
        cnt[i] += 1
    first = np.full(n, 9999)
    dom_first = {d: np.full(n, 9999) for d in DOMAINS}
    for r in rows:
        i = idx[r["sysk"]]
        y = int(r["year"])
        first[i] = min(first[i], y)
        if r["domain"] in dom_first:
            dom_first[r["domain"]][i] = min(dom_first[r["domain"]][i], y)
    X /= cnt[:, None]
    g_rows = tm.system_publication_components([r["sysk"] for r in rows],
                                              [r["doi"] for r in rows])
    comp = {r["sysk"]: g for r, g in zip(rows, g_rows)}
    groups = np.array([comp[s] for s in systems])
    cats = [frozenset(s.split("-")) for s in systems]
    old = tm.system_publication_components([r["sysk"] for r in history],
                                           [r["doi"] for r in history])
    old_groups = {r["sysk"]: g for r, g in zip(history, old)}
    return systems, names, X, first, dom_first, groups, cats, np.array(
        [old_groups.get(s, "") for s in systems])


def scores_for(d, X, P, cats, train, test, ytr):
    s = {}
    clf = tm.hgb()
    clf.fit(X[train], ytr)
    s["model"] = clf.predict_proba(X[test])[:, 1]
    lr = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000)
    lr.fit(P[train], ytr)
    s["presence"] = lr.predict_proba(P[test])[:, 1]
    pos = train[ytr == 1]
    s["nearest_pos"] = np.array([max(len(cats[i] & cats[j]) / len(cats[i] | cats[j])
                                     for j in pos) for i in test])
    s["prior"] = np.full(len(test), ytr.mean())
    return s


def recall_top(y, sc, frac=0.10):
    k = max(1, int(round(frac * len(y))))
    threshold = np.sort(sc)[-k]
    tied = sc == threshold
    above = sc > threshold
    hits = y[above].sum() + (k - above.sum()) * y[tied].mean()
    return hits / max(1, y.sum())


def evaluate(extra_features=None, label=""):
    systems, names, X, first, dom_first, groups, cats, old_groups = load(extra_features)
    elems = sorted(set().union(*(cats[i] for i in np.flatnonzero(first <= CUT))))
    P = np.array([[1.0 if e in c else 0.0 for e in elems] for c in cats])
    known = np.flatnonzero(first <= CUT)
    newA = np.flatnonzero(first > CUT)
    out = []
    line = out.append
    line(f"Test de decouverte retrospectif (protocole 4){label}")
    line("=" * 62)
    line("A1 : fractions historiques, requetes A equimolaires, B hors groupe.")
    line("PR-AUC = average precision. Rappel attendu si ex aequo au seuil.")
    line(f"entrainement : {len(known)} systemes publies jusqu'en {CUT} ; "
         f"test A : {len(newA)} systemes apparus en {CUT + 1}+ ; descripteurs : "
         f"{len(names)}")
    line("")
    resA, resB = {}, {}
    for d in DOMAINS:
        ytr = (dom_first[d][known] <= CUT).astype(int)
        yA = (dom_first[d][newA] < 9999).astype(int)
        if ytr.sum() < MIN_TRAIN or yA.sum() < MIN_TEST:
            line(f"{d} : {ytr.sum()} positifs en entrainement, {yA.sum()} en test A,"
                 f" hors evaluation")
            continue
        sA = scores_for(d, X, P, cats, known, newA, ytr)
        resA[d] = (yA, sA)
        # test B: known systems not yet positive for d
        candB = known[ytr == 0]
        yB = (dom_first[d][candB] < 9999).astype(int)
        if yB.sum() > 0:
            # No candidate is scored by a model fitted with itself as a negative.
            sB_all = {k: np.full(len(candB), np.nan) for k in KEYS}
            folds = GroupKFold(n_splits=5).split(known, groups=old_groups[known])
            for tr, te in folds:
                mask = np.isin(candB, known[te])
                if mask.any():
                    pred = scores_for(d, X, P, cats, known[tr], candB[mask], ytr[tr])
                    for k in KEYS:
                        sB_all[k][mask] = pred[k]
            if not all(np.isfinite(v).all() for v in sB_all.values()):
                raise ValueError("Missing or invalid held-out B scores")
            resB[d] = (yB, sB_all)
        line(f"{d} : {ytr.sum()} positifs en entrainement ; test A {yA.sum()}/{len(yA)}"
             f" positifs ; test B {yB.sum()}/{len(yB)}")
        for k in KEYS:
            line(f"   {LAB[k]:<42} PR-AUC {average_precision_score(yA, sA[k]):.3f}  "
                 f"ROC-AUC {roc_auc_score(yA, sA[k]):.3f}  "
                 f"rappel top10% {recall_top(yA, sA[k]):.2f}")
    line("")
    # paired bootstrap over test-A components, same draw for every domain and model
    evald = [d for d in resA if d != "other"]
    gA = groups[newA]
    G = np.unique(gA)
    where = {g: np.flatnonzero(gA == g) for g in G}
    rng = np.random.default_rng(tm.SEED)
    macro = {k: [] for k in KEYS}
    kept = 0
    if not evald:
        raise ValueError("No eligible domain")
    attempts = 0
    while kept < tm.N_BOOT:
        attempts += 1
        if attempts > 100 * tm.N_BOOT:
            raise RuntimeError("Too few independent positive groups for bootstrap")
        i = np.concatenate([where[g] for g in rng.choice(G, len(G))])
        if any(resA[d][0][i].sum() == 0 for d in evald):
            continue
        kept += 1
        for k in KEYS:
            macro[k].append(np.mean([average_precision_score(resA[d][0][i], resA[d][1][k][i])
                                     for d in evald]))
    point = {k: float(np.mean([average_precision_score(resA[d][0], resA[d][1][k])
                               for d in evald])) for k in KEYS}
    macro = {k: np.array(v) for k, v in macro.items()}
    q = lambda v: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))  # noqa
    line(f"PR-AUC macro sur {len(evald)} domaines (test A, 'other' exclu) : "
         f"{', '.join(evald)}")
    for k in KEYS:
        lo, hi = q(macro[k])
        line(f"   {LAB[k]:<42} {point[k]:.3f} [{lo:.3f}-{hi:.3f}]")
    for k in ("nearest_pos", "presence", "prior"):
        lo, hi = q(macro["model"] - macro[k])
        line(f"   modele - {LAB[k]:<40} {point['model'] - point[k]:+.3f} "
             f"[{lo:+.3f} ; {hi:+.3f}]")
    lo, _ = q(macro["model"] - macro["nearest_pos"])
    ok = lo > 0
    line(f"   critere initial applique apres correction A1 : {'ATTEINT' if ok else 'non atteint'}")
    line("")
    if resB:
        yb = np.concatenate([resB[d][0] for d in resB])
        line(f"Test B (nouveaux usages de systemes connus, hors critere) : "
             f"{int(yb.sum())} couples sur {len(yb)} candidats, "
             f"PR-AUC moyenne sur les domaines")
        for k in KEYS:
            v = [average_precision_score(*(resB[d][0], resB[d][1][k])) for d in resB]
            line(f"   {LAB[k]:<42} {np.mean(v):.3f}")
        line("")
    line(f"genere par tools/retro_discovery.py")
    return "\n".join(out) + "\n", macro, point, resA


def main():
    from threadpoolctl import threadpool_limits
    threadpool_limits(1)  # tiny data: one thread is faster and results are identical
    text = evaluate()[0]
    if "--check" in sys.argv:
        old = open(REPORT, encoding="utf-8").read() if os.path.exists(REPORT) else ""
        if old != text:
            print("QC/retro_discovery.txt pas a jour")
            sys.exit(1)
        print("QC/retro_discovery.txt a jour")
        return
    with open(REPORT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
