"""Element-addition suggestions and frozen candidate lists per validated domain
(protocol docs/protocoles/06_suggestions_candidats.md).

    python tools/domain_candidates.py          # writes data/candidats_domaines.csv and
                                               # QC/candidats_domaines.txt
    python tools/domain_candidates.py --check
"""
import csv
import hashlib
import io
import os
import sys

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
import domain_model as dm  # noqa: E402
import features  # noqa: E402
import predict  # noqa: E402
import train_model as tm  # noqa: E402

DOMAINS = ["battery", "thermal_protection", "dielectric", "photocatalysis", "fuel_cell"]
FROZEN_ON = "2026-12-09"
TOP_FRAC, P_MIN, N_KEEP, PER_PARENT, MAX_CAT = 0.10, 0.8, 20, 3, 8
OUT_CSV = os.path.join(ROOT, "data", "candidats_domaines.csv")
REPORT = os.path.join(ROOT, "QC", "candidats_domaines.txt")
LABEL_FR = {"battery": "batteries", "thermal_protection": "barrieres thermiques",
            "dielectric": "dielectriques", "photocatalysis": "photocatalyse",
            "fuel_cell": "piles SOFC/PCFC"}


class Scorer:
    def __init__(self):
        self.P = predict.Predictor(ROOT)
        ad = self.P.ad
        self.ad_idx = np.array(ad["idx"])
        self.ad_mean, self.ad_scale = np.array(ad["mean"]), np.array(ad["scale"])
        self.ad_rows = np.array(ad["rows"])
        self._feat, self._fam = {}, {}

    def feats(self, sysk):
        if sysk not in self._feat:
            cats = sysk.split("-")
            names, x = features.featurize({c: 1.0 / len(cats) for c in cats},
                                          self.P.elements, self.P.onehot)
            assert names == self.P.featnames
            self._feat[sysk] = np.array(x)
        return self._feat[sysk]

    def family(self, sysk):
        """(family, probability, in applicability domain) of the equimolar system."""
        if sysk not in self._fam:
            x = self.feats(sysk)
            pr = predict.softmax(predict.raw_predict(self.P.model, list(x)),
                                 self.P.model["temperature"])
            cl = self.P.model["classes"]
            i = int(np.argmax(pr))
            z = (x[self.ad_idx] - self.ad_mean) / self.ad_scale
            d = np.sort(np.sqrt(((self.ad_rows - z) ** 2).sum(axis=1)))[:self.P.ad["k"]]
            self._fam[sysk] = (cl[i], float(pr[i]), bool(d.mean() <= self.P.ad["threshold"]))
        return self._fam[sysk]


def top_mask(v, frac=TOP_FRAC):
    k = max(1, int(np.ceil(frac * len(v))))
    thr = np.sort(v)[::-1][k - 1]
    return v >= thr


def run():
    systems, names, X, Y, groups, cats = dm.load_systems()
    S = Scorer()
    assert names == S.P.featnames
    published = set(systems)
    elems = sorted(set().union(*cats))
    pres = lambda keys: np.array([[1.0 if e in set(k.split("-")) else 0.0  # noqa: E731
                                   for e in elems] for k in keys])
    Ptrain = pres(systems)
    with open(os.path.join(ROOT, "data", "heo_candidats.csv"), encoding="utf-8") as fh:
        pool = [r for r in csv.DictReader(fh)]
    pool = [r for r in pool if r["cations"] not in published]
    pool_keys = [r["cations"] for r in pool]
    Xpool = np.array([S.feats(k) for k in pool_keys])
    Ppool = pres(pool_keys)

    rows_out = []
    rep = []
    line = rep.append
    line("Candidats par domaine et suggestions d'ajout (protocole 6)")
    line("=" * 62)
    line(f"liste figee le {FROZEN_ON} ; domaines valides : {', '.join(DOMAINS)}")
    line(f"filtres : domaine d'applicabilite, famille p >= {P_MIN}, consensus top "
         f"{int(TOP_FRAC * 100)} % arbres ET logistique")
    line("le score dit 'ressemble aux systemes publies dans ce domaine', pas une performance")
    line("")
    for d in DOMAINS:
        y = Y[d]
        clf = tm.hgb().fit(X, y)
        lr = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000).fit(Ptrain, y)
        # 1. new systems
        h = clf.predict_proba(Xpool)[:, 1]
        g = lr.predict_proba(Ppool)[:, 1]
        cons = top_mask(h) & top_mask(g)
        keep = [i for i in np.flatnonzero(cons)
                if pool[i]["in_domain"] == "1" and float(pool[i]["p"]) >= P_MIN]
        keep.sort(key=lambda i: (-h[i], pool_keys[i]))
        line(f"{LABEL_FR[d]} ({d}) : {int(y.sum())} systemes publies positifs")
        line(f"  nouveaux systemes : {len(pool)} explores, {int(cons.sum())} en consensus,"
             f" {len(keep)} apres filtre de famille ; {min(N_KEEP, len(keep))} retenus")
        for rank, i in enumerate(keep[:N_KEEP], 1):
            r = pool[i]
            rows_out.append([FROZEN_ON, d, "nouveau_systeme", rank, r["cations"], "",
                             "", r["proto"], f"{float(r['p']):.3f}", f"{h[i]:.3f}",
                             f"{g[i]:.3f}", "", r["voisin_publie"]])
            if rank <= 5:
                line(f"    {rank:>2}. {r['cations']:<28} {r['proto']:<11} score {h[i]:.3f}"
                     f"  (logistique {g[i]:.3f}, voisin publie {r['voisin_publie']})")
        # 2. additions and substitutions on published positive systems
        parents = [systems[i] for i in np.flatnonzero(y)]
        child_best = {}
        for par in parents:
            pc = par.split("-")
            moves = []
            if len(pc) < MAX_CAT:
                moves += [("ajout", "", e) for e in elems if e not in pc]
            moves += [("substitution", a, e) for a in pc for e in elems if e not in pc]
            for kind, a, e in moves:
                ch = sorted([c for c in pc if c != a] + [e])
                key = "-".join(ch)
                if key in published:
                    continue
                child_best.setdefault(key, []).append((par, kind, a, e))
        ckeys = sorted(child_best)
        Xc = np.array([S.feats(k) for k in ckeys])
        hc = clf.predict_proba(Xc)[:, 1]
        gc = lr.predict_proba(pres(ckeys))[:, 1]
        # amendment A1: parent and child scored by the fold model that never saw the parent
        sidx = {s: i for i, s in enumerate(systems)}
        fold_of = {}
        fold_models = []
        for f, (tr, te) in enumerate(GroupKFold(n_splits=dm.N_SPLITS).split(X, y, groups)):
            fold_models.append(tm.hgb().fit(X[tr], y[tr]))
            for i in te:
                fold_of[systems[i]] = f
        par_score = {p: fold_models[fold_of[p]].predict_proba(S.feats(p)[None])[0, 1]
                     for p in parents}
        child_fold = {}

        def fold_score(key, par):
            k = (key, fold_of[par])
            if k not in child_fold:
                child_fold[k] = fold_models[fold_of[par]].predict_proba(
                    S.feats(key)[None])[0, 1]
            return child_fold[k]
        consc = top_mask(hc) & top_mask(gc)
        cand = []
        for i in np.flatnonzero(consc):
            fam, p, ok = S.family(ckeys[i])
            if not ok or p < P_MIN:
                continue
            best = None
            for par, kind, a, e in child_best[ckeys[i]]:
                gain = fold_score(ckeys[i], par) - par_score[par]
                if gain <= 0 or S.family(par)[0] != fam:
                    continue
                if best is None or (gain, par) > (best[0], best[1]):
                    best = (gain, par, kind, a, e)
            if best:
                cand.append((best[0], ckeys[i], best[1], best[2], best[3], best[4], fam, p,
                             hc[i], gc[i]))
        cand.sort(key=lambda c: (-c[0], c[1]))
        per_par, kept = {}, []
        for c in cand:
            if per_par.get(c[2], 0) >= PER_PARENT:
                continue
            per_par[c[2]] = per_par.get(c[2], 0) + 1
            kept.append(c)
            if len(kept) == N_KEEP:
                break
        line(f"  ajouts/substitutions : {len(ckeys)} explores, {int(consc.sum())} en "
             f"consensus, {len(cand)} apres filtres (gain > 0, meme famille) ; "
             f"{len(kept)} retenus")
        for rank, (gain, key, par, kind, a, e, fam, p, hv, gv) in enumerate(kept, 1):
            move = f"+{e}" if kind == "ajout" else f"{a}->{e}"
            rows_out.append([FROZEN_ON, d, kind, rank, key, par, move, fam, f"{p:.3f}",
                             f"{hv:.3f}", f"{gv:.3f}", f"{gain:+.3f}", ""])
            if rank <= 5:
                line(f"    {rank:>2}. {par:<26} {move:<8} -> {key:<30} {fam:<10} "
                     f"gain {gain:+.3f}")
        line("")
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["fige_le", "domaine", "type", "rang", "systeme", "parent", "modification",
                "famille_predite", "p_famille", "score_arbres", "score_logistique",
                "gain_score", "voisin_publie"])
    w.writerows(rows_out)
    csv_text = buf.getvalue()
    sha = hashlib.sha256(csv_text.encode("utf-8")).hexdigest()
    line(f"data/candidats_domaines.csv : {len(rows_out)} lignes, SHA-256 {sha}")
    line("test aveugle prevu (etape 7) : couples systeme/domaine publies apres cette date,")
    line("compares a un tirage au hasard dans les memes espaces et avec le meme filtre.")
    line("")
    line("genere par tools/domain_candidates.py")
    return csv_text, "\n".join(rep) + "\n"


def main():
    from threadpoolctl import threadpool_limits
    threadpool_limits(1)
    csv_text, text = run()
    if "--check" in sys.argv:
        bad = [os.path.relpath(p, ROOT) for p, new in ((OUT_CSV, csv_text), (REPORT, text))
               if not os.path.exists(p) or open(p, encoding="utf-8").read() != new]
        if bad:
            print("pas a jour : " + ", ".join(bad))
            sys.exit(1)
        print("QC/candidats_domaines.txt a jour")
        return
    with open(OUT_CSV, "w", encoding="utf-8") as fh:
        fh.write(csv_text)
    with open(REPORT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
