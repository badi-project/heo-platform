"""Blind test of the frozen candidate list (protocol docs/protocoles/07_test_aveugle.md).

    python tools/blind_test.py --pools                 # sizes of the random-draw spaces
    python tools/blind_test.py NEW_DATABASE.csv        # run the test (not before 2028-01-01)

NEW_DATABASE.csv has the columns of data/heo_database.csv (at least sysk, year, domain,
and a date column `published` in ISO format when available) and contains the papers
harvested after the freeze date.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import domain_candidates as dc  # noqa: E402
import domain_model as dm  # noqa: E402

FROZEN = "2026-12-09"
N_DRAW = 10000


def pools():
    """Random-draw spaces, one per (domain, list type), with the protocol-6 family filters
    and without the model's ranking."""
    systems, names, X, Y, groups, cats = dm.load_systems()
    published = set(systems)
    S = dc.Scorer()
    elems = sorted(set().union(*cats))
    with open(os.path.join(ROOT, "data", "heo_candidats.csv"), encoding="utf-8") as fh:
        new_pool = [r["cations"] for r in csv.DictReader(fh)
                    if r["cations"] not in published and r["in_domain"] == "1"
                    and float(r["p"]) >= dc.P_MIN]
    out = {}
    for d in dc.DOMAINS:
        out[(d, "nouveau_systeme")] = sorted(new_pool)
        kids = set()
        for i in np.flatnonzero(Y[d]):
            pc = systems[i].split("-")
            fam_par = S.family(systems[i])[0]
            moves = [("", e) for e in elems if e not in pc] if len(pc) < dc.MAX_CAT else []
            moves += [(a, e) for a in pc for e in elems if e not in pc]
            for a, e in moves:
                key = "-".join(sorted([c for c in pc if c != a] + [e]))
                if key in published or key in kids:
                    continue
                fam, p, ok = S.family(key)
                if ok and p >= dc.P_MIN and fam == fam_par:
                    kids.add(key)
        out[(d, "ajout_substitution")] = sorted(kids)
    return out


def frozen_lists():
    lists = {}
    with open(dc.OUT_CSV, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            t = "nouveau_systeme" if r["type"] == "nouveau_systeme" else "ajout_substitution"
            lists.setdefault((r["domaine"], t), []).append(r["systeme"])
    return lists


def main():
    from threadpoolctl import threadpool_limits
    threadpool_limits(1)
    P = pools()
    if "--pools" in sys.argv:
        for k, v in P.items():
            print(f"{k[0]:<20} {k[1]:<20} {len(v)}")
        return
    path = sys.argv[1]
    with open(path, encoding="utf-8") as fh:
        new = list(csv.DictReader(fh))
    before = {(r["sysk"], r["domain"]) for r in dm.tm.load_rows()}
    hits_pairs = {(r["sysk"], r["domain"]) for r in new
                  if r.get("published", f"{r['year']}-12-31") > FROZEN} - before
    L = frozen_lists()
    rng = np.random.default_rng(0)
    obs_pairs = set()
    draw_pairs = [set() for _ in range(N_DRAW)]
    for k, pool in P.items():
        lst = L.get(k, [])
        hit_idx = [i for i, s in enumerate(pool) if (s, k[0]) in hits_pairs]
        found = {(s, k[0]) for s in lst if (s, k[0]) in hits_pairs}
        obs_pairs |= found
        if lst and hit_idx:
            hset = set(hit_idx)
            for t in range(N_DRAW):
                for i in rng.choice(len(pool), len(lst), replace=False):
                    if i in hset:
                        draw_pairs[t].add((pool[i], k[0]))
        elif lst:
            for t in range(N_DRAW):
                rng.choice(len(pool), len(lst), replace=False)
        print(f"{k[0]:<20} {k[1]:<20} liste {len(found)}/{len(lst)}  espace "
              f"{len(hit_idx)}/{len(pool)}")
    obs = len(obs_pairs)
    draws = np.array([len(x) for x in draw_pairs])
    n_new = sum(int(np.sum([(s, k[0]) in hits_pairs for s in pool])) for k, pool in P.items())
    p = float(np.mean(draws >= obs))
    print(f"succes : {obs} ; attendus au hasard : {draws.mean():.2f} ; p = {p:.4f}")
    if n_new < 5:
        print("moins de 5 couples nouveaux dans les espaces : test non concluant")
    else:
        print("critere (p < 0,05) : " + ("ATTEINT" if p < 0.05 else "non atteint"))


if __name__ == "__main__":
    main()
