"""Physical descriptors per domain (protocol docs/protocoles/05_descripteurs_physiques.md).

Eleven electronic-structure descriptors computed from the element table, added to the
134 descriptors, judged on the retrospective discovery test of step 4 (paired bootstrap
of the macro PR-AUC). Kept only if the paired 95 % interval excludes zero.

    python tools/physical_descriptors.py          # writes QC/physical_descriptors.txt
    python tools/physical_descriptors.py --check
"""
import json
import math
import os
import sys

import numpy as np
from sklearn.metrics import average_precision_score

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import retro_discovery as rd  # noqa: E402

REPORT = os.path.join(ROOT, "QC", "physical_descriptors.txt")
CHI_O = (13.618 + 1.461) / 2      # Mulliken electronegativity of O, NIST IE and EA (eV)
LOW_SPIN = {0: 0, 1: 1, 2: 2, 3: 3, 4: 2, 5: 1, 6: 0, 7: 1, 8: 2, 9: 1, 10: 0}
NAMES = ["d_count_mean", "d_count_std", "unpaired_mean", "unpaired_std",
         "spin_moment_mean", "frac_magnetic", "frac_d0", "frac_d10", "frac_lone_pair",
         "frac_f_open", "chi_compound"]


def cation_props(e):
    """Electron counts of one cation at its default valence."""
    Z, g, row, ox = e["Z"], e["group"], e["row"], e["ox"]
    lanthanide = 57 <= Z <= 71
    tm = 3 <= g <= 12 and not lanthanide
    d = g - ox if tm else 0
    f = Z - 54 - ox if lanthanide else 0
    if tm and row == 4:
        unp = d if d <= 5 else 10 - d             # 3d high spin
    elif tm:
        unp = LOW_SPIN[d]                         # 4d, 5d low spin octahedral
    elif lanthanide:
        unp = min(f, 14 - f)                      # Hund
    else:
        unp = 0
    return {"d": d, "unp": unp,
            "d0": 1.0 if tm and d == 0 else 0.0,
            "d10": 1.0 if (tm and d == 10) or (13 <= g <= 15 and row >= 4
                                               and ox == g - 10) else 0.0,
            "lp": 1.0 if 13 <= g <= 15 and ox == g - 12 else 0.0,
            "fopen": 1.0 if lanthanide and 0 < f < 14 else 0.0,
            "chi": (e["ie1"] + e["electron_affinity"]) / 2, "ox": ox}


def descriptors(frac, E):
    tot = sum(frac.values())
    w = {k: v / tot for k, v in frac.items()}
    P = {k: cation_props(E[k]) for k in w}
    mean = lambda key: sum(w[k] * P[k][key] for k in w)  # noqa: E731
    std = lambda key: math.sqrt(max(0.0, sum(w[k] * (P[k][key] - mean(key)) ** 2  # noqa
                                              for k in w)))
    n_o = sum(w[k] * P[k]["ox"] / 2 for k in w)
    log_chi = (sum(w[k] * math.log(P[k]["chi"]) for k in w) + n_o * math.log(CHI_O)) \
        / (1 + n_o)
    return [mean("d"), std("d"), mean("unp"), std("unp"),
            sum(w[k] * math.sqrt(P[k]["unp"] * (P[k]["unp"] + 2)) for k in w),
            sum(w[k] for k in w if P[k]["unp"] > 0),
            mean("d0"), mean("d10"), mean("lp"), mean("fopen"), math.exp(log_chi)]


def extra_features(rows):
    with open(os.path.join(ROOT, "data", "reference", "element_properties.json"),
              encoding="utf-8") as fh:
        E = json.load(fh)
    return NAMES, np.array([descriptors(json.loads(r["frac"]), E) for r in rows])


def run():
    base_text, base_macro, base_point, base_res = rd.evaluate()
    aug_text, aug_macro, aug_point, aug_res = rd.evaluate(extra_features,
                                                          " + 11 descripteurs physiques")
    q = lambda v: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))  # noqa
    out = []
    line = out.append
    line("Descripteurs physiques par domaine (protocole 5)")
    line("=" * 62)
    line("descripteurs : " + ", ".join(NAMES))
    line("test : celui de l'etape 4 (entrainement <= 2024, systemes apparus en 2025+),")
    line("memes tirages bootstrap pour les deux modeles")
    line("")
    evald = [d for d in base_res if d != "other"]
    line(f"{'domaine':<26}{'134':>8}{'134+11':>9}{'diff':>8}")
    for d in base_res:
        a = average_precision_score(base_res[d][0], base_res[d][1]["model"])
        b = average_precision_score(aug_res[d][0], aug_res[d][1]["model"])
        line(f"{d:<26}{a:>8.3f}{b:>9.3f}{b - a:>+8.3f}"
             + ("" if d in evald else "   (hors moyenne)"))
    line("")
    diff = aug_macro["model"] - base_macro["model"]
    lo, hi = q(diff)
    line(f"PR-AUC macro, 134 descripteurs          {base_point['model']:.3f} "
         f"[{q(base_macro['model'])[0]:.3f}-{q(base_macro['model'])[1]:.3f}]")
    line(f"PR-AUC macro, 134 + 11 physiques        {aug_point['model']:.3f} "
         f"[{q(aug_macro['model'])[0]:.3f}-{q(aug_macro['model'])[1]:.3f}]")
    line(f"difference appariee                     "
         f"{aug_point['model'] - base_point['model']:+.3f} [{lo:+.3f} ; {hi:+.3f}]")
    lo2, hi2 = q(aug_macro["model"] - aug_macro["presence"])
    line(f"modele augmente - presence des cations  "
         f"{aug_point['model'] - aug_point['presence']:+.3f} [{lo2:+.3f} ; {hi2:+.3f}]")
    keep = lo > 0
    line(f"critere initial applique apres correction A1 : {'ATTEINT, descripteurs conserves' if keep else 'non atteint, descripteurs ecartes'}")
    line("")
    line("Detail du modele augmente")
    line("-" * 62)
    detail = aug_text.replace("arbres boostes, 134 descripteurs",
                              "arbres boostes, 145 descripteurs")
    out.extend(detail.rstrip("\n").split("\n")[2:-1])
    line("genere par tools/physical_descriptors.py")
    return "\n".join(out) + "\n"


def main():
    from threadpoolctl import threadpool_limits
    threadpool_limits(1)
    text = run()
    if "--check" in sys.argv:
        old = open(REPORT, encoding="utf-8").read() if os.path.exists(REPORT) else ""
        if old != text:
            print("QC/physical_descriptors.txt pas a jour")
            sys.exit(1)
        print("QC/physical_descriptors.txt a jour")
        return
    with open(REPORT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
