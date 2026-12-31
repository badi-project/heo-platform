#!/usr/bin/env python3
"""Judge the indexing of src/xrdfit.py on measured patterns of known phases.

Protocol and criteria: docs/protocoles/09_drx_reelle.md, written before the first run.
Third-party data (MIT): data/reference/xrd_real/README.md.

    python tools/validate_xrd_real.py            # rewrite QC/xrd_real_validation.txt
    python tools/validate_xrd_real.py --check    # exit 1 if the report is not up to date
"""
import argparse
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
import predict  # noqa: E402
import xrdfit  # noqa: E402

DATA = os.path.join(ROOT, "data", "reference", "xrd_real")
REPORT = os.path.join(ROOT, "QC", "xrd_real_validation.txt")
A_REF = {"Ni": 4.178, "Mn": 4.446}          # data/reference/lattice_measured.csv, RF05, RF02
CLAIM = 0.5                                  # threshold of the page and the command line
TOL_MAJOR, TOL_MINOR = 0.10, 0.25            # percent
MAJOR = 0.60
CATIONS = ("Li", "Zr", "Ti", "Zn", "V", "Mn", "La", "Ni", "Bi")


def cases():
    """(group, file name, cation of the cubic phase or None, fractions given to the tool)"""
    out = []
    for name in sorted(os.listdir(DATA)):
        stem, ext = os.path.splitext(name)
        if ext == ".xy":
            out.append(("P" if stem == "MnO" else "M", name, "Mn", {"Mn": 1.0}))
        elif ext == ".xrdml":
            m = re.search(r"NiO_0p(\d+)", stem)
            if m:
                group = "P" if round(float("0." + m.group(1)), 2) >= MAJOR else "M"
                out.append((group, name, "Ni", {"Ni": 1.0}))
            else:
                els = sorted(set(re.findall(r"[A-Z][a-z]?", re.sub(r"_0p\d+", "", stem)))
                             & set(CATIONS))
                out.append(("N", name, None, {e: 1 / len(els) for e in els}))
    return sorted(out, key=lambda c: ("PMN".index(c[0]), c[1]))


def evaluate(P):
    rows = []
    for group, name, cation, frac in cases():
        tt, counts = xrdfit.read_pattern(os.path.join(DATA, name))
        found, fits = xrdfit.compare_measured(P, tt, counts, frac)
        row = {"group": group, "name": name, "snr": found["snr"], "best": fits[0]["proto"],
               "score": fits[0].get("score") or 0.0, "n_peaks": len(found["peaks"])}
        if cation:
            f = next(x for x in fits if x["proto"] == "rocksalt")
            row.update(a=f["a"], score=f.get("score") or 0.0, zero=f.get("zero"), n=f["n"],
                       err=100 * (f["a"] / A_REF[cation] - 1) if f["a"] else None,
                       u=f.get("a_uncertainty"), n_un=len(f.get("unindexed") or []),
                       covered=bool(f["a"]) and abs(f["a"] - A_REF[cation]) <= f["a_uncertainty"])
        rows.append(row)
    return rows


def criteria(rows):
    P_, M_, N_ = ([r for r in rows if r["group"] == g] for g in "PMN")

    def within(r, tol):
        return r["err"] is not None and abs(r["err"]) <= tol
    mixed = [r for r in P_ + M_ if r["name"] != "MnO.xy"]
    return [
        ("1 P : rocksalt premier et annonce", [r["best"] == "rocksalt" and r["score"] >= CLAIM for r in P_]),
        (f"2 P : maille a moins de {TOL_MAJOR:.2f} %", [within(r, TOL_MAJOR) for r in P_]),
        (f"3 M : maille a moins de {TOL_MINOR:.2f} %", [within(r, TOL_MINOR) for r in M_]),
        ("4 melanges : phase etrangere signalee", [r["n_un"] > 0 for r in mixed]),
        ("5 N : aucune structure annoncee", [r["score"] < CLAIM for r in N_]),
    ]


def build():
    rows = evaluate(predict.Predictor())
    L = ["Indexation et affinement de maille sur des diffractogrammes MESURES",
         "protocole et criteres : docs/protocoles/09_drx_reelle.md ; donnees : data/reference/xrd_real/",
         "", "Phase cubique connue (P majoritaire, M minoritaire), indexee en rocksalt",
         "  gr fichier                                                 S/B  1er prototype  score"
         "   a affine    ecart  +/-affiche   zero  raies  non indexes"]
    for r in rows:
        if r["group"] == "N":
            continue
        fit = (f"{r['a']:8.4f}  {r['err']:+7.3f} %    {r['u']:.4f}  {r['zero']:+5.2f}    {r['n']:2d}"
               f"       {r['n_un']:2d}" if r["a"] else "    non affinee")
        L.append(f"  {r['group']}  {r['name']:<56s} {r['snr']:5.0f}  {r['best']:<12s}  {r['score']:.2f}   {fit}")
    L += ["", "Temoins sans phase cubique (N) : meilleure des cinq structures"]
    L += [f"  N  {r['name']:<56s} {r['snr']:5.0f}  {r['best']:<12s}  {r['score']:.2f}"
          for r in rows if r["group"] == "N"]
    L += ["", "Criteres"]
    for label, res in criteria(rows):
        L.append(f"  {label:<42s} {sum(res):2d} / {len(res):<2d} -> {'atteint' if all(res) else 'NON ATTEINT'}")
    fitted = [r for r in rows if r.get("a")]
    L += ["", f"Incertitude affichee >= ecart reel : {sum(r['covered'] for r in fitted)} cas sur {len(fitted)}",
          "", "genere par tools/validate_xrd_real.py"]
    return "\n".join(L) + "\n"


def main(check=False):
    report = build()
    if check:
        if not os.path.exists(REPORT) or open(REPORT, encoding="utf-8").read() != report:
            print("QC/xrd_real_validation.txt not up to date: run tools/validate_xrd_real.py")
            return 1
        print("QC/xrd_real_validation.txt is up to date")
        return 0
    with open(REPORT, "w", encoding="utf-8") as fh:
        fh.write(report)
    print(report, end="")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="verify only, do not rewrite")
    sys.exit(main(check=ap.parse_args().check))
