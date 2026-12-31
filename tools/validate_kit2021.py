#!/usr/bin/env python3
"""Judge the lattice model and the pattern indexing on 70 measured high-entropy oxides.

Protocol and criteria: docs/protocoles/10_heo_mesures.md, written before the first run.
Third-party data (MIT): data/reference/kit2021/README.md.

    python tools/validate_kit2021.py            # rewrite QC/kit2021_validation.txt
    python tools/validate_kit2021.py --check    # exit 1 if the report is not up to date
"""
import argparse
import csv
import gzip
import io
import math
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
import predict  # noqa: E402
import xrdfit  # noqa: E402

DATA = os.path.join(ROOT, "data", "reference", "kit2021")
REPORT = os.path.join(ROOT, "QC", "kit2021_validation.txt")
CATIONS = ("Y", "Sm", "La", "Ce", "Pr")
EXCLUDED = {89}         # same cell and crystallite size as no. 24 to the last digit
CALIBRATION = (4, 5)    # CeO2 and PrOx, used for the wavelength only


def samples():
    """{number: (fractions, space group or None if not single phase, published a)}"""
    out = {}
    with open(os.path.join(DATA, "chemical_composition_table.csv"), encoding="utf-8-sig") as fh:
        for row in csv.reader(fh):
            if len(row) < 14 or not row[1].strip().isdigit():
                continue
            amounts = [float(m.group()) if (m := re.match(r"\d+", c.strip())) else 0.0
                       for c in row[7:12]]
            total = sum(amounts)
            sg = re.fullmatch(r"(Fm-3m|Ia-3)\s*\(100%\)", row[12].strip())
            try:
                a = float(row[13])
            except ValueError:
                a = None
            out[int(row[1])] = ({e: v / total for e, v in sorted(zip(CATIONS, amounts)) if v > 0},
                                sg.group(1) if sg else None, a)
    return out


def patterns():
    with gzip.open(os.path.join(DATA, "XRDdata.csv.gz"), "rt", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(io.StringIO(fh.read())))
    numbers = [int(re.search(r"\d+", c).group()) for c in rows[0] if c.strip()]
    out = {}
    for k, n in enumerate(numbers):
        pts = [(float(r[2 * k]), float(r[2 * k + 1])) for r in rows[1:]
               if len(r) > 2 * k + 1 and r[2 * k].strip() and r[2 * k + 1].strip()]
        out[n] = ([p[0] for p in pts], [p[1] for p in pts])
    return out


def ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2
        i = j + 1
    return r


def pearson(x, y):
    mx, my = sum(x) / len(x), sum(y) / len(y)
    return (sum((a - mx) * (b - my) for a, b in zip(x, y))
            / math.sqrt(sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y)))


def pct(v, q):
    s = sorted(v)
    pos = q * (len(s) - 1)
    i = int(pos)
    return s[i] + (pos - i) * (s[min(i + 1, len(s) - 1)] - s[i])


def calibrate_wavelength(S, X):
    """Wavelength that puts the first five fluorite lines of CeO2 and PrOx, at their published
    cells, on the measured peaks, with one zero shift per sample (amendment A1)."""
    peaks = {n: [p["tt"] for p in xrdfit.find_peaks(*X[n], 1.0)["peaks"]] for n in CALIBRATION}

    def residues(lam, n):
        out = []
        for q2 in (3, 4, 8, 11, 12):
            t = xrdfit.tt_of(S[n][2], q2, lam)
            if not math.isnan(t):
                out.append(min((p - t for p in peaks[n]), key=abs))
        return out

    def coarse(lam):
        return sum(min(abs(d), 1.0) for n in CALIBRATION for d in residues(lam, n)
                   ) + sum(5 - len(residues(lam, n)) for n in CALIBRATION)

    def fine(lam):
        total = 0.0
        for n in CALIBRATION:
            r = residues(lam, n)
            m = sum(r) / len(r)
            total += sum((d - m) ** 2 for d in r)
        return total
    lam = min((0.4 + 0.002 * i for i in range(1051)), key=coarse)
    for step in (1e-3, 1e-4, 1e-5):
        lam = min((lam + step * i for i in range(-12, 13)), key=fine)
    lam = round(lam, 5)
    return lam, math.sqrt(fine(lam) / (5 * len(CALIBRATION) - 2 - 1))


def summary(pred, meas, ep, ex, first, covered):
    mae = sum(map(abs, ep)) / len(ep)
    mean = sum(meas) / len(meas)
    const = sum(100 * abs(mean / m - 1) for m in meas) / len(meas)
    rho = pearson(ranks(pred), ranks(meas))
    bias = sum(ep) / len(ep)
    debiased = sum(abs(e - bias) for e in ep) / len(ep)
    ax = [abs(e) for e in ex]
    fitted = [e for e in ex if math.isfinite(e)]
    m = sum(fitted) / len(fitted)
    sd = math.sqrt(sum((e - m) ** 2 for e in fitted) / (len(fitted) - 1))
    crit = [("1 maille predite, ecart absolu moyen <= 1 %", f"{mae:.2f} %", mae <= 1),
            ("2 correlation de rang >= 0,70", f"{rho:.2f}", rho >= 0.70),
            ("3 fluorine premiere et annoncee >= 95 %", f"{sum(first)} / {len(first)}", sum(first) >= 0.95 * len(first)),
            ("4a maille affinee, ecart median <= 0,10 %", f"{pct(ax, .5):.3f} %", pct(ax, .5) <= 0.10),
            ("4b maille affinee, 95e centile <= 0,25 %", f"{pct(ax, .95):.3f} %", pct(ax, .95) <= 0.25),
            ("5 incertitude couvrant l'ecart >= 90 %", f"{sum(covered)} / {len(covered)}", sum(covered) >= 0.9 * len(covered))]
    return [f"maille predite : biais {bias:+.2f} %, ecart absolu moyen {mae:.2f} % ({debiased:.2f} % une fois le biais retire) ;",
            f"  prediction constante egale a la moyenne de la serie : {const:.2f} % ; correlation lineaire {pearson(pred, meas):.2f}",
            f"maille affinee : biais {m:+.3f} %, dispersion {sd:.3f} %"] + [
            f"  {name:<44s} {val:>9s} -> {'atteint' if ok else 'NON ATTEINT'}" for name, val, ok in crit]


def build():
    P, S, X = predict.Predictor(), samples(), patterns()
    kept = [n for n in sorted(S) if n >= 31 and n not in EXCLUDED and len(S[n][0]) == 5
            and S[n][1] and S[n][2]]
    rad, rms = calibrate_wavelength(S, X)
    L = ["Vrais oxydes a haute entropie (Y,Sm,La,Ce,Pr)Ox : maille predite et diffractogrammes mesures",
         "protocole et criteres : docs/protocoles/10_heo_mesures.md ; donnees : data/reference/kit2021/",
         "", f"echantillons retenus : {len(kept)} ({sum(S[n][1] == 'Ia-3' for n in kept)} en Ia-3, maille divisee par deux)",
         f"longueur d'onde ajustee sur CeO2 et PrOx : {rad:.5f} A (residu {rms:.3f} deg en 2 theta)", "",
         "   no  Ce    La    Pr    Sm    Y     groupe  a publiee  a predite  ecart    a affinee  ecart    +/-aff.  1er        annonce"]
    pred, meas, ep, ex, first, covered = [], [], [], [], [], []
    for n in kept:
        frac, sg, a = S[n]
        ref = a / 2 if sg == "Ia-3" else a
        ap = P.geometric_lattice("fluorite", frac)
        _found, fits = xrdfit.compare_measured(P, *X[n], frac, rad)
        f = next(x for x in fits if x["proto"] == "fluorite")
        pred.append(ap)
        meas.append(ref)
        ep.append(100 * (ap / ref - 1))
        ok = fits[0]["proto"] == "fluorite" and f.get("status") in ("main", "mixture")
        first.append(ok)
        ex.append(100 * (f["a"] / ref - 1) if f["a"] else float("inf"))
        covered.append(bool(f["a"]) and abs(f["a"] - ref) <= f["a_uncertainty"])
        L.append(f"  {n:3d}  " + "  ".join(f"{frac[e]:.2f}" for e in sorted(CATIONS))
                 + f"  {sg:<6s}  {ref:8.4f}  {ap:8.4f}  {ep[-1]:+6.2f} %"
                 + (f"  {f['a']:8.4f}  {ex[-1]:+6.3f} %  {f['a_uncertainty']:.4f}" if f["a"] else "  non affinee")
                 + f"  {fits[0]['proto']:<10s} {f.get('status', 'none')}")
    for label, keep in (("les 72 echantillons", lambda n: True),
                        ("echantillons pairs, hors mise au point (amendement A2)", lambda n: n % 2 == 0)):
        idx = [i for i, n in enumerate(kept) if keep(n)]
        L += ["", f"===== {label} ({len(idx)}) ====="] + summary(
            *([v[i] for i in idx] for v in (pred, meas, ep, ex, first, covered)))
    L += ["", "echelle de la bibliotheque, contre d'autres mesures du depot :",
          f"  CeO2 {S[4][2]:.4f} A contre 5.4135 A (RF08) : {100 * (S[4][2] / 5.4135 - 1):+.2f} % ;"
          f" (CeLaPrSmY)O2 {S[106][2]:.4f} A contre 5.5071 A (FL11) : {100 * (S[106][2] / 5.5071 - 1):+.2f} %"]
    return "\n".join(L + ["", "genere par tools/validate_kit2021.py"]) + "\n"


def main(check=False):
    report = build()
    if check:
        if not os.path.exists(REPORT) or open(REPORT, encoding="utf-8").read() != report:
            print("QC/kit2021_validation.txt not up to date: run tools/validate_kit2021.py")
            return 1
        print("QC/kit2021_validation.txt is up to date")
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
