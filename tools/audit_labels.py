#!/usr/bin/env python3
"""Audit of the family and domain labels: automatic checks, review sample, report.

Protocol: docs/protocoles/01_audit_etiquettes.md (written before this script ran).

    python tools/audit_labels.py                 # QC/audit_etiquettes.txt from the verdicts
    python tools/audit_labels.py --check         # exit 1 if that report is not up to date
    python tools/audit_labels.py --draw DB.csv   # flags + draw (run once, on the database
                                                 # of commit d17b209, before correction)

The verdicts live in QC/audit_etiquettes.csv, one line per reviewed row with its
justification. The draw is a record: it was made on the uncorrected database, which
tools/clean_database.py has since corrected with these verdicts, so it is not redrawn
by the CI.
"""
import argparse
import csv
import io
import math
import os
import random
import re
import sys
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB = os.path.join(ROOT, "data", "heo_database.csv")
AUDIT = os.path.join(ROOT, "QC", "audit_etiquettes.csv")
REPORT = os.path.join(ROOT, "QC", "audit_etiquettes.txt")
# family sizes of the database the sample was drawn from (commit d17b209), used to
# reweight the per-family sample back to the whole database
FAMILY_SIZE = {"spinel": 354, "perovskite": 228, "rocksalt": 126, "fluorite": 77,
               "pyrochlore": 38, "layered": 27}
UNUSABLE = ("faux", "non_oxyde", "multiphase", "placeholder", "doublon")
SEED = 20261209
PER_FAMILY = 25
N_APP = 60
FAMILIES = ["spinel", "perovskite", "rocksalt", "fluorite", "pyrochlore", "layered"]

ELEMENTS = set("""H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co
Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La
Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi""".split())

# words that name a family; a formula pattern is a weaker attestation, kept apart
KEYWORDS = {
    "spinel": r"spinel|fd-?3m|ferrite",
    "perovskite": r"perovskite|pnma|pm-?3m|r-?3c|pbnm",
    "rocksalt": r"rock[- ]?salt|nacl[- ]type|periclase",
    "fluorite": r"fluorite|ceria|fm-?3m",
    "pyrochlore": r"pyrochlore|fd-?3m",
    "layered": r"layered|o3[- ]type|p2[- ]type|o3/p2|p2/o3",
}
# Fm-3m is shared by rocksalt and fluorite, Fd-3m by spinel and pyrochlore: they
# attest a family but never contradict the other one
SHARED = {"rocksalt": r"fm-?3m", "fluorite": r"fm-?3m", "spinel": r"fd-?3m",
          "pyrochlore": r"fd-?3m"}
PATTERNS = {
    "spinel": r"\)3O4|3O4\b|[A-Z][a-z]?2O4\b|\)2O4",
    "perovskite": r"O3(?![0-9.])|O3-",
    "rocksalt": r"\)O(?![0-9a-z])|\)1O1\b",
    "fluorite": r"O2-|O2(?![0-9.])|O1\.\d|O2-δ",
    "pyrochlore": r"2O7\b|\)2O7",
    "layered": r"(Na|Li)[^O]*O2\b",
}
NON_OXIDE = re.compile(r"(F|Cl|S|N|Se|P)(?![a-z])(\d|₀|₁|₂|₃|₄|₅|₆|₇|₈|₉|\b|$)")
NON_OXIDE_WORDS = re.compile(r"sulfide|sulphide|fluoride|nitride|selenide|phosphide|"
                             r"oxyhydroxide|hydroxide|\bMOF\b|carbide|boride", re.I)
SITE_LETTERS = re.compile(r"(?<![A-Za-z])(B|M|Me|RE|TM|A)(?=\d|₂|₃|O|\)|\s*=)")


def flags(r):
    f = []
    formula = r["formula_text"]
    text = (r["title"] + " " + r["evidence"]).lower()
    # A1: anion other than O in the formula, or a non-oxide named in the formula
    if NON_OXIDE.search(formula) or NON_OXIDE_WORDS.search(formula):
        f.append("A1")
    # A2: a symbol that is no element, or a site letter written as an element
    syms = set(re.findall(r"[A-Z][a-z]?", formula))
    cats = set(r["cations"].split("-"))
    bad = {s for s in syms if s not in ELEMENTS}
    site = {m.group(1) for m in SITE_LETTERS.finditer(formula)} - cats
    if bad or site:
        f.append("A2")
    if r["phase"] == "multi":
        f.append("A3")
    fam = r["proto"]
    own = re.search(KEYWORDS[fam], text) or re.search(KEYWORDS[fam], formula.lower())
    pat = re.search(PATTERNS[fam], formula)
    if not own and not pat:
        f.append("A4")
    others = []
    for g in FAMILIES:
        if g == fam:
            continue
        kw = KEYWORDS[g]
        if fam in SHARED and g in SHARED and SHARED[fam] == SHARED[g]:
            kw = "|".join(p for p in kw.split("|") if p != SHARED[g])
        if re.search(kw, text):
            others.append(g)
    if others and not own:
        f.append("A5:" + "+".join(others))
    return f


def draw(db_path):
    with open(db_path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    for i, r in enumerate(rows):
        r["row_id"] = i
    lab = [r for r in rows if r["proto"] in FAMILIES]
    rng = random.Random(SEED)
    drawn = {}
    for fam in FAMILIES:
        pool = [r for r in lab if r["proto"] == fam]
        for r in rng.sample(pool, min(PER_FAMILY, len(pool))):
            drawn.setdefault(r["row_id"], set()).add("tirage_famille")
    apps = sorted({r["app"] for r in rows if r["app"]})
    app_pool = [r for r in rows if r["app"]]
    # stratified on domains: same share per domain, at least one when it exists
    per = max(1, N_APP // len(apps))
    for a in apps:
        pool = [r for r in app_pool if r["app"] == a]
        for r in rng.sample(pool, min(per, len(pool))):
            drawn.setdefault(r["row_id"], set()).add("tirage_domaine")
    flagged = {}
    for r in lab:
        f = flags(r)
        if f:
            flagged[r["row_id"]] = f
            drawn.setdefault(r["row_id"], set()).add("signal")
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["row_id", "motif", "signaux", "doi", "year", "tier", "proto", "phase",
                "app", "formula_text", "title", "evidence", "perf"])
    for rid in sorted(drawn):
        r = rows[rid]
        w.writerow([rid, ";".join(sorted(drawn[rid])), ";".join(flagged.get(rid, [])),
                    r["doi"], r["year"], r["tier"], r["proto"], r["phase"], r["app"],
                    r["formula_text"], r["title"], r["evidence"], r["perf"]])
    sys.stdout.write(buf.getvalue())
    c = Counter(x.split(":")[0] for v in flagged.values() for x in v)
    print(f"lignes etiquetees : {len(lab)} ; signalees : {len(flagged)} ; {dict(c)}",
          file=sys.stderr)
    print(f"lignes a relire : {len(drawn)}", file=sys.stderr)
    return 0


def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0, 0.0
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def report():
    with open(AUDIT, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    out = []
    line = out.append
    line(f"lignes relues : {len(rows)} (protocole docs/protocoles/01_audit_etiquettes.md)")
    motifs = Counter(m for r in rows for m in r["motif"].split(";"))
    line("  " + ", ".join(f"{k} {v}" for k, v in sorted(motifs.items())))
    line("relecteur : Claude (modele de langue), sur le titre, la phrase source et la formule")
    line("")
    line("1. Famille : tirage aleatoire, 25 lignes par famille")
    fam = {}
    for r in rows:
        if "tirage_famille" in r["motif"]:
            fam.setdefault(r["proto"], Counter())[r["verdict_famille"]] += 1
    for f in FAMILIES:
        c = fam.get(f, Counter())
        line(f"   {f:<11s} " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())))
    n = sum(sum(c.values()) for c in fam.values())
    tot = sum(FAMILY_SIZE.values())
    for label, bad in (("etiquette fausse", ("faux",)),
                       ("etiquette inutilisable (" + ", ".join(UNUSABLE) + ")", UNUSABLE),
                       ("invérifiable sur la source disponible", ("inverifiable",))):
        k = sum(sum(c[b] for b in bad) for c in fam.values())
        lo, hi = wilson(k, n)
        w = sum(FAMILY_SIZE[f] / tot * sum(c[b] for b in bad) / sum(c.values())
                for f, c in fam.items())
        line(f"   {label} : {k} / {n}, soit {100 * k / n:.1f} % [IC 95 % {100 * lo:.1f}-"
             f"{100 * hi:.1f} %] ; repondere par la taille des familles : {100 * w:.1f} %")
    line("   borne haute du taux inutilisable > 5 % : strates layered et pyrochlore relues"
         " en entier (amendement A4)")
    line("")
    line("2. Domaine d'application : tirage stratifie par domaine")
    dom = Counter(r["verdict_domaine"] for r in rows if "tirage_domaine" in r["motif"])
    nd = sum(dom.values())
    line("   " + ", ".join(f"{k} {v}" for k, v in sorted(dom.items())))
    for b in ("faux", "imprecis"):
        lo, hi = wilson(dom[b], nd)
        line(f"   {b} : {dom[b]} / {nd}, soit {100 * dom[b] / nd:.1f} % "
             f"[IC 95 % {100 * lo:.1f}-{100 * hi:.1f} %]")
    line("")
    line("3. Toutes les lignes relues (tirages, signaux, extension)")
    allf = Counter(r["verdict_famille"] or "sans famille" for r in rows)
    line("   famille : " + ", ".join(f"{k} {v}" for k, v in allf.most_common()))
    alld = Counter(r["verdict_domaine"] for r in rows if r["verdict_domaine"])
    line("   domaine : " + ", ".join(f"{k} {v}" for k, v in alld.most_common()))
    inv = Counter(r["proto"] for r in rows if r["verdict_famille"] == "inverifiable")
    line("   invérifiables par famille : " + ", ".join(f"{k} {v}" for k, v in inv.most_common()))
    line("")
    line("4. Corrections appliquees par tools/clean_database.py")
    for v, what in (("non_oxyde", "ligne ecartee"), ("placeholder", "ligne ecartee"),
                    ("doublon", "ligne ecartee"), ("multiphase", "famille -> unk"),
                    ("faux", "famille corrigee")):
        line(f"   {v} : {allf[v]} ({what})")
    line(f"   domaine faux : {alld['faux']} (domaine corrige)")
    line("")
    line("genere par tools/audit_labels.py")
    return "\n".join(out) + "\n"


def main(check=False):
    text = report()
    if check:
        with open(REPORT, encoding="utf-8") as fh:
            ok = fh.read() == text
        print("QC/audit_etiquettes.txt a jour" if ok else "QC/audit_etiquettes.txt PERIME")
        return 0 if ok else 1
    with open(REPORT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text, end="")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--draw", metavar="DB")
    a = ap.parse_args()
    sys.exit(draw(a.draw) if a.draw else main(a.check))
