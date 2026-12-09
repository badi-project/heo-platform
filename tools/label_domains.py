#!/usr/bin/env python3
"""Application domain of every database entry (protocol docs/protocoles/03_modele_domaines.md).

A keyword rule reads the title, the evidence sentence and the performance field; the
old ``app`` field, written by the extraction language model, is mapped to the same
taxonomy. Where both agree, the domain is kept. Where they disagree, or where the rule
finds nothing while the old field names a use, the entry is decided by hand in
QC/domaines_relus.csv (one justification per line).

    python tools/label_domains.py              # list the entries still to review
    python tools/label_domains.py --report     # QC/domaines.txt
    python tools/label_domains.py --check      # exit 1 if QC/domaines.txt is stale

Used by tools/clean_database.py, which writes the ``domain`` column.
"""
import argparse
import csv
import os
import re
import sys
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REVIEW = os.path.join(ROOT, "QC", "domaines_relus.csv")
REPORT = os.path.join(ROOT, "QC", "domaines.txt")
AUDIT = os.path.join(ROOT, "QC", "audit_etiquettes.csv")

DOMAINS = ["battery", "oxygen_electrocatalysis", "other_electrocatalysis",
           "thermal_catalysis", "photocatalysis", "magnetic", "dielectric",
           "thermal_protection", "fuel_cell", "supercapacitor", "electromagnetic",
           "sensing", "other", "none"]

OLD_TO_NEW = {
    "battery": "battery", "oer": "oxygen_electrocatalysis", "orr": "oxygen_electrocatalysis",
    "her": "other_electrocatalysis", "nor": "other_electrocatalysis",
    "catalysis_other": "thermal_catalysis", "photocatalysis": "photocatalysis",
    "magnetic": "magnetic", "dielectric": "dielectric", "thermal": "thermal_protection",
    "supercapacitor": "supercapacitor", "sensing": "sensing",
    "electromagnetic_absorption": "electromagnetic", "fuel_cell": "fuel_cell",
    "energy_storage": "other", "photovoltaics": "other", "tribological": "other",
    "mechanical": "other", "other": "other", "none": "none", "": "none",
}

RULES = {
    "fuel_cell": r"\bsofc|solid oxide (fuel )?cell|protonic ceramic|\bpcfc|fuel cell|"
                 r"air[- ]electrode|solid oxide electrolysis",
    "oxygen_electrocatalysis": r"oxygen evolution|\boer\b|water oxidation|oxygen reduction|"
                               r"\borr\b|li[-–]o[2₂]|lithium[-–]oxygen|zn[-–]air|zinc[-–]air|"
                               r"li[-–]co[2₂]|seawater (oxidation|electrolysis)|"
                               r"oxygen electro|bifunctional oxygen|\bwor\b|water splitting|"
                               r"water electrolysis",
    "other_electrocatalysis": r"hydrogen evolution|\bher\b|nitrate|electroreduction|"
                              r"electrochemical (ammonia|nitrogen|co2)|\bno reduction|"
                              r"low-concentration no|hmf|hydroxymethylfurfural|"
                              r"electro-?oxidation|nitrogen reduction|\bnrr\b|\bno3rr",
    "photocatalysis": r"photocataly|photo-fenton|visible[- ]light|photothermal|solar[- ]driven|"
                      r"photo-?degradation|under light|light irradiation|photoreduction",
    "battery": r"lithium[- ]ion|li[- ]ion|sodium[- ]ion|na[- ]ion|potassium[- ]ion|k[- ]ion|"
               r"lithium storage|lithium[- ]sulfur|li[-–]s\b|lithium-metal|anode material|"
               r"\banodes?\b|cathode material|\bcathodes?\b|batter(y|ies)|redox flow|"
               r"polysulfide|separator|solid (composite )?electrolyte|lithiation|\blibs?\b",
    "supercapacitor": r"supercapacit|pseudocapacit|specific capacitance|capacitance rectif",
    "thermal_catalysis": r"co oxidation|catalytic oxidation|reforming|hydrogenation|\bscr\b|"
                         r"nh3-sco|combustion of|soot|\bvocs?\b|methane|catalytic combustion|"
                         r"single-atom .* catalysts? via|catalyst support|noble metal stabil|"
                         r"co2 hydrogenation|thermocatal|catalytic activity",
    "magnetic": r"magnet|\bspin\b|spin[- ]|ferrimagn|antiferro|magnetocaloric|mössbauer|"
                r"spin-glass|frustrat",
    "dielectric": r"dielectric|ferroelectric|piezo|electrocaloric|relaxor|"
                  r"energy storage (performance|density|properties)",
    "thermal_protection": r"thermal barrier|\btbc|thermal conductivity|cmas|thermal insulat|"
                          r"infrared radiation|emissivity|water vapou?r corrosion|ablation|"
                          r"thermophysical|thermal expansion|thermal (shock|stability) .*coating|"
                          r"superinsulation|environmental barrier",
    "electromagnetic": r"microwave absorption|wave absorption|electromagnetic|emi shielding",
    "sensing": r"sensor|sensing|photodetect|humidity monitoring|electrochemiluminescen|"
               r"\bdetection\b",
    "other": r"phosphor|luminescen|superconduct|thermoelectric|mechanical propert|"
             r"tribolog|corrosion resistance of epoxy|cement|unclonable|superplastic|"
             r"deformation|hardness|transistor|photovoltaic|memristor|resistive switching",
}
_RX = {d: re.compile(p, re.I) for d, p in RULES.items()}


def text_of(r):
    t = " ".join([r["title"], r["evidence"], r.get("perf", "")])
    return re.sub(r"&lt;.*?&gt;|<[^>]+>", "", t)


def rule_domains(r):
    t = text_of(r)
    return {d for d, rx in _RX.items() if rx.search(t)}


def load_review():
    if not os.path.exists(REVIEW):
        return {}
    with open(REVIEW, encoding="utf-8") as fh:
        return {(x["doi"], x["formula_text"], x["title"]): x for x in csv.DictReader(fh)}


def decide(r, review):
    """(domain, how) for one entry: how is 'accord', 'regle', 'relu' or 'a_relire'."""
    old = OLD_TO_NEW.get(r["app"], "other")
    hit = rule_domains(r)
    v = review.get((r["doi"], r["formula_text"], r["title"]))
    if v is not None:
        return v["domain"], "relu"
    if old in hit:
        return old, "accord"
    if not hit and old == "none":
        return "none", "accord"
    return None, "a_relire"


def report(rows):
    review = load_review()
    out = []
    how = Counter()
    dom = Counter()
    for r in rows:
        d, h = decide(r, review)
        how[h] += 1
        dom[d] += 1
    out.append(f"entrees : {len(rows)}")
    out.append("decision : " + ", ".join(f"{k} {v}" for k, v in how.most_common()))
    out.append("domaines : " + ", ".join(f"{k} {v}" for k, v in dom.most_common()))
    # agreement with the stage-1 audit of the old field
    with open(AUDIT, encoding="utf-8") as fh:
        aud = [a for a in csv.DictReader(fh) if a["verdict_domaine"] in ("correct", "faux")]
    by_key = {(r["doi"], r["formula_text"], r["title"]): r for r in rows}
    agree = n = 0
    for a in aud:
        r = by_key.get((a["doi"], a["formula_text"], a["title"]))
        if r is None:
            continue
        ref = OLD_TO_NEW.get(a["domaine_corrige"] if a["verdict_domaine"] == "faux"
                             else a["app"], "other")
        d, _ = decide(r, review)
        n += 1
        agree += (d == ref)
    out.append(f"accord avec l'audit de l'etape 1 (domaines juges correct ou faux, ramenes a la "
               f"taxonomie) : {agree} / {n}")
    out += ["", "genere par tools/label_domains.py"]
    return "\n".join(out) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    with open(os.path.join(ROOT, "data", "heo_database.csv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if a.report or a.check:
        text = report(rows)
        if a.check:
            with open(REPORT, encoding="utf-8") as fh:
                ok = fh.read() == text
            print("QC/domaines.txt a jour" if ok else "QC/domaines.txt PERIME")
            return 0 if ok else 1
        with open(REPORT, "w", encoding="utf-8") as fh:
            fh.write(text)
        print(text, end="")
        return 0
    review = load_review()
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(["i", "app", "regle", "title", "evidence", "perf"])
    for i, r in enumerate(rows):
        d, h = decide(r, review)
        if h == "a_relire":
            w.writerow([i, r["app"], "+".join(sorted(rule_domains(r))), r["title"][:150],
                        r["evidence"][:150], r["perf"][:80]])
    return 0


if __name__ == "__main__":
    sys.exit(main())
