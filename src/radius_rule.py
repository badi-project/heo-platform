"""Fluorite or pyrochlore: the cation radius ratio rule of A2B2O7 oxides.

The classifier separates every other family well but confuses these two
(QC/external_test.txt). Their boundary is a textbook one: an ordered pyrochlore needs
A cations sufficiently larger than B cations, r(A, VIII) / r(B, VI) >= 1.46; below, the
cations mix into a defect fluorite. It is also, by definition, an A2B2O7: the mean charges
of the two sites add up to 7 (amendment A1). Anything else is a fluorite. The threshold is the published one, observed again on
37 high-entropy A2B2O7 oxides (Teng et al., J. Eur. Ceram. Soc. 2021); nothing is fitted
on the database.

Sites: as features.ab_split, the largest cations fill A up to half of the total, the rest is
on B. Radii: Shannon (radii.py) at the usual valence, cerium being Ce3+ on A and Ce4+ on B.
Mirrored by radiusRatio() and arbitrate() in app/heo_engine.js.
"""
import features
import radii

THRESHOLD = 1.46
CHARGE, CHARGE_TOL = 7.0, 0.1
PAIR = ("fluorite", "pyrochlore")
VALENCE = {"Li": 1, "Na": 1, "K": 1, "Ag": 1, "Mg": 2, "Ca": 2, "Sr": 2, "Ba": 2, "Pb": 2, "Zn": 2,
           "Co": 2, "Ni": 2, "Cu": 2, "Mn": 3, "Fe": 3, "Cr": 3, "Al": 3, "Ga": 3, "In": 3,
           "Ti": 4, "Zr": 4, "Hf": 4, "Sn": 4, "Ge": 4, "Si": 4, "Te": 4, "Nb": 5, "Ta": 5, "Sb": 5,
           "V": 5, "Mo": 6, "W": 6, "U": 4, "Th": 4, "Ru": 4, "Ir": 4}


def valence(el, site):
    """Usual valence; every rare earth and bismuth is 3+, cerium 4+ on the small site."""
    if el == "Ce":
        return 3 if site == "A" else 4
    return VALENCE.get(el, 3)


def ratio(frac, elements):
    """r(A, VIII) / r(B, VI), or None when a radius is missing."""
    A, B = features.ab_split(frac, elements)
    try:
        ra = features.nsum(A[e] * radii.radius(e, valence(e, "A"), 8)[0] for e in sorted(A))
        rb = features.nsum(B[e] * radii.radius(e, valence(e, "B"), 6)[0] for e in sorted(B))
    except (KeyError, ValueError, TypeError):
        return None
    return ra / rb if rb > 0 else None


def site_charge(frac, elements):
    """Mean charge on A plus mean charge on B: 7 for an A2B2O7."""
    A, B = features.ab_split(frac, elements)
    return (features.nsum(A[e] * valence(e, "A") for e in sorted(A))
            + features.nsum(B[e] * valence(e, "B") for e in sorted(B)))


def arbitrate(family, frac, elements):
    """(family, ratio): the rule decides only between the two families it is about, when the
    classifier has already chosen one of them."""
    if family not in PAIR:
        return family, None
    t = ratio(frac, elements)
    if t is None:
        return family, None
    ordered = t >= THRESHOLD and abs(site_charge(frac, elements) - CHARGE) <= CHARGE_TOL
    return ("pyrochlore" if ordered else "fluorite"), t
