"""Contrôles communs au test prospectif, indépendants du modèle."""
from datetime import date
from hashlib import sha256
from pathlib import Path
import re

FREEZE = date(2026, 12, 9)
EARLIEST = date(2028, 1, 1)
DIGEST = "b61ee5ec3c09406b225ca4e19fc255155e4435002f432b800499a31849bbc7d0"


def check_frozen(path):
    if sha256(Path(path).read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Liste du 9 décembre modifiée. Test arrêté.")


def eligible_pairs(rows, before, today):
    """Exclude early evidence even if it is only found during the new harvest."""
    prior = set(before)
    new = set()
    for r in rows:
        ions = r["sysk"].strip().split("-")
        domain = r["domain"].strip()
        if (not domain or len(set(ions)) != len(ions)
                or not all(re.fullmatch("[A-Z][a-z]?", x) for x in ions)):
            raise ValueError(f"Système ou domaine invalide {r}")
        pair = ("-".join(sorted(ions)), domain)
        year = int(r["year"])
        when = (r.get("published") or "").strip()
        if not when and year in (FREEZE.year, today.year):
            raise ValueError(f"Date de première publication requise pour {pair}")
        published = date.fromisoformat(when) if when else date(year, 12, 31)
        if published > today:
            raise ValueError(f"Publication future {pair}")
        (new if published > FREEZE else prior).add(pair)
    return new - prior


def unique_hits(pools, hits):
    return {(s, domain) for (domain, _), pool in pools.items()
            for s in pool if (s, domain) in hits}


def monte_carlo_p(observed, draws):
    if not len(draws):
        raise ValueError("Tirages absents")
    return (1 + sum(int(x >= observed) for x in draws)) / (1 + len(draws))
