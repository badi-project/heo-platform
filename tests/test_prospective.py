from datetime import date
from pathlib import Path
import sys
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'tools'))
import prospective as p

TODAY = date(2028, 1, 3)


def test_frozen(tmp_path):
    p.check_frozen(ROOT / 'data/candidats_domaines.csv')
    dirty = tmp_path / 'changed.csv'
    dirty.write_text('modified')
    with pytest.raises(ValueError):
        p.check_frozen(dirty)


def test_cutoff_and_canonical_system():
    row = dict(sysk='Zn-Co', domain='battery', year='2026')
    old = dict(row, published='2026-12-09')
    new = dict(row, published='2026-12-10')
    assert p.eligible_pairs([new, new], set(), TODAY) == {('Co-Zn', 'battery')}
    assert not p.eligible_pairs([old, new], set(), TODAY)
    assert not p.eligible_pairs([new], {('Co-Zn', 'battery')}, TODAY)
    for wrong in [row, dict(row, published='2028-01-04'), dict(row, published='2026-02-30')]:
        with pytest.raises(ValueError):
            p.eligible_pairs([wrong], set(), TODAY)


def test_overlap_and_p_value():
    pools = {('a','new'): ['X','Y'], ('a','sub'): ['X'], ('b','sub'): ['X']}
    assert p.unique_hits(pools, {('X','a'),('X','b'),('Q','b')}) == {('X','a'),('X','b')}
    assert p.monte_carlo_p(4, [1, 2, 3]) == 0.25
    assert p.monte_carlo_p(3, [3, 3, 4]) == 1
