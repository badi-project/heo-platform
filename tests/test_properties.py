from pathlib import Path
from itertools import combinations
from math import fsum
import csv
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'tools'))
import discover as d
import properties as p
import fluorite_cell as fc


@pytest.fixture(scope='module')
def data():
    return p.measurements('optics', d.Predictor().elements)


def test_provenance_and_controls(data):
    assert len(data) == 20 and len({r['doi'] for r in data}) == 6
    by_id = {r['sample']: r for r in data}
    assert by_id['air']['f'] == by_id['vac']['f']
    assert by_id['air']['gap_eV'] != by_id['vac']['gap_eV']
    assert by_id['Pr40']['gap_eV'] == by_id['Pr50']['gap_eV']
    assert by_id['Pr50']['mb30_pct']-by_id['Pr40']['mb30_pct'] == pytest.approx(40.26)
    assert len(p.KIT_SYSTEMS) == 64
    assert sum(len(g)==4 for g in p.KIT_SYSTEMS) == 35
    for r in data:
        assert fsum(r['f'].values()) == pytest.approx(1)
        if r['doi'] == p.KIT:
            assert frozenset(r['f']) in p.KIT_SYSTEMS


@pytest.mark.parametrize('parts', ['Ce1 Ce2 Gd3 La4 Y1', 'Ce1 Gd1 La1 O2', 'Ce0 Gd1 La1 Y1', 'Ce1 Gd1 La1 Y-2'])
def test_invalid(parts):
    with pytest.raises(ValueError):
        p.composition(parts)


def test_exclusion(data):
    duplicate = dict(data[0], doi='other', f=dict(data[0]['f'], Ce=.24, La=.16))
    train, test = p.holdout(data+[duplicate], data[0]['doi'])
    assert duplicate not in train and duplicate not in test
    assert not {r['doi'] for r in train} & {r['doi'] for r in test}
    assert not {frozenset(r['f']) for r in train} & {frozenset(r['f']) for r in test}
    fit = p.Gap(train)
    same = p.Gap(train*2)
    assert fit(test[0]['f']) == pytest.approx(same(test[0]['f']))


def test_interpolation(data):
    doi = '10.3390/gels11020117'
    assert p.interpolate(data, doi, .035) == pytest.approx(2.29)
    for x in (-.1, .16, float('nan')):
        with pytest.raises(ValueError):
            p.interpolate(data, doi, x)
    for series in [p.KIT, data[0]['doi']]:
        with pytest.raises(ValueError):
            p.interpolate(data, series, .2)
    assert len(p.dose_test(data)) == 7


def test_pareto_and_budget():
    rows = [dict(a=a, b=b) for a,b in [(1,2), (2,1), (2,2), (1,2)]]
    assert p.layers(rows, ['a','b']) == [[rows[0],rows[1],rows[3]], [rows[2]]]
    samples = [dict(measured=x, score=1) for x in [2,3,4,5]]
    expected = sum(min(x) for x in combinations([2,3,4,5], 3))/4
    assert p.best_three(samples, 'score') == expected
    assert p.best_three(samples[::-1], 'score') == expected


def test_ewald_madelung_and_convergence():
    g = fc.green()
    np.testing.assert_allclose(g, fc.green(2.5), atol=1e-11, rtol=0)
    q = np.zeros_like(g)
    shape = q[::2, ::2, ::2].shape
    q[::2, ::2, ::2] = 1-2*(np.indices(shape).sum(axis=0) % 2)
    assert -.5*np.sum(q*g) == pytest.approx(1.747564594633, abs=1e-10)


@pytest.mark.parametrize('mixed', [3, 4])
def test_geometry(mixed):
    f = p.composition('Ce2 Gd2 Pr2 Zr2 Hf1 Tb1')
    initial, q = fc.cell(f, mixed, 7)
    names, delta = fc.arrange(f, mixed, 7)
    assert sorted(initial) == sorted(names)
    assert names[:160] == initial[:160]
    assert q.sum() == 0
    final = q.copy()
    final[160:] = [-2 if e == 'O' else 0 for e in names[160:]]
    energy = lambda x: x @ fc.interaction() @ x / 320
    assert delta == pytest.approx(energy(final)-energy(q))
    assert delta < 0
    lines = fc.xyz(names,5.33).splitlines()
    assert int(lines[0]) == len(lines)-2 and not any(x.startswith('X ') for x in lines)
    with pytest.raises(ValueError):
        fc.cell(p.composition('Ce1 Gd1 Y1 Pr4'), mixed, 7)


def test_discovery_regeneration(data):
    for path, content in d.build().items():
        assert (ROOT/path).read_bytes() == content.encode(), path
    def read(name):
        with (p.BASE/name).open(encoding='utf-8') as file:
            return list(csv.DictReader(file))
    chosen = read('candidates.csv')
    assert len(chosen) == len({frozenset(p.composition(r['parts'])) for r in chosen}) == 10
    parents = {r['sample']: r['f'] for r in data + d.kit.load()}
    for r in chosen:
        child = p.composition(r['parts'])
        assert len(child) >= 5 and r['structural_domain'] == 'True'
        assert child == pytest.approx(p.substitute(parents[r['parent']],r['remove'],r['add'],float(r['x'])))
        assert p.signature(child) not in {p.signature(f) for f in parents.values()}
    assert [r['sample'] for r in read('magnetic_check.csv') if r['measurement']=='300K'] == ['RFS-Fe','RFS-Mg']
    assert len(read('pilot.csv')) == 9


def test_kit_sequences(tmp_path):
    import validate_kit as kit
    rows = kit.load()
    assert len(rows) == 512 and len(kit.initial(rows)) == 21
    assert len({r['sample'] for r in rows}) == len(rows)
    f = p.composition('La1 Sm1 Y1 Zr1')
    assert [r['gap_eV'] for r in rows if r['f'] == f] == [4.91,4.78,4.76,4.89,3.03,2.90,2.93,3.09]
    raw = (p.BASE/'kit2023.csv').read_text()
    for bad in [raw.rsplit('\n',2)[0], raw + raw.splitlines()[1], raw.replace('2.08','2.09',1)]:
        path = tmp_path/'bad.csv'
        path.write_text(bad)
        with pytest.raises(ValueError):
            kit.load(path)


def test_magnesium_is_not_imputed():
    with (p.BASE/'magnesium.csv').open() as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 5
    for row in rows:
        f = p.composition(row['parts'])
        assert 3*f.get('Mg', 0) == pytest.approx(float(row['Mg_per_O4']))
        assert 3*(f.get('Mg', 0)+f['Fe']) == pytest.approx(2.2)
    assert all(not row['Ms_emu_g'] and not row['Hc_Oe'] for row in rows[1:-1])


def test_no_kit_duplicates_or_unknown_phases():
    with (p.BASE/'holdout.csv').open() as file:
        rows = list(csv.DictReader(file))
    subset = {r['sample'] for r in rows if r['doi'] == p.KIT}
    assert subset == {r['sample'] for r in d.kit.initial(d.kit.load())}
    assert len(rows) == 35 and len({r['doi'] for r in rows}) == 5
    assert not {'CGHPZ','vac'} & {r['sample'] for r in rows}
