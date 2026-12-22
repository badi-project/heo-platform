"""Integrity, grouped validation, and comparison of measured neighbours."""
from collections import Counter
from pathlib import Path
import sys
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import kit_optics as kit


def test_grids_and_headers():
    rows = kit.load()
    assert Counter(map(len,rows)) == {4:35, 5:21, 6:7, 7:1}
    assert len(kit.CONDITIONS) == 8
    # In S4 the PDF text baseline changes inside this row. Respect the x coordinates.
    r = rows[frozenset('La Sm Y Zr'.split())]
    assert [r[c] for c in kit.CONDITIONS] == [4.91,4.78,4.76,4.89,3.03,2.90,2.93,3.09]
    assert r['phase_700'] == 'multi'
    assert r['phase_900'] == 'Fm-3m'
    assert sum(r['phase_700']=='unknown' for r in rows.values()) == 1


def test_bad_data(tmp_path):
    text = kit.DATA.read_text()
    path = tmp_path / 'bad.csv'
    for broken in (text.replace('2.08','2.10',1), text.replace('3.25','nan',1),
                   text + text.splitlines()[1], text.rsplit('\n',2)[0]):
        path.write_text(broken)
        with pytest.raises(ValueError):
            kit.load(path)


def test_comparison():
    data = kit.load()
    parent = frozenset('Ce La Sm Y Zr'.split())
    rows = list(kit.moves(data,parent,'air_700_eV',True))
    assert all(r['initial_phase']=='Fm-3m' for r in rows)
    hit = next(r for r in rows if r['remove']=='Y' and r['add']=='Pr')
    assert hit['delta_eV'] == -1.30
    with pytest.raises(ValueError):
        list(kit.moves(data,parent,'Ar_700_eV',True))
    assert not list(kit.moves(data,frozenset(kit.IONS),'air_900_eV'))


def test_no_measurement_leakage():
    np = pytest.importorskip('numpy')
    rows = kit.load()
    y = np.array([[r[k] for k in kit.CONDITIONS] for r in rows.values()])
    ids = [i for i,s in enumerate(rows) if 'Pr' in s]
    first = kit.fit_predict(list(rows),y,ids)
    y[ids] = np.nan
    second = kit.fit_predict(list(rows),y,ids)
    for a,b in zip(first,second,strict=True):
        for k in a:
            assert np.isfinite(b[k]).all()
            np.testing.assert_array_equal(a[k],b[k])


def test_nested_radius_and_report():
    np = pytest.importorskip('numpy')
    data = kit.load()
    systems = list(data)
    y = np.array([[r[k] for k in kit.CONDITIONS] for r in data.values()])
    outer = kit.fit_predict(systems,y,[0])[0]
    residuals = [abs(kit.fit_predict(systems,y,[0,i])[1]['ridge']-y[i])
                 for i in range(1,len(data))]
    np.testing.assert_allclose(outer['radius'],np.quantile(residuals,.9,axis=0,method='higher'))
    assert kit.benchmark(data) == kit.REPORT.read_text(encoding='utf-8')


def test_long_format_matches_wide():
    import csv
    rows = kit.load()
    with kit.DATA.with_name('kit_cycles.csv').open(encoding='utf-8') as f:
        cycles = list(csv.DictReader(f))
    seen = set()
    for r in cycles:
        system = frozenset(r['system'].split('-'))
        pos = int(r['step'])-1
        assert r['doi'] == kit.DOI and 0 <= pos <= 3
        assert r['atmosphere'] == ('air','Ar','H2/Ar','air')[pos]
        assert r['source'] == {'700':'S4','900':'S5'}[r['temp_C']]
        field = f"{kit.STEPS[pos]}_{r['temp_C']}_eV"
        assert float(r['gap_eV']) == float(r['second_read_eV']) == rows[system][field]
        seen.add((system,field))
    assert len(seen) == len(cycles) == 512


def test_browser_comparisons():
    import json
    import shutil
    import subprocess
    html = (kit.ROOT/'app/kit_optics.html').read_text(encoding='utf-8')
    assert kit.DATA.read_text(encoding='utf-8') in html
    if not shutil.which('node'):
        pytest.skip('Node required to execute the offline page')
    script = html.split('<script>')[1].split('</script>')[0]
    stub = """
    const dom = {};
    const document = {getElementById(id) {
        return dom[id] ??= {selectedIndex:0, checked:false, setAttribute(){}};
    }};
    """
    exercise = """
    const tests = [];
    for (const p of rows) for (let j=0;j<8;j++){
        el('parent').value=p.key;
        el('temp').selectedIndex=Math.floor(j/4);
        el('step').selectedIndex=j%4;
        render();
        tests.push([p.key,j,compare(p,Math.floor(j/4),j,false)
                    .map(x=>[x.r.key,Number(x.delta.toFixed(2))]).sort()]);
    }
    el('parent').value='Ce-La-Sm-Y-Zr';
    el('temp').selectedIndex=0;
    el('step').selectedIndex=0;
    el('single').checked=true;
    render();
    if (el('single').disabled || el('results').innerHTML.includes('Plusieurs phases')) throw Error();
    el('results').onclick({target:{dataset:{key:'Ce-La-Pr-Sm-Zr'}}});
    if (el('value').textContent!=='2,06 eV') throw Error();
    console.log(JSON.stringify(tests));
    """
    result = subprocess.run(['node','-'], input=stub+script+exercise, text=True,
                            capture_output=True, check=True)
    data = kit.load()
    tests = json.loads(result.stdout)
    assert len(tests) == 512
    for name,j,actual in tests:
        moves = kit.moves(data,frozenset(name.split('-')),kit.CONDITIONS[j])
        assert actual == sorted([r['system'],r['delta_eV']] for r in moves)


def test_confirmed_nominal_ratios_only(tmp_path):
    p = tmp_path/'grid.csv'
    p.write_text('id,parts\nA,Ce20 Pr20 Sm20 Y20 Zr20\nB,Ce20 Pr10 Sm20 Y30 Zr20\nC,Ce20 Pr20 Sm20 Y20 Hf20\n')
    a,b,c = kit.check_candidates(kit.load(),p)
    assert a[2]['phase_700']=='multi' and a[2]['phase_900']=='Fm-3m'
    assert b[2] is None and c[2] is None and b[1] != c[1]


def test_apl_controls():
    import csv
    with kit.DATA.with_name('apl2020.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert len({r['system'] for r in rows}) == 1
    assert len(set((r['temp_C'], r['history']) for r in rows)) == len(rows) == 6
    vals = [float(r['direct_gap_eV']) for r in rows]
    assert max(vals)-min(vals) == pytest.approx(1.28)
