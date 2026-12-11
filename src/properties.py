"""Small-data models for optical measurements, separate from publication labels."""
from collections import Counter
from itertools import combinations
from math import exp, fsum, isfinite
from pathlib import Path
from statistics import mean
import csv
import re

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'data/properties'
KIT = '10.1002/aenm.202204337'
KIT_SYSTEMS = {frozenset(c) for n in range(4, 8)
               for c in combinations('Ce La Pr Sm Tb Y Zr'.split(), n)}


def composition(parts):
    amounts = {}
    for token in parts.split():
        m = re.fullmatch(r'([A-Z][a-z]?)([0-9]+(?:\.[0-9]+)?)', token)
        if not m or m[1] in amounts or m[1] == 'O':
            raise ValueError(f'Invalid cation parts: {token}')
        v = float(m[2])
        if not isfinite(v) or v <= 0:
            raise ValueError(token)
        amounts[m[1]] = v
    if len(amounts) < 4:
        raise ValueError('At least four distinct cations required')
    total = fsum(amounts.values())
    return {e: amounts[e] / total for e in sorted(amounts)}


def measurements(name, elements, directory=BASE):
    rows = []
    seen = set()
    optical = name == 'optics'
    with (directory / (name + '.csv')).open(encoding='utf-8', newline='') as file:
        for r in csv.DictReader(file):
            if None in r or None in r.values() or r['sample'] in seen or not r['sample']:
                raise ValueError(f'Invalid or duplicate row: {r}')
            if not r['source'] or not r['doi'].startswith('10.') or not r['route']:
                raise ValueError('Missing provenance')
            seen.add(r['sample'])
            r['f'] = composition(r['parts'])
            if set(r['f']) - set(elements):
                raise ValueError('Unsupported cation')
            required = ['gap_eV'] if optical else ['Ms_emu_g','Hc_Oe']
            optional = ['a_A','bet_m2_g','mb30_pct','temp_C'] if optical else ['Tt_K']
            for k in required + optional:
                if k in optional and not r[k]:
                    r[k] = None
                    continue
                v = float(r[k])
                if (not isfinite(v) or v < 0 or (k == 'mb30_pct' and v > 100)
                        or (k in ('gap_eV','a_A','Tt_K') and not v)):
                    raise ValueError(f'Invalid {k} for {r["sample"]}')
                r[k] = v
            rows.append(r)
    return rows


def distance(a, b):
    return 0.5 * fsum(abs(a.get(e, 0) - b.get(e, 0)) for e in a.keys() | b.keys())


def signature(f):
    return tuple((e, round(f[e], 9)) for e in sorted(f))


def kernel(a, b):
    # Exponential kernel on cation fractions and two bounded redox proxies.
    dif = sum(abs(min(a.get(e, 0), .05) - min(b.get(e, 0), .05)) for e in ('Pr', 'Tb'))
    return exp(-distance(a, b) / .4 - dif / .05)


class Gap:
    """Kernel ridge with an unpenalized intercept and equal total weight per DOI."""
    def __init__(self, rows):
        if not rows:
            raise ValueError('Empty train set')
        self.f = [r['f'] for r in rows]
        counts = Counter(r['doi'] for r in rows)
        K = np.array([[kernel(a, b) for a in self.f] for b in self.f])
        y = np.array([r['gap_eV'] for r in rows])
        reg = np.diag([.025 * counts[r['doi']] for r in rows])
        weights = np.linalg.solve(K + reg, np.ones(len(rows)))
        self.mu = float(weights @ y / weights.sum())
        self.beta = np.linalg.solve(K + reg, y - self.mu)

    def __call__(self, f):
        return self.mu + float(np.dot(self.beta, [kernel(f, g) for g in self.f]))


def holdout(rows, doi):
    test = [r for r in rows if r['doi'] == doi]
    forbidden = {frozenset(r['f']) for r in test}
    train = [r for r in rows if r['doi'] != doi and frozenset(r['f']) not in forbidden]
    return train, test


def evaluate(rows):
    """Unseen paper + exclusion of shared systems, reporting every held-out sample."""
    folds, contrasts = [], []
    for doi in sorted({r['doi'] for r in rows}):
        train, test = holdout(rows, doi)
        fit = Gap(train)
        baseline = mean(r['gap_eV'] for r in train)
        for r in test:
            f = r['f']
            d = min(distance(f, t['f']) for t in train)
            neighbor = mean(t['gap_eV'] for t in train if distance(f,t['f']) <= d + 1e-10)
            has = lambda x: bool({'Pr','Tb'} & set(x))
            matches = [t['gap_eV'] for t in train if has(t['f']) == has(f)]
            folds.append(dict(sample=r['sample'], doi=doi, measured=r['gap_eV'],
                              prediction=fit(f), average=baseline, neighbor=neighbor,
                              pr_tb=mean(matches) if matches else baseline, distance=d))
        for a, b in combinations(test, 2):
            if any(a[k] != b[k] for k in ('route','temp_C','atmosphere')):
                continue
            # Compare one addition, deletion, exchange or dose change at a time.
            if max(len(a['f'].keys()-b['f'].keys()), len(b['f'].keys()-a['f'].keys())) > 1:
                continue
            if signature(a['f']) == signature(b['f']):
                continue
            actual = b['gap_eV'] - a['gap_eV']
            delta = fit(b['f']) - fit(a['f'])
            contrasts.append(dict(doi=doi, parent=a['sample'], variant=b['sample'],
                                  observed_delta_eV=actual, predicted_delta_eV=delta,
                                  correct_sign=int(actual * delta > 0) if abs(actual) > 1e-8 else 'tie'))
    return folds, contrasts


def macro_mae(folds, key):
    return mean(mean(abs(r[key] - r['measured']) for r in folds if r['doi'] == doi)
                for doi in sorted({r['doi'] for r in folds}))


def interpolate(rows, series, x):
    """Piecewise linear per published Pr series. Never extrapolate or pool protocols."""
    data = [r for r in rows if r['doi'] == series]
    def matrix(r):
        base = {e: v for e, v in r['f'].items() if e != 'Pr'}
        return (r['route'], r['temp_C'], r['atmosphere'],
                signature({e: v / fsum(base.values()) for e, v in base.items()}))
    if len({matrix(r) for r in data}) != 1:
        raise ValueError('Different matrices or treatments')
    pts = sorted((r['f'].get('Pr',0), r['gap_eV']) for r in data)
    if not isfinite(x) or len(pts) < 2 or len(set(p[0] for p in pts)) != len(pts):
        raise ValueError('Invalid or ambiguous series')
    for (a, u), (b, v) in zip(pts, pts[1:]):
        if a <= x <= b:
            return u + (v-u) * (x-a)/(b-a)
    raise ValueError('Outside measured interval')


def substitute(f, old, new, x):
    if old not in f or new in f or new == 'O' or not 0 < x <= f[old]:
        raise ValueError('Use a new element and a positive fraction within the parent budget')
    child = dict(f)
    child[old] -= x
    if child[old] < 1e-12:
        del child[old]
    child[new] = x
    return dict(sorted(child.items()))


def layers(items, objectives, limit=None):
    """Non-dominated fronts for minimisation, with explicit ties."""
    remaining = list(items)
    fronts = []
    while remaining and (limit is None or len(fronts) < limit):
        values = np.array([[r[k] for k in objectives] for r in remaining], dtype=float)
        if not np.isfinite(values).all():
            raise ValueError('Missing objective')
        front = [i for i, v in enumerate(values)
                 if not ((values <= v).all(axis=1) & (values < v).any(axis=1)).any()]
        fronts.append([remaining[i] for i in front])
        drop = set(front)
        remaining = [r for i, r in enumerate(remaining) if i not in drop]
    return fronts


def best_three(rows, key):
    """Expected lowest measured gap after up to 3 picks. Split ties uniformly."""
    cut = min(3, len(rows))
    score = lambda r: round(r[key], 9) if key else 0
    threshold = sorted(map(score, rows))[cut-1]
    fixed = [r['measured'] for r in rows if score(r) < threshold]
    tied = [r['measured'] for r in rows if score(r) == threshold]
    return mean(min(fixed + list(draw)) for draw in combinations(tied, cut - len(fixed)))


def dose_test(rows):
    output = []
    for doi in sorted({r['doi'] for r in rows if r['route'] in ('gel','citrate')}):
        group = sorted([r for r in rows if r['doi'] == doi], key=lambda r: r['f'].get('Pr', 0))
        for r in group[1:-1]:
            x = r['f']['Pr']
            value = interpolate([t for t in group if t != r], doi, x)
            output.append(dict(doi=doi, sample=r['sample'], x_Pr=x, measured=r['gap_eV'],
                               interpolation=value, error_eV=abs(value-r['gap_eV'])))
    return output


def element_test(rows):
    """Hold out all studies containing the element, even the undoped controls."""
    result = []
    for e in sorted(set().union(*(set(r['f']) for r in rows))):
        test = [r for r in rows if e in r['f']]
        excluded = {r['doi'] for r in test}
        train = [r for r in rows if r['doi'] not in excluded]
        if len({r['doi'] for r in train}) < 2:
            continue
        fit = Gap(train)
        baseline = mean(t['gap_eV'] for t in train)
        result.append(dict(cation=e, n_train=len(train), n_test=len(test),
                           gap_mae=mean(abs(fit(t['f']) - t['gap_eV']) for t in test),
                           mean_mae=mean(abs(baseline - t['gap_eV']) for t in test)))
    return result
