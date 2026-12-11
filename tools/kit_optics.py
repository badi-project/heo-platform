"""Reproduce the KIT optical benchmark or inspect measured neighbours of a system."""
import argparse
import csv
from itertools import combinations
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data/properties/kit2023.csv'
REPORT = ROOT / 'QC/kit_optics.md'
IONS = 'Ce La Pr Sm Tb Y Zr'.split()
STEPS = ['air', 'Ar', 'H2Ar', 'return_air']
CONDITIONS = [f'{s}_{t}_eV' for t in (700, 900) for s in STEPS]
DOI = '10.1002/aenm.202204337'


def load(path=DATA):
    expected = {c for n in range(4, 8) for c in combinations(IONS, n)}
    samples = {}
    with path.open(encoding='utf-8', newline='') as stream:
        for i, row in enumerate(csv.DictReader(stream), 1):
            system = tuple(row['system'].split('-'))
            raw = row['nominal']
            ions = re.findall('[A-Z][a-z]?', raw)
            if (None in row or system not in expected or ''.join(ions) != raw
                    or sorted(ions) != list(system) or len(ions) != int(row['n'])):
                raise ValueError(f'Identité ou doublon, ligne {i}')
            expected.remove(system)
            for t in (700, 900):
                if row[f'phase_{t}'] not in ('Fm-3m','Ia-3','multi','unknown'):
                    raise ValueError(f'Phase inconnue, ligne {i}')
                if row[f'S3_air{t}'] != row[f'air_{t}_eV']:
                    raise ValueError(f'Écart S3 / S4–S5, ligne {i}')
            for field in CONDITIONS:
                value = float(row[field])
                if not math.isfinite(value) or value <= 0:
                    raise ValueError(f'Gap invalide, ligne {i}')
                row[field] = value
            samples[frozenset(system)] = row
    if expected:
        raise ValueError(f'Systèmes manquants {expected}')
    return samples


def moves(data, parent, condition, single=False):
    """Compare measured nominal systems in the same column, never mix atmospheres."""
    if parent not in data or condition not in CONDITIONS:
        raise ValueError('Hors grille KIT')
    temp = condition.split('_')[-2]
    first = condition == f'air_{temp}_eV'
    if single and (not first or data[parent]['phase_'+temp] != 'Fm-3m'):
        raise ValueError('Filtre fluorite disponible en air initial avec parent Fm-3m seul')
    for child, row in data.items():
        new, gone = child-parent, parent-child
        if len(new) != 1 or len(gone) > 1 or len(child) < 5:
            continue
        if single and row['phase_'+temp] != 'Fm-3m':
            continue
        yield dict(system=row['system'], remove=''.join(gone), add=next(iter(new)),
                   gap_eV=row[condition], delta_eV=round(row[condition]-data[parent][condition], 2),
                   initial_phase=row['phase_'+temp])


def check_candidates(data, path):
    """Distinguish a known system from a nominally equimolar match."""
    with path.open(encoding='utf-8-sig', newline='') as stream:
        for r in csv.DictReader(stream):
            tokens = r['parts'].split()
            parts = {}
            for token in tokens:
                m = re.fullmatch(r'([A-Z][a-z]?)([0-9]+(?:[.][0-9]+)?)', token)
                if not m or m[1] in parts or float(m[2]) <= 0 or not math.isfinite(float(m[2])):
                    raise ValueError(f'Fraction invalide {token}')
                parts[m[1]] = float(m[2])
            if not parts:
                raise ValueError('Composition absente')
            row = data.get(frozenset(parts))
            if row is None:
                yield r['id'], 'hors grille', None
            elif len(set(parts.values())) != 1:
                yield r['id'], 'mêmes cations, proportions différentes', None
            else:
                yield r['id'], 'référence équimolaire', row


def inputs(systems):
    import numpy as np
    # Fixed binary descriptors. No measured phase or outcome enters X.
    return np.array([[int(e in s) for e in IONS] +
                     [int(a in s and b in s) for a,b in combinations(IONS, 2)] +
                     [int(bool(s & {'Pr','Tb'}))] for s in systems], dtype=float)


def fit_predict(systems, y, test):
    """Separate responses for all 8 columns. Calibration via internal PRESS residuals."""
    import numpy as np
    x = inputs(systems)
    ids = np.asarray(test, dtype=int)
    train = np.setdiff1d(np.arange(len(systems)), ids)
    z, v = x[train], y[train]
    mu = z.mean(axis=0)
    z = z - mu
    # Ridge with penalty 1, intercept unpenalised. H depends only on training X.
    transform = np.linalg.solve(z.T @ z + np.eye(z.shape[1]), z.T)
    hat = z @ transform + 1/len(train)
    resid = np.abs((v - hat @ v) / (1 - hat.diagonal()[:, None]))
    radius = np.quantile(resid, .90, axis=0, method='higher')
    ridge = (x[ids]-mu) @ transform @ v + v.mean(axis=0)
    output = []
    for pos, idx in enumerate(ids):
        key = systems[idx]
        sim = np.array([len(key & systems[j])/len(key | systems[j]) for j in train])
        mask = x[train, -1] == x[idx, -1]
        output.append(dict(ridge=ridge[pos], radius=radius, average=v.mean(axis=0),
                           neighbor=v[sim == sim.max()].mean(axis=0),
                           rule=v[mask].mean(axis=0) if mask.any() else v.mean(axis=0)))
    return output


def benchmark(data):
    import numpy as np
    systems = list(data)
    y = np.array([[row[c] for c in CONDITIONS] for row in data.values()])
    preds = [fit_predict(systems, y, [i])[0] for i in range(len(data))]
    errors = {k: np.abs(y - np.array([p[k] for p in preds]))
              for k in ('ridge','rule','neighbor','average')}
    widths = np.array([p['radius'] for p in preds])
    heo = np.array([len(s) >= 5 for s in systems])
    lines = ['# Gaps optiques selon le traitement thermique', '',
             f'[Kumbhakar et al.](https://doi.org/{DOI}) · [Données](../data/properties/kit2023.csv) · [Méthode](../docs/KIT.md)',
             '', 'Un système retiré à la fois avec ses huit mesures. Les 35 quaternaires participent à l’apprentissage.',
             'Les erreurs absolues moyennes et les demi-largeurs sont en eV. La couverture est observée sur les systèmes retirés.', '',
             '| Test | Ridge | Pr ou Tb | Voisin | Moyenne | Rayon moyen | Couverture |',
             '|---|---:|---:|---:|---:|---:|---:|']
    for label, ix in [('Tous', slice(None)), ('≥ 5 cations', heo)] + [
            (c[:-3], (heo, j)) for j,c in enumerate(CONDITIONS)]:
        vals = [v[ix].mean() for v in errors.values()] + [widths[ix].mean()]
        cover = np.mean(errors['ridge'][ix] <= widths[ix]+1e-10)
        lines.append(f'| {label} | ' + ' | '.join(f'{v:.3f}' for v in vals) + f' | {cover:.1%} |')
    lines += ['', '## Transfert à un cation absent des données d’apprentissage', '',
              'Chaque ligne exclut toutes les compositions contenant ce cation. Les tests se recoupent.',
              'Les erreurs portent sur les systèmes à cinq cations ou plus, toutes conditions réunies.', '',
              '| Cation | Systèmes testés | Ridge | Pr ou Tb | Voisin | Moyenne |',
              '|---|---:|---:|---:|---:|---:|']
    for atom in IONS:
        ids = [i for i,s in enumerate(systems) if atom in s]
        group = fit_predict(systems, y, ids)
        vals = [np.abs(y[ids] - np.array([p[k] for p in group]))[heo[ids]].mean() for k in errors]
        lines.append(f'| {atom} | {sum(heo[ids])} | ' + ' | '.join(f'{v:.3f}' for v in vals) + ' |')
    lines += ['', '## Écarts observés à composition nominale fixe', '',
              'Les écarts après retour à l’air comparent le dernier au premier traitement. Le seuil de 0,20 eV est descriptif.', '']
    for j,t in [(0,700),(4,900)]:
        dif = np.abs(y[heo,j+3]-y[heo,j])
        span = np.ptp(y[heo,j:j+4],axis=1)
        lines.append(f'- À {t} °C, amplitude médiane sur les quatre étapes de {np.median(span):.2f} eV. '
                     f'Écart absolu au retour supérieur à 0,20 eV pour {sum(dif > .2000001)}/{len(dif)} systèmes.')
    lines += ['', '## Comparaisons avec le parent Ce-La-Pr-Sm-Y', '',
              'Air initial, 700 °C. Le changement de phase peut expliquer une partie des différences.', '',
              '| Retrait | Ajout | Système | Phase initiale | Gap (eV) | Δ (eV) |',
              '|---|---|---|---|---:|---:|']
    parent = frozenset('Ce La Pr Sm Y'.split())
    for r in sorted(moves(data, parent, CONDITIONS[0]), key=lambda r:r['delta_eV']):
        lines.append(f"| {r['remove'] or '—'} | {r['add']} | {r['system']} | {r['initial_phase']} | "
                     f"{r['gap_eV']:.2f} | {r['delta_eV']:+.2f} |")
    lines += ['', 'Les résultats décrivent une publication et son protocole. Ils ne mesurent ni transfert entre laboratoires, ni activité photocatalytique.']
    return '\n'.join(lines)+'\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--check', action='store_true')
    mode.add_argument('--candidates', type=Path, help='CSV contenant id et parts')
    mode.add_argument('--parent', help='Exemple Ce-La-Pr-Sm-Y')
    parser.add_argument('--condition', choices=CONDITIONS, default=CONDITIONS[0])
    parser.add_argument('--single', action='store_true', help='Fluorite seule en air initial')
    args = parser.parse_args()
    data = load()
    if args.candidates:
        if args.single or args.condition != CONDITIONS[0]:
            parser.error('Les filtres sont réservés au mode --parent')
        for label, status, row in check_candidates(data, args.candidates):
            detail = '' if not row else ' · '.join(
                f"{t} °C air initial {row[f'air_{t}_eV']:.2f} eV ({row[f'phase_{t}']})"
                for t in (700,900))
            print(label, status, detail)
        return
    if args.parent:
        tokens = args.parent.split('-')
        key = frozenset(tokens)
        if len(tokens) != len(key) or key not in data:
            parser.error('Système hors grille ou cation répété')
        try:
            rows = sorted(moves(data,key,args.condition,args.single),key=lambda r:r['gap_eV'])
        except ValueError as exc:
            parser.error(str(exc))
        print(f"Mesures KIT · {args.condition} · parent {data[key]['system']} "
              f"{data[key][args.condition]:.2f} eV · {len(rows)} variantes")
        for r in rows:
            print(f"{r['remove'] or '∅'} → {r['add']}  {r['system']:<22} "
                  f"{r['gap_eV']:.2f} eV  Δ {r['delta_eV']:+.2f} eV  phase initiale {r['initial_phase']}")
        return
    if args.single or args.condition != CONDITIONS[0]:
        parser.error('Préciser --parent pour une comparaison')
    result = benchmark(data)
    if args.check:
        if result != REPORT.read_text(encoding='utf-8'):
            raise SystemExit('Rapport KIT à régénérer')
    else:
        REPORT.write_text(result, encoding='utf-8')
    print('KIT · 64 systèmes, 512 mesures, 128 concordances S3')


if __name__ == '__main__':
    main()
