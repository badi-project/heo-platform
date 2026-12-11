"""Recompute the optical benchmarks and a small, falsifiable experiment portfolio."""
import argparse
from collections import Counter
import csv
from io import StringIO
from math import isfinite
from pathlib import Path
from statistics import mean
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
import properties as prop
import validate_kit as kit
from predict import Predictor
from fluorite_cell import arrange, xyz

DATA = Path('data/properties')
STUDIES = ('HEO-0', 'Pr20', 'KIT-CeLaSmYZr-700-air')
SEEDS = (7, 31, 83)


def table(rows):
    stream = StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k: f'{v:.5f}' if isinstance(v, float) else v for k, v in row.items()})
    return stream.getvalue()


def describe(p, f):
    result = p.predict(f, pattern=False)
    return dict(family=result['family'], p_family=result['probability'],
                structural_domain=result['in_domain'], ad=result['ad_distance'],
                n_database=result['known_entries'], kit_system=frozenset(f) in prop.KIT_SYSTEMS,
                a_A=result['lattice']['a'])


def screen(p, training, data, target):
    model = prop.Gap(training)
    fits = {d: prop.Gap(prop.holdout(training, d)[0]) for d in sorted({r['doi'] for r in training})}
    samples = {r['sample']: r for r in data}
    observed = {prop.signature(r['f']) for r in data}
    elements = sorted(set().union(*(r['f'].keys() for r in training)))
    result = []
    counted = Counter()
    for label in STUDIES:
        parent = samples[label]
        f = parent['f']
        for old in sorted(f):
            for new in elements:
                if new in f:
                    continue
                for x in (.025, .05, .10, .15, .20):
                    counted['grid'] += 1
                    child = prop.substitute(f, old, new, x)
                    if prop.signature(child) in observed:
                        counted['measured'] += 1
                        continue
                    info = describe(p, child)
                    if not (info['structural_domain'] and info['family'] == 'fluorite'
                            and info['p_family'] >= .8):
                        counted['structure'] += 1
                        continue
                    d, closest = min((round(prop.distance(t['f'], child), 10), t['sample'])
                                     for t in training)
                    if d > .25:
                        counted['far'] += 1
                        continue
                    gap = model(child)
                    values = [fit(child) for fit in fits.values()]
                    deltas = [fit(child)-fit(f) for fit in fits.values()]
                    reference = fits[parent['doi']]
                    parts = ' '.join(f'{e}{v*100:g}' for e, v in child.items())
                    result.append(dict(parent=label, remove=old, add=new, x=x, parts=parts,
                                       nearest=closest, distance=d, gap_eV=gap,
                                       delta_eV=gap-model(f), sensitivity_min=min(values),
                                       sensitivity_max=max(values), delta_min=min(deltas),
                                       delta_max=max(deltas), delta_without_parent=reference(child)-reference(f),
                                       target_loss=round(abs(gap-target), 8),
                                       spread=round(max(values)-min(values), 8), **info))
    return result, counted


def select(rows, budget):
    """Pareto layers followed by diversity constraints. No duplicate system."""
    used, chosen = set(), []
    parents, additions = Counter(), Counter()
    for i, front in enumerate(prop.layers(rows, ['target_loss', 'spread', 'distance']), 1):
        for r in sorted(front, key=lambda r: (r['target_loss'], r['spread'], r['parts'])):
            system = frozenset(prop.composition(r['parts']))
            # Keep a nominal tetravalent host and a modest optical target window.
            if not system & {'Ce','Zr'} or r['target_loss'] > .30:
                continue
            if system in used or parents[r['parent']] >= 4 or additions[r['add']] >= 4:
                continue
            used.add(system)
            parents[r['parent']] += 1
            additions[r['add']] += 1
            chosen.append(dict(id=f'F{1+len(chosen):02}', front=i, **r))
            if len(chosen) == budget:
                return chosen
    return chosen


def pilot(p, data):
    parent = next(t for t in data if t['sample'] == 'CGHPZ')
    rows = []
    for e in ('Tb', 'Ho', 'Lu'):
        for x in (.05, .10, .20):
            f = prop.substitute(parent['f'], 'Hf', e, x)
            rows.append(dict(id=f'{e}-{round(x*100)}', parent='CGHPZ', x=x,
                             parts=' '.join(f'{c}{v*100:g}' for c, v in f.items()),
                             optical_status='abstain', **describe(p, f)))
    return rows


def magnesium_series(p, magnet):
    """Exchange Fe for Mg along the nominal 0.2 site fraction, at fixed O4."""
    ends = {r['sample']: r for r in magnet if r['measurement'] == '300K'}
    rows = []
    for i in range(5):
        # Integer parts per 20 formula units. No claim about site occupation.
        parts = f'Mn4 Co4 Ni4 Cu4 Fe{44-i}' + (f' Mg{i}' if i else '')
        f = prop.composition(parts)
        label = {0:'RFS-Fe', 4:'RFS-Mg'}.get(i)
        r = ends[label] if label else {}
        if label and prop.signature(f) != prop.signature(prop.composition(r['parts'])):
            raise ValueError('Magnetic endpoint mismatch')
        rows.append(dict(sample=label or f'Mg-{i*5}', Mg_per_O4=i/20, parts=parts,
                         status='measured_300K' if label else 'hypothesis',
                         Ms_emu_g=r.get('Ms_emu_g'), Hc_Oe=r.get('Hc_Oe'), **describe(p,f)))
    return rows


def geometries(rows, export):
    summaries, files = [], {}
    for r in rows:
        if r['family'] != 'fluorite':
            continue
        f = prop.composition(r['parts'])
        for val in ((3, 4) if set(f) & {'Pr','Tb'} else (3,)):
            differences = []
            for seed in SEEDS:
                names, change = arrange(f, val, seed)
                differences.append(change)
                if export:
                    files[Path('cells') / f"{r['id']}-v{val}-s{seed}.xyz"] = xyz(names, r['a_A'])
            summaries.append(dict(id=r['id'], Pr_Tb_valence=val if set(f) & {'Pr','Tb'} else '',
                                  cations=160, oxygen=names.count('O'), vacancies=names.count('X'),
                                  delta=names.count('X')/160, **{f'dE_s{s}': v for s, v in zip(SEEDS,differences)}))
    return summaries, files


def report(training, folds, pairs, doses, candidates, counts, selected, target, magnet):
    lines = ['# Criblage expérimental des fluorites et des spinelles', '',
             'Rapport produit par `python tools/discover.py`. [Méthode et limites](../docs/DECOUVERTE.md).', '',
             '## Transfert du gap optique', '',
             f"{len(training)} points de {len(set(r['doi'] for r in training))} publications. Chaque test retire un DOI et tous ses systèmes cationiques.",
             'Erreur absolue moyenne par étude puis moyenne des études, en eV.', '',
             '| Estimateur | Erreur |', '|---|---:|']
    methods = [('prediction','Régression à noyau'), ('average','Moyenne'),
               ('neighbor','Plus proche voisin'), ('pr_tb','Présence de Pr ou Tb')]
    for k, label in methods:
        lines.append(f'| {label} | {prop.macro_mae(folds,k):.3f} |')
    signs = Counter(r['correct_sign'] for r in pairs)
    lines.extend(['', 'Le modèle de dose reste exploratoire. Le repère Pr/Tb obtient ici la plus faible erreur moyenne.',
                  f"Sens du changement retrouvé pour {signs[1]}/{signs[0]+signs[1]} contrastes non nuls ({signs['tie']} égalités mesurées).",
                  'Les paires partagent des échantillons et les très petits écarts peuvent être du bruit.',
                  '', '### Budget de trois essais', '',
                  'Plus petit gap mesuré parmi trois choix, sur les seules séries de plus de trois points. Les égalités sont moyennées sur tous les tirages. Une valeur basse est favorable ici uniquement.', '',
                  '| DOI | Noyau | Moyenne | Voisin | Pr/Tb | Hasard | Minimum possible |', '|---|---:|---:|---:|---:|---:|---:|'])
    for doi in sorted({r['doi'] for r in folds}):
        group = [r for r in folds if r['doi'] == doi]
        if len(group) > 3:
            values = [prop.best_three(group, k) for k, _ in methods] + [prop.best_three(group,None),min(r['measured'] for r in group)]
            lines.append(f'| {doi} | ' + ' | '.join(f'{v:.3f}' for v in values) + ' |')
    lines.extend(['', '### Teneur en Pr dans une matrice déjà mesurée', ''])
    for doi in sorted({r['doi'] for r in doses}):
        err = [r['error_eV'] for r in doses if r['doi'] == doi]
        lines.append(f'- {doi} — erreur moyenne {mean(err):.3f} eV sur {len(err)} points intérieurs retirés un à un.')
    lines.extend(['', '## Hypothèses à comparer aux parents', '',
                  f"{counts['grid']} substitutions, {counts['measured']} déjà mesurées dans le corpus, {counts['structure']} écartées par le filtre structural et {counts['far']} par la distance optique. {len(candidates)} essais admissibles avant diversification.",
                  f"Cible de travail {target:.2f} eV. Le portefeuille retient au plus dix variantes avec Ce ou Zr à moins de 0,30 eV de la cible. Les bornes indiquent la sensibilité du gap au retrait de chaque étude. Elles ne couvrent pas toutes les erreurs possibles.",
                  '', '| ID | Parent | Remplacement en % des cations | Gap calculé (eV) | Bornes (eV) | Δ calculé (eV) | Système repéré¹ |',
                  '|---|---|---|---:|---|---:|---|'])
    for r in selected:
        seen = 'oui' if r['n_database'] or r['kit_system'] else 'inconnu'
        lines.append(f"| {r['id']} | {r['parent']} | {r['remove']} → {r['add']} ({100*r['x']:g} %) | {r['gap_eV']:.2f} | {r['sensitivity_min']:.2f} à {r['sensitivity_max']:.2f} | {r['delta_eV']:+.2f} | {seen} |")
    lines.extend(['', '¹ Mêmes éléments dans la base structurale ou la grille KIT, indépendamment des proportions. Aucune revendication de nouveauté, de monophasage ou de gain photocatalytique.',
                  '', 'Les variantes [Tb, Ho et Lu du pilote](../data/properties/pilot.csv) sont séparées. Le modèle optique s’abstient pour ces substitutions.',
                  '', '## Noyaux magnétiques à 300 K', '',
                  '| Référence | Ms (emu/g) | Hc (Oe) | Famille estimée |', '|---|---:|---:|---|'])
    for r in magnet:
        if r['measurement'] == '300K':
            lines.append(f"| {r['sample']} | {r['Ms_emu_g']:g} | {r['Hc_Oe']:g} | {r['family']} |")
    lines.extend(['', 'Les deux références présentent un compromis entre aimantation et coercivité. Les pertes, la perméabilité et la réponse en fréquence restent à mesurer. Aucune régression magnétique à ce stade.'])
    lines.extend(['', 'La [série proposée](../data/properties/magnesium.csv) remplace progressivement Fe par Mg. Les trois lots intermédiaires ne portent aucune valeur magnétique imputée.'])
    return '\n'.join(lines)+'\n'


def build(target=2.1, export=False):
    p = Predictor()
    data = prop.measurements('optics', p.elements)
    cycles = kit.load()
    train = [r for r in data if r['doi'] != prop.KIT and r['sample'] not in ('vac','CGHPZ')]
    train += kit.initial(cycles)
    data += cycles
    folds, pairs = prop.evaluate(train)
    doses = prop.dose_test(train)
    candidates, counts = screen(p, train, data, target)
    chosen = select(candidates, 10)
    if not chosen:
        raise ValueError('No eligible proposal within 0.30 eV of target')
    probes = pilot(p, data)
    magnet = []
    for r in prop.measurements('magnets', p.elements):
        f = r.pop('f')
        magnet.append(dict(**r, **describe(p,f)))
    controls = []
    for label in (*STUDIES, 'CGHPZ', 'HEO-3'):
        ref = next(r for r in data if r['sample'] == label)
        controls.append(dict(id=label, parts=ref['parts'], measured_gap_eV=ref['gap_eV'],
                             **describe(p, ref['f'])))
    cells, files = geometries(chosen + probes + [r for r in controls if r['id'] != 'HEO-3'], export)
    for name, rows in [('holdout', folds), ('contrasts', pairs), ('dose', doses),
                       ('elements', prop.element_test(train)), ('candidates', chosen),
                       ('pilot', probes), ('controls', controls), ('cells', cells), ('magnetic_check', magnet),
                       ('magnesium', magnesium_series(p, magnet))]:
        files[DATA / (name+'.csv')] = table(rows)
    files[Path('QC/discovery.md')] = report(train, folds, pairs, doses, candidates,
                                            counts, chosen, target, magnet)
    if export:
        files[DATA / 'grid.csv'] = table(candidates)
        for name in (DATA/'optics.csv', DATA/'magnets.csv', DATA/'kit2023.csv', Path('docs/DECOUVERTE.md')):
            files[name] = (ROOT / name).read_text(encoding='utf-8')
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--target', type=float, default=2.1, help='Exploratory optical target in eV')
    option = parser.add_mutually_exclusive_group()
    option.add_argument('--check', action='store_true')
    option.add_argument('--out', type=Path, help='New directory including all accepted rows and starting XYZs')
    args = parser.parse_args()
    if not isfinite(args.target) or args.target <= 0 or (args.target != 2.1 and not args.out):
        parser.error('Use a positive finite target and --out for custom searches')
    dest = args.out or ROOT
    try:
        files = build(args.target, bool(args.out))
    except ValueError as err:
        parser.error(str(err))
    if args.out:
        dest.mkdir(parents=True, exist_ok=False)
    for name, content in files.items():
        path = dest / name
        if args.check:
            if not path.is_file() or path.read_bytes() != content.encode():
                raise SystemExit(f'Outdated output: {name}')
        else:
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(content.encode())
    print('OK', len(files), 'files')


if __name__ == '__main__':
    main()
