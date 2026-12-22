"""Load Kumbhakar et al., supporting tables S3 to S5. Never pool cycle steps."""
import csv
from math import isfinite
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from properties import KIT, BASE, KIT_SYSTEMS, composition


def load(path=BASE/'kit2023.csv'):
    seen = set()
    output = []
    with path.open(encoding='utf-8', newline='') as f:
        for r in csv.DictReader(f):
            system = frozenset(r['system'].split('-'))
            names = re.findall('[A-Z][a-z]?', r['nominal'])
            if (None in r or None in r.values() or system in seen or system not in KIT_SYSTEMS
                    or len(system) != int(r['n']) or '-'.join(sorted(system)) != r['system']
                    or ''.join(names) != r['nominal'] or sorted(names) != sorted(system)):
                raise ValueError(f"Invalid KIT composition {r}")
            seen.add(system)
            parts = ' '.join(e+'1' for e in sorted(system))
            for temp, table in [(700,'S4'), (900,'S5')]:
                phase = r[f'phase_{temp}']
                if phase not in ('Fm-3m','Ia-3','multi','unknown'):
                    raise ValueError(phase)
                for gas in ('air','Ar','H2Ar','return_air'):
                    value = float(r[f'{gas}_{temp}_eV'])
                    if not isfinite(value) or value <= 0:
                        raise ValueError('Invalid gap')
                    if gas == 'air' and value != float(r[f'S3_air{temp}']):
                        raise ValueError('Disagreement with Table S3')
                    output.append(dict(doi=KIT, sample=f"KIT-{r['nominal']}-{temp}-{gas}",
                                       source=table, route='coprecipitation', temp_C=temp,
                                       atmosphere=gas, parts=parts, f=composition(parts),
                                       initial_phase=phase, gap_eV=value))
    if seen != KIT_SYSTEMS:
        raise ValueError('Incomplete grid')
    return output


def initial(rows):
    return [r for r in rows if r['temp_C'] == 700 and r['atmosphere'] == 'air'
            and r['initial_phase'] == 'Fm-3m' and len(r['f']) >= 5]


if __name__ == '__main__':
    rows = load()
    print(len(rows), 'cycle observations,', len(initial(rows)), 'in cross-study benchmark')
