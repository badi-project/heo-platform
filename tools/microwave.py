"""Filter reported microwave reflection minima without extrapolation."""
import argparse
import csv
from math import isfinite
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data/properties/microwave.csv'


def select(path=DATA, low=0, high=None, max_mm=None, temperature=None):
    if (not isfinite(low) or low < 0 or
            any(x is not None and (not isfinite(x) or x <= 0)
                for x in (high, max_mm, temperature)) or high is not None and high < low):
        raise ValueError('Invalid frequency, thickness or temperature')
    with path.open(encoding='utf-8', newline='') as stream:
        for r in csv.DictReader(stream):
            if None in r or None in r.values() or not all(r[k].strip() for k in
                    ('sample','source','doi','matrix','parts')):
                raise ValueError('Incomplete provenance')
            for k in ('frequency_GHz','thickness_mm','wt_pct','EAB_GHz','RLmin_dB','temp_K'):
                if k == 'temp_K' and r[k] == '':
                    r[k] = None
                    continue
                v = float(r[k])
                if not isfinite(v) or (v >= 0 if k == 'RLmin_dB' else v <= 0):
                    raise ValueError(k)
                r[k] = v
            if r['wt_pct'] > 100:
                raise ValueError('Invalid mass percentage')
            if temperature is not None and r['temp_K'] != temperature:
                continue
            if max_mm is not None and r['thickness_mm'] > max_mm:
                continue
            if r['frequency_GHz'] >= low and (high is None or r['frequency_GHz'] <= high):
                yield r


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--low', type=float, default=0, help='GHz')
    parser.add_argument('--high', type=float, help='GHz')
    parser.add_argument('--max-mm', type=float)
    parser.add_argument('--temperature', type=float, help='K, strictly documented')
    try:
        results = list(select(**vars(parser.parse_args())))
    except ValueError as exc:
        parser.error(str(exc))
    print(len(results), 'références compatibles · minima publiés aux épaisseurs indiquées')
    for r in results:
        temp = str(r['temp_K'])+' K' if r['temp_K'] else 'température non précisée'
        print(f"{r['sample']} · {r['RLmin_dB']} dB à {r['frequency_GHz']} GHz · "
              f"{r['thickness_mm']} mm · bande {r['EAB_GHz']} GHz · {r['wt_pct']} % "
              f"en masse dans {r['matrix']} · {temp}")
