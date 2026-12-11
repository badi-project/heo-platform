"""Formal-charge fluorite starting geometries. No fitted potential or relaxation."""
from functools import lru_cache
from itertools import product
from math import erfc, pi
from random import Random

import numpy as np

# Grid in quarters of the conventional cell, lengths expressed in units of a.
BOX = (2, 4, 5)
CATIONS = sorted(product(*(range(0, 4*n, 2) for n in BOX)))
CATIONS = [r for r in CATIONS if sum(r) % 4 == 0]
ANIONS = list(product(*(range(1, 4*n, 2) for n in BOX)))
GRID = np.array(CATIONS + ANIONS)
VALENCE = dict.fromkeys('La Eu Gd Sm Y Nd Ho Lu'.split(), 3)
VALENCE.update(Ce=4, Hf=4, Zr=4)


@lru_cache(maxsize=3)
def green(alpha=2.0):
    """Ewald potential times a on this periodic grid, neutral cell, tin-foil limit.

    Fold reciprocal vectors onto the FFT bins. Both Gaussian tails cut at 6.
    Includes the self correction, excludes the zero reciprocal vector.
    """
    size = tuple(4*n for n in BOX)
    axes = [np.arange(-m//2, m//2) / 4 for m in size]
    grid = np.array(np.meshgrid(*axes, indexing='ij'))
    real = np.zeros(size)
    shifts = [range(-int(6 / alpha / n + .5), int(6 / alpha / n + .5)+1) for n in BOX]
    for t in product(*shifts):
        r = np.sqrt(sum((x + a*n)**2 for x, a, n in zip(grid, t, BOX)))
        take = (r > 0) & (r <= 6 / alpha)
        real[take] += [erfc(alpha*d)/d for d in r[take]]
    real = np.fft.ifftshift(real)
    real[0, 0, 0] -= 2*alpha/np.sqrt(pi)
    cut = np.ceil(6*alpha*np.array(BOX)/pi).astype(int)
    h = np.array(np.meshgrid(*(np.arange(-m, m+1) for m in cut), indexing='ij'))
    k2 = sum((2*pi*x/n)**2 for x, n in zip(h, BOX))
    take = (k2 > 0) & (k2 <= (12*alpha)**2)
    k2 = k2[take]
    reciprocal = np.zeros(size)
    np.add.at(reciprocal, tuple(x[take] % n for x, n in zip(h, size)),
              (4*pi/np.prod(BOX)) * np.exp(-k2/(4*alpha**2))/k2)
    return real + np.fft.fftn(reciprocal).real - pi/(alpha**2*np.prod(BOX))


@lru_cache(maxsize=1)
def interaction():
    return green()[tuple((GRID[:, None] - GRID[None, :]).transpose(2, 0, 1))]


def cell(f, mixed, seed):
    """Keep cation disorder fixed for both Pr/Tb valence assumptions."""
    val = dict(VALENCE, Pr=mixed, Tb=mixed)
    count = {e: len(CATIONS)*v for e, v in f.items()}
    if mixed not in (3, 4) or not set(f) <= val.keys() or any(
            n <= 0 or abs(round(n)-n) > 1e-9 for n in count.values()):
        raise ValueError('Unsupported valence, cation or fraction')
    names = [e for e in sorted(f) for _ in range(round(count[e]))]
    net = sum(val[e] for e in names)
    if len(names) != len(CATIONS) or net % 2:
        raise ValueError('No neutral integer cell')
    ions = ['O'] * (net//2) + ['X'] * (len(ANIONS) - net//2)
    rng = Random(seed)
    rng.shuffle(names)
    rng.shuffle(ions)
    names += ions
    val.update(O=-2, X=0)
    return names, np.array([val[e] for e in names], dtype=float)


def arrange(f, mixed, seed):
    """At most 12 downhill oxygen-vacancy swaps at fixed cation disorder.

    Dimensionless energy per cation, for within-cell comparison only.
    """
    names, q = cell(f, mixed, seed)
    n = len(CATIONS)
    g = interaction()
    proposed = q.copy()
    v = np.einsum('ij,j->i', g, q)
    for _ in range(12):
        empty = np.flatnonzero(proposed == 0)
        if not len(empty):
            break
        occupied = np.flatnonzero(proposed == -2)
        # Move O from i to j, so dq_i = +2 and dq_j = -2.
        delta = 2*(v[occupied, None] - v[empty]) + 4*(g[0, 0] - g[np.ix_(occupied, empty)])
        ix, jx = np.unravel_index(np.argmin(delta.round(9)), delta.shape)
        if delta[ix, jx] >= -1e-8:
            break
        i, j = occupied[ix], empty[jx]
        proposed[i], proposed[j] = 0, -2
        v += 2*(g[:, i]-g[:, j])
    change = float(.5*np.einsum('i,ij,j->', proposed-q, g, proposed+q)) / n
    names[n:] = ['X' if v == 0 else 'O' for v in proposed[n:]]
    return names, change


def xyz(names, a):
    box = ' '.join(f'{x:.8f}' for x in np.diag(np.array(BOX)*a).flat)
    lines = [str(len(names)-names.count('X')),
             f'Lattice="{box}" Properties=species:S:1:pos:R:3 pbc="T T T"']
    for e, r in zip(names, GRID * (a/4)):
        if e != 'X':
            lines.append(e + ' ' + ' '.join(f'{v:.8f}' for v in r))
    return '\n'.join(lines) + '\n'
