"""Short receiver demonstration. Source files contain only samples and dx.
The optional comparison with certified answers is performed after measurement.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np
from field import read, probe_grid

DATA = Path(__file__).resolve().parents[1]/'results'


def read_pair(q, dx, step=2, angles=48):
    if q.shape[:2] != (2, 2) or q.ndim != 3 or dx <= 0:
        raise ValueError('expected two arms and two stages')
    n = q.shape[-1]-1
    if step < 1 or n % (4*step):
        raise ValueError('incompatible step')
    m = n//(2*step)
    windows = [(0, m), (m, 2*m)]
    probes = probe_grid([-.5+1j, 1j, .5+1j], angles, [.20, .29])
    return np.array([[read(row[::step], step*dx, windows, probes)
                      for row in pair] for pair in q])


def report(v):
    a = v[0]-v[1]
    for j, name in enumerate(['launch', 'propagated']):
        print(name, 'C = %.8f  S = %.8f' % (a[j, 0, 3]-a[j, 1, 3],
                                             a[j, 0, 2]-a[j, 1, 0]))
        print('                right-moving   central    left-moving    intensity')
        for idx, arm in enumerate(['A', 'B']):
            for k, side in enumerate(['left ', 'right']):
                print(' ', arm, side, '  ', ' '.join('%12.8f' % x for x in v[idx, j, k]))


if __name__ == '__main__':
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('wave', type=Path)
    ap.add_argument('--compare', type=Path)
    ap.add_argument('--step', type=int, default=2)
    ap.add_argument('--angles', type=int, default=48)
    args = ap.parse_args()
    with np.load(args.wave) as f:
        if set(f.files) != {'q', 'dx'}:
            raise ValueError('use big_fields_*_0.npz')
        a = read_pair(f['q'], float(f['dx']), args.step, args.angles)
    report(a)
    if args.compare is not None:
        with open(args.compare) as f:
            b = np.asarray(json.load(f)['charges'])
        d = np.abs(a-b)
        print('Max deviations from certificate midpoints')
        print('population %.5g   intensity %.5g' % (d[..., :3].max(), d[..., 3].max()))

