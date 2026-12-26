"""Produce the two uniform gap scans for the revision, saving the phases for offline fits.

Run with 'review' for the grids in the referee examples, including the
dephasing test, or 'fine' for the finer, matched-T2 classification study.
Only the two symmetry lines of the four-band model are used here.
"""
import argparse
import json
import time
import zipfile

import numpy as np

from line_sbe import batched, setting
from paths import DATA_DIR, BIN_DIR
from run_low_field import MILLI_AU, WAVELENGTHS

# Gap offsets in eV. Every grid includes the known reference exactly.
LEVELS = {
    "review": dict(nk=64, spc=128, step_meV=10, t2=[2.0, 1.8, 2.2]),
    "fine": dict(nk=256, spc=256, step_meV=10, t2=[2.0]),
}


def settings():
    """Use the original inputs, before resolving or selecting any fits."""
    points = []
    for tag, name in [('MgO_phi0', 'suite1a_phi0'), ('MgO_phi45', 'suite1b_phi45'),
                      ('ablation_Eg_d', 'suite2_ablation')]:
        for old in json.loads((DATA_DIR / (name + '.json')).read_text()):
            r = setting(old['lam_nm'], old['phi_deg'], old['F0'], old['eg0_ev'], old['vsp_ev'])
            assert all(r[k] == old[k] for k in r)
            points.append(dict(r, tag=tag, added=False))
    points += [dict(setting(lam, 45, i/1000), tag='MgO_phi45', added=True)
               for lam in WAVELENGTHS for i in MILLI_AU]
    assert len(set(key(r) for r in points)) == len(points)
    return sorted(points, key=lambda r: (r['tag'].startswith('ablation'), -r['phi_deg'],
                  r['lam_nm'], r['eg0_ev'], r['vsp_ev'], r['F0']))


def key(r):
    return (r['phi_deg'], r['lam_nm'], r['F0'], r['eg0_ev'], r['vsp_ev'])


def shifts(step_meV):
    assert 400 % step_meV == 0
    return np.arange(-400, 801, step_meV)/1000.


def simulate(r, level):
    c = LEVELS[level]
    offsets = shifts(c['step_meV'])
    times = c['t2']
    pop, m = batched(r, np.tile(offsets, len(times)), np.repeat(times, len(offsets)),
                     nk=c['nk'], spc=c['spc'])
    n = len(offsets)
    i0 = int(np.argmin(abs(offsets)))
    # Data are all at 2 fs. The undressed observation is literally the zero-shift template.
    obs = m[[0, 1, 2, 3+i0]]
    phase = m[3:, :, 3].reshape(len(times), n, -1)
    assert np.all(np.isfinite(phase)) and np.all(np.isfinite(obs)) and np.isfinite(pop)
    return dict(pop=np.array(pop), obs=obs, phase=phase)


def run(level, resume=False):
    points = settings()
    t0 = time.monotonic()
    parts = BIN_DIR / ('parts_' + level)
    parts.mkdir(exist_ok=True, parents=True)
    target = DATA_DIR / ('phases_' + level + '.npz')
    meta = json.dumps(dict(config=LEVELS[level], points=points), sort_keys=True)
    with zipfile.ZipFile(target.with_suffix('.part'), 'w', zipfile.ZIP_DEFLATED) as z:
        # An NPZ is a zip of NPY arrays. Write incrementally for low memory usage.
        with z.open('metadata.npy', 'w') as f:
            np.lib.format.write_array(f, np.array(meta), allow_pickle=False)
        for i, r in enumerate(points):
            path = parts / f'{i:03}.npz'
            if not (resume and path.exists()):
                data = simulate(r, level)
                np.savez(path, **data, config=json.dumps([r, LEVELS[level]], sort_keys=True))
            with np.load(path, allow_pickle=False) as a:
                assert json.loads(str(a['config'])) == [r, LEVELS[level]]
                for field in ('pop', 'obs', 'phase'):
                    with z.open(f'{field}_{i:03}.npy', 'w') as f:
                        np.lib.format.write_array(f, a[field], allow_pickle=False)
            print(level, i+1, '/', len(points), key(r), f'{time.monotonic()-t0:.1f}s', flush=True)
    target.with_suffix('.part').replace(target)
    for i in range(len(points)):
        (parts / f'{i:03}.npz').unlink()
    parts.rmdir()


def records(level):
    """Yield each input, final population, four observation tables and template phases.

    obs has shape (4, n_q, 4) with [full, adiabatic, interband, undressed]
    and columns [q, A, B, Phi]. phase is indexed by (T2, offset, q).
    """
    with np.load(DATA_DIR / ('phases_' + level + '.npz'), allow_pickle=False) as a:
        meta = json.loads(str(a['metadata']))
        assert meta['config'] == LEVELS[level]
        assert meta['points'] == settings()
        for i, r in enumerate(meta['points']):
            yield r, float(a[f'pop_{i:03}']), a[f'obs_{i:03}'], a[f'phase_{i:03}']


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('level', choices=LEVELS)
    ap.add_argument('--resume', action='store_true', help='reuse local scratch after interruption')
    args = ap.parse_args()
    run(args.level, args.resume)
