"""One-body sensitivity at a common mesh and smearing.

An optional --original run uses the old meshes and bare step occupations to
recover the earlier ablation numbers. Both files use the abbreviated hopping
names of models.py.
"""
import argparse
import json
from pathlib import Path

from models import model_luo2023, model_sakakibara2024, bare_properties
from solvers import solve_risb


def ablation(original=False):
    l = model_luo2023()
    s = model_sakakibara2024()
    short = dict(l, t2x=0., t2z=0., t4xz=0., tpx=0.)
    tests = [
        ('Luo2023 (full)', l),
        ('Luo + tpz=-0.664', dict(l, tpz=-.664)),
        ('Luo + t2x=0', dict(l, t2x=0.)),
        ('Luo + t2z=0', dict(l, t2z=0.)),
        ('Luo + t2x=t2z=0', dict(l, t2x=0., t2z=0.)),
        ('Luo + t4xz=0', dict(l, t4xz=0.)),
        ('Luo + t2=t4=tpx=0', short),
        ('Luo + t2=t4=tpx=0 + tpz=-0.664', dict(short, tpz=-.664)),
        ('Sakakibara2024 (Table 1 only)', s),
    ]
    nk = 40 if original else 96
    bare_nk, bare_beta = (48, 1.e6) if original else (nk, 145.)
    rows = []
    for name, p in tests:
        bare = bare_properties(p, nk=bare_nk, beta=bare_beta)
        row = dict(name=name, nk=nk, beta=145., U=3.7, J=.6,
                   bare_nk=bare_nk, bare_beta=bare_beta,
                   bare_nz=bare['n_z'], bare_eM=bare['eM_zp'])
        for dc in ['none', 'hf_sc']:
            r = solve_risb(p, 3.7, .6, nk=nk, beta=145., dc_mode=dc, max_iter=18)
            if not r['converged'] or r['err'] > 1.e-7:
                raise RuntimeError((name, dc, r['err']))
            for label, field in [('eM', 'eM_phys'), ('nz', 'n_z'), ('err', 'err')]:
                row[f"{dc.replace('_', '')}_{label}"] = r[field]
        print(name, f"{row['bare_eM']:+.6f} {row['none_eM']:+.6f} {row['hfsc_eM']:+.6f}",
              flush=True)
        rows.append(row)
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--original', action='store_true')
    old = parser.parse_args().original
    path = Path(__file__).with_name('ablation_results.json' if old else 'ablation_96.json')
    path.write_text(json.dumps(ablation(old), indent=2, allow_nan=False) + '\n')
