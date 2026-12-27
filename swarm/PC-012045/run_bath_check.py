"""Reproduce the matched dimer bath-layout tests with HF subtraction.

Use one Python process per layout to reset the sparse eigensolver. The JSON
contains input-lattice diagnostics at every iteration and a final mixed
self-energy, with its own readjusted lattice chemical potential.
"""
import argparse
import json
from pathlib import Path
import time

from models import model_luo2023
from solvers import solve_ed_cdmft

HERE = Path(__file__).resolve().parent


def run(layout, force=False):
    counts = tuple(map(int, layout))
    settings = dict(U=3.7, J=0.6, mode='dimer', dc_mode='hf_sc', beta=145.,
                    n_tot=3., nk=32, n_iw=200, n_fit=80, weight_pow=1.,
                    bath_counts=counts, use_boltzmann=True, k_states=8,
                    max_iter=50, mix=.45, tol=1.e-3)
    if layout == '1111':
        settings['split_resolvent'] = True
    if layout == '1212':
        settings['max_iter'] = 40  # Same prescription as run_ed_final.py
        settings['split_resolvent'] = True  # Evaluate by conserved orbital parity.
    target = HERE / f'bath_{layout}.json'
    if target.exists() and not force:
        old = json.loads(target.read_text())
        if old.get("settings") == json.loads(json.dumps(settings)) and old.get("trace"):
            print(f"{target.name} already exists. Use --force to recompute.")
            return
    t0 = time.monotonic()
    trace = []

    def add(row):
        trace.append(row)
        print(f"{layout} {row['it']:2} r={row['err']:.5g} "
              f"E_in={row['eM_in']:+.6f} n_imp={row['n_imp']:.5f} gs={row['gs']} "
              f"t={time.monotonic()-t0:.1f}s", flush=True)

    r = solve_ed_cdmft(model_luo2023(), **settings, iteration_hook=add)
    out = {k: v for k, v in r.items() if not k.startswith('_') and k != 'gamma_present'}
    out.update(settings=settings, trace=trace, n_imp=sum(r['n_imp_orb']),
               n_lat=sum(r['n_orb_ba']), bath=[p.tolist() for p in r['_bath_params']],
               sigma_re=r['_Sigma'].real.tolist(), sigma_im=r['_Sigma'].imag.tolist())
    target.write_text(json.dumps(out, indent=2, allow_nan=False) + '\n')
    print(f"{target.name} residual={r['err']:.6g} E_M={r['eM_zp_0']:+.6f}", flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('layout', choices=['1111', '2121', '1212'])
    parser.add_argument('--force', action='store_true', help='ignore an existing result')
    args = parser.parse_args()
    run(args.layout, force=args.force)
