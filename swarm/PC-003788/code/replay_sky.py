#!/usr/bin/env python3
"""Regenerate a single simulation's compact redshift data and check its archive.

One evolution at a time. The optional 2d64_log quadrature check holds the
background length fixed and inserts a 12x12 run with fine (0.04,0.02) clock
steps. For 2d128_sync and 3d32_sync vary only sky sampling using the
original 12x12 and 8x8 lengths, respectively.
Use sky_audit.py --check to re-fit the posted skies without re-evolving.
"""
import argparse
import os
import subprocess
import sys

import numpy as np
from runtime import CODE, TMP, DAT, prepare
from run_convergence_suite import write_params, read_diag_last
from sky_audit import REPLAYS, read, pack, audit
from york_tt import load_snapshot, sym6_to_3x3, inv3x3_field, tt_project_field, k_vec_spec


def check_slice(out, idx, ref):
    """Check the input scales and the full-grid comparator without a York solve."""
    t, L, _, d = load_snapshot(out, idx=idx)
    _, det = inv3x3_field(sym6_to_3x3(d[1:7])/d[0])
    vol = np.sqrt(det)
    a = np.mean(vol)**(1./3.)
    H = -np.sum(vol*d[14]*d[7])/(3*np.sum(vol*d[14]))
    bg = ref["york_and_std"]
    np.testing.assert_allclose([t,a,H], [bg["t"],bg["a_V"],bg["H_V"]], rtol=1.e-7)
    D, Dk = tt_project_field(-2*sym6_to_3x3(d[8:14]), L, use_fd4_k=True)
    total = np.mean(np.sum(D**2, axis=(0,1)))/(12*H**2)
    np.testing.assert_allclose(total, bg["Om_At"], rtol=1.e-6, atol=0.)
    k = np.sqrt(sum(ki**2 for ki in k_vec_spec(*vol.shape, L)))
    p = np.sum(abs(Dk)**2, axis=(0,1))/(12*H**2*vol.size**2)
    for m, row in bg["bins"].items():
        shell = np.rint(k*L/(2*np.pi)) == int(m)
        np.testing.assert_allclose(p[shell].sum(), row[1], rtol=1.e-5, atol=1.e-15)
    print(f"Slice t={t} a_V={a:.9g} H_V={H:.9g} Om_At={total:.9g}", flush=True)


def run(args):
    prepare()
    dataset, gridsize, gauge = REPLAYS[args.label]
    nx = int(gridsize)
    is3 = dataset == "full3d_results.json"
    nz = nx if is3 else 1
    ref = read(dataset)[gridsize]["runs"][gauge]
    p = TMP / (args.label+".txt")
    ini = TMP / (args.label+"_init.bin")
    out = TMP / (args.label+"_evol.bin")
    diag = TMP / (args.label+"_diag.txt")
    if is3:
        dt, tend, save, every, amp, idx = .04, 6., 8, 25, .08, -3
        tau, R, no, nzobs, q, ds, dl = 5.2, 3., 4, 4, 8, .12, .06
    else:
        dt, tend, save, every, amp, idx = 1.28/nx, 8., nx*5//32, nx*20//32, .10, 35
        tau, R, no, nzobs, q, ds, dl = 7., 4., 8, 1, 12, .10, .05
    env = {**os.environ, "OMP_NUM_THREADS": "1", "PC_CONSISTENT_SHOOT": "0"}
    if not args.reuse:
        subprocess.run([sys.executable, CODE/"init_data.py", "--nx", str(nx),
                        "--ny", str(nx), "--nz", str(nz), "--L", "16",
                        "--mode", "twomode", "--amp", str(amp), "--phi0", "0.15",
                        "--out", ini], env=env, check=True)
        write_params(p, nx, nx, nz, 16., gauge, dt, tend, save, every)
        subprocess.run([TMP/"bssn_solver", p, ini, out, diag], check=True, env=env)
    measured = read_diag_last(diag)
    assert abs(measured["t_end"]-tend) < 1.e-10
    np.testing.assert_allclose(measured["H_l2_end"], ref["diag"]["H_l2_end"], rtol=2.e-5)
    print(f"End H_l2={measured['H_l2_end']:.9g}", flush=True)
    check_slice(out, idx, ref)

    def trace(label, nq, ds, dl):
        sky = TMP / (label+"_sky.bin")
        subprocess.run([TMP/"geodesic_clock", out, "sky", sky, str(tau), str(R),
                        str(no), str(no), str(nzobs), str(nq), str(nq), str(ds), str(dl)],
                       check=True, env=env)
        pack(label, sky)
        item = audit(DAT/"skies"/(label+".npz"))
        print(label, {k: item[k] for k in ("P","T","mean_relative_residual",
                                             "pooled_relative_residual")}, flush=True)
    if not args.quad:
        trace(args.label, q, ds, dl)
    elif args.label in ("3d32_sync","2d128_sync"):
        for qtag in args.quad:
            label = args.label if int(qtag) == q else args.label+"_q"+qtag
            trace(label, int(qtag), ds, dl)
    else:
        assert args.label == "2d64_log"
        for qtag in args.quad:
            q = 12 if qtag == "12fine" else int(qtag)
            step = .08 if qtag in ("8","12") else .04
            trace("quad64_q"+qtag, q, step, step/2)
    if not args.keep_evolution:
        out.unlink()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("label", choices=sorted(REPLAYS))
    cli.add_argument("--quad", choices=("8","12","12fine","16","20"), nargs="+")
    cli.add_argument("--reuse", action="store_true", help="reuse a saved evolution")
    cli.add_argument("--keep-evolution", action="store_true")
    args = cli.parse_args()
    if args.quad:
        if args.label not in ("2d64_log","3d32_sync","2d128_sync"):
            cli.error("--quad is available for 2d64_log, 2d128_sync and 3d32_sync")
        if args.label != "2d64_log" and "12fine" in args.quad:
            cli.error("The synchronous examples use the original integration steps")
    run(args)
