#!/usr/bin/env python3
"""Paired, fixed-seed classical-field comparisons. No conversion to rapidity."""
import argparse
from pathlib import Path
import numpy as np
from nls_benchmark import run_nls_ensemble

PATH = Path(__file__).resolve().parent / "data" / "review" / "paired_nls.npz"
SIGMAS = (0.1, 0.3)
COUPLINGS = (0., 0.05, 0.1)
TIMES = (0., 1., 2.)
ARGS = dict(ell=80., V0=1., n_bar=1., lam_B=1., N=1024, M=256,
            tau_list=TIMES, dt_tau=.002, seed=42)


def generate(checkpoint_dir=None):
    out = dict(**ARGS, sigma=SIGMAS, c=COUPLINGS)
    profiles, energies = [], []
    if checkpoint_dir is not None:
        checkpoint_dir.mkdir(parents=True, exist_ok=True)
    for sig in SIGMAS:
        group, energy = [], []
        for c in COUPLINGS:
            part = None if checkpoint_dir is None else checkpoint_dir/f"nls_s{sig}_c{c}.npz"
            if part is not None and part.exists():
                with np.load(part) as d:
                    if str(d["inputs"]) != repr(ARGS):
                        raise ValueError("parameters have changed since checkpoint")
                    p, profile, en = d["p"], d["nk"], d["E"]
            else:
                p, _, nk, _, E = run_nls_ensemble(c=c, sig=sig, **ARGS)
                profile = np.stack([nk[t] for t in TIMES])
                en = np.array([E[t] for t in TIMES])
                if part is not None:
                    tmp = part.with_suffix(".part.npz")
                    np.savez(tmp, inputs=repr(ARGS), p=p, nk=profile, E=en)
                    tmp.replace(part)
            group.append(profile)
            energy.append(en)
            drift = np.max(abs(en/en[0]-1))
            print(f"sigma={sig:g}, c={c:g}, max relative energy drift {drift:.4g}", flush=True)
        profiles.append(np.stack(group))
        energies.append(np.array(energy))
    out.update(p=p, nk=np.stack(profiles), E=np.stack(energies))
    PATH.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(PATH, **out)


def summarize():
    with np.load(PATH) as data:
        nk, E = data["nk"], data["E"]
        dp = 2*np.pi/float(data["ell"])
        np.testing.assert_allclose(nk.sum(axis=-1)*dp, 1., rtol=1.e-12)
        for j in (1, 2):
            np.testing.assert_allclose(nk[:, 0, 0], nk[:, j, 0], atol=1.e-14)
        F = abs(np.fft.rfft(nk, axis=-1))*dp
        k = 2*np.pi*np.fft.rfftfreq(len(data["p"]), d=dp)
        rms = np.sqrt(np.mean(F[..., (k >= 15) & (k <= 35)]**2, axis=-1))
        print(f"NLS M={int(data['M'])} seed={int(data['seed'])} "
              f"max relative change of mean energy {np.max(abs(E/E[..., :1]-1)):.4g}")
        for i, sig in enumerate(data["sigma"]):
            for j, c in enumerate(data["c"][1:], 1):
                for tt, t in enumerate(data["tau_list"][1:], 1):
                    free = nk[i, 0, tt]
                    delta = np.linalg.norm(nk[i, j, tt]-free)/np.linalg.norm(free)
                    ratio = rms[i, j, tt]/rms[i, 0, tt]
                    print(f"  sigma={sig} c={c} tau={t}: d_nk={delta:.5g}, "
                          f"RMS ratio [15,35]={ratio:.5g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true", help="rerun paired classical fields")
    parser.add_argument("--checkpoint-dir", type=Path, help="cache completed ensembles")
    args = parser.parse_args()
    if args.run:
        generate(args.checkpoint_dir)
    summarize()
