#!/usr/bin/env python3
"""Separate distinct-seed check of the archived lambda=1/3, a=1/4 fits.

Use 'python3 replicate.py' to read the supplied check data. For a fresh
replay, 'python3 replicate.py --simulate ./arw_sim --directory replay'
generates the same six data files in a NEW directory before analysis.
"""
import argparse
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parent
# n, M, T. Run one deterministic batch per size. Do not pool with the archive.
DESIGN = ((101,24,2000), (201,24,2000), (401,20,2000),
          (801,16,1500), (1601,12,1200), (3201,8,1000))
BASE_SEED = 8675309
LAMBDA = "0.3333333333333333"


def generate(binary, directory):
    directory.mkdir(parents=True, exist_ok=False)
    for n, M, T in DESIGN:
        cmd = [str(binary.resolve()), "chain", str(n), LAMBDA, str(M), str(T),
               str(BASE_SEED + n), str(directory / f"lam1o3_n{n}.dat")]
        subprocess.run(cmd, check=True)


def analyze(directory):
    from analyze_arw import parse_dat, verify_extent_data
    from extent_fits import fit_models
    import numpy as np

    archive = json.loads((ROOT/"data_summary.json").read_text())["series"]["lam1o3"]
    training = archive["fits"]["0.25"]
    points, jump_z = [], []
    for n, M, T in DESIGN:
        run = parse_dat(directory / f"lam1o3_n{n}.dat")
        assert (run["n"],run["M"],run["T"],run["seed"],run["lam_mode"]) == (n,M,T,BASE_SEED+n,2)
        verify_extent_data(run)
        exact = run["x0"] * (n+1-run["x0"])
        assert run["exact_jmp"] == exact and run["se_jmp"] > 0
        jump_z.append((run["av_jmp"] - exact) / run["se_jmp"])
        row = run["fracs"]["0.25"]
        points.append((n,row["p"],row["se"]))
    n, p, s = np.array(points).T
    assert np.array_equal(n, archive["ns"][:-1])
    orig = np.array([row["P"]["0.25"][1:] for row in archive["rows_compact"][:-1]])
    assert len(training["mult_free_beta"]) == 19
    print("Distinct-seed checks at lambda=1/3 and a=1/4")
    print("n   archive_p  check_p   check_se  difference / combined SE   jump mean z")
    for (ni,pi,si),(p0,s0),z in zip(points,orig,jump_z):
        print(f"{ni:4}  {p0:.6f}  {pi:.6f}  {si:.6f}  {(pi-p0)/np.hypot(si,s0):+.3f} {z:+20.3f}")

    print("Scores on new measurements for fixed predictions from all seven archived sizes")
    for key in ("power_P","pade_P","log_corrected_P"):
        param = training[key]
        if key == "power_P":
            pred = param["C"] * n**(-param["beta"])
        elif key == "pade_P":
            pred = 1/(param["c1"] + param["c2"]*n**param["beta"])
        else:
            pred = 1/(param["c1"] + param["c2"]*np.log(n)**param["k"])
        print(f"{key:18} {np.sum(((p-pred)/s)**2):.6f}")
    scores = []
    for w, param in training["mult_free_beta"].items():
        pred = param["C"] * n**(-param["beta"]) * (1 + param["b"]*n**(-float(w)))
        scores.append(np.sum(((p-pred)/s)**2))
    print(f"mult over 19 w     {min(scores):.6f} to {max(scores):.6f}")
    print("Six-size refits on the same size window, separately for each sample")
    for label,f in (("archive",archive["sensitivity_025"]["omit_largest"]),
                    ("check",fit_models(n,p,s,detailed=True))):
        print(f"{label} varied-w beta {f['mult_beta_range'][0]:.5f} to {f['mult_beta_range'][1]:.5f}, "
              f"chi2 {f['mult_chi2_range'][0]:.6f} to {f['mult_chi2_range'][1]:.6f}")
        print(f"1/P fits, power beta={f['pade_free']['beta']:.5f} chi2={f['pade_free']['chi2']:.6f}, "
              f"log k={f['log_corrected']['k']:.5f} chi2={f['log_corrected']['chi2']:.6f}")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory",type=Path,default=ROOT/"replication")
    parser.add_argument("--simulate",type=Path,metavar="BINARY")
    args = parser.parse_args()
    if args.simulate:
        generate(args.simulate,args.directory)
    analyze(args.directory)


if __name__ == "__main__":
    main()
