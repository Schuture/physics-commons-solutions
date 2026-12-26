#!/usr/bin/env python3
"""Optional trajectory replay for provenance, separate from the spectral analysis.

Run one initial endpoint per selected archive by default. --full replaces the
spot check with the full, computationally expensive production parameters.
All output goes to a new, isolated directory. Historical swap behavior is
reconstructed only in a private build for the three primary IPL-12 archives.
Do not use that build to prepare new glasses.
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
INPUTS = {"poly": "poly_N1500_Tp0.1.npz",
          "m2": "m2_N1500_Tp0.1.npz",
          "minf": "minf_N1500_Tp0.1.npz",
          "kalj": "kalj_N1000_Tp0.55.npz",
          "poly3000": "poly_N3000_Tp0.1.npz",
          "minf3000": "minf_N3000_Tp0.1.npz"}


def build(path, historical):
    code = (HERE / "qlm_engine.cpp").read_text()
    if historical:
        # Reconstruct the energy-evaluation order described in the original
        # submission, including its error for neighboring particles.
        begin = code.index("            // Swap in place so pair")
        end = code.index("            double dE = Enew - Eold;", begin)
        code = code[:begin] + """            // HISTORICAL ERROR. Offline replay only.
            double Enew = particle_energy_with_sigma(i, sj) + particle_energy_with_sigma(j, si);
            sigma[i] = sj;
            sigma[j] = si;
""" + code[end:]
    (path / "qlm_engine.cpp").write_text(code)
    shutil.copyfile(HERE / "run_factorial.py", path / "run_factorial.py")
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-fopenmp",
                    "-shared", "-fPIC", "qlm_engine.cpp", "-o", "libqlm.so"],
                   cwd=path, check=True, env={**os.environ, "TMPDIR": str(path)})


def ordered(data, full):
    """Align by (parent, chain, stability, rank), independent of worker order."""
    cfg = data["cfg"]
    k = json.loads(data["meta"].item())["kmodes"]
    for j, name in enumerate(["m_pid", "m_cid", "m_stab"]):
        np.testing.assert_array_equal(data[name], np.repeat(cfg[:, j], k))
    rows = np.lexsort((cfg[:, 2], cfg[:, 1], cfg[:, 0]))
    if not full:
        rows = rows[(cfg[rows, 0] == 0) & (cfg[rows, 1] == 0)]
    out = {"cfg": cfg[rows]}
    for m in ("m_w", "m_pr"):
        out[m] = data[m].reshape(len(cfg), k)[rows].astype(float)
    return out


def compare(reference, replay, full):
    with np.load(reference, allow_pickle=False) as a, np.load(replay, allow_pickle=False) as b:
        names = json.loads(a["cfg_cols"].item())
        assert names == json.loads(b["cfg_cols"].item())
        x, y = ordered(a, full), ordered(b, full)
    np.testing.assert_array_equal(x["cfg"][:, :3], y["cfg"][:, :3])
    diff = np.abs(x["cfg"] - y["cfg"])
    errors = {c: float(diff[:, names.index(c)].max()) for c in ("e_IS", "G", "K", "p", "omega_0")}
    for m in ("m_w", "m_pr"):
        errors[m] = float(np.max(np.abs(x[m] - y[m])))
    return {"states": len(x["cfg"]), "max_abs_differences": errors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", nargs="+", choices=INPUTS, default=["poly"])
    parser.add_argument("--full", action="store_true", help="run every parent and segment, including AQS")
    parser.add_argument("--output", default="replay", help="new directory next to this script")
    args = parser.parse_args()
    root = HERE / args.output
    if root.parent.resolve() != HERE:
        parser.error("--output must be a new subdirectory name")
    root.mkdir(exist_ok=False)
    records = {}
    for historical in (True, False):
        group = [m for m in args.models if (m in ("poly", "m2", "minf")) == historical]
        if not group:
            continue
        with tempfile.TemporaryDirectory(dir=root) as tmp:
            path = Path(tmp)
            build(path, historical)
            for m in group:
                ref = HERE / "data" / INPUTS[m]
                with np.load(ref, allow_pickle=False) as d:
                    opts = json.loads(d["meta"].item())
                if not args.full:
                    opts.update(parents=1, chain=1, do_aqs=0)
                opts.update(workers=1)
                cmd = [sys.executable, "run_factorial.py"]
                for k, v in opts.items():
                    cmd.extend(["--" + k.replace("_", "-"), str(v)])
                print(f"{m}: {'historical swap order' if historical else 'standard engine'}", flush=True)
                subprocess.run(cmd, cwd=path, check=True)
                target = root / ref.name
                (path / "data" / ref.name).rename(target)
                records[m] = {"archive": ref.name, "historical_swap": historical, "full": args.full,
                              **compare(ref, target, args.full)}
                print(json.dumps(records[m], indent=2), flush=True)
                (root / "comparison.json").write_text(json.dumps(records, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
