#!/usr/bin/env python3
"""Run cases from the published parameter manifest, or extract saved raw planes.

Examples (from the directory containing the submission):
  python3 submission/run_sweep.py list
  python3 submission/run_sweep.py audit
  python3 submission/run_sweep.py run thick20_s2_z10
  python3 submission/run_sweep.py run revision
  python3 submission/run_sweep.py extract revision
  python3 submission/run_sweep.py compare revision

Runs are serial, use one thread, and never replace the published data. Outputs go to
.tmp/pc1566. The comparison command reads those outputs and the archived data.
"""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import analyze_spectra as A
from compare_kernels import compile_solver, WORK, ROOT

DATA = ROOT / "data"
ARCHIVE = json.loads((DATA / "summary.json").read_text())
THICK = {L: f"siA_w25_L{L}.0" for L in (20, 50)}
# Match the archived 10 nm time step exactly, even for the 20 nm grid.
# All planes and boundaries remain grid aligned, as does the 80 nm shift.
DT_AS = 21.980502222471227
REVISION = {f"thick{L}_s{sr}_z{dz}": (L, sr, dz)
            for L in THICK for sr, dz in ((2, 10), (4, 20), (2, 20), (4, 40))}
GROUPS = {
    "revision": json.loads((DATA / "review_runs.json").read_text()),
    "direct": [k for k, (_, sr, dz) in REVISION.items() if (sr, dz) in ((2, 10), (4, 20))],
    "factorial": [k for k, (_, sr, dz) in REVISION.items() if dz in (10, 20)],
    "coarse": [k for k, (_, sr, dz) in REVISION.items() if dz == 40],
    "published": list(ARCHIVE),
    "baselines": [*THICK.values()],
    "ten": ["conv_mw_ref_L10", "conv_wmw_11.0", "siA_w25_L10_fp"],
    "partA": [k for k in ARCHIVE if k.startswith("c1_")],
    "partB": [k for k in ARCHIVE if k.startswith("si")],
    "partC": [k for k in ARCHIVE if k.startswith("scale_")],
    "benchmarks": [k for k in ARCHIVE if k.startswith("bench_") or k == "lowfield_sbe"],
    "all": [*ARCHIVE, *REVISION],
}


def settings(name):
    """Rebuild the C arguments, including time horizon and optional return pass."""
    reference = THICK[REVISION[name][0]] if name in REVISION else name
    m = ARCHIVE[reference]["meta"]
    args = {
        "model": m["model"], "L": m["L_um"], "w0": m["w0_um"],
        "Rmax": m["Rmax_um"], "E0": m["E0_Vm"], "lam0": m["lam0_um"],
        "fwhm": m["fwhm_fs"], "t0": 85, "T2": m["T2_fs"], "T-extra": 95,
        "use-sbe": m["use_sbe"], "use-mw": m["use_mw"], "fp-echo": m["fp_echo"],
        "W-mw": m["W_mw_um"] if m["use_mw"] else 11, "margin": 2.2,
        "eps-act": m["eps_act"], "eps-ret": m["eps_ret"], "eps-ret-p": 0.0005,
        "sr": m["sr"], "Nk": m["Nk"], "M-lin": m["M_lin"],
        "dr": m["dr_nm"], "dz": m["dz_nm"], "cfl": 0.78, "shift-chunk": 8,
        "order4-z": m["order4_z"], "save-planes": int(not name.startswith("scale_")),
        "rec-stride": m["record_stride"], "diag-every": 500,
    }
    if name in ("bench_vac2", "bench_linL2", "lowfield_sbe", "nl_L1_fix"):
        args["t0"] = 48
    if name.startswith("bench_") or name in ("lowfield_sbe", "nl_L1_fix", "nl_L1_strong"):
        args["T-extra"] = 60 if name == "bench_vac2" else 110
    if name.startswith("c1_dt"):
        args["dt"] = m["dt_as"]
    if name in REVISION:
        _, sr, dz = REVISION[name]
        args["sr"] = sr
        if dz != 10:
            args.update({"dz": dz, "dt": DT_AS, "shift-chunk": round(80/dz)})
    return args


def build_command(executable, name, work=WORK):
    kv = [part for key, value in settings(name).items() for part in ("--" + key, str(value))]
    return [str(executable), *kv, "--out", str(work / name)]


def check_meta(name, meta):
    """Reject stale runs, including a CFL clamp or changed trace duration."""
    ref = THICK[REVISION[name][0]] if name in REVISION else name
    m = ARCHIVE[ref]["meta"]
    opts = settings(name)
    expected = dict(m)
    expected["sr"] = opts["sr"]
    expected["dz_nm"] = opts["dz"]
    expected["Nslab"] = round(1e3 * opts["L"] / opts["dz"])
    expected["Nz_win"] = round(1e3 * m["W_mw_um"] / opts["dz"])
    for key in ("model", "L_um", "use_sbe", "use_mw", "fp_echo", "order4_z", "dr_nm",
                "Rmax_um", "Nk", "M_lin", "sr", "eps_act", "eps_ret", "Nt", "Nr",
                "Nz_win", "Nslab", "Nrec", "record_stride", "lam0_um", "w0_um",
                "fwhm_fs", "E0_Vm", "T2_fs", "dt_as"):
        if expected[key] != meta[key]:
            raise ValueError(f"{name} {key}: expected {expected[key]}, read {meta[key]}")
    if not math.isclose(expected["dz_nm"], meta["dz_nm"], abs_tol=5.1e-7):
        raise ValueError("axial pitch mismatch")
    for key, opt in (("t0_fs", "t0"), ("T_extra_fs", "T-extra"),
                     ("eps_ret_p", "eps-ret-p"), ("shift_chunk", "shift-chunk")):
        if key in meta and meta[key] != opts[opt]:
            raise ValueError(f"{name} {key}: expected {opts[opt]}, read {meta[key]}")
    if meta["use_mw"]:
        actual = meta["n_shifts_fwd"]
        needed = math.ceil((meta["Nz_glob"] - meta["Nz_win"]) / opts["shift-chunk"])
        if actual != needed:
            raise ValueError(f"{name} exit not reached ({actual} of {needed} shifts)")
    if not np.isfinite([v for v in meta.values() if isinstance(v, float)]).all():
        raise FloatingPointError(name)


def audit():
    """Check the archived grid, duration and Fourier bins against the run settings."""
    names = GROUPS["published"] + GROUPS["revision"]
    checked = 0
    for name in names:
        entry = ARCHIVE.get(name)
        if entry is None:
            entry = json.loads((DATA / (name + "_summary.json")).read_text())
        meta, a = entry["meta"], settings(name)
        check_meta(name, meta)
        limit = 1 / A.C0 / math.sqrt((1.3611111111 if a["order4-z"] else 1)/(a["dz"]*1e-9)**2
                                    + 4/(a["dr"]*1e-9)**2)
        dt = a["dt"]*1e-18 if "dt" in a else a["cfl"]*limit
        assert abs(dt*1.e18-meta["dt_as"]) <= 5.1e-7, name
        t = (a["t0"]+2.5*a["fwhm"]+a["T-extra"])*1e-15
        transit = (1 if a["model"] == "V" else 3.6)*a["L"]*1e-6/A.C0
        t += transit + a["fp-echo"]*(transit+80e-15)
        assert math.ceil(t/dt) == meta["Nt"], name
        assert round(a["L"]*1000/a["dz"]) + round(2800/a["dz"]) + round(2700/a["dz"]) == meta["Nz_glob"]
        if not (DATA / (name+"_ff.npz")).exists():
            continue
        nfft = max(32768, 1 << (meta["Nrec"]-1).bit_length())
        q = np.fft.rfftfreq(nfft, dt*a["rec-stride"])/(A.C0/(a["lam0"]*1e-6))
        with np.load(DATA / (name+"_ff.npz")) as saved:
            np.testing.assert_array_equal(saved["q"], q[(q>=.05)&(q<=13)].astype("f4"))
            np.testing.assert_array_equal(saved["theta_deg"], np.arange(46))
        print(name, "FFT length", nfft, "frequency and angle bins agree")
        checked += 1
    assert checked == 8 + len(GROUPS["revision"])
    print("Verified durations and grids for", len(names), "cases and binning for", checked, "maps")


def simulate(name, binary, work=WORK, force=False):
    cmd = build_command(binary, name, work)
    mp = work / f"{name}_meta.json"
    if mp.exists() and not force:
        check_meta(name, json.loads(mp.read_text()))
        print(f"Using saved {name}. Use --force to rerun.", flush=True)
        return
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    check_meta(name, json.loads(mp.read_text()))


def extract(name, work=WORK, output=None, aperture_um=None):
    """Use the archived q and theta grid. Outputs are separate from the raw data."""
    out = output or work / "data"
    out.mkdir(parents=True, exist_ok=True)
    pre = str(work / name)
    meta = json.loads(Path(pre + "_meta.json").read_text())
    check_meta(name, meta)
    opts = settings(name)
    meta.update(t0_fs=opts["t0"], T_extra_fs=opts["T-extra"],
                eps_ret_p=opts["eps-ret-p"], shift_chunk=opts["shift-chunk"])
    result = {"name": name, "meta": meta}
    if opts["save-planes"]:
        arrays = {}
        radius = (meta["Rmax_um"] - 1.6) if aperture_um is None else aperture_um
        nr = round(1000 * radius / meta["dr_nm"])
        meta["aperture_um"] = radius
        meta["nfft"] = max(32768, 1 << (meta["Nrec"]-1).bit_length())
        meta["theta_step_deg"] = 1.0
        meta["tukey_alpha"] = 0.15
        for side in ("T", "R"):
            er, ep, dt, dr = A.read_plane(f"{pre}_obs{side}.bin")
            assert er.shape == (meta["Nrec"], meta["Nr"])
            assert ep.shape == (meta["Nrec"], meta["Nr"]+1)
            assert abs(dt * 1e18 - meta["dt_as"]) < 5.1e-7
            assert np.isfinite(er).all() and np.isfinite(ep).all()
            ff = A.compute_farfield(er, ep, dt, dr, lam0_um=meta["lam0_um"],
                                    r_pad_cut=nr, n_theta=46, theta_max_deg=45.0,
                                    nfft=meta["nfft"])
            del er, ep
            arrays.update(q=ff["q"].astype(np.float32),
                          theta_deg=ff["theta_deg"].astype(np.float32))
            for key, field in (("avg", "S_avg"), ("H", "S_H"), ("E", "S_E"), ("on", "S_onaxis")):
                arrays["S" + side + "_" + key] = ff[field].astype(np.float32)
            result["h"+side] = A.harmonic_summary(ff)
            result[f"Parseval_{side}_ang"] = ff["U_ang_J"]
            result[f"Parseval_{side}_nf"] = ff["U_nf_J"]
            print(f"{name} {side} fixed-band integrals in J (including background)",
                  [f"{v['U_J']:.7g}" for v in result["h"+side].values()], flush=True)
        np.savez_compressed(out / f"{name}_ff.npz", **arrays)
        peak, front, _, dz, radial, dr = A.read_axial(pre + "_axial.bin")
        np.savez_compressed(out / f"{name}_axial.npz",
                            z_um=(np.arange(len(peak))-front)*dz*1e6, peak_Ex=peak,
                            r_um=(np.arange(len(radial))+0.5)*dr*1e6, peak_Ex_r_back=radial)
    (out / f"{name}_summary.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    return result


def compare(name, work=WORK):
    """Describe discrepancies in a fresh reproduction without overwriting either file."""
    new = json.loads((work / "data" / f"{name}_summary.json").read_text())
    if name not in ARCHIVE and name not in GROUPS["revision"]:
        print(name, "has no published repeat. Compare to the posted grid via",
              "review_spectra.py --runs", work / "data")
        return
    old = ARCHIVE[name] if name in ARCHIVE else json.loads((DATA / f"{name}_summary.json").read_text())
    for key in ("R_frac", "T_frac", "E_in_J"):
        print(name, key, "relative change", new["meta"][key] / old["meta"][key] - 1)
    if "hT" in old:
        for side in ("R", "T"):
            for h in ("1", "3", "5", "7", "9"):
                vals = [new["h"+side][h][k] / old["h"+side][h][k] - 1 for k in ("U_J", "dUdO_0")]
                print(name, side, h, "relative changes in band integral and on-axis value", *vals)
    if (DATA / f"{name}_ff.npz").exists():
        with np.load(DATA / f"{name}_ff.npz") as a, np.load(work / "data" / f"{name}_ff.npz") as b:
            for key in ("q", "theta_deg"):
                np.testing.assert_array_equal(a[key], b[key])
            for key in ("ST_avg", "SR_avg"):
                for h in (1, 3):
                    mask = np.abs(a["q"] - h) <= .45
                    first, second = a[key][mask].astype(float), b[key][mask].astype(float)
                    print(name, key, h, "relative array L2", np.linalg.norm(second-first) / np.linalg.norm(first))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", choices=("list", "audit", "run", "simulate", "extract", "compare"))
    parser.add_argument("names", nargs="*")
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--force", action="store_true", help="ignore existing raw outputs in the work folder")
    parser.add_argument("--kernel", choices=("scalar", "row", "as-run"), default="as-run")
    args = parser.parse_args(argv)
    if args.action == "list":
        for k, v in GROUPS.items():
            if k not in ("all", "published"):
                print(k, *v)
        return
    if args.action == "audit":
        audit()
        return
    names = list(dict.fromkeys(k for n in args.names or ["revision"] for k in GROUPS.get(n, [n])))
    if not set(names) <= set(GROUPS["all"]):
        parser.error("Unknown case. Use list for names.")
    binaries = {}
    for name in names:
        if args.action in ("simulate", "run"):
            row = name in REVISION if args.kernel == "as-run" else args.kernel == "row"
            if row not in binaries:
                binary = args.work / ("solver_row" if row else "solver_scalar")
                if args.kernel == "as-run" and not row:
                    args.work.mkdir(exist_ok=True, parents=True)
                    subprocess.run(["gcc", "-O3", "-march=native", "-Wall", "-Wextra", "-o", str(binary),
                                    str(ROOT / "maxwell_sbe_bor.c"), "-lm"], check=True)
                    binaries[row] = binary.resolve()
                else:
                    binaries[row] = compile_solver(binary, row=row)
            simulate(name, binaries[row], work=args.work, force=args.force)
        if args.action in ("extract", "run"):
            extract(name, work=args.work)
        if args.action == "compare":
            compare(name, work=args.work)


if __name__ == "__main__":
    main()
