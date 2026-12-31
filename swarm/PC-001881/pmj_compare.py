#!/usr/bin/env python3
"""Controlled protocol comparison against Pan, Meng & Jin (arXiv:2208.08793, Eqs. 3-4 & Fig. 6B).

Compares our jamming-plane protocol (shear-jam at dZ->0, then isotropically compress to P0)
against Pan-Meng-Jin's constant-Z/P protocol (start from isotropically jammed EQ64_ISO at P0=1e-4,
shear in +xz to gamma in {0.03, 0.06, 0.10}, then isotropically decompress at fixed gamma to
P_target in {1e-5, 1e-4, 1e-3}), measuring the exact 6x6 stiffness tensor (G_par, G_perp, G_virt,
C_np, C_full) on the same 3D polydisperse harmonic sphere model (N=512, seeds 1001..1004).

Writes results to data/pmj_compare.jsonl (replayed automatically by deep_analysis.py).
"""
import concurrent.futures
import json
import os
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
import scipy.linalg as la

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from elastic_exact import compute_tensor, extract_moduli, load_contacts

def svd_split(cs_path):
    _, N_r, N_b, V, data = load_contacts(str(cs_path))
    ii, jj = data[:, 0].astype(int), data[:, 1].astype(int)
    dvec, rr, dij, s = data[:, 2:5], data[:, 5], data[:, 6], data[:, 7]
    n = dvec / rr[:, None]
    sk = 1.0 / dij
    S = np.zeros((N_b, 3 * N_r))
    for b in range(N_b):
        for c in range(3):
            S[b, 3 * jj[b] + c] += sk[b] * n[b, c]
            S[b, 3 * ii[b] + c] -= sk[b] * n[b, c]
    U, _, _ = la.svd(S, full_matrices=True)
    E_sss = U[:, 3 * N_r - 3:]
    e0 = s / np.linalg.norm(s)
    P_virt = E_sss @ E_sss.T - np.outer(e0, e0)
    dZ = 2.0 * N_b / N_r - 6.0 + 6.0 / N_r
    rho = N_r / V
    diagP = np.diag(P_virt)
    def do(w):
        tot = float(w @ P_virt @ w) / V
        dg = float(np.sum(diagP * w * w)) / V
        return dg / (rho * dZ), (tot - dg) / (rho * dZ)
    dxz, oxz = do((rr / dij) * n[:, 0] * n[:, 2])
    dxy, oxy = do((rr / dij) * n[:, 0] * n[:, 1])
    dyz, oyz = do((rr / dij) * n[:, 1] * n[:, 2])
    return dict(svd_par_d=dxz, svd_par_off=oxz, svd_tr_d=0.5*(dxy+dyz), svd_tr_off=0.5*(oxy+oyz))

def run_seed(args):
    seed, bin_path, work_dir = args
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="")
    def run(cmd, allow_rc2=False):
        p = subprocess.run([str(bin_path)] + [str(a) for a in cmd], env=env, capture_output=True, text=True, timeout=600)
        if p.returncode != 0 and not (allow_rc2 and p.returncode == 2):
            raise RuntimeError(f"Fail rc={p.returncode}: {cmd}\n{p.stderr}")
        return p.stdout

    # Reuse prebuilt eq/jstate if present in work_dir, else build cleanly from scratch
    eq_cfg = work_dir / "eq" / f"N512_eq640_s{seed+200}.cfg"
    j_cfg = work_dir / "jstate" / f"N512_EQ64_ISO_s{seed}.cfg"
    eq_cfg.parent.mkdir(parents=True, exist_ok=True)
    j_cfg.parent.mkdir(parents=True, exist_ok=True)
    pdir = work_dir / "pmj" / f"s{seed}"
    pdir.mkdir(parents=True, exist_ok=True)

    if not eq_cfg.exists():
        run(["prep_eq", 512, 0.64, seed + 200, eq_cfg, 400, 2500])
    if not j_cfg.exists():
        run(["find_iso_j", eq_cfg, j_cfg, "1e-13"])

    # Isotropic reference at P_target in {1e-5, 1e-4, 1e-3}
    iso_ref = {}
    p4_cfg = pdir / "iso_P1e-4.cfg"
    for Pt in [1e-5, 1e-4, 1e-3]:
        ptag = f"P{Pt:.0e}".replace("-0", "-")
        cfg = pdir / f"iso_{ptag}.cfg"
        cs = pdir / f"iso_{ptag}.cs"
        run(["match_p", j_cfg, Pt, cfg, cs, "1e-13"], allow_rc2=True)
        r = compute_tensor(str(cs))
        mfu = extract_moduli(r["C_full"])
        mnp = extract_moduli(r["C_np"])
        rho_r = r["N_r"] / r["V"]
        iso_ref[Pt] = {
            "Giso_np": (mnp["G_par"] + mnp["G_xy"] + mnp["G_yz"]) / 3.0,
            "Giso_full": (mfu["G_par"] + mfu["G_xy"] + mfu["G_yz"]) / 3.0,
            "Giso_full_rho": (mfu["G_par"] + mfu["G_xy"] + mfu["G_yz"]) / (3.0 * rho_r),
        }

    # Shear from iso_P1e-4 to gamma in {0.03, 0.06, 0.10} and decompress to P_target
    recs = []
    for g in [0.03, 0.06, 0.10]:
        sh_cfg = pdir / f"sh_g{g:.2f}.cfg"
        run(["shear_save", p4_cfg, g, 0.005, sh_cfg, "1e-13", 100000])
        for Pt in [1e-5, 1e-4, 1e-3]:
            ptag = f"P{Pt:.0e}".replace("-0", "-")
            cfg = pdir / f"sh_g{g:.2f}_{ptag}.cfg"
            cs = pdir / f"sh_g{g:.2f}_{ptag}.cs"
            run(["match_p", sh_cfg, Pt, cfg, cs, "1e-13"], allow_rc2=True)
            r = compute_tensor(str(cs))
            mnp, mfu, mv = extract_moduli(r["C_np"]), extract_moduli(r["C_full"]), extract_moduli(r["C_virt"])
            rho_r = r["N_r"] / r["V"]
            rec = {
                "seed": seed, "gamma_shear": g, "P_target": Pt,
                "P": float(r["P"]), "dZ": float(r["dZ"]), "N_r": int(r["N_r"]),
                "N_sss": int(r["N_sss"]), "rho_r": float(rho_r),
                "mu_xz": float(-r["mu"][4]), "c0": float(r["c0"]),
                "max_f": float(r["meta"].get("max_f", float("nan"))),
                "Gpar_np": float(mnp["G_par"]), "Gperp_np": float(0.5*(mnp["G_xy"]+mnp["G_yz"])),
                "Gpar_full": float(mfu["G_par"]), "Gperp_full": float(0.5*(mfu["G_xy"]+mfu["G_yz"])),
                "Gvirt_par": float(mv["G_par"]), "Gvirt_perp": float(0.5*(mv["G_xy"]+mv["G_yz"])),
                "Giso_np": float(iso_ref[Pt]["Giso_np"]),
                "Giso_full": float(iso_ref[Pt]["Giso_full"]),
                "Giso_full_rho": float(iso_ref[Pt]["Giso_full_rho"]),
            }
            if Pt in (1e-4, 1e-3):
                rec.update(svd_split(cs))
            recs.append(rec)
    return recs

def main():
    t0 = time.time()
    work_dir = Path(os.environ.get("PMJ_WORK_DIR", str(HERE / ".pmj_tmp")))
    bin_path = work_dir / "jam_plane_pmj"
    work_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    subprocess.run(["g++", "-O3", "-std=c++17", "-march=native", "-o", str(bin_path), str(HERE / "jam_plane.cpp")],
                   check=True, env=env)
    seeds = [1001, 1002, 1003, 1004]
    all_recs = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        for recs in ex.map(run_seed, [(s, bin_path, work_dir) for s in seeds]):
            all_recs.extend(recs)
            print(f"[done seed {recs[0]['seed']}] {len(recs)} records ({time.time()-t0:.1f}s)", flush=True)
    out = HERE / "data" / "pmj_compare.jsonl"
    with open(out, "w") as f:
        for r in sorted(all_recs, key=lambda x: (x["seed"], x["gamma_shear"], x["P_target"])):
            f.write(json.dumps(r) + "\n")
    print(f"Saved {len(all_recs)} records to {out} in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
