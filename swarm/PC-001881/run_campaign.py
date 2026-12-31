#!/usr/bin/env python3
"""Master campaign runner for PC-001881 (3D frictionless jamming plane: elasticity & nonlinear shear).

Strictly single-threaded (OMP_NUM_THREADS=1). Checkpoints every output on disk for safe resume.
Stages:
  ELASTIC_ALL : static 6x6 exact stiffness tensor across N=512 (4s), 1024 (2s), 2048 (2s), 4096 (1s)
                and P0 in [1e-6, 1e-5, 1e-4, 1e-3] + matched-dphi check
  SHEAR_N512  : nonlinear AQS curves (fwd, rev, xy, yz, pure) across 6 J-plane states & P0=1e-5,1e-4,1e-3
  SHEAR_FSS   : nonlinear AQS curves at N=1024 (2s) and N=2048 (1s) for finite-size convergence
  CONV        : dg=0.005, ftol=1e-13, gmax=1.6 steady-state, and SJ reversibility checks
"""
import argparse
import json
import os
import subprocess
import time
from pathlib import Path
import numpy as np
from elastic_exact import compute_tensor, extract_moduli

BIN = str(Path(__file__).resolve().parent / "jam_plane")
DATA_DIR = Path(__file__).resolve().parent / "data"

def run_cmd(args, timeout=600, allow_rc2=False):
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="")
    t0 = time.time()
    p = subprocess.run([BIN] + [str(a) for a in args], env=env, capture_output=True, text=True, timeout=timeout)
    dt = time.time() - t0
    if p.returncode != 0 and not (allow_rc2 and p.returncode == 2):
        raise RuntimeError(f"Command failed ({p.returncode}) in {dt:.1f}s: {args}\nSTDOUT:{p.stdout}\nSTDERR:{p.stderr}")
    return p.stdout, p.stderr, dt, p.returncode

def parse_kv(line):
    out = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                out[k] = float(v)
            except ValueError:
                out[k] = v
    return out

def parse_header_cs(cs_path):
    with open(cs_path) as f:
        hdr = f.readline().strip()
    return parse_kv(hdr.lstrip("#"))

def analyze_elastic_record(state_tag, N, seed, phi_eq, gamma_j, P_target, dphi_tag, cs_path, extra=None):
    hdr = parse_header_cs(cs_path)
    if hdr.get("N_b", 0) < 4 or hdr.get("P", 0) <= 0:
        return None
    res = compute_tensor(cs_path)
    D = np.diag([1.0, 1.0, 1.0, 1.0/np.sqrt(2.0), 1.0/np.sqrt(2.0), 1.0/np.sqrt(2.0)])
    evals_np = np.linalg.eigvalsh(D @ res["C_np"] @ D).tolist()
    evals_full = np.linalg.eigvalsh(D @ res["C_full"] @ D).tolist()
    evals_virt = np.linalg.eigvalsh(D @ res["C_virt"] @ D).tolist()
    w, V = np.linalg.eigh(D @ res["C_np"] @ D)
    v_top = V[:, -1]
    mu_K = np.array([res["mu"][0], res["mu"][1], res["mu"][2],
                     np.sqrt(2)*res["mu"][3], np.sqrt(2)*res["mu"][4], np.sqrt(2)*res["mu"][5]])
    mu_K_hat = mu_K / np.linalg.norm(mu_K)
    align_top = float(abs(np.dot(v_top, mu_K_hat)))
    C_cv = res["C_cauchy_v"]
    rec = {
        "state": state_tag, "N": N, "seed": seed,
        "phi_eq": phi_eq, "gamma_j": gamma_j,
        "P_target": P_target, "dphi_tag": dphi_tag,
        "phi": hdr["phi"], "P": res["P"], "N_r": res["N_r"], "N_b": res["N_b"],
        "f_NR": res["N_r"] / N, "Z_NR": 2.0 * res["N_b"] / res["N_r"],
        "dZ": res["dZ"], "N_sss": res["N_sss"],
        "mu_xz": float(-res["mu"][4]), "mu_xy": float(-res["mu"][5]), "mu_yz": float(-res["mu"][3]),
        "N1_P": float(res["mu"][0] - res["mu"][2]), "N2_P": float(res["mu"][1] - res["mu"][2]),
        "c0": float(res["c0"]), "f_moment": hdr.get("f_moment", float("nan")),
        "R_A": hdr.get("R_A", float("nan")), "R_xz": hdr.get("R_xz", float("nan")),
        "max_f": hdr.get("max_f", float("nan")), "e_per_N": hdr.get("e_per_N", float("nan")),
        "res_np": float(res["res_np"]), "res_full": float(res["res_full"]),
        "align_top_mu": align_top,
        "evals_np": evals_np, "evals_full": evals_full, "evals_virt": evals_virt,
        "mod_C0": extract_moduli(res["C0"]),
        "mod_Cvirt": extract_moduli(res["C_virt"]),
        "mod_Cnp": extract_moduli(res["C_np"]),
        "mod_Cpre": extract_moduli(res["C_pre"]),
        "mod_Cfull": extract_moduli(res["C_full"]),
        "cauchy_Gpar": float(-C_cv[4, 4]),
        "cauchy_Gxy": float(-C_cv[5, 5]),
        "cauchy_Gyz": float(-C_cv[3, 3]),
        "cauchy_Cvol_xz": float((C_cv[0, 4] + C_cv[1, 4] + C_cv[2, 4]) / 3.0),
        "cauchy_B": float(-np.sum(C_cv[0:3, 0:3]) / 9.0),
        "C_np_6x6": res["C_np"].tolist(),
        "C_virt_6x6": res["C_virt"].tolist(),
        "C_full_6x6": res["C_full"].tolist(),
    }
    if extra:
        rec.update(extra)
    return rec

def ensure_eq(N, phi_eq, seed, eq_sw=300, fin_sw=2000):
    tag = f"N{N}_eq{int(round(phi_eq*1000)):03d}_s{seed}"
    out = DATA_DIR / "eq" / f"{tag}.cfg"
    out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists() or out.stat().st_size < 100:
        _, err, dt, _ = run_cmd(["prep_eq", N, phi_eq, seed, out, eq_sw, fin_sw], timeout=900)
        print(f"[eq] {tag} ({dt:.1f}s) | {err.strip()}", flush=True)
    return out

def ensure_iso_j(eq_cfg, tag):
    out = DATA_DIR / "jstate" / f"{tag}.cfg"
    meta_f = DATA_DIR / "jstate" / f"{tag}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and meta_f.exists():
        return out, json.loads(meta_f.read_text())
    stdout, _, dt, _ = run_cmd(["find_iso_j", eq_cfg, out, "1e-13"], timeout=600)
    kv = parse_kv(stdout.strip().splitlines()[-1])
    kv["gamma_j"] = 0.0
    kv["elapsed"] = dt
    meta_f.write_text(json.dumps(kv))
    print(f"[iso_j] {tag} phi_j={kv.get('phi_j'):.6f} P={kv.get('P'):.2e} maxF={kv.get('max_f'):.2e} ({dt:.1f}s)", flush=True)
    return out, kv

def ensure_sj(eq_cfg, phi_target, tag, dgamma=0.01, gmax=0.9):
    out = DATA_DIR / "jstate" / f"{tag}.cfg"
    meta_f = DATA_DIR / "jstate" / f"{tag}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and meta_f.exists():
        return out, json.loads(meta_f.read_text())
    try:
        stdout, _, dt, rc = run_cmd(["find_sj", eq_cfg, phi_target, out, dgamma, "1e-13", gmax], timeout=600, allow_rc2=True)
    except RuntimeError as e:
        print(f"[sj_SKIP] {tag}: {str(e)[:180]}", flush=True)
        return None, None
    if rc == 2:
        print(f"[sj_ALREADY_JAMMED] {tag} at phi={phi_target}", flush=True)
        return None, None
    kv = parse_kv(stdout.strip().splitlines()[-1])
    kv["elapsed"] = dt
    meta_f.write_text(json.dumps(kv))
    print(f"[sj] {tag} phi_j={kv.get('phi_j'):.6f} g_j={kv.get('gamma_j'):.5f} mu={kv.get('mu_xz'):.4f} maxF={kv.get('max_f'):.2e} ({dt:.1f}s)", flush=True)
    return out, kv

def ensure_match_p(j_cfg, P_target, tag):
    out_cfg = DATA_DIR / "matched" / f"{tag}.cfg"
    out_cs = DATA_DIR / "matched" / f"{tag}.cs"
    out_cfg.parent.mkdir(parents=True, exist_ok=True)
    if out_cfg.exists() and out_cs.exists() and out_cs.stat().st_size > 100:
        return out_cfg, out_cs, 0
    stdout, _, dt, rc = run_cmd(["match_p", j_cfg, P_target, out_cfg, out_cs, "1e-13"], timeout=600, allow_rc2=True)
    line = stdout.strip().splitlines()[-1]
    print(f"[match_p rc={rc}] {tag} ({dt:.1f}s) | {line}", flush=True)
    return out_cfg, out_cs, rc

def ensure_match_dphi(j_cfg, dphi, tag):
    out_cfg = DATA_DIR / "matched" / f"{tag}.cfg"
    out_cs = DATA_DIR / "matched" / f"{tag}.cs"
    out_cfg.parent.mkdir(parents=True, exist_ok=True)
    if out_cfg.exists() and out_cs.exists() and out_cs.stat().st_size > 100:
        return out_cfg, out_cs, 0
    stdout, _, dt, _ = run_cmd(["match_dphi", j_cfg, dphi, out_cfg, out_cs, "1e-13"], timeout=600)
    line = stdout.strip().splitlines()[-1]
    print(f"[match_dphi] {tag} ({dt:.1f}s) | {line}", flush=True)
    return out_cfg, out_cs

def ensure_shear(m_cfg, d, gmax, dglin, dgcoarse, ftol, max_steps, tag):
    out = DATA_DIR / "shear" / f"{tag}_{d}.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and out.stat().st_size > 500:
        return out
    if not Path(m_cfg).exists():
        print(f"[shear_SKIP] missing {m_cfg}", flush=True)
        return None
    _, _, dt, _ = run_cmd(["shear_curve", m_cfg, d, gmax, dglin, out, ftol, max_steps, dgcoarse], timeout=900)
    print(f"[shear] {tag}_{d} ({dt:.1f}s)", flush=True)
    return out

def load_el(el_path):
    if not el_path.exists():
        return []
    return [json.loads(line) for line in open(el_path) if line.strip()]

def save_el(el_path, recs):
    el_path.parent.mkdir(parents=True, exist_ok=True)
    with open(el_path, "w") as f:
        for r in recs:
            f.write(json.dumps(r) + "\n")

def run_elastic_all():
    t_start = time.time()
    el_path = DATA_DIR / "elastic_all.jsonl"
    recs = load_el(el_path)
    # Also ingest any prior elastic_N512.jsonl
    p_old = DATA_DIR / "elastic_N512.jsonl"
    seen = {(r["state"], r["N"], r["seed"], r.get("P_target"), r.get("dphi_tag")) for r in recs}
    if p_old.exists():
        for r in load_el(p_old):
            k = (r["state"], r["N"], r["seed"], r.get("P_target"), r.get("dphi_tag"))
            if k not in seen:
                recs.append(r); seen.add(k)
        save_el(el_path, recs)

    def add(state, N, seed, phi_eq, jmeta, Pt, dtag, cs):
        k = (state, N, seed, Pt, dtag)
        if k in seen: return
        rec = analyze_elastic_record(state, N, seed, phi_eq, jmeta["gamma_j"], Pt, dtag, cs,
                                     extra={"phi_j_exact": jmeta["phi_j"], "gamma_j_exact": jmeta["gamma_j"]})
        if rec is not None:
            recs.append(rec); seen.add(k); save_el(el_path, recs)

    configs = [
        (512,  [1001, 1002, 1003, 1004], 300, 1500, 400, 2500),
        (1024, [2001, 2002],             300, 1500, 400, 2500),
        (2048, [3001, 3002],             250, 1200, 350, 1800),
        (4096, [4001],                   200, 1000, 300, 1500),
    ]
    for N, seeds, eq62_s, eq62_f, eq64_s, eq64_f in configs:
        for s_idx, seed in enumerate(seeds):
            eq0 = ensure_eq(N, 0.0, seed, 0, 0)
            eq64 = ensure_eq(N, 0.64, seed + 200, eq64_s, eq64_f)
            specs = [
                ("EQ0_ISO",  0.0,  eq0,  None),
                ("EQ64_ISO", 0.64, eq64, None),
                ("EQ64_SJ1", 0.64, eq64, 0.666),
            ]
            if N <= 2048:
                specs.append(("EQ64_SJ2", 0.64, eq64, 0.658))
            if N <= 1024:
                eq62 = ensure_eq(N, 0.62, seed + 100, eq62_s, eq62_f)
                specs.append(("EQ62_ISO", 0.62, eq62, None))
                if N == 512:
                    specs.append(("EQ62_SJ", 0.62, eq62, 0.651))
            for st_name, phi_eq, eq_cfg, phi_sj in specs:
                jtag = f"N{N}_{st_name}_s{seed}"
                j_cfg, jmeta = ensure_iso_j(eq_cfg, jtag) if phi_sj is None else ensure_sj(eq_cfg, phi_sj, jtag, 0.01, 0.9)
                if j_cfg is None: continue
                if N == 512:
                    Ps = [1e-5, 1e-4, 1e-3]
                    if s_idx < 3 and st_name in ("EQ0_ISO", "EQ64_ISO", "EQ64_SJ1", "EQ64_SJ2"):
                        Ps = [1e-6] + Ps
                elif N == 1024:
                    Ps = [1e-5, 1e-4, 1e-3]
                    if st_name in ("EQ0_ISO", "EQ64_ISO", "EQ64_SJ1"):
                        Ps = [1e-6] + Ps
                elif N == 2048:
                    Ps = [1e-4, 1e-3] if s_idx == 0 else [1e-4]
                else:
                    Ps = [1e-4]
                for Pt in Ps:
                    ptag = f"P{Pt:.0e}".replace("-0", "-")
                    mtag = f"{jtag}_{ptag}"
                    _, m_cs, _ = ensure_match_p(j_cfg, Pt, mtag)
                    add(st_name, N, seed, phi_eq, jmeta, Pt, None, m_cs)
                # Matched dphi check (dphi = 2.5e-4) at N=1024
                if N == 1024 and st_name in ("EQ64_ISO", "EQ64_SJ1", "EQ64_SJ2"):
                    dtag = "dphi2.5e-4"
                    mtag = f"{jtag}_{dtag}"
                    _, m_cs = ensure_match_dphi(j_cfg, 2.5e-4, mtag)
                    add(st_name, N, seed, phi_eq, jmeta, None, dtag, m_cs)
    print(f"[STAGE DONE] ELASTIC_ALL in {(time.time()-t_start)/60:.2f} min, records={len(recs)}", flush=True)

def run_shear_n512():
    t_start = time.time()
    # 3 seeds at P0=1e-4 across all 6 J-plane states (fwd, rev, xy; yz on 2 seeds; pure on 2 seeds SJ1/SJ2)
    for s_idx, seed in enumerate([1001, 1002, 1003]):
        for st_name in ["EQ0_ISO", "EQ62_ISO", "EQ62_SJ", "EQ64_ISO", "EQ64_SJ1", "EQ64_SJ2"]:
            mtag = f"N512_{st_name}_s{seed}_P1e-4"
            m_cfg = DATA_DIR / "matched" / f"{mtag}.cfg"
            if not m_cfg.exists(): continue
            dirs = ["fwd", "rev", "xy"]
            if s_idx < 2: dirs.append("yz")
            if s_idx < 2 and st_name in ("EQ64_SJ1", "EQ64_SJ2"): dirs.append("pure")
            for d in dirs:
                ensure_shear(m_cfg, d, 0.85, 0.01, 0.025, "1e-11", 300000, mtag)
    # P0 scaling at 1e-5 and 1e-3 (2 seeds for EQ64_SJ1, 1 seed for EQ64_ISO, EQ64_SJ2; EQ0_ISO s1001 already done!)
    p_jobs = [
        (1001, "EQ64_ISO", [1e-5, 1e-3]),
        (1001, "EQ64_SJ1", [1e-5, 1e-3]),
        (1002, "EQ64_SJ1", [1e-5, 1e-3]),
        (1001, "EQ64_SJ2", [1e-5, 1e-3]),
        (1002, "EQ64_SJ2", [1e-5, 1e-3]),
    ]
    for seed, st_name, Ps in p_jobs:
        for Pt in Ps:
            ptag = f"P{Pt:.0e}".replace("-0", "-")
            mtag = f"N512_{st_name}_s{seed}_{ptag}"
            m_cfg = DATA_DIR / "matched" / f"{mtag}.cfg"
            if not m_cfg.exists(): continue
            for d in ["fwd", "rev", "xy"]:
                ensure_shear(m_cfg, d, 0.75, 0.01, 0.025, "1e-11", 300000, mtag)
    print(f"[STAGE DONE] SHEAR_N512 in {(time.time()-t_start)/60:.2f} min", flush=True)

def run_shear_fss():
    t_start = time.time()
    # N=1024 (2 seeds, P0=1e-4)
    for s_idx, seed in enumerate([2001, 2002]):
        for st_name in ["EQ0_ISO", "EQ64_ISO", "EQ64_SJ1", "EQ64_SJ2"]:
            mtag = f"N1024_{st_name}_s{seed}_P1e-4"
            m_cfg = DATA_DIR / "matched" / f"{mtag}.cfg"
            if not m_cfg.exists(): continue
            dirs = ["fwd", "rev", "xy"] + (["yz"] if s_idx == 0 else [])
            for d in dirs:
                ensure_shear(m_cfg, d, 0.80, 0.01, 0.025, "1e-11", 25000, mtag)
    # N=2048 (1 seed, P0=1e-4)
    for st_name in ["EQ0_ISO", "EQ64_ISO", "EQ64_SJ1"]:
        mtag = f"N2048_{st_name}_s3001_P1e-4"
        m_cfg = DATA_DIR / "matched" / f"{mtag}.cfg"
        if not m_cfg.exists(): continue
        for d in ["fwd", "rev", "xy"]:
            ensure_shear(m_cfg, d, 0.75, 0.01, 0.025, "1e-11", 25000, mtag)
    print(f"[STAGE DONE] SHEAR_FSS in {(time.time()-t_start)/60:.2f} min", flush=True)

def run_conv():
    t_start = time.time()
    m_cfg = DATA_DIR / "matched" / "N512_EQ64_SJ1_s1001_P1e-4.cfg"
    if m_cfg.exists():
        ensure_shear(m_cfg, "fwd", 0.3, 0.005, 0.005, "1e-12", 40000, "CONV_dg005_ft12")
        ensure_shear(m_cfg, "fwd", 0.3, 0.01,  0.01,  "1e-13", 50000, "CONV_dg010_ft13")
        ensure_shear(m_cfg, "rev", 0.3, 0.005, 0.005, "1e-12", 40000, "CONV_dg005_ft12")
        ensure_shear(m_cfg, "fwd", 1.6, 0.01,  0.025, "1e-11", 300000, "CONV_g16")
        ensure_shear(m_cfg, "rev", 1.6, 0.01,  0.025, "1e-11", 300000, "CONV_g16")
        ensure_shear(m_cfg, "xy",  1.6, 0.01,  0.025, "1e-11", 300000, "CONV_g16")
    # Reversibility check on N512 SJ1 & SJ2 s1001
    for tag in ["N512_EQ64_SJ1_s1001", "N512_EQ64_SJ2_s1001", "N1024_EQ64_SJ1_s2001", "N1024_EQ64_SJ2_s2001"]:
        jf = DATA_DIR / "jstate" / f"{tag}.json"
        if not jf.exists(): continue
        jmeta = json.loads(jf.read_text())
        out, _, _, _ = run_cmd(["reversibility_check", DATA_DIR / "jstate" / f"{tag}.cfg", jmeta["gamma_j"], 0.01, "1e-12"])
        print(f"[rev_check] {tag} g_j={jmeta['gamma_j']:.4f}: {out.strip()}", flush=True)
    # One N=4096 elastic check already in ELASTIC_ALL; add 1 N=512 EQ64_SJ1 P=1e-6 curve check for reverse unjamming scaling!
    m6 = DATA_DIR / "matched" / "N512_EQ64_SJ1_s1001_P1e-6.cfg"
    if m6.exists():
        for d in ["fwd", "rev", "xy"]:
            ensure_shear(m6, d, 0.35, 0.01, 0.02, "1e-11", 30000, "N512_EQ64_SJ1_s1001_P1e-6")
    # Also one N=512 EQ64_SJ1 s1001 at P=1e-4 finite-difference elastic cross-check
    if m_cfg.exists():
        out, _, _, _ = run_cmd(["fd_elastic", m_cfg, "1e-7", "1e-14"])
        (DATA_DIR / "conv_fd_elastic_N512_SJ1.txt").write_text(out)
    print(f"[STAGE DONE] CONV in {(time.time()-t_start)/60:.2f} min", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["ELASTIC_ALL", "SHEAR_N512", "SHEAR_FSS", "CONV", "ALL"])
    args = ap.parse_args()
    if args.stage in ("ELASTIC_ALL", "ALL"): run_elastic_all()
    if args.stage in ("SHEAR_N512", "ALL"): run_shear_n512()
    if args.stage in ("SHEAR_FSS", "ALL"): run_shear_fss()
    if args.stage in ("CONV", "ALL"): run_conv()
