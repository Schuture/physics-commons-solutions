#!/usr/bin/env python3
"""Independent end-to-end verification & benchmark script for PC-002912.
Compiles sm_lsf.cpp and runs from scratch (<= 2 CPU cores):
  1. Exact 20Ne (usda.snt) energies & 0+_1 -> 1+ B(M1) vs KSHELL reference,
     exact discrete vs LSF agreement, and non-energy-weighted sum-rule identity.
  2. Exact full dsyevd vs FTLM canonical M1 strength on 60Ni (jun45.snt) and 44Ca (gxpf1a.snt).
  3. Reproducible spot-checks of the core physics results:
     - 44Ti vs 60Ti (gxpf1a) p-n interference sign flip (+25% -> -55%) & finite-Eg V_pn ablation,
     - 70Zn (ng0, D=19) vs 68Zn (ng0, active nu-pf, D=906) vs 72Zn (ng2, active nu-g9/2, D=411)
       separating N=40 neutron unfreezing from direct nu-g9/2 vs p-nu(g9/2) interference.
"""
import os, sys, json, math, subprocess, tempfile, time
import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CPP  = os.path.join(BASE, "code", "sm_lsf.cpp")
BIN  = os.path.join(BASE, "code", "sm_lsf")
SNT  = os.path.join(BASE, "snt")
REF  = os.path.join(SNT, "ne20_usda_kshell_ref.json")
A_M1 = 1.15473e-8  # MeV^-3 mu_N^-2

def compile_bin(bin_path):
    cmd = ["g++", "-O3", "-march=native", "-fopenmp", CPP, "-o", bin_path, "-llapack", "-lblas", "-lm"]
    print("[BUILD]", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)

def run_sm(bin_path, args, threads=2):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    r = subprocess.run([bin_path] + args, env=env, capture_output=True, text=True, check=True)
    return r.stdout

def exact_canonical_M1(states_file, bm1_file, T=1.5, full_2j1=False):
    st = np.loadtxt(states_file, skiprows=1)
    E = st[:, 1]
    twoJ = st[:, 3].astype(int)
    E0 = E[0]
    w = ((twoJ + 1.0) if full_2j1 else np.ones_like(E)) * np.exp(-(E - E0) / T)
    Z = float(np.sum(w))
    Ex_avg = float(np.sum(w * (E - E0)) / Z)
    bm = np.loadtxt(bm1_file, skiprows=1)
    i_idx = bm[:, 0].astype(int)
    eg = bm[:, 4]
    bval = bm[:, 7]
    # Note: FTLM traces over fixed-M (M=0) subspace where every spin J>=0 appears once (w = exp(-beta E)).
    # By Wigner-Eckart, sum_mu |<f,M+mu|M1_mu|i,M>|^2 = sum_f B(M1; i->f) is strictly M-independent.
    B_tot = float(np.sum(w[i_idx] * bval) / Z)
    B02   = float(np.sum(w[i_idx[(eg > 0.0) & (eg < 2.0)]] * bval[(eg > 0.0) & (eg < 2.0)]) / Z)
    B012  = float(np.sum(w[i_idx[(eg >= 0.1) & (eg < 2.0)]] * bval[(eg >= 0.1) & (eg < 2.0)]) / Z)
    B25   = float(np.sum(w[i_idx[(eg >= 2.0) & (eg < 5.0)]] * bval[(eg >= 2.0) & (eg < 5.0)]) / Z)
    return {"Z": Z, "Ex": Ex_avg, "B_inel": B_tot, "B02": B02, "B012": B012, "B25": B25}

def load_sr_T(sr_file, T=1.5):
    res = {}
    with open(sr_file) as f:
        hdr = f.readline().strip().split("\t")
        for line in f:
            p = line.strip().split("\t")
            if len(p) >= 7 and abs(float(p[1]) - T) < 1e-6:
                d = {"B_inel": float(p[2]), "B_el": float(p[3]),
                     "B_hist": float(p[4]), "B02": float(p[5]), "B25": float(p[6])}
                if len(p) >= 16:
                    d["B012"] = float(p[7]); d["B001"] = float(p[8]); d["Bsym02"] = float(p[9])
                    d["B02_sem"] = float(p[11]); d["B012_sem"] = float(p[12])
                res[p[0]] = d
    return res

def main():
    t0 = time.time()
    threads = int(os.environ.get("OMP_NUM_THREADS", "2"))
    out_report = {}
    with tempfile.TemporaryDirectory(prefix="pc002912_ver_") as tmp:
        bin_path = os.path.join(tmp, "sm_lsf")
        compile_bin(bin_path)
        # 1. 20Ne exact vs KSHELL benchmark
        p_ne = os.path.join(tmp, "ne20")
        run_sm(bin_path, ["--snt", os.path.join(SNT, "usda.snt"), "--np", "2", "--nn", "2",
                "--twoM", "0", "--par", "1", "--exact", "--discrete_bm1", "--neig", "640",
                "--gsp", "5.0271", "--gsn", "-3.4435", "--nlsf", "150",
                "--lsf_max", "20", "--out", p_ne], threads=threads)
        ref = json.load(open(REF))
        st = np.loadtxt(p_ne + "_states.tsv", skiprows=1)
        bm = np.loadtxt(p_ne + "_discrete_bm1.tsv", skiprows=1)
        sr = np.loadtxt(p_ne + "_sumrules.tsv", skiprows=1, usecols=(0,1,2,3,5,6,7,8))

        lvl_diffs = []
        j_matches = 0
        for idx, r in enumerate(ref["levels"][:20]):
            lvl_diffs.append(abs(st[idx, 1] - r["E"]))
            if int(round(st[idx, 3])) == r["twoJ"]:
                j_matches += 1
        bm0 = bm[bm[:, 0] == 0]
        bm_diffs = []
        for idx, r in enumerate(ref["bm1_0p1_to_1p"][:15]):
            bm_diffs.append(abs(bm0[idx, 7] - r["BM1_fwd"]))
        max_sr_err = float(np.max(np.abs(sr[:, 7])))
        out_report["ne20_kshell"] = {
            "n_levels_checked": 20, "twoJ_exact_matches": j_matches,
            "max_E_diff_MeV": float(max(lvl_diffs)),
            "n_bm1_checked": 15, "max_BM1_diff_muN2": float(max(bm_diffs)),
            "max_sumrule_err": max_sr_err,
            "pass": (j_matches == 20 and max(lvl_diffs) < 1e-4 and max(bm_diffs) < 1e-6 and max_sr_err < 1e-12)
        }
        print("[BENCH 1] 20Ne vs KSHELL:", json.dumps(out_report["ne20_kshell"]))

        # 2. Exact full dsyevd vs FTLM on 60Ni (jun45, D=365) and 44Ca (gxpf1a, D=565!)
        for tag, snt_name, nn, gsq, nl, dim_full in [("ni60_jun45", "jun45.snt", 4, 0.7, 150, 365),
                                                     ("ca44_gxpf1a", "gxpf1a.snt", 4, 0.75, 120, 565)]:
            pe = os.path.join(tmp, tag + "_ex")
            pf = os.path.join(tmp, tag + "_ft")
            run_sm(bin_path, ["--snt", os.path.join(SNT, snt_name), "--np", "0", "--nn", str(nn),
                    "--twoM", "0", "--par", "1", "--exact", "--discrete_bm1",
                    "--neig", str(dim_full), "--gs_quench", str(gsq),
                    "--nlsf", "2", "--lsf_max", str(dim_full), "--out", pe], threads=threads)
            run_sm(bin_path, ["--snt", os.path.join(SNT, snt_name), "--np", "0", "--nn", str(nn),
                    "--twoM", "0", "--par", "1", "--ftlm", "64", "--nlsf", str(nl),
                    "--gs_quench", str(gsq), "--modes", "tot", "--out", pf], threads=threads)
            ex15 = exact_canonical_M1(pe + "_states.tsv", pe + "_discrete_bm1.tsv", T=1.5, full_2j1=False)
            st_e = np.loadtxt(pe + "_states.tsv", skiprows=1)
            sr_e = np.loadtxt(pe + "_sumrules.tsv", skiprows=1, usecols=(0,1,2,3,5,6,7,8))
            w_e = np.exp(-(st_e[:, 1] - st_e[0, 1]) / 1.5)
            ex15_sr_tot = float(np.sum(w_e * sr_e[:, 5]) / np.sum(w_e))
            ft15 = load_sr_T(pf + "_ftlm_sr_T.tsv", T=1.5)["tot"]
            rel_02 = 100.0 * (ft15["B02"] - ex15["B02"]) / ex15["B02"]
            rel_012 = 100.0 * (ft15["B012"] - ex15["B012"]) / ex15["B012"]
            rel_tot = 100.0 * (ft15["B_inel"] - ex15_sr_tot) / ex15_sr_tot
            out_report[tag + "_exact_vs_ftlm_T15"] = {
                "dim_full": dim_full,
                "exact_M0_B02": round(ex15["B02"], 5), "ftlm_B02": round(ft15["B02"], 5), "rel_err_B02_pct": round(rel_02, 2),
                "exact_M0_B012": round(ex15["B012"], 5), "ftlm_B012": round(ft15["B012"], 5), "rel_err_B012_pct": round(rel_012, 2),
                "exact_M0_B_inel_sr": round(ex15_sr_tot, 5), "ftlm_B_inel": round(ft15["B_inel"], 5), "rel_err_B_inel_pct": round(rel_tot, 2),
                "pass": (abs(rel_02) < 5.0 and abs(rel_012) < 5.0 and abs(rel_tot) < 5.0)
            }
            print(f"[BENCH 2] {tag} Exact(M=0) vs FTLM (T=1.5):", json.dumps(out_report[tag + "_exact_vs_ftlm_T15"]))

        # 3. Quick physics spot-checks (44Ti vs 60Ti p-n flip & finite-Eg V_pn ablation alpha=0.25 -> 1.0)
        p_t44 = os.path.join(tmp, "ti44"); p_t60 = os.path.join(tmp, "ti60"); p_t44_025 = os.path.join(tmp, "ti44_a025")
        run_sm(bin_path, ["--snt", os.path.join(SNT, "gxpf1a.snt"), "--np", "2", "--nn", "2", "--twoM", "0", "--par", "1",
                "--ftlm", "16", "--nlsf", "100", "--gs_quench", "0.75", "--modes", "tot,diag,sf,p,n", "--out", p_t44], threads=threads)
        run_sm(bin_path, ["--snt", os.path.join(SNT, "gxpf1a.snt"), "--np", "2", "--nn", "18", "--twoM", "0", "--par", "1",
                "--ftlm", "16", "--nlsf", "100", "--gs_quench", "0.75", "--modes", "tot,diag,sf,p,n", "--out", p_t60], threads=threads)
        run_sm(bin_path, ["--snt", os.path.join(SNT, "gxpf1a.snt"), "--np", "2", "--nn", "2", "--twoM", "0", "--par", "1",
                "--ftlm", "16", "--nlsf", "100", "--gs_quench", "0.75", "--alpha_pn", "0.25", "--modes", "tot,diag,p,n", "--out", p_t44_025], threads=threads)
        sr44 = load_sr_T(p_t44 + "_ftlm_sr_T.tsv", 1.5)
        sr60 = load_sr_T(p_t60 + "_ftlm_sr_T.tsv", 1.5)
        sr44_025 = load_sr_T(p_t44_025 + "_ftlm_sr_T.tsv", 1.5)
        pn44 = 100.0 * (sr44["tot"]["B012"] - sr44["p"]["B012"] - sr44["n"]["B012"]) / sr44["tot"]["B012"]
        pn60 = 100.0 * (sr60["tot"]["B012"] - sr60["p"]["B012"] - sr60["n"]["B012"]) / sr60["tot"]["B012"]
        out_report["spot_check_ti44_ti60"] = {
            "ti44_B012": round(sr44["tot"]["B012"], 4), "ti44_pn_012_pct": round(pn44, 1),
            "ti60_B012": round(sr60["tot"]["B012"], 4), "ti60_pn_012_pct": round(pn60, 1),
            "ti44_a025_B012": round(sr44_025["tot"]["B012"], 4), "ti44_a100_B012": round(sr44["tot"]["B012"], 4),
            "pass": (pn44 > 15.0 and pn60 < -40.0 and sr44_025["tot"]["B012"] > 2.2 * sr44["tot"]["B012"])
        }
        print("[SPOT 3] Ti44/Ti60 finite-Eg p-n flip & V_pn ablation:", json.dumps(out_report["spot_check_ti44_ti60"]))

        # 4. Zn70 frozen-vs-active & 3x3 operator separation spot-check (70Zn ng0 vs 68Zn ng0 vs 72Zn ng2)
        m_sep = "tot,p,n,orb:8,orbs:5+6+7,orbs:1+2+3+4+5+6+7,orbs:1+2+3+4+8"
        p_z70 = os.path.join(tmp, "zn70_ng0"); p_z68 = os.path.join(tmp, "zn68_ng0"); p_z72 = os.path.join(tmp, "zn72_ng2")
        run_sm(bin_path, ["--snt", os.path.join(SNT, "jun45.snt"), "--np", "2", "--nn", "12", "--twoM", "0", "--par", "1",
                "--max_n", "8:0", "--ftlm", "32", "--nlsf", "100", "--gs_quench", "0.70", "--modes", m_sep, "--out", p_z70], threads=threads)
        run_sm(bin_path, ["--snt", os.path.join(SNT, "jun45.snt"), "--np", "2", "--nn", "10", "--twoM", "0", "--par", "1",
                "--max_n", "8:0", "--ftlm", "16", "--nlsf", "100", "--gs_quench", "0.70", "--modes", m_sep, "--out", p_z68], threads=threads)
        run_sm(bin_path, ["--snt", os.path.join(SNT, "jun45.snt"), "--np", "2", "--nn", "14", "--twoM", "0", "--par", "1",
                "--max_n", "8:2", "--ftlm", "16", "--nlsf", "100", "--gs_quench", "0.70", "--modes", m_sep, "--out", p_z72], threads=threads)
        s70 = load_sr_T(p_z70 + "_ftlm_sr_T.tsv", 1.5)
        s68 = load_sr_T(p_z68 + "_ftlm_sr_T.tsv", 1.5)
        s72 = load_sr_T(p_z72 + "_ftlm_sr_T.tsv", 1.5)
        ip_npf_68 = 100.0 * (s68["orbs:1+2+3+4+5+6+7"]["B012"] - s68["p"]["B012"] - s68["orbs:5+6+7"]["B012"]) / s68["tot"]["B012"]
        ng_72_pct = 100.0 * s72["orb:8"]["B012"] / s72["tot"]["B012"]
        ip_ng_72  = 100.0 * (s72["orbs:1+2+3+4+8"]["B012"] - s72["p"]["B012"] - s72["orb:8"]["B012"]) / s72["tot"]["B012"]
        out_report["spot_check_zn70_separation"] = {
            "zn70_ng0_B012": round(s70["tot"]["B012"], 4), "zn70_ng0_Bn": round(s70["n"]["B012"], 5),
            "zn68_ng0_B012": round(s68["tot"]["B012"], 4), "zn68_ng0_I_P_Npf_pct": round(ip_npf_68, 1),
            "zn72_ng2_B012": round(s72["tot"]["B012"], 4), "zn72_ng2_orb8_pct": round(ng_72_pct, 1),
            "zn72_ng2_I_P_Ng_pct": round(ip_ng_72, 1),
            "pass": (s70["n"]["B012"] < 1e-8 and s68["tot"]["B012"] > 8.0 * s70["tot"]["B012"]
                     and ip_npf_68 < -15.0 and ng_72_pct < 6.0 and ip_ng_72 > 15.0)
        }
        print("[SPOT 4] Zn70 frozen-vs-active & nu-g9/2 interference separation:", json.dumps(out_report["spot_check_zn70_separation"]))

    all_pass = all(v["pass"] for v in out_report.values())
    print(f"\nALL BENCHMARKS PASSED = {all_pass} (wall time {time.time()-t0:.1f}s)")
    if not all_pass:
        sys.exit(1)

if __name__ == "__main__":
    main()
