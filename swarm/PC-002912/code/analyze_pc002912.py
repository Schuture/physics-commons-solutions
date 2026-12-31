#!/usr/bin/env python3
"""Deterministic full analysis & table-auditing script for PC-002912 (v2).
Reads raw sm_lsf outputs from ./.tmp/PC-002912/data_v2 (or CLI arg), computes:
  - Automated .snt interaction TBME audit (verifying nonzero V_pn for all p-n interactions;
    jj44pna is restricted strictly to pure-neutron Ni because upstream jj44pna.snt has V_pn == 0).
  - Exact benchmarks: 20Ne (D=640) vs KSHELL; exact full dsyevd vs FTLM on 60Ni (D=365),
    44Ca (full D=565), and 78Zn (full D=2533, NL=100 & NL=200); exact M=0 vs (2J+1) comparison.
  - Exact integrated leave-one-out ratio-jackknife SEMs (zero correlated-bin quadrature bias).
  - Elastic-free finite-energy metrics B[0.1, 2.0], bin-0 leakage B[0, 0.1], symmetric B_sym[0, 2],
    exponential fits (C0, TB, R^2) strictly excluding [0, 0.1) (rebinned over [0.1, 2.2) MeV),
    and separate detailed balance DB(0.05) vs DB(>=0.15).
  - Convergence tables on 66Ni (NL=60..200, R=4..12) and 75Cu (NL=60..200).
  - Pure-neutron chains (Ca, Ni), p-n chains (Cu, Zn, 70Zn, Sc, Ti, 56Fe), bare gs, V_pn ablations,
    and Brink-Axel T/Ex evolution.
"""
import os, sys, json, math, glob
import numpy as np

A_M1 = 1.15473e-8  # 16*pi/(9*(hbar*c)^3) * mu_N^2 [MeV^-3 mu_N^-2]

def audit_snt_tbmes(snt_dir):
    report = {}
    for fn in sorted(glob.glob(os.path.join(snt_dir, "*.snt"))):
        name = os.path.basename(fn)
        lines = []
        with open(fn) as f:
            for l in f:
                s = l.split("!")[0].strip()
                if s: lines.append(s)
        p0 = lines[0].split()
        np_orb, nn_orb = int(p0[0]), int(p0[1])
        idx = 1 + np_orb + nn_orb
        n_spe = int(lines[idx].split()[0]); idx += 1 + n_spe
        n_tbme = int(lines[idx].split()[0]); idx += 1
        max_pp = max_nn = max_pn = 0.0
        n_pn = n_pn_nz = 0
        for k in range(n_tbme):
            p = lines[idx + k].split()
            a, b, c, d = int(p[0]), int(p[1]), int(p[2]), int(p[3])
            v = abs(float(p[5]))
            ap, bp = (a <= np_orb), (b <= np_orb)
            if ap and bp: max_pp = max(max_pp, v)
            elif (not ap) and (not bp): max_nn = max(max_nn, v)
            else:
                n_pn += 1
                if v > 1e-12: n_pn_nz += 1
                max_pn = max(max_pn, v)
        report[name] = {
            "n_orb_p": np_orb, "n_orb_n": nn_orb, "n_tbme": n_tbme,
            "max_Vpp": round(max_pp, 5), "max_Vnn": round(max_nn, 5),
            "max_Vpn": round(max_pn, 5), "n_pn_entries": n_pn, "n_pn_nonzero": n_pn_nz
        }
    return report

def load_ftlm_run(pref, T=1.5, dE_rebin=0.3):
    sr_file = f"{pref}_ftlm_sr_T.tsv"
    th_file = f"{pref}_ftlm_thermo.tsv"
    T_file  = f"{pref}_ftlm_T.tsv"
    W_file  = f"{pref}_ftlm_W.tsv"
    st_file = f"{pref}_states.tsv"
    if not (os.path.exists(sr_file) and os.path.getsize(sr_file) > 100):
        return None
    name = os.path.basename(pref)
    # Guard: never include jj44pna p-n runs (jj44pna.snt has V_pn == 0)
    if "jj44pna" in name and not name.startswith("ni_jj44pna_"):
        return None

    out = {"name": name, "T": T}
    if os.path.exists(st_file) and os.path.getsize(st_file) > 20:
        st = np.loadtxt(st_file, skiprows=1)
        if st.ndim == 1: st = st[None, :]
        out["Egs"] = float(st[0, 1])
        j2s = st[st[:, 3] == 4]
        out["E_2p1"] = float(j2s[0, 2]) if len(j2s) > 0 else None

    out["thermo_all"] = {}
    with open(th_file) as f:
        hdr = f.readline().strip().split("\t")
        for line in f:
            p = line.strip().split("\t")
            if len(p) < 4: continue
            Tv = float(p[0])
            out["thermo_all"][str(Tv)] = {
                "Z": float(p[1]), "Ex": float(p[2]), "Ex_sem": float(p[3]),
                "occs": {hdr[i]: round(float(p[i]), 4) for i in range(4, len(p))}
            }
    if str(T) not in out["thermo_all"]:
        return None
    out["thermo"] = out["thermo_all"][str(T)]

    out["sr_all"] = {}
    with open(sr_file) as f:
        f.readline()
        for line in f:
            p = line.strip().split("\t")
            if len(p) < 7: continue
            mode, Tv = p[0], str(float(p[1]))
            d = {
                "B_inel": float(p[2]), "B_el": float(p[3]), "B_hist": float(p[4]),
                "B02": float(p[5]), "B25": float(p[6]),
            }
            if len(p) >= 16:
                d["B012"] = float(p[7]); d["B001"] = float(p[8]); d["Bsym02"] = float(p[9])
                d["B_inel_sem"] = float(p[10]); d["B02_sem"] = float(p[11])
                d["B012_sem"] = float(p[12]); d["B001_sem"] = float(p[13])
                d["Bsym02_sem"] = float(p[14]); d["B25_sem"] = float(p[15])
            out["sr_all"].setdefault(Tv, {})[mode] = d
    out["sr"] = out["sr_all"].get(str(T), {})

    raw_T = {}
    with open(T_file) as f:
        f.readline()
        for line in f:
            p = line.strip().split("\t")
            if len(p) < 5: continue
            raw_T.setdefault((p[0], float(p[1])), []).append((float(p[2]), float(p[3]), float(p[4])))

    def analyze_spec(rows, Tv, sr_entry=None):
        def win(lo, hi):
            return sum(v * 0.1 for e, v, _ in rows if lo <= e < hi)
        b001 = win(0.0, 0.1)
        bm01 = win(-0.1, 0.0)
        b012 = win(0.1, 2.0)
        b02  = b001 + b012
        bsym = 0.5 * (b001 + bm01) + b012
        b25  = win(2.0, 5.0)
        b5p  = win(5.0, 12.0)
        # Detailed balance at bin 0 (0.05 MeV) vs finite-energy bins [0.15, 2.15] MeV
        s_map = {round(e, 2): v for e, v, _ in rows}
        db_005 = None
        if s_map.get(0.05, 0.0) > 1e-4 and s_map.get(-0.05, 0.0) > 0:
            db_005 = s_map[-0.05] / (s_map[0.05] * math.exp(-0.05 / Tv))
        # Elastic-free rebin on [0.1, 5.8) MeV into 0.3 MeV bins (centers 0.25, 0.55, ..., 2.05, ...)
        nb = 19
        rebin_s = np.zeros(nb); rebin_dn = np.zeros(nb)
        for e, v, _ in rows:
            if 0.1 <= e < 0.1 + nb * dE_rebin:
                idx = int((e - 0.1 + 1e-9) / dE_rebin)
                if 0 <= idx < nb: rebin_s[idx] += v * 0.1 / dE_rebin
            elif -(0.1 + nb * dE_rebin) < e <= -0.1:
                idx = int((-e - 0.1 + 1e-9) / dE_rebin)
                if 0 <= idx < nb: rebin_dn[idx] += v * 0.1 / dE_rebin
        centers = 0.1 + (np.arange(nb) + 0.5) * dE_rebin
        f_e8 = (A_M1 / 3.0) * rebin_s * 1e8
        db_gt = []
        for idx in range(7):  # 0.25 .. 2.05 MeV
            ec = centers[idx]
            if rebin_s[idx] > 0.02 and rebin_dn[idx] > 0:
                db_gt.append(rebin_dn[idx] / (rebin_s[idx] * math.exp(-ec / Tv)))
        # Exponential fit strictly excluding [0, 0.1) MeV: 7 bins covering [0.1, 2.2) MeV
        mask = (centers <= 2.15) & (f_e8 > 0)
        C0, TB, se_TB, r2 = None, None, None, None
        if mask.sum() >= 3:
            x = centers[mask]; y = np.log(f_e8[mask])
            X = np.vstack([np.ones_like(x), x]).T
            a, b = np.linalg.lstsq(X, y, rcond=None)[0]
            yhat = a + b * x
            ss_res = float(np.sum((y - yhat) ** 2))
            ss_tot = float(np.sum((y - y.mean()) ** 2))
            r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
            C0 = float(math.exp(a))
            if b < -1e-4:
                TB = float(-1.0 / b)
                dof = len(x) - 2
                if dof > 0:
                    cov = (ss_res / dof) * np.linalg.inv(X.T @ X)
                    se_TB = float(math.sqrt(cov[1, 1]) / (b * b))
        res = {
            "B02": round(sr_entry["B02"] if sr_entry else b02, 5),
            "B02_sem": round(sr_entry.get("B02_sem", 0.0), 5) if sr_entry else None,
            "B012": round(sr_entry.get("B012", b012) if sr_entry else b012, 5),
            "B012_sem": round(sr_entry.get("B012_sem", 0.0), 5) if sr_entry else None,
            "B001": round(sr_entry.get("B001", b001) if sr_entry else b001, 5),
            "B001_sem": round(sr_entry.get("B001_sem", 0.0), 5) if sr_entry else None,
            "Bsym02": round(sr_entry.get("Bsym02", bsym) if sr_entry else bsym, 5),
            "Bsym02_sem": round(sr_entry.get("Bsym02_sem", 0.0), 5) if sr_entry else None,
            "B25": round(sr_entry["B25"] if sr_entry else b25, 5),
            "B25_sem": round(sr_entry.get("B25_sem", 0.0), 5) if sr_entry else None,
            "B5p": round(b5p, 5),
            "f_01_2_e8": round((A_M1 / 3.0) * (b012 / 1.9) * 1e8, 4),
            "C0_e8": round(C0, 4) if C0 is not None else None,
            "TB": round(TB, 3) if TB is not None else None,
            "se_TB": round(se_TB, 3) if se_TB is not None else None,
            "r2": round(r2, 3) if r2 is not None else None,
            "f_profile_01_e8": [round(float(x), 4) for x in f_e8[:12]],
            "db_005": round(float(db_005), 3) if db_005 is not None else None,
            "db_gt015": round(float(np.mean(db_gt)), 3) if db_gt else None,
        }
        return res

    out["spec"] = {m: analyze_spec(raw_T.get((m, T), []), T, out["sr"].get(m)) for m in out["sr"].keys()}
    out["tot_by_T"] = {}
    for Tv_str in sorted(out["thermo_all"].keys(), key=float):
        Tv = float(Tv_str)
        if ("tot", Tv) in raw_T:
            sp_t = analyze_spec(raw_T[("tot", Tv)], Tv, out["sr_all"][Tv_str].get("tot"))
            sp_t["Ex"] = round(out["thermo_all"][Tv_str]["Ex"], 3)
            sp_t["B_inel"] = round(out["sr_all"][Tv_str]["tot"]["B_inel"], 5)
            out["tot_by_T"][Tv_str] = sp_t

    # Exact interference decompositions on BOTH B[0,2] and elastic-free B[0.1,2]
    sp = out["spec"]
    sr = out["sr"]
    interf = {}
    for name_i, a, b in [("diag_sf", "diag", "sf"), ("p_n", "p", "n"), ("l_s", "l", "s")]:
        if "tot" in sp and a in sp and b in sp:
            t02, t012, t25 = sp["tot"]["B02"], sp["tot"]["B012"], sp["tot"]["B25"]
            i02  = t02  - sp[a]["B02"]  - sp[b]["B02"]
            i012 = t012 - sp[a]["B012"] - sp[b]["B012"]
            i25  = t25  - sp[a]["B25"]  - sp[b]["B25"]
            interf[name_i] = {
                "B02": round(i02, 5),   "frac02_pct":  round(100.0 * i02 / t02, 2)   if abs(t02) > 1e-9 else 0.0,
                "B012": round(i012, 5), "frac012_pct": round(100.0 * i012 / t012, 2) if abs(t012) > 1e-9 else 0.0,
                "B25": round(i25, 5),   "frac25_pct":  round(100.0 * i25 / t25, 2)   if abs(t25) > 1e-9 else 0.0,
                "a_frac012_pct": round(100.0 * sp[a]["B012"] / t012, 2) if abs(t012) > 1e-9 else 0.0,
                "b_frac012_pct": round(100.0 * sp[b]["B012"] / t012, 2) if abs(t012) > 1e-9 else 0.0,
            }
    out["interf"] = interf

    # Exact 3x3 operator partition M = M_P + M_{N_pf} + M_{N_g9} (when subset modes are present)
    req_3x3 = ("tot", "p", "n", "orb:8", "orbs:5+6+7", "orbs:1+2+3+4+5+6+7", "orbs:1+2+3+4+8")
    if all(m in sp for m in req_3x3):
        t012 = sp["tot"]["B012"]
        bp = sp["p"]["B012"]; bnpf = sp["orbs:5+6+7"]["B012"]; bng = sp["orb:8"]["B012"]
        bp_npf = sp["orbs:1+2+3+4+5+6+7"]["B012"]; bp_ng = sp["orbs:1+2+3+4+8"]["B012"]; bn = sp["n"]["B012"]
        i_p_npf = bp_npf - bp - bnpf
        i_p_ng = bp_ng - bp - bng
        i_npf_ng = bn - bnpf - bng
        net_ng = t012 - bp_npf
        pct = lambda x: round(100.0 * x / t012, 2) if abs(t012) > 1e-9 else 0.0
        out["op_3x3_ng9"] = {
            "P_B012": round(bp, 5), "P_pct": pct(bp),
            "Npf_B012": round(bnpf, 5), "Npf_pct": pct(bnpf),
            "Ng_B012": round(bng, 5), "Ng_pct": pct(bng),
            "I_P_Npf_B012": round(i_p_npf, 5), "I_P_Npf_pct": pct(i_p_npf),
            "I_P_Ng_B012": round(i_p_ng, 5), "I_P_Ng_pct": pct(i_p_ng),
            "I_Npf_Ng_B012": round(i_npf_ng, 5), "I_Npf_Ng_pct": pct(i_npf_ng),
            "excl8_B012": round(bp_npf, 5), "excl8_pct": pct(bp_npf),
            "excl8_TB": sp["orbs:1+2+3+4+5+6+7"]["TB"],
            "excl8_r2": sp["orbs:1+2+3+4+5+6+7"]["r2"],
            "net_ng9_op_B012": round(net_ng, 5), "net_ng9_op_pct": pct(net_ng),
            "recon_diff_B012": round(t012 - (bp + bnpf + bng + i_p_npf + i_p_ng + i_npf_ng), 5),
        }

    if os.path.exists(W_file):
        raw_W = {}
        with open(W_file) as f:
            f.readline()
            for line in f:
                p = line.strip().split("\t")
                if len(p) < 7 or p[0] != "tot": continue
                key = f"{float(p[1]):.0f}-{float(p[2]):.0f}"
                raw_W.setdefault(key, []).append((float(p[4]), float(p[5]), float(p[6])))
        out["micro_W"] = {}
        for k, rows in raw_W.items():
            b02  = sum(v * 0.1 for e, v, _ in rows if 0.0 < e < 2.0)
            b012 = sum(v * 0.1 for e, v, _ in rows if 0.1 <= e < 2.0)
            b25  = sum(v * 0.1 for e, v, _ in rows if 2.0 <= e < 5.0)
            out["micro_W"][k] = {"B02": round(b02, 5), "B012": round(b012, 5), "B25": round(b25, 5)}
    return out

def exact_canonical_M1(states_file, bm1_file, T=1.5, full_2j1=False, sr_file=None):
    st = np.loadtxt(states_file, skiprows=1)
    E = st[:, 1]; twoJ = st[:, 3].astype(int); E0 = E[0]
    w = ((twoJ + 1.0) if full_2j1 else np.ones_like(E)) * np.exp(-(E - E0) / T)
    Z = float(np.sum(w))
    Ex = float(np.sum(w * (E - E0)) / Z)
    bm = np.loadtxt(bm1_file, skiprows=1)
    i_idx = bm[:, 0].astype(int); eg = bm[:, 4]; bval = bm[:, 7]
    b_inel_sr = None
    if sr_file and os.path.exists(sr_file):
        sr_e = np.loadtxt(sr_file, skiprows=1, usecols=(0,1,2,3,5,6,7,8))
        b_inel_sr = round(float(np.sum(w * sr_e[:, 5]) / Z), 5)
    return {
        "dim": int(len(st)), "Z": round(Z, 4), "Ex": round(Ex, 4),
        "B_inel_bm": round(float(np.sum(w[i_idx] * bval) / Z), 5),
        "B_inel_sr": b_inel_sr,
        "B02":  round(float(np.sum(w[i_idx[(eg > 0.0) & (eg < 2.0)]] * bval[(eg > 0.0) & (eg < 2.0)]) / Z), 5),
        "B012": round(float(np.sum(w[i_idx[(eg >= 0.1) & (eg < 2.0)]] * bval[(eg >= 0.1) & (eg < 2.0)]) / Z), 5),
        "B001": round(float(np.sum(w[i_idx[(eg > 0.0) & (eg < 0.1)]] * bval[(eg > 0.0) & (eg < 0.1)]) / Z), 5),
        "B25":  round(float(np.sum(w[i_idx[(eg >= 2.0) & (eg < 5.0)]] * bval[(eg >= 2.0) & (eg < 5.0)]) / Z), 5),
    }

def exact_micro_comparison(states_file, bm1_file):
    st = np.loadtxt(states_file, skiprows=1)
    E = st[:, 1]; twoJ = st[:, 3].astype(int); E0 = E[0]
    bm = np.loadtxt(bm1_file, skiprows=1)
    i_idx = bm[:, 0].astype(int); eg = bm[:, 4]; bval = bm[:, 7]
    res = {}
    for lo, hi in [(3, 8), (4, 6), (6, 8)]:
        m = ((E - E0) >= lo) & ((E - E0) < hi)
        if m.sum() == 0: continue
        wm0 = m.astype(float); wf = m.astype(float) * (twoJ + 1.0)
        sel = (eg >= 0.1) & (eg < 2.0)
        b012_m0 = float(np.sum(wm0[i_idx[sel]] * bval[sel]) / np.sum(wm0))
        b012_f  = float(np.sum(wf[i_idx[sel]]  * bval[sel]) / np.sum(wf))
        res[f"{lo}-{hi}"] = {"M0_B012": round(b012_m0, 5), "full2J1_B012": round(b012_f, 5),
                             "ratio_M0_to_full": round(b012_m0 / b012_f, 4) if b012_f > 0 else None}
    return res

def audit_benchmarks(data_dir, ref_json, snt_dir):
    bench = {"snt_tbme_audit": audit_snt_tbmes(snt_dir)}
    if os.path.exists(ref_json) and os.path.exists(f"{data_dir}/bench_ne20_v2_states.tsv"):
        ref = json.load(open(ref_json))
        st = np.loadtxt(f"{data_dir}/bench_ne20_v2_states.tsv", skiprows=1)
        bm = np.loadtxt(f"{data_dir}/bench_ne20_v2_discrete_bm1.tsv", skiprows=1)
        sr = np.loadtxt(f"{data_dir}/bench_ne20_v2_sumrules.tsv", skiprows=1, usecols=(0,1,2,3,5,6,7,8))
        bm0 = bm[bm[:, 0] == 0]
        ediffs = [abs(st[i, 1] - r["E"]) for i, r in enumerate(ref["levels"][:20])]
        jok = sum(1 for i, r in enumerate(ref["levels"][:20]) if int(round(st[i, 3])) == r["twoJ"])
        bdiffs = [abs(bm0[i, 7] - r["BM1_fwd"]) for i, r in enumerate(ref["bm1_0p1_to_1p"][:15])]
        bench["ne20_usda_vs_kshell"] = {
            "dim": int(len(st)), "levels_checked": 20, "twoJ_matches": jok,
            "max_E_diff_MeV": float(f"{max(ediffs):.2e}"),
            "bm1_checked": 15, "max_BM1_diff_muN2": float(f"{max(bdiffs):.2e}"),
            "max_lsf_sumrule_err": float(f"{np.max(np.abs(sr[:, 7])):.2e}"),
            "Egs_sm_lsf": round(float(st[0, 1]), 6), "Egs_kshell": ref["levels"][0]["E"],
            "BM1_first_sm_lsf": round(float(bm0[0, 7]), 7), "BM1_first_kshell": ref["bm1_0p1_to_1p"][0]["BM1_fwd"]
        }
    for key, ex_pref, ft_pref in [
        ("ni60_jun45", "val_60ni_exact", "val_60ni_ftlm_R64"),
        ("ca44_gxpf1a", "val_44ca_exact", "val_44ca_ftlm"),
        ("zn78_jun45_NL100", "val_78zn_exact", "zn_jun45_A78_p"),
        ("zn78_jun45_NL200", "val_78zn_exact", "conv_zn78_NL200"),
        ("ti44_gxpf1a", "val_44ti_exact", "ti_gxpf1a_A44_p"),
    ]:
        if os.path.exists(f"{data_dir}/{ex_pref}_states.tsv") and os.path.exists(f"{data_dir}/{ft_pref}_ftlm_sr_T.tsv"):
            ft = load_ftlm_run(f"{data_dir}/{ft_pref}", T=1.5)
            sr_f = f"{data_dir}/{ex_pref}_sumrules.tsv" if os.path.exists(f"{data_dir}/{ex_pref}_sumrules.tsv") else None
            bench[key + "_exact_vs_ftlm"] = {}
            for Tv in [1.0, 1.5, 2.0]:
                ex = exact_canonical_M1(f"{data_dir}/{ex_pref}_states.tsv", f"{data_dir}/{ex_pref}_discrete_bm1.tsv", T=Tv, full_2j1=False, sr_file=sr_f)
                ex2 = exact_canonical_M1(f"{data_dir}/{ex_pref}_states.tsv", f"{data_dir}/{ex_pref}_discrete_bm1.tsv", T=Tv, full_2j1=True, sr_file=sr_f)
                fs = ft["sr_all"][str(Tv)]["tot"]
                b_ref = ex["B_inel_sr"] if ex["B_inel_sr"] is not None else ex["B_inel_bm"]
                bench[key + "_exact_vs_ftlm"][str(Tv)] = {
                    "dim": ex["dim"], "exact_M0_Ex": ex["Ex"], "ftlm_Ex": round(ft["thermo_all"][str(Tv)]["Ex"], 4),
                    "exact_M0_B02": ex["B02"], "ftlm_B02": round(fs["B02"], 5),
                    "rel_B02_pct": round(100.0 * (fs["B02"] - ex["B02"]) / ex["B02"], 2) if ex["B02"] > 0 else None,
                    "exact_M0_B012": ex["B012"], "ftlm_B012": round(fs["B012"], 5),
                    "rel_B012_pct": round(100.0 * (fs["B012"] - ex["B012"]) / ex["B012"], 2) if ex["B012"] > 0 else None,
                    "exact_M0_B001": ex["B001"], "ftlm_B001": round(fs["B001"], 5),
                    "exact_M0_B_inel": b_ref, "ftlm_B_inel": round(fs["B_inel"], 5),
                    "rel_B_inel_pct": round(100.0 * (fs["B_inel"] - b_ref) / b_ref, 2) if b_ref > 0 else None,
                    "full_2J1_Ex": ex2["Ex"], "full_2J1_B012": ex2["B012"],
                }
            if key in ("ni60_jun45", "ca44_gxpf1a", "zn78_jun45_NL100"):
                bench[key.split("_NL")[0] + "_micro_M0_vs_2J1"] = exact_micro_comparison(
                    f"{data_dir}/{ex_pref}_states.tsv", f"{data_dir}/{ex_pref}_discrete_bm1.tsv"
                )
    return bench

def fmt(v, d=3):
    return "--" if v is None else f"{v:.{d}f}"

def print_tables(runs, bench):
    def row(k):
        r = runs[k]; sp = r["spec"]["tot"]; th = r["thermo"]; sr = r["sr"]["tot"]
        diag_012 = 100.0 * r["spec"]["diag"]["B012"] / sp["B012"] if "diag" in r["spec"] and abs(sp["B012"]) > 1e-9 else None
        sf_012   = 100.0 * r["spec"]["sf"]["B012"]   / sp["B012"] if "sf" in r["spec"]   and abs(sp["B012"]) > 1e-9 else None
        dsf_012  = r["interf"]["diag_sf"]["frac012_pct"] if "diag_sf" in r["interf"] else None
        pn_012   = r["interf"]["p_n"]["frac012_pct"] if "p_n" in r["interf"] else None
        pn_25    = r["interf"]["p_n"]["frac25_pct"]  if "p_n" in r["interf"] else None
        ls_012   = r["interf"]["l_s"]["frac012_pct"] if "l_s" in r["interf"] else None
        return (k, th["Ex"], sr["B_inel"], sp["B02"], sp["B02_sem"], sp["B012"], sp["B012_sem"],
                sp["B001"], sp["Bsym02"], sp["B25"], sp["C0_e8"], sp["TB"], sp["r2"],
                diag_012, sf_012, dsf_012, pn_012, pn_25, ls_012, sp["db_005"], sp["db_gt015"])

    print("\n=== BENCHMARKS & SNT AUDIT ===")
    print(json.dumps(bench, indent=2))

    print("\n=== CONVERGENCE: 66Ni (NL & R), 75Cu (NL), 78Zn (NL) ===")
    print("| Run | Ex | B_inel | B[0,2] (sem) | B[0.1,2] (sem) | B[0,0.1] | B[2,5] | diag012% | pn012% | TB(>=0.1) | R2 | DB(0.05) | DB(>=0.15) |")
    for k in ["conv_ni66_NL60", "conv_ni66_NL100", "conv_ni66_NL150", "conv_ni66_NL200",
              "conv_ni66_R4", "conv_ni66_R12",
              "conv_cu75_NL60", "conv_cu75_NL100", "conv_cu75_NL150", "conv_cu75_NL200",
              "zn_jun45_A78_p", "conv_zn78_NL200"]:
        if k in runs:
            v = row(k)
            print(f"| {k} | {v[1]:.2f} | {v[2]:.3f} | {v[3]:.4f} ({v[4]:.4f}) | {v[5]:.4f} ({v[6]:.4f}) | {v[7]:.4f} | {v[9]:.4f} | {fmt(v[13],1)} | {fmt(v[16],1)} | {fmt(v[11],2)} | {fmt(v[12],2)} | {fmt(v[19],2)} | {fmt(v[20],3)} |")

    for title, keys in [
        ("PURE-NEUTRON Ca CHAIN (gxpf1a & kb3g)",
         [f"ca_{inter}_A{40+nn}_p" for inter in ["gxpf1a", "kb3g"] for nn in range(2, 20, 2)]),
        ("PURE-NEUTRON Ni CHAIN (jun45 & jj44pna valid V_nn)",
         [f"ni_{inter}_A{56+nn}_p" for inter in ["jun45", "jj44pna"] for nn in range(2, 22, 2)]),
        ("Cu & Zn CHAINS (jun45 ONLY — valid V_pn != 0)",
         [k for k in sorted(runs.keys()) if k.startswith("cu_jun45_") or k.startswith("zn_jun45_") or k.startswith("zn70_jun45_")]),
        ("pf-SHELL p-n CHAINS: Sc, Ti, 56Fe (gxpf1a & kb3g)",
         [k for k in sorted(runs.keys()) if k.startswith("sc_") or k.startswith("ti_") or k.startswith("fe56_")]),
        ("BARE vs QUENCHED gs SENSITIVITY",
         ["zn_jun45_A60_p", "bare_zn60", "zn_jun45_A78_p", "bare_zn78",
          "ti_gxpf1a_A44_p", "bare_ti44", "ti_gxpf1a_A60_p", "bare_ti60"]),
        ("CAUSAL V_pn ABLATION (alpha_pn = 0.00 .. 1.00; BOTH B[0.1,2] & B_sym[0,2]!)",
         [k for k in sorted(runs.keys()) if k.startswith("abl_")]),
    ]:
        print(f"\n=== {title} ===")
        print("| Run | Ex | B_inel | B[0,2] (sem) | B[0.1,2] (sem) | B[0,0.1] | Bsym[0,2] | B[2,5] | C0e8 | TB | R2 | diag012% | sf012% | pn012% | pn25% | ls012% | DB005 | DB>=015 |")
        for k in keys:
            if k in runs:
                v = row(k)
                print(f"| {k} | {v[1]:.2f} | {v[2]:.3f} | {v[3]:.4f} ({v[4]:.4f}) | {v[5]:.4f} ({v[6]:.4f}) | {v[7]:.4f} | {v[8]:.4f} | {v[9]:.4f} | {fmt(v[10],2)} | {fmt(v[11],2)} | {fmt(v[12],2)} | {fmt(v[13],1)} | {fmt(v[14],1)} | {fmt(v[16],1)} | {fmt(v[17],1)} | {fmt(v[18],1)} | {fmt(v[19],2)} | {fmt(v[20],3)} |")

    print("\n=== ORBITAL-RESOLVED CONTRIBUTIONS (B[0.1,2] / occ) ===")
    for k in sorted(runs.keys()):
        r = runs[k]
        orbs = [m for m in r["spec"].keys() if m.startswith("orb:")]
        if orbs:
            tot012 = r["spec"]["tot"]["B012"]
            parts = []
            for om in sorted(orbs, key=lambda s: int(s.split(":")[1])):
                oid = om.split(":")[1]
                b012 = r["spec"][om]["B012"]; b25 = r["spec"][om]["B25"]
                occ = r["thermo"]["occs"].get(f"occ_{oid}", None)
                pct = 100.0 * b012 / tot012 if abs(tot012) > 1e-9 else 0.0
                parts.append(f"{om}(occ={fmt(occ,2)}, B012={b012:.4f}[{pct:.1f}%], B25={b25:.4f})")
            print(f"{k}: tot012={tot012:.4f} | " + "; ".join(parts))

    print("\n=== ZN70 & ZN66-78 MECHANISM SEPARATION (EXACT 3x3 OPERATOR BUDGET: P, N_pf, N_g9/2) ===")
    sep_keys = [k for k in sorted(runs.keys()) if "op_3x3_ng9" in runs[k]]
    if sep_keys:
        print("| Run | Ex | <n_g9> | B[0.1,2] (sem) | P% | Npf% | Ng9% | I(P,Npf)% | I(P,Ng9)% | I(Npf,Ng9)% | excl8% | net_Ng9_op% | TB(excl8->tot) | R2 |")
        for k in sep_keys:
            r = runs[k]; sp = r["spec"]["tot"]; th = r["thermo"]; b3 = r["op_3x3_ng9"]
            occ8 = th["occs"].get("occ_8", 0.0)
            print(f"| {k} | {th['Ex']:.2f} | {occ8:.2f} | {sp['B012']:.4f} ({sp['B012_sem']:.4f}) | {b3['P_pct']:.1f} | {b3['Npf_pct']:.1f} | {b3['Ng_pct']:.1f} | {b3['I_P_Npf_pct']:+.1f} | {b3['I_P_Ng_pct']:+.1f} | {b3['I_Npf_Ng_pct']:+.1f} | {b3['excl8_pct']:.1f} | {b3['net_ng9_op_pct']:+.1f} | {fmt(b3['excl8_TB'],2)}->{fmt(sp['TB'],2)} | {fmt(sp['r2'],2)} |")

    print("\n=== DIAGONAL FRACTION AUDIT ACROSS RISING FITS (TB > 0, R2 >= 0.5) ===")
    pn_unblk, pn_blk, ni_mid, ni_wing = [], [], [], []
    for k, r in sorted(runs.items()):
        if any(k.startswith(p) for p in ("abl_", "conv_", "val_", "bare_", "sep_")):
            if k != "conv_ni66_R12":
                continue
        sp = r["spec"]["tot"]
        if sp["TB"] is None or (sp["r2"] is not None and sp["r2"] < 0.5):
            continue
        if "diag" not in r["spec"] or abs(sp["B012"]) < 1e-9:
            continue
        dp = round(100.0 * r["spec"]["diag"]["B012"] / sp["B012"], 1)
        if k.startswith("ni_jun45_") or k.startswith("ni_jj44pna_") or k == "conv_ni66_R12":
            if any(a in k for a in ("A70", "A72", "A74", "A76")):
                ni_wing.append((dp, k, sp["TB"], sp["r2"]))
            else:
                ni_mid.append((dp, k, sp["TB"], sp["r2"]))
        elif any(k.startswith(p) for p in ("cu_", "zn_", "zn70_", "sc_", "ti_", "fe56_")):
            if "blk" in k:
                pn_blk.append((dp, k, sp["TB"], sp["r2"]))
            else:
                pn_unblk.append((dp, k, sp["TB"], sp["r2"]))
    for label, grp in [("Unblocked p-n rising (R2>=0.5)", pn_unblk),
                       ("pi-g9/2-blocked p-n rising (R2>=0.5)", pn_blk),
                       ("Pure-n Ni mid-shell peak (R2>=0.5)", ni_mid),
                       ("Pure-n Ni upper wing A=70-74 (R2>=0.5)", ni_wing)]:
        if grp:
            vals = [x[0] for x in grp]
            print(f"  {label}: {min(vals):.1f}% - {max(vals):.1f}% ({len(grp)} runs; min={min(grp)[1]}, max={max(grp)[1]})")

    print("\n=== BRINK-AXEL T-EVOLUTION & MICROCANONICAL Ex WINDOWS (ELASTIC-FREE B[0.1,2]) ===")
    for k in ["conv_ni66_NL100", "zn_jun45_A60_p", "zn70_jun45_act_ng2", "zn_jun45_A78_p",
              "ti_gxpf1a_A44_p", "ti_gxpf1a_A60_p", "fe56_gxpf1a_tm3", "cu_jun45_A75_m"]:
        if k not in runs: continue
        r = runs[k]
        tline = " | ".join([f"T={tv}(Ex={d['Ex']:.1f}): B012={d['B012']:.3f}, B25={d['B25']:.3f}, TB={fmt(d['TB'],2)}"
                            for tv, d in r["tot_by_T"].items()])
        wline = " | ".join([f"Ex[{wk}]: B012={d['B012']:.3f}, B25={d['B25']:.3f}"
                            for wk, d in sorted(r.get("micro_W", {}).items())])
        print(f"{k}\n  T: {tline}\n  W: {wline}")

if __name__ == "__main__":
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if len(sys.argv) >= 2 and sys.argv[1] == "--audit-json":
        in_json = sys.argv[2] if len(sys.argv) >= 3 else os.path.join(base, "results_summary.json")
        payload = json.load(open(in_json))
        print(f"Auditing {len(payload['runs'])} archived FTLM runs from {in_json}")
        print_tables(payload["runs"], payload["benchmarks"])
        sys.exit(0)
    data_dir = sys.argv[1] if len(sys.argv) > 1 else "./.tmp/PC-002912/data_v2"
    out_json = sys.argv[2] if len(sys.argv) > 2 else os.path.join(base, "results_summary.json")
    ref_json = os.path.join(base, "snt", "ne20_usda_kshell_ref.json")
    snt_dir  = os.path.join(base, "snt")
    files = sorted(glob.glob(f"{data_dir}/*_ftlm_sr_T.tsv"))
    runs = {}
    for fp in files:
        pref = fp[:-len("_ftlm_sr_T.tsv")]
        res = load_ftlm_run(pref, T=1.5)
        if res: runs[os.path.basename(pref)] = res
    bench = audit_benchmarks(data_dir, ref_json, snt_dir)
    payload = {"n_ftlm_runs": len(runs), "benchmarks": bench, "runs": runs}
    with open(out_json, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Audited {len(runs)} clean FTLM runs + benchmarks -> {out_json}")
    print_tables(runs, bench)
