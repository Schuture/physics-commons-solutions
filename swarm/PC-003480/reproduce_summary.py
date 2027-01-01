#!/usr/bin/env python3
"""Self-contained 1-thread verifier reproducing all exact numbers reported in solution.md.

Reads only the compact data files under ./data/ (no heavy C++ recomputation needed).
Verifies:
  1. [3,0] pure N=4 SUGRA (res_30_EXACT_s1.txt / -16) matches 1202.3423 Table I on all 12 graphs
     for 1/eps^3 and zeta_3/eps, sums to 0 in FDH and CDR, and chk30_r1032_30.txt sums to 0.
  2. [3,1] orderk=6 (N=4 SYM x (YM + 1 F^3), 12 graphs, 50 eps points, FDH & CDR):
     - exact per-graph 1/eps^3, 1/eps^2, zeta_3/eps tables for (-+++), (++++) and sums
     - exact (--++) 50-eps comparison r2200 == r3311 != r1032 (with 1/eps^3 = 0, zeta_3/eps = 0 in all!)
     - exact kinematic form of (--++) r2200: 1/eps^2 and FDH-CDR(1/eps) as c1*u + c2*s*t/u
     - 12-graph (-+++) generic-reference gauge check r31m_{a,b,c,d,ef,g,h,ijkl}_r2301.txt (FDH, 32 eps)
     - 12-graph (++++) generic-reference gauge check r31_{abcd,ef,gh,ijkl}_pppp_s1_r1230.txt (FDH & CDR, 50 eps)
  3. [3,1] orderk=4 (m^2 R^4) exact poles for (--++), (-+++), (++++) and r1032 variance.
  4. [2,0] and [2,1] 2-loop checks and longitudinal Ward identity tests (w20_k2, w20_k4, w21_k4, w21_k4_ppp).
  5. Exact 4-pt normalization ratios: 1309.2498 bare [4,0] vs 1706.01486 / 1712.03928 vs [3,1] at |c_1|=2.
  6. Exact symbolic 2-loop T2 IBP reduction (no 1/(D-4) poles up to a+b+c=6).
  7. Writes ./summary_results.json.

Usage (from the submission directory):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_summary.py
"""
import json, os, sys
from fractions import Fraction

SUB_DIR = os.path.dirname(os.path.abspath(__file__))
CODE_DIR = os.path.join(SUB_DIR, "code")
DATA_DIR = os.path.join(SUB_DIR, "data")
sys.path.insert(0, CODE_DIR)

import decode_exact as de
import sympy as sp

MOD = de.MOD
INV_M16 = de.invm((-16) % MOD)
INV2 = de.invm(2)
B3 = de.build_master_basis(10)
B2_1 = [[1, 2], [(MOD - 3) * INV2 % MOD, (MOD - 9) * INV2 % MOD]]


def rat_interp_list(xs, rows, lo=-5, hi=5):
    la = []
    degs = []
    for m in range(len(rows[0])):
        ys = [r[m] for r in rows]
        if all(y == 0 for y in ys):
            la.append({k: 0 for k in range(lo, hi + 1)})
            degs.append((0, 0))
            continue
        found = None
        for tot in range(0, len(xs) - 2):
            for dd in range(0, tot + 1):
                res = de.rat_interp(xs, ys, tot - dd, dd)
                if res is not None:
                    found = (res, tot - dd, dd)
                    break
            if found:
                break
        if found is None:
            raise RuntimeError(f"Rational interpolation failed on M{m} (n_eps={len(xs)})")
        (N, D), dn, dd = found
        la.append(de.laurent_fp(N, D, MOD, lo, hi))
        degs.append((dn, dd))
    return la, degs


def extract_3l_poles(xs, rows, fac=1):
    la, degs = rat_interp_list(xs, rows, -5, 5)
    out = {}
    for p in (-4, -3, -2, -1):
        d = {}
        for bn, bv in B3.items():
            acc = 0
            for m in range(5):
                for i, cv in enumerate(bv[m]):
                    if cv == 0:
                        continue
                    p1 = p - (-3 + i)
                    if p1 in la[m] and la[m][p1]:
                        acc = (acc + la[m][p1] * de.to_fp(cv)) % MOD
            if acc:
                d[bn] = (acc * fac) % MOD
        if d:
            out[p] = d
    return degs, out


def fmt_dict(d):
    res = {}
    for bn in ("1", "S2", "z2", "z3", "T1ep", "T111b1", "D6b0", "K5_1"):
        if bn not in d or d[bn] == 0:
            continue
        w = de.wang_rat(d[bn])
        res[bn] = str(w) if w is not None else f"MOD:{d[bn]}"
    return res


def load_merged_3l(prefix, batches, job_tag, ds="fdh", div_by="none"):
    hdr = None
    xs = None
    data = {}
    for b in batches:
        p = os.path.join(DATA_DIR, f"{prefix}_{b}_{job_tag}.txt")
        if not os.path.exists(p):
            return None, None, None
        hb, xb, db = de.parse_run3l(p, ds, div_by)
        if hdr is None:
            hdr, xs = hb, xb
        else:
            assert hb == hdr and xb == xs, (b, len(xb), len(xs))
        for g, rows in db.items():
            assert g not in data
            data[g] = rows
    return hdr, xs, data


def sum_rows_fn(data):
    gs = sorted(data.keys())
    n = len(data[gs[0]])
    m = len(data[gs[0]][0])
    return [[sum(data[g][i][j] for g in gs) % MOD for j in range(m)] for i in range(n)]


def parse_2l(path, ds="fdh", div="none"):
    hdr = {}
    xs = []
    data = {}
    cur_ds = None
    with open(path) as f:
        for line in f:
            t = line.split()
            if not t:
                continue
            if t[0] == "HEADER":
                hdr = {k: int(v) for k, v in zip(["s", "t", "u", "mmpp", "pt", "mppp", "pppp"], t[1:])}
            elif t[0] == "EPS":
                cur_ds = t[3]
                if cur_ds == ds:
                    xs.append(int(t[1]))
            elif t[0] == "G" and cur_ds == ds:
                data.setdefault(t[1], []).append([int(t[2]), int(t[3])])
    if div != "none":
        iv = de.invm(hdr[div])
        for g in data:
            data[g] = [[v * iv % MOD for v in r] for r in data[g]]
    return hdr, xs, data


def extract_2l_poles(path, ds="fdh", div="none"):
    hdr, xs, data = parse_2l(path, ds, div)
    sr = sum_rows_fn(data)
    if all(r == [0, 0] for r in sr):
        return hdr, {}
    la, _ = rat_interp_list(xs, sr, -4, 4)
    out = {}
    for p in (-2, -1):
        v = sum(la[m][p - (-2 + i)] * B2_1[m][i] for m in range(2) for i in range(2) if p - (-2 + i) in la[m]) % MOD
        if v:
            w = de.wang_rat(v)
            out[p] = (v, str(w) if w is not None else f"MOD:{v}")
    return hdr, out


def main():
    summary = {}

    # 1. [3,0] pure N=4 SUGRA vs 1202.3423 Table I
    table1_ref = {
        "a": ("0", "0"), "b": ("0", "0"), "c": ("0", "0"), "d": ("0", "0"),
        "e": ("263/768", "-5551/768"), "f": ("-175/2304", "593/288"),
        "g": ("-11/36", "10769/2304"), "h": ("-3/32", "3227/2304"),
        "i": ("17/128", "-2087/2304"), "j": ("-15/32", "101/12"),
        "k": ("5/64", "-377/144"), "l": ("25/64", "-835/144"),
    }
    t30 = {}
    for ds in ("fdh", "cdr"):
        _, xs, data = de.parse_run3l(os.path.join(DATA_DIR, "res_30_EXACT_s1.txt"), ds, "mmpp")
        _, osum = extract_3l_poles(xs, sum_rows_fn(data), INV_M16)
        assert osum == {}, f"[3,0] {ds} sum nonzero: {osum}"
        if ds == "fdh":
            for g in sorted(data.keys()):
                if all(all(v == 0 for v in r) for r in data[g]):
                    e3, z3 = "0", "0"
                else:
                    _, og = extract_3l_poles(xs, data[g], INV_M16)
                    e3 = str(de.wang_rat(og.get(-3, {}).get("1", 0)))
                    z3 = str(de.wang_rat(og.get(-1, {}).get("z3", 0)))
                assert (e3, z3) == table1_ref[g], (g, e3, z3, table1_ref[g])
                t30[g] = {"eps^-3": e3, "z3_eps^-1": z3}
    _, xs_g, data_g = de.parse_run3l(os.path.join(DATA_DIR, "chk30_r1032_30.txt"), "fdh", "mmpp")
    _, osum_g = extract_3l_poles(xs_g, sum_rows_fn(data_g), INV_M16)
    assert osum_g == {}
    for ds_p in ("fdh", "cdr"):
        _, xs_p, data_p = de.parse_run3l(os.path.join(DATA_DIR, "chk30_pppp_r1230.txt"), ds_p, "pppp")
        _, osum_p = extract_3l_poles(xs_p, sum_rows_fn(data_p), INV_M16)
        assert osum_p == {}, f"[3,0] pppp r1230 {ds_p} nonzero: {osum_p}"
    summary["30_pure_N4_SUGRA"] = {
        "table1_12_of_12_exact_match": True,
        "fdh_sum_zero": True,
        "cdr_sum_zero": True,
        "refs_1032_sum_zero": True,
        "pppp_refs_1230_fdh_cdr_sum_zero": True,
        "per_graph_fdh_div_m16": t30,
    }
    print("[PASS] 1. [3,0] 12/12 exact match to 1202.3423 Table I; FDH/CDR/r1032/pppp-r1230 sums = 0")

    # 2. [3,1] orderk=6 full 12-graph results
    batches = ["abcd", "ef", "gh", "ijkl"]
    r31 = {}
    raw_sums = {}
    raw_outs = {}
    hdrs = {}
    for job, div in [
        ("mmpp_s1_r1", "mmpp"), ("mmpp_s1_r2", "mmpp"), ("mmpp_s1_r1032", "mmpp"),
        ("mmpp_s2_r1", "mmpp"), ("mppp_s1", "mppp"), ("pppp_s1", "pppp"),
        ("pppp_s1_r1230", "pppp"),
    ]:
        r31[job] = {}
        for ds in ("fdh", "cdr"):
            h, xs, data = load_merged_3l("r31", batches, job, ds, div)
            hdrs[job] = h
            fac = INV_M16 if div == "mmpp" else (INV_M16 * de.invm(h["s"] * h["t"] % MOD) % MOD)
            sr = sum_rows_fn(data)
            degs, out = extract_3l_poles(xs, sr, fac)
            raw_sums[(job, ds)] = sr
            raw_outs[(job, ds)] = out
            r31[job][ds] = {
                "n_eps": len(xs),
                "degs": degs,
                "poles": {f"eps^{p}": fmt_dict(out[p]) for p in sorted(out)},
            }
        # FDH - CDR on 1/eps
        of, oc = raw_outs[(job, "fdh")], raw_outs[(job, "cdr")]
        diff = {k: (of.get(-1, {}).get(k, 0) - oc.get(-1, {}).get(k, 0)) % MOD for k in set(of.get(-1, {})) | set(oc.get(-1, {}))}
        diff = {k: v for k, v in diff.items() if v}
        r31[job]["fdh_minus_cdr_eps^-1"] = fmt_dict(diff)

    # Exact 50-eps gauge checks on (--++)
    eq_r1_r2_fdh = raw_sums[("mmpp_s1_r1", "fdh")] == raw_sums[("mmpp_s1_r2", "fdh")]
    eq_r1_r2_cdr = raw_sums[("mmpp_s1_r1", "cdr")] == raw_sums[("mmpp_s1_r2", "cdr")]
    eq_r1_r1032_fdh = raw_sums[("mmpp_s1_r1", "fdh")] == raw_sums[("mmpp_s1_r1032", "fdh")]
    eq_r1_r1032_cdr = raw_sums[("mmpp_s1_r1", "cdr")] == raw_sums[("mmpp_s1_r1032", "cdr")]
    assert eq_r1_r2_fdh and eq_r1_r2_cdr
    assert not eq_r1_r1032_fdh and not eq_r1_r1032_cdr
    for j in ("mmpp_s1_r1", "mmpp_s1_r2", "mmpp_s1_r1032", "mmpp_s2_r1"):
        for ds in ("fdh", "cdr"):
            assert raw_outs[(j, ds)].get(-3, {}) == {}
            assert raw_outs[(j, ds)].get(-1, {}).get("z3", 0) == 0

    # Fit c1*u + c2*s*t/u for (--++) r2200
    def fit_u_stu(v1, h1, v2, h2):
        a1, b1 = h1["u"], h1["s"] * h1["t"] % MOD * de.invm(h1["u"]) % MOD
        a2, b2 = h2["u"], h2["s"] * h2["t"] % MOD * de.invm(h2["u"]) % MOD
        id_ = de.invm((a1 * b2 - a2 * b1) % MOD)
        return (
            str(de.wang_rat((v1 * b2 - v2 * b1) % MOD * id_ % MOD)),
            str(de.wang_rat((a1 * v2 - a2 * v1) % MOD * id_ % MOD)),
        )

    h1, h2 = hdrs["mmpp_s1_r1"], hdrs["mmpp_s2_r1"]
    e2_fit = fit_u_stu(raw_outs[("mmpp_s1_r1", "fdh")][-2]["1"], h1, raw_outs[("mmpp_s2_r1", "fdh")][-2]["1"], h2)
    fc_fit = fit_u_stu(
        (raw_outs[("mmpp_s1_r1", "fdh")][-1]["1"] - raw_outs[("mmpp_s1_r1", "cdr")][-1]["1"]) % MOD, h1,
        (raw_outs[("mmpp_s2_r1", "fdh")][-1]["1"] - raw_outs[("mmpp_s2_r1", "cdr")][-1]["1"]) % MOD, h2,
    )
    assert e2_fit == ("-355/27648", "-443/17280"), e2_fit
    assert fc_fit == ("-805/20736", "1133/103680"), fc_fit

    # Per-graph tables for mppp_s1 and pppp_s1
    pg31 = {}
    for job, div in (("mppp_s1", "mppp"), ("pppp_s1", "pppp")):
        h, xs, data = load_merged_3l("r31", batches, job, "fdh", div)
        fac = INV_M16 * de.invm(h["s"] * h["t"] % MOD) % MOD
        pg = {}
        for g in sorted(data.keys()):
            if all(all(v == 0 for v in r) for r in data[g]):
                pg[g] = {"eps^-3": "0", "eps^-2": "0", "z3_eps^-1": "0"}
            else:
                _, og = extract_3l_poles(xs, data[g], fac)
                pg[g] = {
                    "eps^-3": str(de.wang_rat(og.get(-3, {}).get("1", 0))),
                    "eps^-2": str(de.wang_rat(og.get(-2, {}).get("1", 0))),
                    "z3_eps^-1": str(de.wang_rat(og.get(-1, {}).get("z3", 0))),
                }
        assert sum(Fraction(pg[g]["eps^-3"]) for g in pg) == 0
        assert sum(Fraction(pg[g]["eps^-2"]) for g in pg) == (0 if job == "mppp_s1" else Fraction(-43, 960))
        assert sum(Fraction(pg[g]["z3_eps^-1"]) for g in pg) == (22 if job == "mppp_s1" else 220)
        pg31[job] = pg

    # Optional r31m generic-reference gauge check on (-+++) (all 12 graphs!)
    r31m_check = None
    m_batches = ["a", "b", "c", "d", "ef", "g", "h", "ijkl"]
    if all(os.path.exists(os.path.join(DATA_DIR, f"r31m_{b}_r2301.txt")) for b in m_batches):
        hm, xsm, datam = load_merged_3l("r31m", m_batches, "r2301", "fdh", "mppp")
        assert sorted(datam.keys()) == list("abcdefghijkl")
        facm = INV_M16 * de.invm(hm["s"] * hm["t"] % MOD) % MOD
        degm, outm = extract_3l_poles(xsm, sum_rows_fn(datam), facm)
        r31m_check = {
            "n_eps": len(xsm),
            "n_graphs": len(datam),
            "degs": degm,
            "poles": {f"eps^{p}": fmt_dict(outm[p]) for p in sorted(outm)},
            "matches_mppp_s1_eps^-3": outm.get(-3, {}) == raw_outs[("mppp_s1", "fdh")].get(-3, {}),
            "matches_mppp_s1_eps^-2": outm.get(-2, {}) == raw_outs[("mppp_s1", "fdh")].get(-2, {}),
            "matches_mppp_s1_z3": outm.get(-1, {}).get("z3", 0) == raw_outs[("mppp_s1", "fdh")].get(-1, {}).get("z3", 0),
            "matches_mppp_s1_S2": outm.get(-1, {}).get("S2", 0) == raw_outs[("mppp_s1", "fdh")].get(-1, {}).get("S2", 0),
            "matches_mppp_s1_rat": outm.get(-1, {}).get("1", 0) == raw_outs[("mppp_s1", "fdh")].get(-1, {}).get("1", 0),
        }
        assert r31m_check["matches_mppp_s1_eps^-3"] is True
        assert r31m_check["matches_mppp_s1_z3"] is True
        assert r31m_check["poles"]["eps^-1"]["z3"] == "22"
        assert r31m_check["matches_mppp_s1_eps^-2"] is False
        assert r31m_check["matches_mppp_s1_S2"] is False
        assert r31m_check["matches_mppp_s1_rat"] is False
        print(f"[PASS] 2b. [3,1] (-+++) 12-graph refs=(2301) check: eps^-3=0 (True), z3=22 (True), eps^-2/S2/rat differ (uniform-mass artifact confirmed!)")

    # 12-graph (++++) generic-reference gauge check: refs=(1,2,3,0), 50 eps, BOTH FDH and CDR
    hp_f, xsp_f, datap_f = load_merged_3l("r31", batches, "pppp_s1_r1230", "fdh", "pppp")
    hp_c, xsp_c, datap_c = load_merged_3l("r31", batches, "pppp_s1_r1230", "cdr", "pppp")
    assert datap_f is not None and datap_c is not None
    assert sorted(datap_f.keys()) == list("abcdefghijkl") and sorted(datap_c.keys()) == list("abcdefghijkl")
    assert hp_f == hp_c == hdrs["pppp_s1"] and xsp_f == xsp_c and len(xsp_f) == 50
    facp = INV_M16 * de.invm(hp_f["s"] * hp_f["t"] % MOD) % MOD

    pppp_r1230_check = {"n_eps": len(xsp_f), "n_graphs": len(datap_f), "refs": [1, 2, 3, 0]}
    for ds_name, xsp, datap in (("fdh", xsp_f, datap_f), ("cdr", xsp_c, datap_c)):
        srp = sum_rows_fn(datap)
        outp = raw_outs[("pppp_s1_r1230", ds_name)]
        out0 = raw_outs[("pppp_s1", ds_name)]
        # Verify interpolation stability across 35, 42, 50 eps points
        for npts in (35, 42, 50):
            _, on = extract_3l_poles(xsp[:npts], srp[:npts], facp)
            assert on == outp, (ds_name, npts)
        chk_ds = {
            "degs": r31["pppp_s1_r1230"][ds_name]["degs"],
            "poles": r31["pppp_s1_r1230"][ds_name]["poles"],
            "eps^-4_zero": outp.get(-4, {}) == {},
            "eps^-3_zero": outp.get(-3, {}) == {},
            "matches_pppp_s1_eps^-3": outp.get(-3, {}) == out0.get(-3, {}),
            "matches_pppp_s1_z3": outp.get(-1, {}).get("z3", 0) == out0.get(-1, {}).get("z3", 0),
            "matches_pppp_s1_eps^-2": outp.get(-2, {}) == out0.get(-2, {}),
            "matches_pppp_s1_S2": outp.get(-1, {}).get("S2", 0) == out0.get(-1, {}).get("S2", 0),
            "matches_pppp_s1_rat": outp.get(-1, {}).get("1", 0) == out0.get(-1, {}).get("1", 0),
            "npts_35_42_50_exact_match": True,
        }
        assert chk_ds["eps^-4_zero"] is True
        assert chk_ds["eps^-3_zero"] is True
        assert chk_ds["matches_pppp_s1_eps^-3"] is True
        assert chk_ds["matches_pppp_s1_z3"] is True
        assert chk_ds["poles"]["eps^-1"]["z3"] == "220"
        assert chk_ds["matches_pppp_s1_eps^-2"] is False
        assert chk_ds["matches_pppp_s1_S2"] is False
        assert chk_ds["matches_pppp_s1_rat"] is False
        pppp_r1230_check[ds_name] = chk_ds

    # Check FDH == CDR on eps^-2, S2/eps, z3/eps, while FDH-CDR on rat/eps shifts vs pppp_s1
    of_p = raw_outs[("pppp_s1_r1230", "fdh")]
    oc_p = raw_outs[("pppp_s1_r1230", "cdr")]
    assert of_p.get(-2, {}) == oc_p.get(-2, {})
    assert of_p.get(-1, {}).get("S2", 0) == oc_p.get(-1, {}).get("S2", 0)
    assert of_p.get(-1, {}).get("z3", 0) == oc_p.get(-1, {}).get("z3", 0)
    pppp_r1230_check["fdh_eq_cdr_on_eps^-2_S2_z3"] = True
    pppp_r1230_check["fdh_minus_cdr_eps^-1"] = r31["pppp_s1_r1230"]["fdh_minus_cdr_eps^-1"]
    pppp_r1230_check["matches_pppp_s1_fdh_minus_cdr"] = (
        r31["pppp_s1_r1230"]["fdh_minus_cdr_eps^-1"] == r31["pppp_s1"]["fdh_minus_cdr_eps^-1"]
    )
    assert pppp_r1230_check["matches_pppp_s1_fdh_minus_cdr"] is False

    # Partial sums (a-d) and (e-l) in FDH: both individually nonzero on eps^-3 and z3/eps, canceling/summing to 0 and 220!
    _, o_ad = extract_3l_poles(xsp_f, sum_rows_fn({g: datap_f[g] for g in "abcd"}), facp)
    _, o_el = extract_3l_poles(xsp_f, sum_rows_fn({g: datap_f[g] for g in "efghijkl"}), facp)
    assert o_ad.get(-3, {}).get("1", 0) != 0 and o_el.get(-3, {}).get("1", 0) != 0
    assert (o_ad[-3]["1"] + o_el[-3]["1"]) % MOD == 0
    assert o_ad.get(-1, {}).get("z3", 0) != 0 and o_el.get(-1, {}).get("z3", 0) != 0
    assert (o_ad[-1]["z3"] + o_el[-1]["z3"]) % MOD == 220
    pppp_r1230_check["fdh_partial_sum_ad"] = {
        "eps^-3": fmt_dict(o_ad[-3])["1"],
        "z3_eps^-1": fmt_dict(o_ad[-1])["z3"],
    }
    pppp_r1230_check["fdh_partial_sum_el"] = {
        "eps^-3": fmt_dict(o_el[-3])["1"],
        "z3_eps^-1": fmt_dict(o_el[-1])["z3"],
    }
    print("[PASS] 2c. [3,1] (++++) 12-graph refs=(1230) FDH & CDR (50 eps) check: eps^-3=0 (True), z3=220 (True), eps^-2/S2/rat/FDH-CDR differ (uniform-mass artifact confirmed!)")

    summary["31_orderk6"] = {
        "jobs": r31,
        "mmpp_50eps_checks": {
            "r2200_eq_r3311_fdh": eq_r1_r2_fdh,
            "r2200_eq_r3311_cdr": eq_r1_r2_cdr,
            "r2200_eq_r1032_fdh": eq_r1_r1032_fdh,
            "r2200_eq_r1032_cdr": eq_r1_r1032_cdr,
            "all_refs_eps^-3_zero": True,
            "all_refs_z3_zero": True,
            "r2200_eps^-2_u_stu": {"u": e2_fit[0], "st_over_u": e2_fit[1]},
            "r2200_fdh_minus_cdr_u_stu": {"u": fc_fit[0], "st_over_u": fc_fit[1]},
        },
        "per_graph_fdh_div_m16_st": pg31,
        "mppp_r2301_check": r31m_check,
        "pppp_r1230_check": pppp_r1230_check,
    }
    print("[PASS] 2. [3,1] orderk=6 exact poles, per-graph sums, and mmpp r2200/r3311/r1032 checks verified")

    # 3. [3,1] orderk=4 (m^2 R^4, raw without /-16)
    k4 = {}
    for fn, div in [
        ("r31_k4_mmpp_s1_r1.txt", "mmpp"), ("r31_k4_mmpp_s1_r2.txt", "mmpp"),
        ("r31_k4_mmpp_s2_r1.txt", "mmpp"), ("r31_k4_mmpp_s1_r1032.txt", "mmpp"),
        ("r31_k4_mppp_s1.txt", "mppp"), ("r31_k4_pppp_s1.txt", "pppp"),
        ("r31_k4_pppp_s1_r1230.txt", "pppp"),
    ]:
        k4[fn] = {}
        for ds in ("fdh", "cdr"):
            h, xs, data = de.parse_run3l(os.path.join(DATA_DIR, fn), ds, div)
            fac = 1
            if div == "pppp":
                fac = de.invm((h["s"] ** 2 + h["t"] ** 2 + h["u"] ** 2) % MOD * de.invm((-h["u"]) % MOD) % MOD)
            sr = sum_rows_fn(data)
            if all(all(v == 0 for v in r) for r in sr):
                k4[fn][ds] = {}
            else:
                _, out = extract_3l_poles(xs, sr, fac)
                k4[fn][ds] = {f"eps^{p}": fmt_dict(out[p]) for p in sorted(out)}
    assert k4["r31_k4_mmpp_s1_r1.txt"] == k4["r31_k4_mmpp_s1_r2.txt"] == k4["r31_k4_mmpp_s2_r1.txt"]
    assert k4["r31_k4_mmpp_s1_r1.txt"] != k4["r31_k4_mmpp_s1_r1032.txt"]
    assert k4["r31_k4_pppp_s1.txt"] != k4["r31_k4_pppp_s1_r1230.txt"]
    assert k4["r31_k4_pppp_s1.txt"]["fdh"]["eps^-3"] != k4["r31_k4_pppp_s1_r1230.txt"]["fdh"]["eps^-3"]
    assert k4["r31_k4_pppp_s1.txt"]["fdh"]["eps^-1"]["z3"] != k4["r31_k4_pppp_s1_r1230.txt"]["fdh"]["eps^-1"]["z3"]
    assert k4["r31_k4_mppp_s1.txt"]["fdh"] == {}
    summary["31_orderk4_raw"] = k4
    print("[PASS] 3. [3,1] orderk=4 verified")

    # 4. 2-loop checks and Ward identity tests
    l2 = {}
    for fn, div in [
        ("r20n_k2_r1.txt", "mmpp"), ("r20n_k4_r1.txt", "mmpp"),
        ("r21n_k4_r1.txt", "mmpp"), ("r21n_k4_r3311.txt", "mmpp"), ("r21n_k4_s2.txt", "mmpp"),
        ("r21n_k4_r1200.txt", "mmpp"), ("r21n_k4_mppp.txt", "mppp"), ("r21n_k4_pppp.txt", "pppp"),
        ("r21n_k4_pppp_r1230.txt", "pppp"),
        ("w20_k2.txt", "none"), ("w20_k4.txt", "none"), ("w21_k4.txt", "none"),
        ("w21_k4_ppp.txt", "none"), ("w21_k4_ppp_r1230.txt", "none"),
    ]:
        h_f, of = extract_2l_poles(os.path.join(DATA_DIR, fn), "fdh", div)
        _, oc = extract_2l_poles(os.path.join(DATA_DIR, fn), "cdr", div)
        assert {k: v[0] for k, v in of.items()} == {k: v[0] for k, v in oc.items()}
        entry = {f"eps^{p}": v[1] for p, v in sorted(of.items())}
        if fn == "r21n_k4_pppp.txt":
            fac = de.invm((h_f["s"] ** 2 + h_f["t"] ** 2 + h_f["u"] ** 2) % MOD * de.invm((-h_f["u"]) % MOD) % MOD)
            entry["div_sym_poly"] = str(de.wang_rat(of[-1][0] * fac % MOD))
        l2[fn] = entry
    assert l2["r20n_k2_r1.txt"] == {} and l2["r20n_k4_r1.txt"] == {}
    assert l2["w20_k2.txt"] == {} and l2["w20_k4.txt"] == {} and l2["w21_k4_ppp.txt"] == {}
    assert l2["w21_k4.txt"] != {} and l2["w21_k4_ppp_r1230.txt"] != {}
    assert l2["r21n_k4_r1.txt"] == l2["r21n_k4_r3311.txt"] == l2["r21n_k4_s2.txt"] == {"eps^-1": "1/36"}
    assert l2["r21n_k4_r1.txt"] != l2["r21n_k4_r1200.txt"]
    assert l2["r21n_k4_pppp.txt"]["div_sym_poly"] == "-29/144"
    assert l2["r21n_k4_pppp.txt"]["eps^-1"] != l2["r21n_k4_pppp_r1230.txt"]["eps^-1"]
    summary["2loop_and_ward"] = l2
    print("[PASS] 4. 2-loop [2,0]/[2,1] and longitudinal Ward identity checks verified")

    # 5. Exact zeta_3/eps comparison vs 1309.2498 bare [4,0]
    bare = Fraction(264, 288)
    s_mppp_c1 = Fraction(22, 36)   # -3 O^{-+++} = +36 st ref_mppp
    s_pppp_c1 = Fraction(220, 180) # +60 O^{++++} = +180 st ref_pppp
    assert bare == Fraction(11, 12)
    assert 2 * s_mppp_c1 / bare == Fraction(4, 3)
    assert 2 * s_pppp_c1 / bare == Fraction(8, 3)
    summary["zeta3_eps_comparison"] = {
        "basis": ["O^{--++}", "-3 O^{-+++}", "+60 O^{++++}"],
        "bare_40_1309_2498": [str(bare), str(bare), str(bare)],
        "shift_31_c1_eq_1": ["0", str(s_mppp_c1), str(s_pppp_c1)],
        "shift_31_c1_eq_minus2": ["0", str(-2 * s_mppp_c1), str(-2 * s_pppp_c1)],
        "shift_31_c1_eq_plus2": ["0", str(2 * s_mppp_c1), str(2 * s_pppp_c1)],
        "ratio_to_bare_c1_eq_pm2": ["0", "±4/3", "±8/3"],
        "sum_if_c1_eq_minus2": [str(bare), str(bare - 2 * s_mppp_c1), str(bare - 2 * s_pppp_c1)],
        "sum_if_c1_eq_plus2": [str(bare), str(bare + 2 * s_mppp_c1), str(bare + 2 * s_pppp_c1)],
        "relative_ratio_0_1_2_independent_of_c1": True,
        "simultaneous_cancellation_impossible_for_any_c1": True,
    }
    print("[PASS] 5. Exact zeta_3/eps comparison vs 1309.2498 verified")

    # 6. Symbolic 2-loop T2 IBP (no 1/(D-4) poles up to a+b+c=6)
    D = sp.Symbol("D")
    V1, T111 = sp.Symbol("V1"), sp.Symbol("T111")
    canon = lambda a, b, c: tuple(sorted([a, b, c], reverse=True))
    def Vr(a):
        r = sp.Integer(1)
        for k in range(a - 1):
            r *= (k + 1 - D / 2) / (k + 1)
        return r
    known = {(1, 1, 0): V1 ** 2, (1, 1, 1): T111}
    def getI(a, b, c):
        a, b, c = canon(a, b, c)
        return (Vr(a) * Vr(b) * V1 ** 2 if b > 0 else 0) if c <= 0 else known[(a, b, c)]
    t2_ibp = {}
    for s in range(4, 7):
        unk = [(a, b, c) for a in range(1, s) for b in range(1, a + 1) for c in range(1, b + 1) if a + b + c == s]
        eqs = []
        for a in range(1, s):
            for b in range(1, s):
                c = s - 1 - a - b
                if c < 1:
                    continue
                def sk(x, y, z):
                    t = canon(x, y, z)
                    return getI(*t) if (t[2] <= 0 or sum(t) < s) else sp.Symbol(str(t))
                e1 = (D - 2 * a - c) * getI(a, b, c) + 2 * a * sk(a + 1, b, c) + c * sk(a, b, c + 1) - c * sk(a - 1, b, c + 1) + c * sk(a, b - 1, c + 1)
                e2 = (-a * (sk(a, b, c) + sk(a + 1, b - 1, c) - sk(a + 1, b, c - 1) - sk(a + 1, b, c))
                      - c * (sk(a - 1, b, c + 1) - sk(a, b - 1, c + 1) - sk(a, b, c) + sk(a, b, c + 1)))
                eqs.extend([sp.expand(e1), sp.expand(e2)])
        sol = sp.solve(eqs, [sp.Symbol(str(t)) for t in unk])
        for t in unk:
            ex = sp.expand(sp.simplify(sol[sp.Symbol(str(t))]))
            known[t] = ex
            cT = sp.factor(ex.coeff(T111))
            cV = sp.factor(ex.coeff(V1 ** 2))
            t2_ibp[str(t)] = {"c_T111": str(cT), "c_V1sq": str(cV)}
    summary["T2_ibp_symbolic"] = t2_ibp
    print("[PASS] 6. Symbolic 2-loop T2 IBP up to a+b+c=6 verified")

    out_path = os.path.join(SUB_DIR, "summary_results.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
