#!/usr/bin/env python3
"""Supplementary diagnostic checks addressing review requests for PC-015375:
1. Exact audit of kinematic-floor decisions (L_end = 2 crossings and 'at or after'
   entries with 2*dt >= t_0.1) in the stored NNN-XXZ and tilted-field Ising data.
2. Small-dt failure-to-decohere check (G_max(L=2) -> 1 as dt -> 0) and exact
   T_0.90(L) history counts k_90(L) for NNN-XXZ N=14 DW at dt=1.0.
3. Intermediate-dt scan (dt=2.5, 3.0, plus N=14 DW dt=3.5, 4.0 and N=16 DW
   dt=5.0 to L=10 and dt=10.0) in NNN-XXZ(0.8, 0.5) inside the dynamically
   undecided window 2*dt < t_0.1 and G_max(L=2) <= eps.
4. Exact ED thermalization (p_diag, D_eff, t_1/e, t_0.1) at N=12 and exact
   T_0.90(L) history counts k_90(L) for tilted-field Ising halfE (N=6,8,10,12),
   plus N=12 Haar+ dt=2.0 extended to L=10.

Strictly single-threaded (OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import json
import sys
import time
import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import simulate as S


def audit_stored_data():
    """Exact audit of stored xxz_scaling.json (with dw_longtime_16_18.json) and ising_scaling.json."""
    xxz = json.load(open(os.path.join(HERE, "data", "xxz_scaling.json")))
    dw_lt = json.load(open(os.path.join(HERE, "data", "dw_longtime_16_18.json")))
    ising = json.load(open(os.path.join(HERE, "data", "ising_scaling.json")))

    # --- NNN-XXZ audit at eps = 0.30 across N = 6..16 ---
    def run_xxz_audit(dts_filter=None, skip_n6_mide=False, include_censored=False):
        b_tot = b_l2 = a_tot = a_forced = a_l2_unforced = 0
        dynamically_decided = []
        for Ns in ["6", "8", "10", "12", "14", "16"]:
            ent = xxz["sizes"][Ns]
            for sname in ["DW", "MidE", "Haar+"]:
                if skip_n6_mide and Ns == "6" and sname == "MidE":
                    continue
                se = ent["states"][sname]
                th = se["therm"]
                t1e = dw_lt[Ns]["t_1e_vs_05"] if (sname == "DW" and Ns in dw_lt) else th["t_1e_first"]
                t01 = dw_lt[Ns]["t_01_vs_05"] if (sname == "DW" and Ns in dw_lt) else th["t_01_first"]
                for dt_s in sorted(se["by_dt"].keys(), key=float):
                    dt = float(dt_s)
                    if dts_filter is not None and dt not in dts_filter:
                        continue
                    bd = se["by_dt"][dt_s]
                    L_all = bd["cross_all"]["0.3"]
                    L_90 = bd["cross_90"]["0.3"]
                    rows = bd["rows"]
                    g2 = float(rows[1]["gmax_all"])
                    Lmax = int(rows[-1]["L"])
                    k90_seq = [int(r["typ"]["0.9"]["k"]) for r in rows]
                    if L_all is not None:
                        t_all = float(L_all * dt)
                        if t_all < t01:
                            b_tot += 1
                            if L_all == 2:
                                b_l2 += 1
                            else:
                                dynamically_decided.append({
                                    "N": int(Ns), "state": sname, "dt": dt,
                                    "t_1e": float(t1e), "t_01": float(t01),
                                    "g2": g2, "L_all": int(L_all), "t_all": t_all,
                                    "ratio_t01": t_all / float(t01),
                                    "L_90": int(L_90) if L_90 is not None else None,
                                    "t_90": float(L_90 * dt) if L_90 is not None else None,
                                    "k90_seq": k90_seq,
                                    "ordering": "before_t01",
                                })
                        else:
                            a_tot += 1
                            if 2.0 * dt >= t01:
                                a_forced += 1
                            elif L_all == 2:
                                a_l2_unforced += 1
                            else:
                                dynamically_decided.append({
                                    "N": int(Ns), "state": sname, "dt": dt,
                                    "t_1e": float(t1e), "t_01": float(t01),
                                    "g2": g2, "L_all": int(L_all), "t_all": t_all,
                                    "ratio_t01": t_all / float(t01),
                                    "L_90": int(L_90) if L_90 is not None else None,
                                    "t_90": float(L_90 * dt) if L_90 is not None else None,
                                    "k90_seq": k90_seq,
                                    "ordering": "at_or_after_t01",
                                })
                    elif include_censored:
                        if (Lmax + 1) * dt >= t01:
                            a_tot += 1
                            if 2.0 * dt >= t01:
                                a_forced += 1
                            else:
                                dynamically_decided.append({
                                    "N": int(Ns), "state": sname, "dt": dt,
                                    "t_1e": float(t1e), "t_01": float(t01),
                                    "g2": g2, "L_all": None, "Lmax": Lmax,
                                    "t_all_lb": float(Lmax * dt),
                                    "ratio_t01_lb": float(Lmax * dt) / float(t01),
                                    "L_90": int(L_90) if L_90 is not None else None,
                                    "k90_seq": k90_seq,
                                    "ordering": "after_t01_censored",
                                })
        return {
            "before_L2": b_l2, "before_total": b_tot,
            "at_or_after_2dt_ge_t01": a_forced, "at_or_after_L2_unforced": a_l2_unforced,
            "at_or_after_total": a_tot,
            "dynamically_decided": dynamically_decided,
        }

    xxz_audit = {
        "all_stored_finite": run_xxz_audit(None, False, False),
        "all_stored_incl_censored": run_xxz_audit(None, False, True),
        "dedup_N6_MidE_finite": run_xxz_audit(None, True, False),
        "dedup_N6_MidE_incl_censored": run_xxz_audit(None, True, True),
        "table_dts_1_2_5_20_dedup_incl_censored": run_xxz_audit([1.0, 2.0, 5.0, 20.0], True, True),
    }

    # --- Ising audit across halfE, halfZ, site0 at eps = 0.30 (using stored ising_scaling.json times) ---
    ising_audit = {}
    for proj in ["halfE", "halfZ", "site0"]:
        b_tot = b_l2 = a_tot = a_forced = 0
        dyn = []
        for Ns in sorted(ising["projectors"][proj].keys(), key=int):
            ent = ising["projectors"][proj][Ns]
            for sname in ["DW", "Neel", "Haar+"]:
                if sname not in ent["states"]:
                    continue
                se = ent["states"][sname]
                th = se["therm"]
                t1e, t01 = float(th["t_1e_first"]), float(th["t_01_first"])
                for dt_s in sorted(se["by_dt"].keys(), key=float):
                    dt = float(dt_s)
                    bd = se["by_dt"][dt_s]
                    L_all = bd["cross_all"]["0.3"]
                    L_90 = bd["cross_90"]["0.3"]
                    g2 = float(bd["gmax_all"][1])
                    Lmax = len(bd["gmax_all"])
                    if L_all is not None:
                        t_all = float(L_all * dt)
                        if t_all < t01:
                            b_tot += 1
                            if L_all == 2:
                                b_l2 += 1
                            else:
                                dyn.append({
                                    "N": int(Ns), "state": sname, "dt": dt,
                                    "t_1e_stored": t1e, "t_01_stored": t01,
                                    "g2": g2, "L_all": int(L_all), "t_all": t_all,
                                    "L_90": int(L_90) if L_90 is not None else None,
                                    "t_90": float(L_90 * dt) if L_90 is not None else None,
                                    "ordering_stored": "before_both" if t_all < t1e else "between_t1e_t01",
                                })
                        else:
                            a_tot += 1
                            if 2.0 * dt >= t01:
                                a_forced += 1
                            elif L_all >= 3:
                                dyn.append({
                                    "N": int(Ns), "state": sname, "dt": dt,
                                    "t_1e_stored": t1e, "t_01_stored": t01,
                                    "g2": g2, "L_all": int(L_all), "t_all": t_all,
                                    "L_90": int(L_90) if L_90 is not None else None,
                                    "t_90": float(L_90 * dt) if L_90 is not None else None,
                                    "ordering_stored": "at_or_after_t01",
                                })
                    else:
                        if (Lmax + 1) * dt >= t01:
                            a_tot += 1
                            if 2.0 * dt >= t01:
                                a_forced += 1
                            else:
                                dyn.append({
                                    "N": int(Ns), "state": sname, "dt": dt,
                                    "t_1e_stored": t1e, "t_01_stored": t01,
                                    "g2": g2, "L_all": None, "Lmax": Lmax,
                                    "t_all_lb": float(Lmax * dt),
                                    "L_90": int(L_90) if L_90 is not None else None,
                                    "ordering_stored": "after_t01_censored",
                                })
        ising_audit[proj] = {
            "before_L2": b_l2, "before_total": b_tot,
            "at_or_after_2dt_ge_t01": a_forced, "at_or_after_total": a_tot,
            "dynamically_decided": dyn,
        }
    return {"xxz": xxz_audit, "ising": ising_audit}


def check_xxz_n14_small_dt_and_typ90():
    """Verify G_max(L=2) -> 1 as dt -> 0 and exact T_0.90(L) history composition for N=14 DW."""
    t0 = time.time()
    H_csr, basis, imbal, z0 = S.build_xxz_sparse(14, 0, 0.8, 0.5)
    evals, evecs = eigh(H_csr.toarray())
    mask0 = imbal > 0
    states = S.pick_xxz_states(H_csr, mask0, imbal, seed=42)
    psi_dw = states["DW"][0]

    # 1. Small-dt scan of L=2 overlap
    dt_scan = []
    for dt in [0.1, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0]:
        ap = S.make_ed_propagator(evals, evecs, dt)
        rows = S.compute_fine_histories(ap, mask0, psi_dw, dt, 2, compute_greedy=False)
        r2 = rows[1]
        bp = r2["best_pair"]
        dt_scan.append({
            "dt": dt,
            "gmax_L2": float(r2["gmax_all"]),
            "best_x": bp["x_bits"],
            "best_y": bp["y_bits"],
            "wx": float(bp["wx"]),
            "wy": float(bp["wy"]),
        })

    # 2. Exact T_0.90(L) breakdown for N=14 DW dt=1.0, L=1..9
    ap1 = S.make_ed_propagator(evals, evecs, 1.0)
    idx_m = [np.where(mask0)[0], np.where(~mask0)[0]]
    V = ap1(psi_dw[:, None])
    hv = [V[idx_m[0], :], V[idx_m[1], :]]
    hb = [np.array([0], dtype=np.int64), np.array([1], dtype=np.int64)]
    typ90_rows = []
    D = len(psi_dw)
    for L in range(1, 10):
        ws = [np.sum(np.abs(hv[b]) ** 2, axis=0) for b in [0, 1]]
        all_w = np.concatenate(ws)
        all_b = np.concatenate(hb)
        all_end = np.concatenate([np.zeros(len(ws[0]), dtype=int), np.ones(len(ws[1]), dtype=int)])
        n0 = len(ws[0])
        order = np.argsort(all_w)[::-1]
        csum = np.cumsum(all_w[order])
        k90 = min(int(np.searchsorted(csum, 0.90)) + 1, len(all_w))
        sel = np.zeros(len(all_w), dtype=bool)
        sel[order[:k90]] = True
        g90 = 0.0
        g_all = 0.0
        for b in [0, 1]:
            nz = ws[b] > 1e-30
            if nz.sum() >= 2:
                Vn = hv[b][:, nz] / np.sqrt(ws[b][nz])[None, :]
                Gb = np.abs(Vn.conj().T @ Vn)
                np.fill_diagonal(Gb, 0.0)
                g_all = max(g_all, float(np.max(Gb)))
                sb = (sel[:n0] if b == 0 else sel[n0:])[nz]
                if sb.sum() >= 2:
                    g90 = max(g90, float(np.max(Gb[np.ix_(sb, sb)])))
        histories = []
        for idx in order[:k90]:
            histories.append({
                "bits": format(int(all_b[idx]), f"0{L}b")[::-1],
                "weight": float(all_w[idx]),
                "end_sector": int(all_end[idx]),
            })
        n_end0 = sum(1 for h in histories if h["end_sector"] == 0)
        n_end1 = sum(1 for h in histories if h["end_sector"] == 1)
        typ90_rows.append({
            "L": L,
            "t": float(L),
            "k90": int(k90),
            "n_end0": int(n_end0),
            "n_end1": int(n_end1),
            "cum_weight": float(csum[k90 - 1]),
            "gmax_all": float(g_all),
            "gmax_90": float(g90),
            "histories": histories,
        })
        if L < 9:
            Vf = np.zeros((D, len(all_w)), dtype=np.complex128)
            Vf[idx_m[0], :n0] = hv[0]
            Vf[idx_m[1], n0:] = hv[1]
            Vn = ap1(Vf)
            hv = [Vn[idx_m[0], :], Vn[idx_m[1], :]]
            ab = np.concatenate(hb)
            hb = [ab | (0 << L), ab | (1 << L)]

    # 3. Also run N=14 intermediate dt scan while evals/evecs are in memory
    n14_interm = {}
    for sname, (psi0, _) in states.items():
        n14_interm[sname] = {}
        dts = [2.5, 3.0, 3.5, 4.0] if sname == "DW" else [2.5, 3.0]
        for dt in dts:
            ap = S.make_ed_propagator(evals, evecs, dt)
            rows = S.compute_fine_histories(ap, mask0, psi0, dt, 9, compute_greedy=False)
            n14_interm[sname][str(dt)] = {
                "cross_all": S.extract_crossings(rows, "all"),
                "cross_90": S.extract_crossings(rows, "0.9"),
                "gmax_all": [float(r["gmax_all"]) for r in rows],
                "gmax_90": [float(r["typ"]["0.9"]["gmax"]) for r in rows],
                "k90": [int(r["typ"]["0.9"]["k"]) for r in rows],
            }
    print(f"[XXZ N=14 small-dt, T_90, and intermediate-dt done in {time.time()-t0:.1f}s]", flush=True)
    return {"dt_scan_L2": dt_scan, "typ90_dt1": typ90_rows, "n14_intermediate_dt": n14_interm}


def check_xxz_intermediate_dt(n14_interm):
    """Intermediate-dt dynamically decided scan for NNN-XXZ N=10, 12, 14, 16."""
    t0 = time.time()
    out = {"14": n14_interm}
    for N, Sz2, Lmax in [(10, 0, 10), (12, 2, 10)]:
        H_csr, _, imbal, _ = S.build_xxz_sparse(N, Sz2, 0.8, 0.5)
        evals, evecs = eigh(H_csr.toarray())
        mask0 = imbal > 0
        states = S.pick_xxz_states(H_csr, mask0, imbal, seed=42)
        ent = {}
        for sname, (psi0, _) in states.items():
            ent[sname] = {}
            for dt in [2.5, 3.0]:
                ap = S.make_ed_propagator(evals, evecs, dt)
                rows = S.compute_fine_histories(ap, mask0, psi0, dt, Lmax, compute_greedy=False)
                ent[sname][str(dt)] = {
                    "cross_all": S.extract_crossings(rows, "all"),
                    "cross_90": S.extract_crossings(rows, "0.9"),
                    "gmax_all": [float(r["gmax_all"]) for r in rows],
                    "gmax_90": [float(r["typ"]["0.9"]["gmax"]) for r in rows],
                    "k90": [int(r["typ"]["0.9"]["k"]) for r in rows],
                }
        out[str(N)] = ent

    # N=16 Chebyshev: dt=2.5, 3.0 (all 3 states, Lmax=8), plus DW dt=5.0 (Lmax=10) & dt=10.0 (Lmax=8)
    H_csr, _, imbal, _ = S.build_xxz_sparse(16, 2, 0.8, 0.5)
    mask0 = imbal > 0
    emin = float(eigsh(H_csr, k=1, which="SA", return_eigenvectors=False)[0])
    emax = float(eigsh(H_csr, k=1, which="LA", return_eigenvectors=False)[0])
    bounds = (emin, emax)
    states = S.pick_xxz_states(H_csr, mask0, imbal, seed=42)
    ent16 = {"DW": {}, "MidE": {}, "Haar+": {}}
    for dt, Lmax, s_list in [
        (2.5, 8, ["DW", "MidE", "Haar+"]),
        (3.0, 8, ["DW", "MidE", "Haar+"]),
        (5.0, 10, ["DW"]),
        (10.0, 8, ["DW"]),
    ]:
        ap, _, K = S.make_cheb_propagator(H_csr, dt, bounds=bounds)
        for sname in s_list:
            rows = S.compute_fine_histories(ap, mask0, states[sname][0], dt, Lmax, compute_greedy=False)
            ent16[sname][str(dt)] = {
                "cheb_K": int(K),
                "Lmax": int(Lmax),
                "cross_all": S.extract_crossings(rows, "all"),
                "cross_90": S.extract_crossings(rows, "0.9"),
                "gmax_all": [float(r["gmax_all"]) for r in rows],
                "gmax_90": [float(r["typ"]["0.9"]["gmax"]) for r in rows],
                "k90": [int(r["typ"]["0.9"]["k"]) for r in rows],
            }
    out["16"] = ent16
    print(f"[XXZ intermediate-dt N=10,12,16 done in {time.time()-t0:.1f}s]", flush=True)
    return out


def check_ising_halfE_details():
    """Exact ED thermalization for N=12 halfE, exact k90(L) for N=6,8,10,12 halfE, and N=12 Haar+ dt=2 L=10."""
    t0 = time.time()
    out = {"sizes": {}}
    # N=6, 8, 10 ED: exact k90(L) at dt=1.0, 2.0, 5.0
    for N, Lmax in [(6, 10), (8, 10), (10, 9)]:
        H_csr = S.build_tilted_ising_sparse(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
        evals, evecs = eigh(H_csr.toarray())
        VB, mask0, _ = S.build_ising_half_energy_basis(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
        e_in = VB.T @ evecs
        D = 1 << N
        dw = sum(1 << j for j in range(N // 2, N))
        psi_dw = np.zeros(D, dtype=np.complex128); psi_dw[dw] = 1.0; psi_dw = VB.T @ psi_dw
        neel = sum(1 << j for j in range(1, N, 2))
        psi_neel = np.zeros(D, dtype=np.complex128); psi_neel[neel] = 1.0; psi_neel = VB.T @ psi_neel
        i0 = np.where(mask0)[0]
        rng = np.random.default_rng(42)
        psi_h = np.zeros(D, dtype=np.complex128)
        v = rng.standard_normal(len(i0)) + 1j * rng.standard_normal(len(i0))
        psi_h[i0] = v / np.linalg.norm(v)
        s_out = {}
        for sname, psi0 in [("DW", psi_dw), ("Neel", psi_neel), ("Haar+", psi_h)]:
            by_dt = {}
            for dt in [1.0, 2.0, 5.0]:
                ap = S.make_ed_propagator(evals, e_in, dt)
                rows = S.compute_fine_histories(ap, mask0, psi0, dt, Lmax, compute_greedy=False)
                by_dt[str(dt)] = {
                    "cross_all": S.extract_crossings(rows, "all"),
                    "cross_90": S.extract_crossings(rows, "0.9"),
                    "gmax_all": [float(r["gmax_all"]) for r in rows],
                    "gmax_90": [float(r["typ"]["0.9"]["gmax"]) for r in rows],
                    "k90": [int(r["typ"]["0.9"]["k"]) for r in rows],
                }
            s_out[sname] = {"by_dt": by_dt}
        out["sizes"][str(N)] = s_out

    # N=12 exact ED p_diag, D_eff, t_1/e, t_0.1 (using fast Chebyshev for pt(t) verified against exact ED)
    N = 12
    D = 1 << N
    H_csr = S.build_tilted_ising_sparse(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
    evals, evecs = eigh(H_csr.toarray())
    to_B, from_B, mask0, _ = S.make_half_energy_ops(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
    e_in = to_B(evecs)
    i0 = np.where(mask0)[0]
    p0_E = np.sum(e_in[i0, :] ** 2, axis=0)
    dw = sum(1 << j for j in range(N // 2, N))
    psi_dw = np.zeros(D, dtype=np.complex128); psi_dw[dw] = 1.0; psi_dw = to_B(psi_dw)
    neel = sum(1 << j for j in range(1, N, 2))
    psi_neel = np.zeros(D, dtype=np.complex128); psi_neel[neel] = 1.0; psi_neel = to_B(psi_neel)
    rng = np.random.default_rng(42)
    psi_h = np.zeros(D, dtype=np.complex128)
    v = rng.standard_normal(len(i0)) + 1j * rng.standard_normal(len(i0))
    psi_h[i0] = v / np.linalg.norm(v)

    bounds = (float(evals[0]), float(evals[-1]))
    ap_dt, _, _ = S.make_cheb_propagator(H_csr, 0.25, bounds=bounds)
    s12 = {}
    for sname, psi0 in [("DW", psi_dw), ("Neel", psi_neel), ("Haar+", psi_h)]:
        c0 = e_in.T @ psi0
        p_diag = float(np.sum(np.abs(c0) ** 2 * p0_E))
        D_eff = float(1.0 / np.sum(np.abs(c0) ** 4))
        # Propagate to tmax=200 on dt=0.25 grid via sparse Chebyshev (exact to <1e-13)
        nsteps = 800
        ts = np.arange(nsteps + 1, dtype=np.float64) * 0.25
        pt = np.zeros(nsteps + 1, dtype=np.float64)
        psi = from_B(psi0)
        for i in range(nsteps + 1):
            pb = to_B(psi)
            pt[i] = float(np.sum(np.abs(pb[mask0]) ** 2))
            if i < nsteps:
                psi = ap_dt(psi)
        # Spot-check Chebyshev against exact ED at t=200.0
        psi_ed_200 = e_in @ (c0 * np.exp(-1j * evals * 200.0))
        p_ed_200 = float(np.sum(np.abs(psi_ed_200[i0]) ** 2))
        cheb_err = abs(pt[-1] - p_ed_200)
        assert cheb_err < 1e-10, f"Cheb vs ED mismatch at t=200: {cheb_err}"
        dev0 = abs(pt[0] - p_diag)
        ii_e = np.where(np.abs(pt - p_diag) <= np.exp(-1.0) * dev0)[0]
        ii_1 = np.where(np.abs(pt - p_diag) <= 0.1 * dev0)[0]
        ex_1 = np.where(np.abs(pt - p_diag) > 0.1 * dev0)[0]
        s12[sname] = {
            "therm_exact_ed": {
                "p0": float(pt[0]),
                "p_diag_exact": p_diag,
                "p_eq": float(mask0.mean()),
                "D_eff": D_eff,
                "t_1e_first": float(ts[ii_e[0]]) if len(ii_e) else None,
                "t_01_first": float(ts[ii_1[0]]) if len(ii_1) else None,
                "t_01_last_exc_200": float(ts[ex_1[-1]]) if len(ex_1) else 0.0,
                "late_fluct_max_100_200": float(np.max(np.abs(pt[400:] - p_diag))),
                "cheb_vs_ed_err_t200": float(cheb_err),
            },
            "by_dt": {},
        }
    for dt in [1.0, 2.0, 5.0]:
        ap_raw, _, K = S.make_cheb_propagator(H_csr, dt, bounds=bounds)
        ap = lambda V, _ap=ap_raw: to_B(_ap(from_B(V)))
        for sname, psi0 in [("DW", psi_dw), ("Neel", psi_neel), ("Haar+", psi_h)]:
            Lmax = 10 if (sname == "Haar+" and dt == 2.0) else 8
            rows = S.compute_fine_histories(ap, mask0, psi0, dt, Lmax, compute_greedy=False)
            s12[sname]["by_dt"][str(dt)] = {
                "Lmax": int(Lmax),
                "cross_all": S.extract_crossings(rows, "all"),
                "cross_90": S.extract_crossings(rows, "0.9"),
                "gmax_all": [float(r["gmax_all"]) for r in rows],
                "gmax_90": [float(r["typ"]["0.9"]["gmax"]) for r in rows],
                "k90": [int(r["typ"]["0.9"]["k"]) for r in rows],
            }
    out["sizes"]["12"] = s12

    # N=14 sparse Chebyshev extension for halfE (D=16384): DW & Haar+ thermalization to t=200 + dt=1,2,5
    N = 14
    D = 1 << N
    H_csr = S.build_tilted_ising_sparse(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
    to_B, from_B, mask0, _ = S.make_half_energy_ops(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
    emin = float(eigsh(H_csr, k=1, which="SA", return_eigenvectors=False)[0])
    emax = float(eigsh(H_csr, k=1, which="LA", return_eigenvectors=False)[0])
    bounds14 = (emin, emax)
    i0 = np.where(mask0)[0]
    dw = sum(1 << j for j in range(N // 2, N))
    psi_dw = np.zeros(D, dtype=np.complex128); psi_dw[dw] = 1.0; psi_dw = to_B(psi_dw)
    rng = np.random.default_rng(42)
    psi_h = np.zeros(D, dtype=np.complex128)
    v = rng.standard_normal(len(i0)) + 1j * rng.standard_normal(len(i0))
    psi_h[i0] = v / np.linalg.norm(v)
    ap_dt14, _, _ = S.make_cheb_propagator(H_csr, 0.25, bounds=bounds14)
    s14 = {}
    for sname, psi0 in [("DW", psi_dw), ("Haar+", psi_h)]:
        nsteps = 800  # tmax = 200
        ts = np.arange(nsteps + 1, dtype=np.float64) * 0.25
        pt = np.zeros(nsteps + 1, dtype=np.float64)
        psi = from_B(psi0)
        for i in range(nsteps + 1):
            pb = to_B(psi)
            pt[i] = float(np.sum(np.abs(pb[mask0]) ** 2))
            if i < nsteps:
                psi = ap_dt14(psi)
        p_diag_100_200 = float(np.mean(pt[400:]))
        p_diag_150_200 = float(np.mean(pt[600:]))
        std_100_200 = float(np.std(pt[400:]))
        dev0 = abs(pt[0] - p_diag_100_200)
        ii_e = np.where(np.abs(pt - p_diag_100_200) <= np.exp(-1.0) * dev0)[0]
        ii_1 = np.where(np.abs(pt - p_diag_100_200) <= 0.1 * dev0)[0]
        s14[sname] = {
            "therm_cheb_200": {
                "p0": float(pt[0]),
                "p_diag_100_200": p_diag_100_200,
                "p_diag_150_200": p_diag_150_200,
                "p_eq": float(mask0.mean()),
                "std_100_200": std_100_200,
                "t_1e_first": float(ts[ii_e[0]]) if len(ii_e) else None,
                "t_01_first": float(ts[ii_1[0]]) if len(ii_1) else None,
            },
            "by_dt": {},
        }
    for dt in [1.0, 2.0, 5.0]:
        ap_raw, _, K = S.make_cheb_propagator(H_csr, dt, bounds=bounds14)
        ap = lambda V, _ap=ap_raw: to_B(_ap(from_B(V)))
        for sname, psi0 in [("DW", psi_dw), ("Haar+", psi_h)]:
            Lmax = 9 if (sname == "DW" and dt == 2.0) else 8
            rows = S.compute_fine_histories(ap, mask0, psi0, dt, Lmax, compute_greedy=False)
            s14[sname]["by_dt"][str(dt)] = {
                "cheb_K": int(K),
                "Lmax": int(Lmax),
                "cross_all": S.extract_crossings(rows, "all"),
                "cross_90": S.extract_crossings(rows, "0.9"),
                "gmax_all": [float(r["gmax_all"]) for r in rows],
                "gmax_90": [float(r["typ"]["0.9"]["gmax"]) for r in rows],
                "k90": [int(r["typ"]["0.9"]["k"]) for r in rows],
            }
    out["sizes"]["14"] = s14
    print(f"[Ising halfE exact N=12 ED + N=14 Cheb + k90 done in {time.time()-t0:.1f}s]", flush=True)
    return out


def main():
    t_all = time.time()
    audit = audit_stored_data()
    n14_diag = check_xxz_n14_small_dt_and_typ90()
    xxz_interm = check_xxz_intermediate_dt(n14_diag["n14_intermediate_dt"])
    ising_halfE = check_ising_halfE_details()

    out = {
        "audit_stored_data": audit,
        "xxz_N14_DW_small_dt_L2": n14_diag["dt_scan_L2"],
        "xxz_N14_DW_dt1_typ90": n14_diag["typ90_dt1"],
        "xxz_intermediate_dt": xxz_interm,
        "ising_halfE_details": ising_halfE,
    }
    S.save_json("revision_checks.json", out)
    print(f"[check_revision_diagnostics.py completed in {time.time()-t_all:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
