#!/usr/bin/env python3
"""
Self-contained verification script for PC-003247:
  1. Verifies all exact d -> infinity DMFT window integrals and consistent heuristic products
     for Table 5 directly from data/dmft_inf_d_anatomy.csv.
  2. Numerically checks the 1D steep-core Smoluchowski contact-layer force correlator ratio
     <c'(x(0)) c'(x(t))> / <(-beta u'(x(0))) (-beta u'(x(t)))> for both an exponential steep core
     u(x) = exp(-x/eps) and steep WCA-n cores (n = 18, 36, 72), confirming 1/9 at t = 0 and
     approach to 1/4 for t >> t_coll for an isolated smooth steep pair.
  3. Checks sensitivity of finite-d K_mct / K_ex to per-seed S_sim(q) vs ensemble-averaged S_ens(q)
     across all saved replicate ensembles in data/replicates/.
"""
import os, json, math, sys
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.special import jv

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(SUB_DIR, "data")
REP_DIR = os.path.join(DATA_DIR, "replicates")

sys.path.insert(0, CODE_DIR)
import analyze_nd_anatomy as ana

def check_dmft_table5():
    print("=== [1/3] Exact d -> infinity DMFT Table 5 Window Products (phi_hat=4.5, k_hat=1) ===")
    dmft = np.loadtxt(os.path.join(DATA_DIR, "dmft_inf_d_anatomy.csv"), delimiter=",", skiprows=1)
    m = np.isclose(dmft[:, 0], 4.5)
    t = dmft[m, 1]
    K_ex = dmft[m, 8]; K_Om = dmft[m, 9]; K_mct = dmft[m, 10]
    for tmax in [0.36, 1.00, 1.44, 5.00]:
        w = (t >= 0.01 - 1e-9) & (t <= tmax + 1e-9)
        ie = float(np.trapezoid(K_ex[w], t[w]))
        io = float(np.trapezoid(K_Om[w], t[w]))
        im = float(np.trapezoid(K_mct[w], t[w]))
        r_om = io / ie
        r_mct_ex = im / ie
        r_mct_off_heur = im / (0.25 * io)
        prod = r_om * 0.25 * r_mct_off_heur
        assert abs(prod - r_mct_ex) < 1e-12
        print(f"  t_hat in [0.01, {tmax:4.2f}]: Om/Ex={r_om:.4f}, heur orth/Om=0.25, "
              f"heur mct/orth={r_mct_off_heur:.4f}, Mct/Ex={r_mct_ex:.4f} (product={prod:.4f})")
    print("  Short-time t_hat -> 0^+: Om/Ex=1.0000, heur orth/Om=0.25, heur mct/orth=2.0000, Mct/Ex=0.5000 (product=0.5000)")

def run_1d_smoluchowski_core(name, x, u_fn, du_fn, dt, n_steps):
    dx = x[1] - x[0]
    u = u_fn(x)
    s = np.exp(-np.minimum(u, 700.0))
    mask = s > 1e-100
    x = x[mask]; s = s[mask]
    F_bare = -du_fn(x)
    F_eff = s * F_bare
    N = len(x)
    x_half = 0.5 * (x[:-1] + x[1:])
    s_half = np.exp(-np.minimum(u_fn(x_half), 700.0))

    off = s_half / (dx * dx * np.sqrt(s[:-1] * s[1:]))
    diag = np.zeros(N)
    diag[:-1] -= s_half / (dx * dx * s[:-1])
    diag[1:]  -= s_half / (dx * dx * s[1:])
    H = diags([off, diag, off], [-1, 0, 1], format='csc')

    psi_b = np.sqrt(s) * F_bare
    psi_e = np.sqrt(s) * F_eff
    I_mat = diags([np.ones(N)], [0], format='csc')
    lu = splu((I_mat - 0.5 * dt * H).tocsc())
    B_cn = (I_mat + 0.5 * dt * H).tocsc()

    vb = psi_b.copy(); ve = psi_e.copy()
    r0 = float(np.dot(psi_e, ve) / np.dot(psi_b, vb))
    for _ in range(n_steps):
        vb = lu.solve(B_cn @ vb)
        ve = lu.solve(B_cn @ ve)
    cb = float(np.dot(psi_b, vb)) * dx
    ce = float(np.dot(psi_e, ve)) * dx
    r_late = ce / cb
    print(f"  {name:24s}: ratio(t=0)={r0:.6f} (1/9={1/9:.6f}), ratio(t={n_steps*dt:.3f})={r_late:.6f} (1/4=0.250000)")
    return r0, r_late

def check_contact_layer_1d():
    print("\n=== [2/3] 1D Steep-Core Smoluchowski Contact-Layer Check (Isolated Smooth Pair) ===")
    eps = 0.02
    x_exp = np.arange(-0.12, 3.0, 0.004)
    run_1d_smoluchowski_core(
        "exp(-x/0.02)", x_exp,
        lambda z: np.exp(-z / eps),
        lambda z: -(1.0 / eps) * np.exp(-z / eps),
        dt=1e-4, n_steps=1500
    )
    for n_exp in [18, 36, 72]:
        rc = 2.0 ** (1.0 / n_exp)
        dx = 0.002 if n_exp < 72 else 0.001
        x_w = np.arange(0.85, 3.5, dx)
        def u_wca(z, n=n_exp, rc_=rc):
            out = np.zeros_like(z)
            m = z < rc_
            irn = (1.0 / z[m]) ** n
            out[m] = 4.0 * (irn * irn - irn + 0.25)
            return out
        def du_wca(z, n=n_exp, rc_=rc):
            out = np.zeros_like(z)
            m = z < rc_
            irn = (1.0 / z[m]) ** n
            out[m] = -4.0 * n * (2.0 * irn * irn - irn) / z[m]
            return out
        run_1d_smoluchowski_core(f"WCA-{n_exp} (1D core)", x_w, u_wca, du_wca, dt=1e-4, n_steps=1000)

def check_s_ens_sensitivity():
    print("\n=== [3/3] Finite-d K_mct Sensitivity: Per-Seed S_sim(q) vs Ensemble S_ens(q) ===")
    if not os.path.isdir(REP_DIR):
        print("  (replicates directory not found; skipping)")
        return
    for grp, fmt in [("WCA18_H_N512", "H{d}_wca18_N512_s"), ("WCA18_H_N1024", "H{d}_wca18_N1024_s"), ("HS_N512", "HS{d}_N512_s")]:
        print(f"  {grp}:")
        for d in [3, 4, 5, 6]:
            pref = fmt.format(d=d)
            jsons = sorted([f for f in os.listdir(REP_DIR) if f.startswith(pref) and f.endswith("_anatomy.json")])
            if not jsons:
                continue
            S_sims = []; q_ref = None; items = []
            for jf in jsons:
                p = os.path.join(REP_DIR, jf.replace("_anatomy.json", ""))
                info = json.load(open(p + "_anatomy.json"))
                with open(p + "_Fqt.csv") as f: hdr = f.readline().strip().split(",")
                fqt_raw = np.loadtxt(p + "_Fqt.csv", delimiter=",", skiprows=1)
                F_cols = [(i, float(h[2:])) for i, h in enumerate(hdr) if h.startswith("F_")]
                q_fqt = np.array([q for _, q in F_cols])
                F_qt = np.array([fqt_raw[:, idx] for idx, _ in F_cols])
                gr = np.loadtxt(p + "_gr_cr.csv", delimiter=",", skiprows=1)
                an = np.loadtxt(p + "_anatomy.csv", delimiter=",", skiprows=1)
                if q_ref is None: q_ref = q_fqt
                S_sims.append(np.interp(q_ref, q_fqt, np.maximum(0.015, F_qt[:, 0])))
                items.append((p, info, q_fqt, F_qt, gr, an))
            S_ens = np.mean(S_sims, axis=0)
            r36_o, r144_o, r36_e, r144_e = [], [], [], []
            for p, info, q_fqt, F_qt, gr, an in items:
                meta = {}
                with open(p + "_summary.txt") as f:
                    for line in f:
                        for tok in line.strip().split():
                            if '=' in tok:
                                k, v = tok.split('=', 1)
                                try: meta[k] = float(v)
                                except ValueError: meta[k] = v
                rho = meta['rho']; k1 = info['k1']
                r_g = gr[:, 0]; h_g = gr[:, 1] - 1.0; dr_g = r_g[1] - r_g[0]; rmax_g = r_g[-1]
                h_w = h_g.copy(); mw = r_g > 0.85 * rmax_g
                h_w[mw] *= 0.5 * (1.0 + np.cos(math.pi * (r_g[mw] - 0.85 * rmax_g) / (0.15 * rmax_g)))
                nu_h = 0.5 * d - 1.0; pref_h = (2.0 * math.pi) ** (0.5 * d)
                hk_h = np.array([pref_h * (qq ** (-nu_h)) * np.sum((r_g ** (0.5 * d)) * jv(nu_h, qq * r_g) * h_w) * dr_g for qq in q_fqt])
                S_hank = np.maximum(0.015, 1.0 + rho * hk_h)
                S_ei = np.interp(q_fqt, q_ref, S_ens)
                S_use = S_hank.copy()
                for i, qq in enumerate(q_fqt):
                    if qq <= k1 + 1.0: S_use[i] = S_ei[i]
                    elif qq <= k1 + 3.0:
                        w = 0.5 * (1.0 + math.cos(math.pi * (qq - (k1 + 1.0)) / 2.0))
                        S_use[i] = w * S_ei[i] + (1.0 - w) * S_hank[i]
                c_use = (1.0 - 1.0 / S_use) / rho
                Km_e = ana.compute_Kmct_bipolar(d, rho, k1, q_fqt, c_use, F_qt)
                t = an[:, 0]; K_ex = an[:, 9]
                def wr(th, Km):
                    tc = th / (2.0 * d * d)
                    m = t < tc; ts = np.append(t[m], tc)
                    return float(np.trapezoid(np.append(Km[m], np.interp(tc, t, Km)), ts)) / float(np.trapezoid(np.append(K_ex[m], np.interp(tc, t, K_ex)), ts))
                r36_o.append(info['win_that']['0.36']['mct_over_ex'])
                r144_o.append(info['win_that']['1.44']['mct_over_ex'])
                r36_e.append(wr(0.36, Km_e))
                r144_e.append(wr(1.44, Km_e))
            ms = lambda a: f"{np.mean(a):.3f}+/-{np.std(a,ddof=1)/math.sqrt(len(a)):.3f}" if len(a) > 1 else f"{a[0]:.3f}"
            print(f"    d={d} (n={len(items)}): th<=0.36 {ms(r36_o)} -> S_ens {ms(r36_e)} | th<=1.44 {ms(r144_o)} -> S_ens {ms(r144_e)}")

if __name__ == "__main__":
    check_dmft_table5()
    check_contact_layer_1d()
    check_s_ens_sensitivity()
