"""Monte Carlo estimates for two-loop M-layer diagrams G_{2,b}, K_{2,3} and G_{3,b}.

For a fresh calculation use after mlayer_2loop_exact.py in the same output
directory. If needed, use the copy of results_exact.json next to this script.
The combination uses
the leading large-length Ansatz and the normalization and subtraction assumptions
in Section 3.2. Sampling errors are propagated without covariance between the three
kite observables. Auxiliary samples in mlayer_2loop_checks.py do not enter this fit.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
    python3 mlayer_2loop_mc.py [--smoke] [--outdir DIR]
"""
import argparse
import json
import os
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import gammaln


# 16 connected masks for kite (edges: 0=1a, 1=1b, 2=2a, 3=2b, 4=ab)
KITE_MASKS = [m for m in range(32)
              if ((m & 0b0101) == 0b0101) or ((m & 0b1010) == 0b1010)
              or (((m & 0b10000) != 0) and ((m & 0b0011) != 0) and ((m & 0b1100) != 0))]
KITE_SGNS = np.array([(-1.0 if (5 - bin(m).count("1")) % 2 else 1.0) for m in KITE_MASKS], dtype=np.float64)


def connected_3pt_masks(edges, ext=(0, 1, 2), n_verts=5):
    masks = []
    for m in range(1 << len(edges)):
        p = list(range(n_verts))
        def find(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        for i, (u, v) in enumerate(edges):
            if (m >> i) & 1:
                ru, rv = find(u), find(v)
                if ru != rv:
                    p[ru] = rv
        if find(ext[0]) == find(ext[1]) == find(ext[2]):
            masks.append(m)
    return masks


K23_EDGES = [(0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)]
G3B_EDGES = [(0, 3), (0, 4), (3, 4), (3, 1), (4, 2), (1, 2)]
K23_MASKS = connected_3pt_masks(K23_EDGES)
G3B_MASKS = connected_3pt_masks(G3B_EDGES)


def kite_get_lc_vec(J, ha, hb):
    Ba = np.abs(J[:, 0]) + np.abs(J[:, 2]) + np.abs(J[:, 4]) + 1.0
    Bb = np.abs(J[:, 1]) + np.abs(J[:, 3]) + np.abs(J[:, 4]) + 1.0
    area = 4.0 * Ba * Bb
    N = J.shape[0]
    c_acc = np.zeros(N); d_acc = np.zeros(N)
    tol = 1e-11 * (np.sum(np.abs(J), axis=1) + 1.0)
    for m, sgn in zip(KITE_MASKS, KITE_SGNS):
        j1 = J[:, 0] if (m & 1) else 0.0
        j2 = J[:, 1] if (m & 2) else 0.0
        j3 = J[:, 2] if (m & 4) else 0.0
        j4 = J[:, 3] if (m & 8) else 0.0
        j5 = J[:, 4] if (m & 16) else 0.0
        A = j1 + j3; B = j2 + j4; C = j1 - j3; D = j2 - j4
        t0 = -j5 - ha - hb; t1 = j5 - ha + hb; t2 = j5 + ha - hb; t3 = -j5 + ha + hb
        epp = np.minimum(np.minimum(t0 - A - B, t1 - A + B), np.minimum(t2 + A - B, t3 + A + B))
        emm = np.minimum(np.minimum(t0 + A + B, t1 + A - B), np.minimum(t2 - A + B, t3 - A - B))
        epm = np.minimum(np.minimum(t0 - C - D, t1 - C + D), np.minimum(t2 + C - D, t3 + C + D))
        emp = np.minimum(np.minimum(t0 + C + D, t1 + C - D), np.minimum(t2 - C + D, t3 - C - D))
        jeff = -0.25 * (epp - epm - emp + emm)
        c_acc += sgn * 2.0 * np.abs(jeff)
        d_acc += sgn * (np.abs(jeff) < tol)
    d_acc -= float(KITE_SGNS.sum())
    return area * c_acc, area * d_acc


def kite_lnsmax_GL(ng):
    x, w = leggauss(ng); x = 0.5 * (x + 1.0); w = 0.5 * w
    A, U, V = np.meshgrid(x, x, x, indexing='ij')
    W = w[:, None, None] * w[None, :, None] * w[None, None, :]
    y1 = A * U; y2 = A * (1.0 - U); y5 = 1.0 - A
    g4 = y1*y2 + y2*y5 + y5*y1; fk0 = V*(1.0 - V)
    lns = np.log(1.0 / (1.0 + A))
    return (float(-(W*A*g4*fk0*fk0).sum()), float(+(W*A*g4*fk0).sum()), float(-(W*A*g4*fk0).sum())), \
           (float(-(W*A*g4*fk0*fk0*lns).sum()), float(+(W*A*g4*fk0*lns).sum()), float(-(W*A*g4*fk0*lns).sum()))


def eval_kite_t(t, N_tot, batch, rng):
    n_done = 0; sC = sC2 = sD = sD2 = sM = sM2 = 0.0
    while n_done < N_tot:
        nb = min(batch, N_tot - n_done)
        a = np.clip(np.sin(0.5*np.pi*rng.random(nb))**2, 1e-12, 1-1e-12)
        u = np.clip(np.sin(0.5*np.pi*rng.random(nb))**2, 1e-12, 1-1e-12)
        v = np.clip(np.sin(0.5*np.pi*rng.random(nb))**2, 1e-12, 1-1e-12)
        iw = (np.pi**3) * np.sqrt(a*(1-a)*u*(1-u)*v*(1-v))
        smax = 1.0 / (1.0 + a); s = t * smax
        L1 = s*a*u; L2 = s*a*(1-u); L5 = s*(1-a); L3 = (1-s)*v; L4 = (1-s)*(1-v)
        L = np.column_stack([L1, L2, L3, L4, L5])
        E = rng.choice([-1.0, 1.0], size=(nb, 5)) * rng.exponential(1.0, size=(nb, 5))
        J = E / L
        Ba = np.abs(J[:,0]) + np.abs(J[:,2]) + np.abs(J[:,4]) + 1.0
        Bb = np.abs(J[:,1]) + np.abs(J[:,3]) + np.abs(J[:,4]) + 1.0
        ha = (2*rng.random(nb) - 1)*Ba; hb = (2*rng.random(nb) - 1)*Bb
        c_lc, d_lc = kite_get_lc_vec(J, ha, hb)
        w = (32.0 / 256.0) * L1*L2*L3*L4*L5
        U_n = 1.0 - s + s*a*(1.0 - a)
        fk = (L1*L2*(1-s) + L3*L4*s*a + L5*(L1+L3)*(L2+L4)) / (s * U_n)
        jac = a * (1.0 - s) * (U_n**-4.0)
        y1 = a*u; y2 = a*(1-u); y5 = 1-a; g4 = y1*y2 + y2*y5 + y5*y1; fk0 = v*(1-v)
        dC = iw * (-jac*w*c_lc*fk/s + a*g4*fk0*fk0) / t
        dD = iw * (-2.0*jac*w*d_lc/s - a*g4*fk0) / t
        dM = iw * (-jac*w*c_lc/s + a*g4*fk0) / t
        sC += dC.sum(); sC2 += (dC*dC).sum()
        sD += dD.sum(); sD2 += (dD*dD).sum()
        sM += dM.sum(); sM2 += (dM*dM).sum()
        n_done += nb
    def st(a1, a2):
        m = a1 / N_tot
        return float(m), float(np.sqrt(max(0.0, a2/N_tot - m*m) / N_tot))
    return st(sC, sC2), st(sD, sD2), st(sM, sM2)


def run_G2b_grid(nt, N_base, seed):
    xg, wg = leggauss(nt); t_pts = 0.5*(xg+1); w_pts = 0.5*wg
    rng = np.random.default_rng(seed)
    p2, lns = kite_lnsmax_GL(24)
    Bc, Bd, Bm = lns; vC = vD = vM = 0.0; prof = []
    for t, wt in zip(t_pts, w_pts):
        Nt = max(20000, int(N_base * min(24.0, max(1.0, 0.25/(t*t)))))
        (mC, sC), (mD, sD), (mM, sM) = eval_kite_t(t, Nt, 50000, rng)
        Bc += wt*mC; vC += (wt*sC)**2
        Bd += wt*mD; vD += (wt*sD)**2
        Bm += wt*mM; vM += (wt*sM)**2
        prof.append({"t": float(t), "w": float(wt), "N": Nt, "dC": mC, "sC": sC, "dD": mD, "sD": sD, "dM": mM, "sM": sM})
    return {"nt": nt, "N_base": N_base, "seed": seed, "Bc": Bc, "Bc_se": float(np.sqrt(vC)),
            "Bd": Bd, "Bd_se": float(np.sqrt(vD)), "Bm": Bm, "Bm_se": float(np.sqrt(vM)),
            "poles_1e2": [2*p2[0], 2*p2[1], 2*p2[2]], "ln_smax": list(lns), "profile": prof}


def exact_C3_from_E_vec(E):
    N = E.shape[0]; out = np.zeros(N)
    for s in range(4):
        sb = 7 ^ s; d = 0.5*(E[:, s] - E[:, sb])
        lo0 = -0.5*(E[:, s^4] - E[:, s]); hi0 = 0.5*(E[:, sb^4] - E[:, sb])
        lo1 = -0.5*(E[:, s^2] - E[:, s]); hi1 = 0.5*(E[:, sb^2] - E[:, sb])
        lo2 = -0.5*(E[:, s^1] - E[:, s]); hi2 = 0.5*(E[:, sb^1] - E[:, sb])
        a0 = 0.5*(hi0-lo0); a1 = 0.5*(hi1-lo1); a2 = 0.5*(hi2-lo2)
        m = (a0 > 0) & (a1 > 0) & (a2 > 0)
        if not np.any(m):
            continue
        dm = d[m] - 0.5*(hi0[m]+lo0[m] + hi1[m]+lo1[m] + hi2[m]+lo2[m])
        x0, x1, x2 = a0[m], a1[m], a2[m]; acc = np.zeros(x0.shape[0])
        for e0 in (-1.0, 1.0):
            for e1 in (-1.0, 1.0):
                for e2 in (-1.0, 1.0):
                    v = dm + e0*x0 + e1*x1 + e2*x2; pos = v > 0
                    if np.any(pos):
                        acc[pos] += e0*e1*e2*v[pos]*v[pos]
        out[m] += 0.5*acc
    return out


def eval_3pt_lc_vec(edges, masks, J, ha, hb):
    N = J.shape[0]
    Ba = np.ones(N); Bb = np.ones(N)
    for i, (u, v) in enumerate(edges):
        if u == 3 or v == 3:
            Ba += np.abs(J[:, i])
        if u == 4 or v == 4:
            Bb += np.abs(J[:, i])
    area = 4.0 * Ba * Bb
    S_ext = np.array([[1.0 if not (m & 4) else -1.0, 1.0 if not (m & 2) else -1.0, 1.0 if not (m & 1) else -1.0] for m in range(8)])
    S_int = ((1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0))
    c_acc = np.zeros(N)
    for m in masks:
        sgn = -1.0 if (6 - bin(m).count("1")) % 2 else 1.0
        E_min = np.full((N, 8), np.inf)
        h_a = ha[:, None] * np.ones((1, 8)); h_b = hb[:, None] * np.ones((1, 8))
        e_ext = np.zeros((N, 8)); j_ab = 0.0
        for i, (u, v) in enumerate(edges):
            if not ((m >> i) & 1):
                continue
            ji = J[:, i][:, None]
            if u < 3 and v < 3:
                e_ext -= ji * (S_ext[:, u] * S_ext[:, v])[None, :]
            elif u == 3 and v < 3:
                h_a += ji * S_ext[:, v][None, :]
            elif v == 3 and u < 3:
                h_a += ji * S_ext[:, u][None, :]
            elif u == 4 and v < 3:
                h_b += ji * S_ext[:, v][None, :]
            elif v == 4 and u < 3:
                h_b += ji * S_ext[:, u][None, :]
            else:
                j_ab = ji
        for sa, sb in S_int:
            E_min = np.minimum(E_min, e_ext - (sa*h_a + sb*h_b + (sa*sb)*j_ab))
        c_acc += sgn * exact_C3_from_E_vec(E_min)
    return area * c_acc


def run_K23(N_tot, batch, alpha, seed):
    rng = np.random.default_rng(seed)
    c_dir = float(np.exp(6.0*gammaln(alpha) - gammaln(6.0*alpha)))
    n_done = 0; s1 = s2 = 0.0
    while n_done < N_tot:
        nb = min(batch, N_tot - n_done)
        X = np.maximum(rng.gamma(alpha, 1.0, size=(nb, 6)), 1e-12)
        X /= X.sum(axis=1, keepdims=True)
        iw = c_dir * np.prod(X**(1.0 - alpha), axis=1)
        s_1 = X[:,0]+X[:,1]; s_2 = X[:,2]+X[:,3]; s_3 = X[:,4]+X[:,5]
        U = s_1*s_2 + s_2*s_3 + s_3*s_1
        E = rng.choice([-1.0, 1.0], size=(nb, 6)) * rng.exponential(1.0, size=(nb, 6))
        J = E / X
        Ba = np.abs(J[:,0]) + np.abs(J[:,2]) + np.abs(J[:,4]) + 1.0
        Bb = np.abs(J[:,1]) + np.abs(J[:,3]) + np.abs(J[:,5]) + 1.0
        ha = (2*rng.random(nb) - 1)*Ba; hb = (2*rng.random(nb) - 1)*Bb
        c_lc = eval_3pt_lc_vec(K23_EDGES, K23_MASKS, J, ha, hb)
        v = iw * (64.0 / 2048.0 * np.prod(X, axis=1) * c_lc) * (U**-4.0)
        s1 += v.sum(); s2 += (v*v).sum(); n_done += nb
    m = s1 / N_tot
    return float(m), float(np.sqrt(max(0.0, s2/N_tot - m*m) / N_tot))


def eval_G3b_sub_s(s, N_tot, batch, rng):
    c_dir2 = float(np.exp(3.0*gammaln(0.5) - gammaln(1.5)))
    n_done = 0; s1 = s2 = 0.0
    while n_done < N_tot:
        nb = min(batch, N_tot - n_done)
        a = np.clip(np.sin(0.5*np.pi*rng.random(nb))**2, 1e-12, 1-1e-12)
        u = np.clip(np.sin(0.5*np.pi*rng.random(nb))**2, 1e-12, 1-1e-12)
        Z = np.maximum(rng.gamma(0.5, 1.0, size=(nb, 3)), 1e-12); Z /= Z.sum(axis=1, keepdims=True)
        iw = (np.pi**2 * np.sqrt(a*(1-a)*u*(1-u))) * (c_dir2 * np.prod(Z**0.5, axis=1))
        X = np.column_stack([s*a*u, s*a*(1-u), s*(1-a), (1-s)*Z[:,0], (1-s)*Z[:,1], (1-s)*Z[:,2]])
        E = rng.choice([-1.0, 1.0], size=(nb, 6)) * rng.exponential(1.0, size=(nb, 6))
        J = E / X
        Ba = np.abs(J[:,0]) + np.abs(J[:,2]) + np.abs(J[:,3]) + 1.0
        Bb = np.abs(J[:,1]) + np.abs(J[:,2]) + np.abs(J[:,4]) + 1.0
        ha = (2*rng.random(nb) - 1)*Ba; hb = (2*rng.random(nb) - 1)*Bb
        c_lc = eval_3pt_lc_vec(G3B_EDGES, G3B_MASKS, J, ha, hb)
        U_n = 1.0 - s + s*a*(1.0 - a)
        g_s = a * (1-s)**2 * (U_n**-4.0) * (3.0/1024.0 * 64.0 * np.prod(X, axis=1)) * c_lc / s
        y1 = a*u; y2 = a*(1-u); y3 = 1-a
        g_0 = 3.0 * a * (y1*y2 + y2*y3 + y3*y1) * (Z[:,0]*Z[:,1] + Z[:,1]*Z[:,2] + Z[:,2]*Z[:,0])
        v = iw * (g_s - g_0) / s
        s1 += v.sum(); s2 += (v*v).sum(); n_done += nb
    m = s1 / N_tot
    return float(m), float(np.sqrt(max(0.0, s2/N_tot - m*m) / N_tot))


def run_G3b_grid(ns, N_base, seed):
    xg, wg = leggauss(ns); s_pts = 0.5*(xg+1); w_pts = 0.5*wg
    rng = np.random.default_rng(seed)
    tot = var = 0.0; prof = []
    for s, ws in zip(s_pts, w_pts):
        Ns = max(10000, int(N_base * min(20.0, max(1.0, 0.16/(s*s)))))
        m, se = eval_G3b_sub_s(s, Ns, 20000, rng)
        tot += ws*m; var += (ws*se)**2
        prof.append({"s": float(s), "w": float(ws), "N": Ns, "dg": m, "se": se})
    return {"ns": ns, "N_base": N_base, "seed": seed, "G3b": tot, "G3b_se": float(np.sqrt(var)), "profile": prof}


def inv_var_combine(a, sa, b, sb):
    w1 = 1.0 / (sa*sa); w2 = 1.0 / (sb*sb)
    return float((w1*a + w2*b)/(w1 + w2)), float(np.sqrt(1.0/(w1 + w2)))


def combine_with_exact(exact_path, g2b_comb, k23_val, k23_se, g3b_val, g3b_se):
    with open(exact_path) as source:
        ex = json.load(source)
    g2a = ex["G2a"]["(60, 60, 160)"]
    g3a = ex["G3a"]["(28, 28, 140)"]
    a1_2a = g2a["mSp_pole"] - 1.0/450.0
    p1_2a = g2a["Pi_pole"] + 1.0/90.0
    g1_3a = g3a["g3a_plus_ct"]
    t1_2a = g2a["dS_pole"] + g2a["Sp_dt_pole"]
    t1_2b = g2b_comb["Bm"] - g2b_comb["Bc"] - 1.0/120.0
    a1 = a1_2a + g2b_comb["Bc"]; p1 = p1_2a + g2b_comb["Bd"]
    g1 = g1_3a + g3b_val + k23_val; t1 = t1_2a + t1_2b - 11.0/1800.0
    def lc(ca, cp, cg, ct=0.0, c0=0.0):
        v = ca*a1 + cp*p1 + cg*g1 + ct*t1 + c0
        var = ((ca-ct)*g2b_comb["Bc_se"])**2 + (cp*g2b_comb["Bd_se"])**2 + (ct*g2b_comb["Bm_se"])**2 + (cg*g3b_se)**2 + (cg*k23_se)**2
        return [float(v), float(np.sqrt(var))]
    b3 = lc(-4, -1, -2)
    lc2 = lc(4*3375/256, 3375/256, 2*3375/256)
    om2 = lc(4*225/32, 225/32, 2*225/32)
    eta2 = lc(-1125/128, -225/512, -225/256)
    etab2 = lc(-1125/128, -2925/512, 675/256)
    th2 = lc(0, 675/128, -225/64)
    nu2 = lc(225/128, 225/512, 225/256, 225/128, 5/256)
    gam2 = lc(2*225/128 + 1125/256, 2*225/512 + 225/1024, 2*225/256 + 225/512, 2*225/128, 11/256)
    df2 = lc(1125/256, -0.5*(675/128 - 225/512), 0.5*(225/64 + 225/256))
    inv1 = lc(-1125/32, -225/32, 0)
    inv2 = lc(-1800/256, 0, 0, 450/256, 5/256)
    omP7 = [-1.0/(1.0 + om2[0]), om2[1]/(1.0 + om2[0])**2]
    disc_D7 = (4.0/15.0)**2 + 2.0*b3[0]
    eps_max = (4.0/15.0)**2 / (-2.0*b3[0]) if b3[0] < 0 else None
    return {
        "poles": {"a1": [a1, g2b_comb["Bc_se"]], "p1": [p1, g2b_comb["Bd_se"]],
                  "g1": [g1, float(np.hypot(g3b_se, k23_se))],
                  "t1": [t1, float(np.hypot(g2b_comb["Bm_se"], g2b_comb["Bc_se"]))],
                  "a1_2a": a1_2a, "p1_2a": p1_2a, "g1_3a": g1_3a, "t1_2a": t1_2a, "t1_2b": t1_2b},
        "series": {"b3": b3, "lc2": lc2, "om2": om2, "eta2": eta2, "etab2": etab2,
                   "th2": th2, "nu2": nu2, "gam2": gam2, "df2": df2,
                   "inv_etab_plus_3eta": inv1, "inv_nu_plus_eta_minus_half": inv2},
        "beta_disc_D7": float(disc_D7), "beta_eps_max": float(eps_max) if eps_max else None,
        "pade11_omega_D7": omP7,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--outdir", default=os.path.dirname(os.path.abspath(__file__)))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    t0 = time.time()

    ex_path = os.path.join(args.outdir, "results_exact.json")
    if not os.path.isfile(ex_path):
        ex_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_exact.json")
        if os.path.isfile(ex_path):
            print("Using the supplied results_exact.json beside the script.")
    if not os.path.isfile(ex_path):
        ap.error("First run mlayer_2loop_exact.py with the same --outdir.")
    if args.smoke:
        g2b_12 = run_G2b_grid(12, 20000, 2026); g2b_24 = run_G2b_grid(12, 20000, 9999)
        k_specs = [(1.0, 100000, 10), (0.5, 100000, 11), (0.5, 100000, 12)]
        grid12, grid24 = (12, 10000, 201), (12, 10000, 202)
    else:
        g2b_12 = run_G2b_grid(12, 400000, 2026); g2b_24 = run_G2b_grid(24, 200000, 9999)
        k_specs = [(1.0, 800000, 10), (0.5, 800000, 11), (0.5, 1600000, 12)]
        grid12, grid24 = (12, 200000, 201), (24, 100000, 202)
    k_runs = [run_K23(n, 20000, alpha, seed) for alpha, n, seed in k_specs]
    g3b_12 = run_G3b_grid(*grid12)
    g3b_24 = run_G3b_grid(*grid24)

    Bc, Bc_se = inv_var_combine(g2b_12["Bc"], g2b_12["Bc_se"], g2b_24["Bc"], g2b_24["Bc_se"])
    Bd, Bd_se = inv_var_combine(g2b_12["Bd"], g2b_12["Bd_se"], g2b_24["Bd"], g2b_24["Bd_se"])
    Bm, Bm_se = inv_var_combine(g2b_12["Bm"], g2b_12["Bm_se"], g2b_24["Bm"], g2b_24["Bm_se"])
    g2b_c = {"Bc": Bc, "Bc_se": Bc_se, "Bd": Bd, "Bd_se": Bd_se, "Bm": Bm, "Bm_se": Bm_se}
    k23_c, k23_se = inv_var_combine(k_runs[1][0], k_runs[1][1], k_runs[2][0], k_runs[2][1])
    g3b_c, g3b_se = inv_var_combine(g3b_12["G3b"], g3b_12["G3b_se"], g3b_24["G3b"], g3b_24["G3b_se"])

    print(f"G2b: Bc={Bc:+.6f}+-{Bc_se:.6f}, Bd={Bd:+.6f}+-{Bd_se:.6f}, Bm={Bm:+.6f}+-{Bm_se:.6f}")
    print(f"K23: {k23_c:+.6f}+-{k23_se:.6f}  (Dir1.0: {k_runs[0][0]:+.6f}+-{k_runs[0][1]:.6f})")
    print(f"G3b: {g3b_c:+.6f}+-{g3b_se:.6f}")

    comb = combine_with_exact(ex_path, g2b_c, k23_c, k23_se, g3b_c, g3b_se)
    for k, (v, e) in comb["series"].items():
        print(f"  {k:28s}: {v:+.5f} +- {e:.5f}")
    print(f"  beta_disc(D=7)={comb['beta_disc_D7']:+.5f}, eps_max={comb['beta_eps_max']:.4f}, Pade[1/1] omega(D=7)={comb['pade11_omega_D7'][0]:+.4f}+-{comb['pade11_omega_D7'][1]:.4f}")

    out_name = "results_2loop_smoke.json" if args.smoke else "results_2loop.json"
    out_path = os.path.join(args.outdir, out_name)
    with open(out_path, "w") as f:
        json.dump({"smoke": args.smoke,
                   "G2b_r12": g2b_12, "G2b_r24": g2b_24, "G2b_combined": g2b_c,
                   "K23_runs": [{"alpha": a, "N": n, "seed": seed, "K23": v, "K23_se": se}
                                for (a, n, seed), (v, se) in zip(k_specs, k_runs)],
                   "K23": k23_c, "K23_se": k23_se,
                   "G3b_r12": g3b_12, "G3b_r24": g3b_24, "G3b": g3b_c, "G3b_se": g3b_se,
                   "combined": comb}, f, indent=2, allow_nan=False)
    print(f"Saved {out_path} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
