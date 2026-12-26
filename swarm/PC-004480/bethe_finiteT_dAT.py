"""Population estimates of the finite-T, finite-z Bethe lattice dAT line (z = 3, 14, 16).

Uses exact analytic J-integration (erfc) with importance resampling for the T=0 linearized BP
replicon operator, numerical T_c(z) quadrature, chain correlations G_R(L) and G_LA(L) = G_R(L) - 2*G_CD(L),
local field density P_1(0), and SK-proxy bare cubic couplings w_1^{SK}, w_2^{SK}.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
    python3 bethe_finiteT_dAT.py [--smoke] [--outdir DIR]
"""
import argparse
import json
import os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfc


def step_u(J, h, beta):
    def logcosh(x):
        ax = np.abs(x)
        return ax + np.log1p(np.exp(-2.0*ax)) - np.log(2.0)
    return 0.5/beta * (logcosh(beta*(h + J)) - logcosh(beta*(h - J)))


def d1_u_dh(J, h, beta):
    return 0.5*(np.tanh(beta*(h + J)) - np.tanh(beta*(h - J)))


def Tc_exact(z):
    sigma_J = 1.0 / np.sqrt(z - 1.0)
    def res(T):
        val, _ = quad(lambda x: np.exp(-0.5*x*x)/np.sqrt(2*np.pi) * np.tanh(sigma_J*x/T)**2,
                      -10, 10, epsabs=1e-13, epsrel=1e-12)
        return (z - 1.0)*val - 1.0
    return float(brentq(res, 0.05, 2.0, xtol=1e-12))


def solve_PB_and_lR(z, beta, H, N_pop=60000, n_pb=160, n_eig=80, T0=False, seed=42):
    rng = np.random.default_rng(seed)
    sigma_J = 1.0 / np.sqrt(z - 1.0)
    pop = 0.05 * rng.standard_normal(N_pop)
    k = z - 1
    for _ in range(n_pb):
        idx = rng.integers(0, N_pop, size=(N_pop, k))
        h = H + pop[idx].sum(axis=1)
        J = sigma_J * rng.standard_normal(N_pop)
        pop = np.sign(J*h)*np.minimum(np.abs(J), np.abs(h)) if T0 else step_u(J, h, beta)
    k2 = z - 2
    u_g = pop.copy(); w = np.ones(N_pop); lams = []
    for it in range(n_eig):
        idx = rng.integers(0, N_pop, size=(N_pop, k2))
        idx_p = rng.integers(0, N_pop, size=N_pop)
        h = H + pop[idx].sum(axis=1) + u_g[idx_p]
        if T0:
            p_pass = erfc(np.abs(h) / (np.sqrt(2.0)*sigma_J))
            u_new = rng.choice([-1.0, 1.0], size=N_pop) * h
            w_new = p_pass * w[idx_p]
        else:
            J = sigma_J * rng.standard_normal(N_pop)
            u_new = step_u(J, h, beta)
            chi = d1_u_dh(J, h, beta)
            w_new = (chi*chi) * w[idx_p]
        mw = float(w_new.mean())
        if mw <= 1e-300:
            return 0.0, pop
        rs = rng.choice(N_pop, size=N_pop, p=w_new/w_new.sum())
        u_g = u_new[rs]; w = np.ones(N_pop)
        if it >= n_eig // 2:
            lams.append(mw)
    return float(np.mean(lams)), pop


def chain_LA_and_moments(z, beta, H, pop, L_max=4, N_chain=400000, seed=99):
    rng = np.random.default_rng(seed)
    N_pop = len(pop); k = z - 2; sigma_J = 1.0 / np.sqrt(z - 1.0)
    idx_m = rng.integers(0, N_pop, size=(N_chain, z))
    h_tot = H + pop[idx_m].sum(axis=1)
    m_tot = np.tanh(beta*h_tot)
    m2 = float(np.mean(m_tot**2)); m4 = float(np.mean(m_tot**4)); m6 = float(np.mean(m_tot**6))
    bw = max(0.02, 0.25 / np.sqrt(z))
    p1_0 = float(np.mean(np.abs(h_tot) < bw) / (2.0*bw))
    w1_sk = float((beta**3) * np.mean((1.0 - m_tot**2)**3))
    w2_sk = float((beta**3) * np.mean(2.0*(m_tot**2)*((1.0 - m_tot**2)**2)))
    u0 = np.zeros(N_chain); uL = np.zeros(N_chain)
    J = sigma_J * rng.standard_normal(N_chain)
    h0_ext = H + pop[rng.integers(0, N_pop, size=(N_chain, z - 1))].sum(axis=1)
    chain = []
    for L in range(1, L_max + 1):
        h0 = h0_ext + u0
        hL = H + pop[rng.integers(0, N_pop, size=(N_chain, z - 1))].sum(axis=1) + uL
        lpp = beta*(h0 + hL + J); lpm = beta*(h0 - hL - J)
        lmp = beta*(-h0 + hL - J); lmm = beta*(-h0 - hL + J)
        lm = np.maximum(np.maximum(lpp, lpm), np.maximum(lmp, lmm))
        wpp = np.exp(lpp - lm); wpm = np.exp(lpm - lm); wmp = np.exp(lmp - lm); wmm = np.exp(lmm - lm)
        Z = wpp + wpm + wmp + wmm
        s0 = (wpp + wpm - wmp - wmm)/Z; sL = (wpp - wpm + wmp - wmm)/Z
        c0L = (wpp - wpm - wmp + wmm)/Z - s0*sL
        GR = float(np.mean(c0L*c0L)); GLA = GR - 2.0*float(np.mean(c0L*s0*sL))
        f = (z - 1.0)**L
        chain.append({"L": L, "zGR": f*GR, "zGR_e": f*float(np.std(c0L*c0L)/np.sqrt(N_chain)),
                      "zGLA": f*GLA, "zGLA_e": f*float(np.std(c0L*c0L - 2*c0L*s0*sL)/np.sqrt(N_chain))})
        if L < L_max:
            hc = H + pop[rng.integers(0, N_pop, size=(N_chain, k))].sum(axis=1) + uL
            J2 = sigma_J * rng.standard_normal(N_chain)
            qpp = np.logaddexp(beta*(J + hc + J2), -beta*(J + hc + J2))
            qpm = np.logaddexp(beta*(J + hc - J2), -beta*(J + hc - J2))
            qmp = np.logaddexp(beta*(-J + hc + J2), -beta*(-J + hc + J2))
            qmm = np.logaddexp(beta*(-J + hc - J2), -beta*(-J + hc - J2))
            u0 = u0 + 0.25/beta*(qpp + qpm - qmp - qmm)
            uL = 0.25/beta*(qpp - qpm + qmp - qmm)
            J = 0.25/beta*(qpp - qpm - qmp + qmm)
    return {"m2": m2, "m4": m4, "m6": m6, "p1_0": p1_0, "w1_sk": w1_sk, "w2_sk": w2_sk,
            "lamR_sk_approx": float(beta**2*(1 - 2*m2 + m4)),
            "lamLA_sk_approx": float(beta**2*(1 - 4*m2 + 3*m4)), "chain": chain}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--outdir", default=os.path.dirname(os.path.abspath(__file__)))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    zs = [14] if args.smoke else [3, 14, 16]
    fracs = [0.85, 0.40, 0.15] if args.smoke else [0.95, 0.85, 0.70, 0.55, 0.40, 0.25, 0.15, 0.10]
    n_pop_s, n_pop_f, n_ch = (10000, 15000, 80000) if args.smoke else (40000, 80000, 400000)
    out = {}
    for z in zs:
        Tc = Tc_exact(z)
        Hc = float(brentq(lambda H: (z - 1)*solve_PB_and_lR(z, 1.0, H, 60000 if not args.smoke else 15000, 200 if not args.smoke else 100, 80 if not args.smoke else 50, T0=True, seed=42)[0] - 1, 0.05, 3.0, xtol=5e-4, maxiter=30))
        print(f"\n=== z={z}: Tc={Tc:.6f}, Hc(T=0)={Hc:.5f} ===")
        rows = []
        for f in fracs:
            T = round(Tc*f, 4); beta = 1.0/T
            def resT(H):
                return (z - 1)*solve_PB_and_lR(z, beta, H, n_pop_s, 140 if not args.smoke else 80, 60 if not args.smoke else 40, seed=42)[0] - 1
            H_hi = Hc*1.2
            while resT(H_hi) > 0 and H_hi < 4.0:
                H_hi += 0.5
            H_at = float(brentq(resT, 1e-4, H_hi, xtol=1e-3, maxiter=25))
            lR, pop = solve_PB_and_lR(z, beta, H_at, n_pop_f, 200 if not args.smoke else 100, 80 if not args.smoke else 50, seed=42)
            info = chain_LA_and_moments(z, beta, H_at, pop, L_max=4, N_chain=n_ch, seed=99)
            c1, c2, c3 = info["chain"][0], info["chain"][1], info["chain"][2]
            # Only tabulate the ratio for two positive estimates. Use JSON null otherwise.
            rLA12 = c2["zGLA"]/c1["zGLA"] if c1["zGLA"] > 0 and c2["zGLA"] > 0 else None
            row = {"T": T, "H_AT": H_at, "zlR": (z - 1)*lR, "m2": info["m2"], "m4": info["m4"], "m6": info["m6"],
                   "p1_0": info["p1_0"], "w1_sk": info["w1_sk"], "w2_sk": info["w2_sk"],
                   "lamR_sk": info["lamR_sk_approx"], "lamLA_sk": info["lamLA_sk_approx"],
                   "rR23": c3["zGR"]/c2["zGR"], "rLA12": rLA12,
                   "GLA_over_GR_L1": c1["zGLA"]/c1["zGR"], "GLA_over_GR_L2": c2["zGLA"]/c2["zGR"], "chain": info["chain"]}
            rows.append(row)
            print(f"  T={T:.4f} H_AT={H_at:.4f} zlR={(z-1)*lR:.4f} m2={info['m2']:.4f} P1(0)={info['p1_0']:.3f} w1={info['w1_sk']:.2f} w2={info['w2_sk']:.2f} lLA_sk={info['lamLA_sk_approx']:.3f} GLA/GR=({row['GLA_over_GR_L1']:.3f},{row['GLA_over_GR_L2']:.3f})")
        out[str(z)] = {"Tc": Tc, "Hc": Hc, "rows": rows}
    name = "results_bethe_finiteT_smoke.json" if args.smoke else "results_bethe_finiteT.json"
    with open(os.path.join(args.outdir, name), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"Saved {os.path.join(args.outdir, name)}")


if __name__ == "__main__":
    main()
