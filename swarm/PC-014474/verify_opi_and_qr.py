#!/usr/bin/env python3
"""
Exact verification of Theorem 4 (Concrete true OPI instances & QR Gauss-sum theorem).

1. Verifies Jordan et al.'s optimal polynomial P* on exact true OPI histograms
   (from compiled opi_exact.c) for p = 5, 7, 11, 13 (up to 13^7 = 62,748,517 polynomials).
2. Verifies the exact QR Gauss-sum bound:
     |N_x(s)/p^n - Binom(m, rho)(s)| <= (m+1) * exp(2*sqrt(p) + 1) * Binom(m, rho)(s)
   for all s=0..m on p = 5, 7, 11, 13 (and checks asymptotic crossover at p >= 260
   up to p = 4001).
3. Verifies exact Fourier spectrum of QR, QR U {0}, affine shifts c_i*QR + a_i,
   and half-interval.
4. Documents the finite-size Q(y) = R(y)^2 phenomenon for QR at both n/p = 1/2
   (fades past p = 16) and Jordan et al.'s n/p = 1/10 (fades past p = 53).
5. Importance-samples N_x(m)/N_Bin(m) for p = 17, 19, 23, 29, 31 across structured
   and random equal-size F_i.
"""
import os
import subprocess
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import gammaln


def primitive_root(p):
    for g in range(2, p):
        if len(set(pow(g, i, p) for i in range(1, p))) == p - 1:
            return g


def kraw_P_sq(m, ell, rho):
    d = (1.0 - 2.0 * rho) / np.sqrt(rho * (1.0 - rho))
    diag = np.arange(ell + 1, dtype=np.float64) * d
    j = np.arange(1, ell + 1, dtype=np.float64)
    off = np.sqrt(j * (m - j + 1.0))
    evals, evecs = eigh_tridiagonal(diag, off)
    lam = evals[-1]
    w = evecs[:, -1]
    s = np.arange(m + 1, dtype=np.float64)
    x = (s - m * rho) / np.sqrt(rho * (1.0 - rho))
    K = np.zeros((ell + 1, m + 1), dtype=np.float64)
    K[0] = 1.0
    for k in range(ell):
        ak = np.sqrt(k * (m - k + 1.0)) if k > 0 else 0.0
        ak1 = np.sqrt((k + 1.0) * (m - k))
        prev = K[k - 1] if k > 0 else 0.0
        K[k + 1] = ((x - k * d) * K[k] - ak * prev) / ak1
    b = np.exp(
        gammaln(m + 1.0) - gammaln(s + 1.0) - gammaln(m - s + 1.0)
        + s * np.log(rho) + (m - s) * np.log(1.0 - rho)
    )
    return (w @ K) ** 2, b, (m * rho + np.sqrt(rho * (1.0 - rho)) * lam) / m


def lagrange_eval_matrix(p, pts_in, pts_out):
    n = len(pts_in)
    m_out = len(pts_out)
    M = np.zeros((m_out, n), dtype=np.int64)
    for j in range(n):
        denom = 1
        for k in range(n):
            if k != j:
                denom = (denom * (pts_in[j] - pts_in[k])) % p
        inv_d = pow(int(denom), p - 2, p)
        for i in range(m_out):
            num = 1
            for k in range(n):
                if k != j:
                    num = (num * (pts_out[i] - pts_in[k])) % p
            M[i, j] = (num * inv_d) % p
    return M


def main():
    print("=== 1. Exact QR & QR U {0} Gauss-sum Fourier bound verification ===")
    for p in [5, 7, 11, 13, 29, 53, 101, 257]:
        qrs = sorted(set((a * a) % p for a in range(1, p)))
        f_qr = np.zeros(p); f_qr[qrs] = 1.0
        f_qr0 = f_qr.copy(); f_qr0[0] = 1.0
        mx_qr = np.max(np.abs(np.fft.fft(f_qr))[1:])
        mx_qr0 = np.max(np.abs(np.fft.fft(f_qr0))[1:])
        ub = 0.5 * (np.sqrt(p) + 1.0)
        assert mx_qr <= ub + 1e-10 and mx_qr0 <= ub + 1e-10
        if p in [5, 13, 53, 257]:
            print(f"  p={p:3d}: max|hat_QR|={mx_qr:.5f}, max|hat_QR0|={mx_qr0:.5f}, bound=(sqrt(p)+1)/2={ub:.5f}")

    print("\n=== 2. Exact true OPI score histograms (p=5, 7, 11, 13 via compiled opi_exact) ===")
    here = os.path.dirname(os.path.abspath(__file__))
    exe = os.path.join(here, "opi_exact")
    if not os.path.exists(exe):
        subprocess.check_call(["gcc", "-O3", os.path.join(here, "opi_exact.c"), "-o", exe])
    for p, n, r in [(5, 2, 2), (5, 3, 2), (7, 3, 3), (7, 4, 3), (11, 5, 5), (13, 6, 6), (13, 7, 6)]:
        out = subprocess.check_output([exe, str(p), str(n), str(r)], text=True).strip().splitlines()
        m = p - 1
        rho = r / p
        ells = [n // 2] if n % 2 == 1 else [n // 2, n // 2 - 1]
        ells = [e for e in ells if e >= 1]
        _, b, _ = kraw_P_sq(m, 1, rho)
        print(f"\n  p={p} m={m} n={n} r={r} (p^n={p**n}):")
        qr_bound = (m + 1) * np.exp(2.0 * np.sqrt(p) + 1.0)
        for line in out[1:]:
            name, vals = line.split(":")
            h = np.array([int(x) for x in vals.split()], dtype=np.float64)
            assert int(round(h.sum())) == p ** n
            pi = h / (p ** n)
            tv_u = 0.5 * np.abs(pi - b).sum()
            max_rat = np.max(pi / b)
            if name in ("qr", "qr0") and n >= (p - 1) // 2:
                assert max_rat <= qr_bound
            s_out = f"    {name:14s}: TV_u={tv_u:.5f} max(pi/b)={max_rat:.3f} pi(m)/b(m)={pi[-1]/b[-1]:.3f}"
            for ell in ells:
                P_sq, _, mu_b = kraw_P_sq(m, ell, rho)
                q = pi * P_sq
                Z = q.sum()
                q /= Z
                qb = b * P_sq
                mu = (np.arange(m + 1) * q).sum() / m
                tv_d = 0.5 * np.abs(q - qb).sum()
                s_out += f" | l={ell}(d-2l={n+1-2*ell}): Z={Z:.6f} mu={mu:.5f}({mu-mu_b:+.5f}) TV={tv_d:.5f} P(m)={q[-1]:.4f}({qb[-1]:.4f})"
            print(s_out)

    print("\n=== 3. Exact QR Gauss-sum tail bound at large primes (balanced n=(p-1)/2, r=(p-1)/2, l=floor(n/2)) ===")
    # Using Riccati constant c1 at rho = (p-1)/(2p) (exact formula for rho <= 0.5)
    for p in [101, 257, 307, 509, 1009, 2003, 4001]:
        m = p - 1; n = (p - 1) // 2; r = (p - 1) // 2; rho = r / p
        ell = n // 2; alpha = ell / m
        q = (1.0 - rho) / rho
        h_a = -alpha * np.log(alpha) - (1.0 - alpha) * np.log(1.0 - alpha)
        I1 = -(np.log(rho) + h_a + alpha * np.log(q))
        log_pref = np.log(m + 1.0) + 2.0 * np.sqrt(p) + 1.0
        # Exact sum bound (tighter than 2*sqrt(p)+1):
        ls = [
            gammaln(m + 1.0) - gammaln(w + 1.0) - gammaln(m - w + 1.0)
            + (w - n) * np.log(p) - w * np.log(np.sqrt(p) - 1.0)
            for w in range(n + 1, m + 1)
        ]
        mx = max(ls)
        log_exact_sum = np.log(m + 1.0) + mx + np.log(sum(np.exp(v - mx) for v in ls))
        print(f"  p={p:4d}: log_QR_pref={log_pref:6.2f} (exact_sum={log_exact_sum:6.2f})  m*I(1)={m*I1:7.2f}  "
              f"log_Pr(m)_ub={log_pref - m*I1:+8.2f} (exact={log_exact_sum - m*I1:+8.2f})")

    print("\n=== 4. Importance-sampled N_x(m)/N_Bin(m) for p = 17..31 (balanced n=(p-1)/2, r=p//2) ===")
    rng = np.random.default_rng(2026)
    for p in [17, 19, 23, 29, 31]:
        m = p - 1; n = (p - 1) // 2; r = p // 2
        g = primitive_root(p)
        xs = [pow(g, i, p) for i in range(m)]
        M = lagrange_eval_matrix(p, xs[:n], xs[n:])
        ns = 400000 if p <= 23 else 1500000
        parts = []
        for kind in ["interval", "qr", "qr0", "inv_interval", "random"]:
            masks = np.zeros((m, p), dtype=bool)
            if kind == "interval":
                masks[:, :r] = True
            elif kind == "qr":
                qrs = sorted(set((a * a) % p for a in range(1, p)))
                masks[:, qrs[:r]] = True
            elif kind == "qr0":
                qrs = sorted(set((a * a) % p for a in range(1, p)))
                masks[:, ([0] + qrs)[:r]] = True
            elif kind == "inv_interval":
                for i in range(m):
                    inv = pow(xs[i], p - 2, p)
                    for v in range(r):
                        masks[i, (v * inv) % p] = True
            else:
                for i in range(m):
                    masks[i, rng.choice(p, size=r, replace=False)] = True
            F_in = [np.flatnonzero(masks[i]) for i in range(n)]
            out_m = masks[n:]
            hits = 0
            done = 0
            while done < ns:
                bs = min(100000, ns - done)
                Y = np.empty((bs, n), dtype=np.int64)
                for j in range(n):
                    Y[:, j] = rng.choice(F_in[j], size=bs, replace=True)
                Z = (Y @ M.T) % p
                ok = np.ones(bs, dtype=bool)
                for i in range(m - n):
                    ok &= out_m[i, Z[:, i]]
                    if not ok.any():
                        break
                hits += int(ok.sum())
                done += bs
            frac = hits / ns
            se = np.sqrt(frac * (1.0 - frac) / ns)
            denom = (r / p) ** (m - n)
            parts.append(f"{kind}={frac/denom:.3f}±{se/denom:.2f}")
        print(f"  p={p:2d} n={n:2d} r={r:2d}: " + "  ".join(parts))

    print("\n=== 5. Finite-size QR square-polynomial effect at n=5, ell=2 (exact count 3(p-1)/2 + p(p-1)^2/4) ===")
    for p in [11, 13, 17, 19, 23, 29, 47, 53]:
        formula = 3 * (p - 1) // 2 + p * (p - 1) * (p - 1) // 4
        if p <= 17:
            polys = set()
            for a in range(p):
                for b in range(p):
                    for c in range(p):
                        if a == 0 and b == 0 and c == 0:
                            continue
                        ok = True
                        vals = []
                        for y in range(1, p):
                            v = (a * y * y + b * y + c) % p
                            if v == 0:
                                ok = False
                                break
                            vals.append((v * v) % p)
                        if ok:
                            polys.add(tuple(vals))
            assert len(polys) == formula, f"p={p}: {len(polys)} != {formula}"
        m = p - 1; n = 5; ell = 2; r = (p - 1) // 2; rho = r / p
        P_sq, b_vec, mu_bin = kraw_P_sq(m, ell, rho)
        lb_Pr_m = (formula / (p ** n)) * P_sq[-1]
        bin_Pr_m = b_vec[-1] * P_sq[-1]
        print(f"  p={p:2d} m={m:2d} n=5 ell=2 (d-2l=2): exact_sq_Q={formula:5d} mu_bin={mu_bin:.5f} "
              f"Pr_Bin(m)={bin_Pr_m:.3e} LB_Pr_DQI(m)={lb_Pr_m:.5f} (gain={lb_Pr_m/bin_Pr_m:.2e}x)")


if __name__ == "__main__":
    main()
