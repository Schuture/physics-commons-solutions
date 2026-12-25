#!/usr/bin/env python3
"""Exact continuous-time ED measurement of Var(Q_t), P(Q_t=0), and excess kurtosis
gamma_4(t) for the open XXZ chain across Delta = 2, 4, 10, 40, and folded XXZ (inf)
on L = 8, 10 (cut between sites R = L//2 - 1 and R + 1 = L//2).

Uses the exact two-point characteristic function:
  <e^{i theta Q_t}> = (1/2^L) Tr[e^{i theta S_L} e^{-i H t} e^{-i theta S_L} e^{i H t}]
computed inside each conserved total-Sz sector (exact to machine precision).
"""
import json
import os
import numpy as np
from scipy.special import gamma as gam


def D_exact_xxz(Delta):
    if np.isinf(Delta):
        return 4.0 / (3.0 * np.pi)
    eta = np.arccosh(Delta)
    D = 0.0
    for s in range(1, 500):
        term = (1 + s) * ((s + 2) / np.sinh(eta * s) - s / np.sinh(eta * (s + 2)))
        D += term
        if abs(term) < 1e-16:
            break
    return D * 2.0 * np.sinh(eta) / (9.0 * np.pi)


def ed_fcs_obc(L, Delta, ts, folded=False):
    """Return exact Var(Q_t), P(Q_t=0), P(Q_t=1), and gamma_4(t) at infinite T."""
    dim = 1 << L
    R = L // 2 - 1
    by_n = [[] for _ in range(L + 1)]
    for st in range(dim):
        by_n[st.bit_count()].append(st)

    # Q_t is integer-valued in [-(R+1), R+1], so use DFT of size M >= L + 4
    M = max(16, L + 6)
    thetas = 2.0 * np.pi * np.arange(M) / M
    cf = np.zeros((len(ts), M), dtype=np.complex128)

    for nup in range(L + 1):
        sts = by_n[nup]
        m = len(sts)
        if m == 0:
            continue
        idx = {s: i for i, s in enumerate(sts)}
        H = np.zeros((m, m), dtype=np.float64)
        sl = np.zeros(m, dtype=np.float64)
        for i, st in enumerate(sts):
            sl[i] = sum(0.5 if ((st >> j) & 1) else -0.5 for j in range(R + 1))
            if folded:
                for j in range(1, L - 2):
                    if ((st >> j) & 1) != ((st >> (j + 1)) & 1) and ((st >> (j - 1)) & 1) == ((st >> (j + 2)) & 1):
                        H[idx[st ^ (1 << j) ^ (1 << (j + 1))], i] -= 0.5
            else:
                diag = 0.0
                for j in range(L - 1):
                    b1, b2 = (st >> j) & 1, (st >> (j + 1)) & 1
                    diag += 0.25 * Delta if b1 == b2 else -0.25 * Delta
                    if b1 != b2:
                        H[idx[st ^ (1 << j) ^ (1 << (j + 1))], i] += 0.5
                H[i, i] = diag
        if m == 1:
            cf += 1.0
            continue
        evals, evecs = np.linalg.eigh(H)
        # Note: <e^{i th Q_t}>_sector = sum_a Tr[e^{i th S_L} U(t) e^{-i th S_L} U^\dagger(t)]
        # Since S_L has integer or half-integer eigenvalues (same parity inside each sector!),
        # let S_L_rel = S_L - min(S_L) so e^{i th S_L_rel} is 2*pi-periodic in th!
        sl_rel = sl - sl[0]
        for ti, t in enumerate(ts):
            # U(t) = evecs @ diag(e^{-i E t}) @ evecs^T
            ph = np.exp(-1j * evals * t)
            U = (evecs * ph[None, :]) @ evecs.T
            # For each th: Tr[D(th) U D(-th) U^\dagger] = sum_{i,j} e^{i th (sl_i - sl_j)} |U_{ij}|^2 !!
            # OH! That is an EXACT O(m^2) closed form — NO matrix multiplications per theta!!
            P_mat = np.abs(U) ** 2
            dq = np.round(sl_rel[:, None] - sl_rel[None, :]).astype(int)
            for q_val in np.unique(dq):
                w = float(np.sum(P_mat[dq == q_val]))
                cf[ti] += w * np.exp(1j * thetas * q_val)

    cf /= dim
    out = []
    # Probability P(Q_t = q) for integer q in [-M//2, M//2)
    qs = np.fft.fftfreq(M, d=1.0 / M)
    qs = np.round(qs).astype(int)
    for ti, t in enumerate(ts):
        probs = np.real(np.fft.fft(cf[ti])) / M
        # Wait: cf(th) = sum_q P(q) e^{i q th}, so P(q) = (1/M) sum_j cf(th_j) e^{-i q th_j} = fft(cf)[q]/M!
        assert abs(np.sum(probs) - 1.0) < 1e-12
        varQ = float(np.sum(probs * (qs ** 2)))
        m4Q = float(np.sum(probs * (qs ** 4)))
        g4 = (m4Q - 3.0 * varQ ** 2) / (varQ ** 2) if varQ > 1e-14 else 0.0
        p0 = float(probs[0])
        p1 = float(0.5 * (probs[1] + probs[-1]))
        out.append({"t": float(t), "VarQ": varQ, "P0": p0, "P1": p1, "g4": g4})
    return out


def main():
    ts = [0.5, 1.0, 2.0, 3.0, 4.0]
    results = {}
    for label, Delta, folded in [
        ("D2", 2.0, False),
        ("D4", 4.0, False),
        ("D10", 10.0, False),
        ("D40", 40.0, False),
        ("folded", np.inf, True),
    ]:
        D_ex = D_exact_xxz(Delta)
        c0 = np.sqrt(D_ex / (4.0 * np.pi))
        cP0 = float(gam(0.25) / (np.pi * (D_ex ** 0.25)))
        print(f"\n=== {label} (Delta={Delta}) | D={D_ex:.5f}, c0={c0:.5f}, cP0={cP0:.5f} ===")
        r8 = ed_fcs_obc(8, Delta, ts, folded=folded)
        r10 = ed_fcs_obc(10, Delta, ts, folded=folded)
        for a, b in zip(r8, r10):
            t = a["t"]
            v_def = b["VarQ"] - c0 * np.sqrt(t)
            p_def = (b["P0"] - cP0 * t ** (-0.25)) * np.sqrt(t)
            print(
                f"  t={t:3.1f} | VarQ L8={a['VarQ']:.6f} L10={b['VarQ']:.6f} (v-c0rt={v_def:+.5f}) "
                f"| P0 L8={a['P0']:.6f} L10={b['P0']:.6f} (t^0.25*P0={b['P0']*t**0.25:.4f}, cP1_eff={p_def:+.4f}) "
                f"| g4 L10={b['g4']:+.4f}"
            )
        results[label] = {"Delta": None if np.isinf(Delta) else Delta, "D": D_ex, "c0": c0, "cP0": cP0, "L8": r8, "L10": r10}

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "finite_delta_peak_ed.json")
    with open(out_path, "w") as fp:
        json.dump(results, fp, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
