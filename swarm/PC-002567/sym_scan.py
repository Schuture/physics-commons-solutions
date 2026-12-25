"""Driver for Z_p and U(1) symmetric Gilt-TNR2D scans and bisection of phase boundary."""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sym_gilt import (
    build_diluted_clock_sym, build_diluted_xy_sym, build_blume_capel_sym,
    sym_gilttnr_step, sym_extract_cft
)


def make_tensor(model, beta, mu, p, n_max=10):
    if model == "clock":
        return build_diluted_clock_sym(beta, mu, p, phantom=True)
    elif model == "xy":
        return build_diluted_xy_sym(beta, mu, n_max=n_max)
    elif model == "bc":
        return build_blume_capel_sym(beta, mu)  # mu plays role of D
    else:
        raise ValueError(model)


def run_flow(model, T, mu, p, chi, gilt_eps, max_iter, n_max=10, stop_early=True):
    beta = 1.0 / T
    A = make_tensor(model, beta, mu, p, n_max=n_max)
    log_fact = 0.0
    hist = []
    for it in range(1, max_iter + 1):
        A, log_fact, err, kept = sym_gilttnr_step(A, log_fact, chi=chi, gilt_eps=gilt_eps)
        f, c, chi_inv, spec, q_low = sym_extract_cft(A, log_fact, beta, 4 ** it)
        hist.append({
            "it": it, "L": 2 ** it, "f": float(f), "c": float(c),
            "chi_inv": float(chi_inv), "err": float(err), "kept": int(kept),
            "spec": [(float(d), int(q), int(par), float(re), float(im)) for d, q, par, re, im in spec[:20]],
            "q_low": {f"{q},{par}": ds[:5] for (q, par), ds in q_low.items() if abs(q) <= 4},
        })
        if stop_early and it >= 6:
            if abs(chi_inv - 1.0) < 1e-4 and abs(c) < 1e-3:
                break
            if p > 0 and abs(chi_inv - p) < 1e-4 and abs(c) < 1e-3:
                break
    return hist


def classify_phase(hist, p):
    # Returns +1 if ordered/QLRO (chi_inv > 2.0 or c > 0.5 at last step), -1 if disordered (chi_inv -> 1.0)
    last = hist[-1]
    if last["chi_inv"] < 1.5 and last["c"] < 0.3:
        return -1
    if last["chi_inv"] > 2.0 or last["c"] > 0.5:
        return +1
    return -1 if last["chi_inv"] < 1.8 else +1


def bisect_mu(model, T, mu_lo, mu_hi, p, chi, gilt_eps, max_iter, n_bis=18, n_max=10):
    """Find mu_c(T) between disordered mu_lo and QLRO/ordered mu_hi."""
    lo, hi = mu_lo, mu_hi
    h_lo = run_flow(model, T, lo, p, chi, gilt_eps, max_iter, n_max=n_max)
    h_hi = run_flow(model, T, hi, p, chi, gilt_eps, max_iter, n_max=n_max)
    c_lo, c_hi = classify_phase(h_lo, p), classify_phase(h_hi, p)
    print(f"Bracket T={T:.5f}: mu_lo={lo:.6f} ({c_lo}, L={h_lo[-1]['L']}, chi={h_lo[-1]['chi_inv']:.3f}, c={h_lo[-1]['c']:.3f}) "
          f"| mu_hi={hi:.6f} ({c_hi}, L={h_hi[-1]['L']}, chi={h_hi[-1]['chi_inv']:.3f}, c={h_hi[-1]['c']:.3f})", flush=True)
    if c_lo == c_hi:
        return None, h_lo, h_hi
    for b in range(n_bis):
        mid = 0.5 * (lo + hi)
        h_mid = run_flow(model, T, mid, p, chi, gilt_eps, max_iter, n_max=n_max)
        cm = classify_phase(h_mid, p)
        if cm == -1:
            lo, h_lo = mid, h_mid
        else:
            hi, h_hi = mid, h_mid
        if (b + 1) % 3 == 0 or b == n_bis - 1:
            # print flow of mid
            print(f"  bis {b+1:2d}: [{lo:.9f}, {hi:.9f}] width={hi-lo:.2e} mid_last=(L={h_mid[-1]['L']}, c={h_mid[-1]['c']:.3f}, chi={h_mid[-1]['chi_inv']:.3f})", flush=True)
    return 0.5 * (lo + hi), h_lo, h_hi


def print_hist(label, hist):
    print(f"=== {label} ===")
    for h in hist:
        ql = h["q_low"]
        q0e = ql.get("0,1", [])[:3]
        q0o = ql.get("0,-1", [])[:2]
        q1e = ql.get("1,1", [])[:2]
        q2e = ql.get("2,1", [])[:2]
        q3e = ql.get("3,1", [])[:1]
        fmt = lambda xs: ",".join(f"{x:.4f}" for x in xs)
        print(f"  it={h['it']:2d} L={h['L']:5d} c={h['c']:6.3f} chi={h['chi_inv']:5.3f} "
              f"q0+=[{fmt(q0e)}] q0-=[{fmt(q0o)}] q1+=[{fmt(q1e)}] q2+=[{fmt(q2e)}] q3+=[{fmt(q3e)}] f={h['f']:.9f}", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "point":
        model = sys.argv[2]
        p = int(sys.argv[3])
        T = float(sys.argv[4])
        mu = float(sys.argv[5])
        chi = int(sys.argv[6])
        eps = float(sys.argv[7])
        max_iter = int(sys.argv[8])
        n_max = int(sys.argv[9]) if len(sys.argv) > 9 else 10
        h = run_flow(model, T, mu, p, chi, eps, max_iter, n_max=n_max, stop_early=False)
        print_hist(f"{model}_p{p}_T{T}_mu{mu}_chi{chi}_eps{eps:.0e}", h)
    elif mode == "bisect":
        model = sys.argv[2]
        p = int(sys.argv[3])
        T = float(sys.argv[4])
        mu_lo = float(sys.argv[5])
        mu_hi = float(sys.argv[6])
        chi = int(sys.argv[7])
        eps = float(sys.argv[8])
        max_iter = int(sys.argv[9])
        n_bis = int(sys.argv[10])
        out_json = sys.argv[11]
        n_max = int(sys.argv[12]) if len(sys.argv) > 12 else 10
        muc, hlo, hhi = bisect_mu(model, T, mu_lo, mu_hi, p, chi, eps, max_iter, n_bis=n_bis, n_max=n_max)
        print_hist(f"LO {model}_p{p}_T{T}_mu{mu_lo}->{muc}", hlo)
        print_hist(f"HI {model}_p{p}_T{T}_mu{mu_hi}->{muc}", hhi)
        with open(out_json, "w") as fp:
            json.dump({"model": model, "p": p, "T": T, "mu_c": muc, "chi": chi, "eps": eps,
                       "max_iter": max_iter, "h_lo": hlo, "h_hi": hhi}, fp, indent=2)
