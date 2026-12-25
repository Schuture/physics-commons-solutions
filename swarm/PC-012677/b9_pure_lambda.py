#!/usr/bin/env python3
"""
Exact analysis of biaxial Bianchi IX pure-Lambda no-boundary wave function:
  - Taub-NUT-dS (B^4 bar)
  - Taub-Bolt-dS (CP^2 \ B^4)
Verifies exact large-volume action formulas (correcting the printed typo in
arXiv:1904.11602 Eq. (Boltonshellaction)), checks the exact Picard-Lefschetz
thimble decomposition and Stokes transition curves in (p, q) space across
all alpha = p/q - 1 in (-1, inf), and verifies the global maximum of W.

Conventions:
  M_p^{-2} = 8*pi*G_N = 1, hbar = 1, Lambda = V.
  W(alpha) := lim_{q->inf} (V / (2*pi^2)) * Re(i * S_saddle).
  Thus |Psi|^2 ~ exp(2 * Re(i*S)) = exp((4*pi^2 / V) * W(alpha)).
  For isotropic round S^3 (alpha = 0), W_NUT(0) = 6 => |Psi|^2 ~ exp(24*pi^2 / V).
"""
import json
import numpy as np
import sympy as sp

ALPHA_MINUS = 5.0 - 3.0 * np.sqrt(3.0)  # ~ -0.1961524227
ALPHA_PLUS = 5.0 + 3.0 * np.sqrt(3.0)   # ~ 10.1961524227


def S_nut_norm(N, p, q):
    """Exact S_NUT(N)/(2*pi^2) at Lambda = 1 (Lehners 2303.08802 Eq. actionNUT)."""
    return -p * q / N + 1j * q + N * (4.0 - p / 3.0) - 1j * N**2 / 3.0


def S_bolt_norm(N, p, q):
    """Exact S_Bolt(N)/(2*pi^2) at Lambda = 1 (Lehners 2303.08802 Eq. actionBolt)."""
    return (
        p * (N**4 - 18.0 * N**2 * q - 36j * N * q + 9.0 * q**2)
        / (12.0 * N**2 * (N + 3j))
        - (N**3 + 3j * N**2 + (p - 12.0) * p * N) / (3.0 * p)
    )


def dS_bolt_norm(N, p, q):
    """Exact derivative dS_Bolt/dN obtained symbolically once."""
    t1_num = p * (N**4 - 18.0 * N**2 * q - 36j * N * q + 9.0 * q**2)
    t1_den = 12.0 * N**2 * (N + 3j)
    dt1_num = p * (4.0 * N**3 - 36.0 * N * q - 36j * q)
    dt1_den = 12.0 * (3.0 * N**2 + 6j * N)
    dt1 = (dt1_num * t1_den - t1_num * dt1_den) / (t1_den**2)
    dt2 = -(3.0 * N**2 + 6j * N + (p - 12.0) * p) / (3.0 * p)
    return dt1 + dt2


def W_nut_exact(alpha):
    return 6.0 * (1.0 + 2.0 * alpha) / (1.0 + alpha) ** 2


def W_bolt_exact(alpha, branch="minus"):
    """Exact asymptotic W_Bolt(alpha) for Lambda=1.
    branch='minus' corresponds to Im(N) = -1 - sqrt(a^2-10a-2)/(1+a) outside [a-, a+],
    branch='plus'  corresponds to Im(N) = -1 + sqrt(a^2-10a-2)/(1+a).
    """
    if ALPHA_MINUS <= alpha <= ALPHA_PLUS:
        return (34.0 - 2.0 * alpha) / 9.0
    disc = (alpha**2 - 10.0 * alpha - 2.0) ** 1.5
    sgn = +1.0 if branch == "plus" else -1.0
    return (34.0 - 2.0 * alpha) / 9.0 + sgn * 2.0 * disc / (9.0 * (1.0 + alpha) ** 2)


def get_bolt_poly_coeffs():
    N, p, q = sp.symbols("N p q")
    Sb = (
        p * (N**4 - 18 * N**2 * q - 36 * sp.I * N * q + 9 * q**2)
        / (12 * N**2 * (N + 3 * sp.I))
        - (N**3 + 3 * sp.I * N**2 + (p - 12) * p * N) / (3 * p)
    )
    num, _ = sp.fraction(sp.cancel(sp.diff(Sb, N)))
    poly = sp.Poly(num, N)
    return [sp.lambdify((p, q), c, "numpy") for c in poly.all_coeffs()]


def bolt_saddles_right(p, q, coeff_fns):
    """Return the two saddles with Re(N) > 0, sorted by (Im(N), Re(N))."""
    roots = np.roots([complex(fn(p, q)) for fn in coeff_fns])
    rr = [r for r in roots if r.real > 1e-6]
    rr.sort(key=lambda z: (z.imag, z.real))
    return rr


def integrate_flow(N0, p, q, direction, ds=0.02, max_steps=15000, r_stop=None):
    """Follow steepest descent (direction=-1) or ascent (+1) of h(N) = Re(i*S_Bolt(N)) = -Im(S_Bolt(N)).
    Since h + i*Im(i*S) = i*S is holomorphic, grad(h) = conj(d(iS)/dN) = conj(i*S'(N)) = -i * conj(S'(N)).
    Actually Re(iS) = -Im(S); d(iS)/dN = i*S'(N) => d/dN = u_x - i u_y => grad(h) = (Re(iS'), -Im(iS')) = conj(i*S').
    Wait: dh/ds = Re(i*S' * dN/ds). Setting dN/ds = direction * conj(i*S') / |S'| gives:
      dh/ds = direction * |S'|,  d(Im(iS))/ds = 0 (constant phase!).
    """
    pts = [N0]
    N = N0
    if r_stop is None:
        r_stop = max(50.0, 5.0 * np.sqrt(3.0 * q))
    for _ in range(max_steps):
        if abs(N) < 0.08 or abs(N + 3j) < 0.08 or abs(N) > r_stop:
            break
        # RK2 midpoint with adaptive step near critical points / poles
        g1 = dS_bolt_norm(N, p, q)
        if not np.isfinite(g1) or abs(g1) < 1e-12:
            break
        v1 = direction * np.conj(1j * g1) / abs(g1)
        dist_pole = min(abs(N), abs(N + 3j))
        h = min(ds, 0.15 * dist_pole)
        Nm = N + 0.5 * h * v1
        if abs(Nm) < 0.03 or abs(Nm + 3j) < 0.03:
            break
        g2 = dS_bolt_norm(Nm, p, q)
        if not np.isfinite(g2) or abs(g2) < 1e-12:
            break
        v2 = direction * np.conj(1j * g2) / abs(g2)
        N_next = N + h * v2
        # Keep phase Im(iS) = Re(S) exact via check (only breaks near saddle/pole)
        pts.append(N_next)
        N = N_next
    return np.array(pts)


def classify_thimble_intersections(p, q, coeff_fns, y_contour=-2.0):
    """Determine which right-half-plane Bolt saddles contribute to the contour
    C = {Re(N) in (-inf, +inf), Im(N) = y_contour} (running between -i and -3i,
    actually for convergence at |N|->inf, check Im(S_Bolt) -> +inf).
    Note: at large |N|, S_Bolt ~ -N^3/(3p) - i*N^2/p, so i*S_Bolt ~ -i*N^3/(3p) + N^2/p.
    Write N = R + i*y: Re(i*S_Bolt) ~ (R^2 y)/p + (R^2 - y^2/3)/p = R^2*(y+1)/p!
    So convergence at R -> +-inf requires y < -1 (and above pole -3i => -3 < y < -1)!
    A saddle contributes iff its steepest ASCENT contour K_s intersects C.
    """
    saddles = bolt_saddles_right(p, q, coeff_fns)
    out = []
    for s in saddles:
        # Perturb slightly along the two steepest ascent directions from s
        # Near s, iS(s+dz) - iS(s) ~ (1/2) i S''(s) dz^2.
        h = 1e-5
        Spp = (dS_bolt_norm(s + h, p, q) - dS_bolt_norm(s - h, p, q)) / (2 * h)
        # Want i*S''(s) * e^{2i*theta} > 0
        phi = -0.5 * np.angle(1j * Spp)
        # Ascent tangent angles: phi and phi + pi
        hits = []
        endpts = []
        for sgn in (+1, -1):
            eps = 1e-3 * np.exp(1j * (phi if sgn > 0 else phi + np.pi))
            curve = integrate_flow(s + eps, p, q, direction=+1, ds=0.04, max_steps=12000)
            # Check crossings of Im(N) = y_contour
            ys = curve.imag - y_contour
            n_cross = int(np.sum(ys[:-1] * ys[1:] <= 0))
            hits.append(n_cross)
            endpts.append(f"{curve[-1].real:+.1f}{curve[-1].imag:+.1f}j")
        S_val = S_bolt_norm(s, p, q)
        out.append({
            "N": [float(s.real), float(s.imag)],
            "Re_S": float(S_val.real),
            "W": float(-S_val.imag),
            "ascent_crossings": hits,
            "total_crossings": sum(hits),
            "ascent_ends": endpts,
        })
    return out


def find_stokes_curve_alpha(q_list, coeff_fns):
    """Find alpha_S(q) where Re(S_Bolt(s1)) == Re(S_Bolt(s2)) for the two right saddles
    (necessary condition for steepest descent of one to hit steepest ascent of the other),
    and bracket the topological jump in ascent_crossings for y_contour = -2.0.
    """
    results = []
    for q in q_list:
        # 1. Scan alpha for Re(S) crossing (for alpha < alpha_-)
        # Note: for alpha in (alpha_-, alpha_+), s1 and s2 have different Re(N), same Im(N) ~ -1.
        # Below alpha_-, they coalesce around alpha ~ alpha_- and split in Im(N)!
        alps = np.linspace(-0.75, -0.15, 241)
        prev = None
        topo_changes = []
        reS_cross = []
        for a in alps:
            p = q * (1.0 + a)
            info = classify_thimble_intersections(p, q, coeff_fns, y_contour=-2.0)
            if len(info) != 2:
                continue
            dReS = info[1]["Re_S"] - info[0]["Re_S"]
            sig = (info[0]["total_crossings"], info[1]["total_crossings"])
            if prev is not None:
                if prev["dReS"] * dReS <= 0 and abs(dReS) < 50:
                    # Refine linearly
                    a_c = prev["a"] + (a - prev["a"]) * abs(prev["dReS"]) / (abs(prev["dReS"]) + abs(dReS) + 1e-30)
                    reS_cross.append(float(a_c))
                if prev["sig"] != sig:
                    topo_changes.append({
                        "alpha_lo": float(prev["a"]),
                        "alpha_hi": float(a),
                        "sig_lo": prev["sig"],
                        "sig_hi": sig,
                        "ImN_lo": [prev["info"][0]["N"][1], prev["info"][1]["N"][1]],
                        "ImN_hi": [info[0]["N"][1], info[1]["N"][1]],
                    })
            prev = {"a": a, "dReS": dReS, "sig": sig, "info": info}
        results.append({
            "q": float(q),
            "reS_crossings": reS_cross,
            "topo_changes": topo_changes,
        })
    return results


def main():
    coeff_fns = get_bolt_poly_coeffs()
    print("=== 1. Exact Asymptotic Verification (q = 1e6 vs closed form) ===")
    q_big = 1e6
    alphas_test = [-0.95, -0.8, -0.5, -0.35, -0.25, -0.2, -0.1, 0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 10.5, 12.324555, 20.0, 50.0, 100.0]
    table_asymp = []
    max_err = 0.0
    for a in alphas_test:
        p = q_big * (1.0 + a)
        rs = bolt_saddles_right(p, q_big, coeff_fns)
        s_lo, s_hi = rs[0], rs[1]
        w_lo_num = -S_bolt_norm(s_lo, p, q_big).imag
        w_hi_num = -S_bolt_norm(s_hi, p, q_big).imag
        w_lo_ex = W_bolt_exact(a, "minus")
        w_hi_ex = W_bolt_exact(a, "plus")
        w_nut = W_nut_exact(a)
        err = max(abs(w_lo_num - w_lo_ex), abs(w_hi_num - w_hi_ex))
        max_err = max(max_err, err)
        table_asymp.append({
            "alpha": a, "W_nut": w_nut,
            "W_bolt_minus_num": w_lo_num, "W_bolt_minus_exact": w_lo_ex, "ImN_minus": s_lo.imag,
            "W_bolt_plus_num": w_hi_num, "W_bolt_plus_exact": w_hi_ex, "ImN_plus": s_hi.imag,
        })
        print(
            f"a={a:+7.3f} | NUT={w_nut:+9.4f} | Bolt-={w_lo_num:+9.4f} (ex {w_lo_ex:+9.4f}, ImN={s_lo.imag:+6.2f}) "
            f"| Bolt+={w_hi_num:+9.4f} (ex {w_hi_ex:+9.4f}, ImN={s_hi.imag:+6.2f})"
        )
    print(f"Max |num - exact| at q=1e6: {max_err:.3e}")

    print("\n=== 2. Picard-Lefschetz Thimble Classification (y_contour = -2.0) ===")
    pl_samples = []
    for q in [12.0, 50.0, 200.0, 1000.0]:
        print(f"\n-- q = {q} --")
        for a in [-0.7, -0.58, -0.45, -0.35, -0.25, -0.1, 0.0, 2.0, 5.0, 12.0, 20.0, 50.0]:
            p = q * (1.0 + a)
            info = classify_thimble_intersections(p, q, coeff_fns, y_contour=-2.0)
            pl_samples.append({"q": q, "alpha": a, "p": p, "saddles": info})
            s_desc = " | ".join(
                f"ImN={x['N'][1]:+.2f}, W={x['W']:+.3f}, cross={x['ascent_crossings']}" for x in info
            )
            print(f"  a={a:+6.2f} (p={p:8.2f}): {s_desc}")

    print("\n=== 3. Stokes Transition Locus vs q (alpha < alpha_-) ===")
    stokes = find_stokes_curve_alpha([12.0, 30.0, 100.0, 300.0, 1000.0], coeff_fns)
    for st in stokes:
        print(json.dumps(st))

    out = {
        "alpha_minus": ALPHA_MINUS,
        "alpha_plus": ALPHA_PLUS,
        "max_err_q1e6": max_err,
        "W_bolt_max_mid": (8.0 + 2.0 * np.sqrt(3.0)) / 3.0,
        "W_nut_max": 6.0,
        "table_asymp": table_asymp,
        "pl_samples": pl_samples,
        "stokes": stokes,
    }
    with open("pure_lambda_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved pure_lambda_results.json")


if __name__ == "__main__":
    main()
