#!/usr/bin/env python3
"""Self-contained numerical verification for PC-015091.

Compiles submission/PC-015091/fast_fit.c (if needed) and verifies the three
principal numerical findings reported in solution.md:
  1. W2 (4-2-2) point from arXiv:2503.16654 Eq. (W2) at x=0.5497562303851395, y=0.90
     admits a (3,3,2) fit to dist ~ 8.2e-8 (while (3,2,2) stays at ~ 2.16e-3).
  2. Non-symmetric full-support (4,3,3)/(3,4,3) candidates aW17_b3 and aWDD_53:
     verifies explicit distances, full support, non-one-side-collapsibility,
     cost of dropping any single value of the 4-valued source, and 24,000-restart
     (3,3,3) best distances.
  3. (3,3,2) template verification on W2 at x=0.85, y in {0.50, 0.80, 0.90, 0.95}.

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015091/reproduce_numerics.py
"""
import json
import os
import subprocess
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
FAST_FIT_SRC = os.path.join(HERE, "fast_fit.c")
FAST_FIT_BIN = os.path.join(HERE, "fast_fit")


def eval_E(q, r, s, X, Y, Z):
    return np.array([
        r @ X @ s, s @ Y @ q, q @ Z @ r,
        np.sum(s * (r @ X) * (Y @ q)),
        np.sum(q * (s @ Y) * (Z @ r)),
        np.sum(r * (X @ s) * (q @ Z)),
        np.einsum('a,b,g,bg,ga,ab->', q, r, s, X, Y, Z),
    ])


def corrs_to_probs(E):
    p = []
    for a in (1.0, -1.0):
        for b in (1.0, -1.0):
            for c in (1.0, -1.0):
                p.append(0.125 * (1 + E[0]*a + E[1]*b + E[2]*c
                                  + E[3]*a*b + E[4]*b*c + E[5]*a*c + E[6]*a*b*c))
    return np.array(p)


def unpack_logits(params, ca, cb, cg):
    n1, n2, n3 = ca, ca + cb, ca + cb + cg
    n4, n5 = n3 + cb * cg, n3 + cb * cg + cg * ca
    eq = np.exp(params[:n1] - params[:n1].max()); q = eq / eq.sum()
    er = np.exp(params[n1:n2] - params[n1:n2].max()); r = er / er.sum()
    es = np.exp(params[n2:n3] - params[n2:n3].max()); s = es / es.sum()
    X = params[n3:n4].reshape(cb, cg)
    Y = params[n4:n5].reshape(cg, ca)
    Z = params[n5:].reshape(ca, cb)
    return q, r, s, X, Y, Z


def loss_and_grad(params, ca, cb, cg, E_tgt):
    q, r, s, X, Y, Z = unpack_logits(params, ca, cb, cg)
    Xs, rX = X @ s, r @ X
    Yq, sY = Y @ q, s @ Y
    Zr, qZ = Z @ r, q @ Z
    eA, eB, eC = r @ Xs, s @ Yq, q @ Zr
    eAB = np.dot(s * rX, Yq)
    eBC = np.dot(q * sY, Zr)
    eAC = np.dot(r * Xs, qZ)
    Xr, Ys, Zq = r[:, None] * X, s[:, None] * Y, q[:, None] * Z
    XY, YZ, ZX = Xr @ Ys, Ys @ Zq, Zq @ Xr
    eABC = np.einsum('ba,ab->', XY, Zq)
    E = np.array([eA, eB, eC, eAB, eBC, eAC, eABC])
    diff = E - E_tgt
    loss = 0.125 * np.dot(diff, diff)
    d = 0.25 * diff
    gX = d[0]*np.outer(r, s) + d[3]*np.outer(r, s*Yq) + d[5]*np.outer(r*qZ, s) + d[6]*(r[:, None]*YZ.T)
    gY = d[1]*np.outer(s, q) + d[3]*np.outer(s*rX, q) + d[4]*np.outer(s, q*Zr) + d[6]*(s[:, None]*ZX.T)
    gZ = d[2]*np.outer(q, r) + d[4]*np.outer(q*sY, r) + d[5]*np.outer(q, r*Xs) + d[6]*(q[:, None]*XY.T)
    gq = d[1]*sY + d[2]*Zr + d[3]*((s*rX)@Y) + d[4]*(sY*Zr) + d[5]*(Z@(r*Xs)) + d[6]*np.einsum('ab,ba->a', Z, XY)
    gr = d[0]*Xs + d[2]*qZ + d[3]*(X@(s*Yq)) + d[4]*((q*sY)@Z) + d[5]*(Xs*qZ) + d[6]*np.einsum('bg,gb->b', X, YZ)
    gs = d[0]*rX + d[1]*Yq + d[3]*(rX*Yq) + d[4]*(Y@(q*Zr)) + d[5]*((r*qZ)@X) + d[6]*np.einsum('ga,ag->g', Y, ZX)
    glq = q * (gq - np.dot(q, gq))
    glr = r * (gr - np.dot(r, gr))
    gls = s * (gs - np.dot(s, gs))
    return loss, np.concatenate([glq, glr, gls, gX.ravel(), gY.ravel(), gZ.ravel()])


def run_c_fit(E, ca, cb, cg, nr, mi, seed):
    cmd = [FAST_FIT_BIN, "fit", str(ca), str(cb), str(cg), str(nr), str(mi), str(seed)] + [f"{v:.15f}" for v in E]
    lines = subprocess.check_output(cmd, text=True).splitlines()
    dist = float(lines[0].split("dist=")[1].split()[0])
    x = np.array([float(v) for v in lines[2].split()[1:]])
    return dist, x


def polish(E, x_prob, ca, cb, cg, maxiter=1000):
    n1, n2, n3 = ca, ca + cb, ca + cb + cg
    tl = lambda p: np.log(np.maximum(p, 1e-14))
    x0 = np.concatenate([tl(x_prob[:n1]), tl(x_prob[n1:n2]), tl(x_prob[n2:n3]), x_prob[n3:]])
    bt = [(-30, 30)] * n3 + [(-1, 1)] * (len(x_prob) - n3)
    rr = minimize(loss_and_grad, x0, args=(ca, cb, cg, E), method="L-BFGS-B", jac=True, bounds=bt,
                  options={"maxiter": maxiter, "ftol": 1e-16, "gtol": 1e-13})
    return float(np.sqrt(rr.fun)), unpack_logits(rr.x, ca, cb, cg)


def w2_corrs(x, y):
    den = 1 - 4*x + 6*x**2 - 4*x**3 - x*y + x**2*y + x**3*y
    z = (x-1)**3 * x / den
    t = (x-1) * x**3 * (1-y) / den
    assert z >= 0 and t >= 0 and 1 - 2*z - t >= 0
    q = np.array([z, z, t, 1 - 2*z - t])
    r = np.array([x, 1 - x])
    s = np.array([x, 1 - x])
    A = np.array([[0., 1.], [1., 1.]])
    B = np.array([[y, 1., 1., 0.], [0., 1., 0., 1.]])
    C = np.array([[1., 1.], [y, 0.], [1., 0.], [0., 1.]])
    return eval_E(q, r, s, 2*A - 1, 2*B - 1, 2*C - 1)


def main():
    if not os.path.exists(FAST_FIT_BIN):
        subprocess.check_call(["gcc", "-O3", "-march=native", FAST_FIT_SRC, "-lm", "-o", FAST_FIT_BIN])

    out = {}

    # 1. W2 (4-2-2) point at x=0.5497562303851395, y=0.90 vs (3,3,2) and (3,2,2)
    x_w2, y_w2 = 0.5497562303851395, 0.90
    E_w2 = w2_corrs(x_w2, y_w2)
    d332_raw, x332 = run_c_fit(E_w2, 3, 3, 2, 5000, 1000, 77)
    d332_pol, m332 = polish(E_w2, x332, 3, 3, 2)
    d322_raw, x322 = run_c_fit(E_w2, 3, 2, 2, 5000, 1000, 77)
    d322_pol, _ = polish(E_w2, x322, 3, 2, 2)
    out["W2_point"] = {
        "x": x_w2, "y": y_w2, "E": E_w2.tolist(),
        "dist_332": d332_pol, "dist_322": d322_pol,
    }
    print(f"W2 ({x_w2:.6f}, {y_w2:.2f}): dist(3,3,2)={d332_pol:.3e}, dist(3,2,2)={d322_pol:.6e}")

    # 2. W2 (3,3,2) template at x=0.85, y in {0.50, 0.80, 0.90, 0.95}
    tpl_res = []
    for y in [0.50, 0.80, 0.90, 0.95]:
        Et = w2_corrs(0.85, y)
        def obj_t(v):
            eq = np.exp(v[:3] - v[:3].max()); q = eq / eq.sum()
            er = np.exp(v[3:6] - v[3:6].max()); r = er / er.sum()
            es = np.exp(v[6:8] - v[6:8].max()); s = es / es.sum()
            A = np.array([[0., 1.], [1., 0.], [1., 1.]])
            B = np.array([[y, v[9], 0.], [1., 0., v[8]]])
            C = np.array([[0., 1., 0.], [1., 0., 1.], [0., 1., 1.]])
            return 0.125 * np.sum((eval_E(q, r, s, 2*A-1, 2*B-1, 2*C-1) - Et)**2)
        rng = np.random.default_rng(1)
        best = 1e9
        for _ in range(15):
            v0 = np.concatenate([rng.normal(0, 1, 8), [y, y]])
            rr = minimize(obj_t, v0, method="L-BFGS-B", bounds=[(-15, 15)]*8 + [(0, 1), (0, 1)],
                          options={"ftol": 1e-16, "gtol": 1e-13, "maxiter": 600})
            best = min(best, float(np.sqrt(rr.fun)))
        tpl_res.append({"x": 0.85, "y": y, "dist_template_332": best})
        print(f"W2 template (3,3,2) at x=0.85, y={y:.2f}: dist={best:.3e}")
    out["W2_template"] = tpl_res

    # 3. Non-symmetric (4,3,3) and (3,4,3) candidates
    cands = [
        ("aW17_b3", np.array([-0.29470987, 0.46848551, 0.75910298, -0.69675576, 0.2978972, -0.43827909, -0.86983417]),
         (4, 3, 3),
         np.array([0.028884, 0.766313, 0.187148, 0.017654]),
         np.array([0.109007, 0.866562, 0.024431]),
         np.array([0.187438, 0.728404, 0.084159]),
         np.array([[0.11056, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0]]),
         np.array([[0.0, 0.0, 0.0, 1.0], [0.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.99861, 1.0]]),
         np.array([[1.0, 1.0, 1.0], [0.0, 1.0, 0.99948], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]])),
        ("aWDD_53", np.array([0.33406002, -0.04318954, 0.64703982, -0.58601054, -0.28782246, 0.08048388, -0.84733365]),
         (3, 4, 3),
         np.array([0.128153, 0.79615, 0.075697]),
         np.array([0.569835, 0.373929, 0.026026, 0.03021]),
         np.array([0.291015, 0.631172, 0.077813]),
         np.array([[0.0, 1.0, 0.50373], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]]),
         np.array([[0.15725, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0]]),
         np.array([[0.0, 0.0, 1.0, 0.0], [1.0, 1.0, 1.0, 0.0], [0.0, 0.99534, 1.0, 0.0]])),
    ]
    cand_out = []
    for name, E, shape, q, r, s, A, B, C in cands:
        ca, cb, cg = shape
        q, r, s = q / q.sum(), r / r.sum(), s / s.sum()
        xp = np.concatenate([q, r, s, (2*A-1).ravel(), (2*B-1).ravel(), (2*C-1).ravel()])
        dc, mod = polish(E, xp, ca, cb, cg)
        E_pgot = eval_E(*mod)
        minp = float(corrs_to_probs(E_pgot).min())
        # Check minimum pairwise L_inf difference on both connected sides of the 4-valued source
        src = 0 if ca == 4 else 1
        _, _, _, X, Y, Z = mod
        min_os_diff = 1e9
        for i in range(4):
            for j in range(i + 1, 4):
                if src == 0:
                    d1 = float(np.max(np.abs(Y[:, i] - Y[:, j])))
                    d2 = float(np.max(np.abs(Z[i, :] - Z[j, :])))
                else:
                    d1 = float(np.max(np.abs(Z[:, i] - Z[:, j])))
                    d2 = float(np.max(np.abs(X[i, :] - X[j, :])))
                min_os_diff = min(min_os_diff, d1, d2)
        d3_best = 1e9
        for sd in [1, 2, 3]:
            d3, x3 = run_c_fit(E, 3, 3, 3, 8000, 900, sd * 1009)
            d3p, _ = polish(E, x3, 3, 3, 3)
            d3_best = min(d3_best, d3p)
        print(f"{name}: shape={shape} dist={dc:.9f} d333(24k)={d3_best:.9f} gap={d3_best-dc:+.3e} minp={minp:.5f} min_oneside_diff={min_os_diff:.3f}")
        cand_out.append({
            "name": name, "shape": list(shape), "E_tgt": E.tolist(),
            "dist_4": dc, "dist_333_24k": d3_best, "gap": d3_best - dc,
            "minp_model": minp, "min_oneside_diff_spin": min_os_diff,
        })
    out["candidates_433"] = cand_out

    with open(os.path.join(HERE, "numerical_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote numerical_results.json")


if __name__ == "__main__":
    main()
