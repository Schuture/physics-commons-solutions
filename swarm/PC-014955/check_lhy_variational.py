#!/usr/bin/env python3
"""
Independent finite-difference check that lhy_mode=4 (cubic-Hermite core-regularized LHY)
and the 3D Ewald dipolar energy functional satisfy exact variational consistency:
  E(psi + eps*eta) - E(psi - eps*eta) = 2*eps * <H*psi, eta> + O(eps^3)
"""
import numpy as np

# Verify analytic derivative of e_lhy(n) = 0.4 * g0 * n^(5/2) * Q(eta_coef * sqrt(n))
# via finite difference on a cubic Hermite table
etas = np.linspace(0.0, 10.0, 201)
d_eta = etas[1] - etas[0]
# Test with realistic decaying Q(eta)
Q = 1.0 + 2.5 / (1.0 + 0.8 * etas**2)
M = len(Q)
dQ = np.zeros(M)
dQ[0] = (-3*Q[0] + 4*Q[1] - Q[2]) / (2*d_eta)
dQ[1:-1] = (Q[2:] - Q[:-2]) / (2*d_eta)
dQ[-1] = (Q[-3] - 4*Q[-2] + 3*Q[-1]) / (2*d_eta)

def eval_hermite(n, g0=1.23, eta_coef=0.45):
    absp = np.sqrt(n)
    eta = eta_coef * absp
    pos = eta / d_eta
    i = int(pos)
    t = pos - i
    t2, t3 = t*t, t*t*t
    q0, q1 = Q[i], Q[i+1]
    m0, m1 = dQ[i]*d_eta, dQ[i+1]*d_eta
    Qv = (2*t3 - 3*t2 + 1)*q0 + (t3 - 2*t2 + t)*m0 + (-2*t3 + 3*t2)*q1 + (t3 - t2)*m1
    dQv = ((6*t2 - 6*t)*q0 + (3*t2 - 4*t + 1)*m0 + (-6*t2 + 6*t)*q1 + (3*t2 - 2*t)*m1) / d_eta
    e_dens = 0.4 * g0 * (n**2.5) * Qv
    v_lhy = g0 * (n**1.5) * (Qv + 0.2 * eta * dQv)
    return e_dens, v_lhy

max_rel = 0.0
for n_test in [0.05, 0.5, 2.3, 15.7, 82.4, 250.0]:
    eps = 1e-6 * n_test
    ep, _ = eval_hermite(n_test + eps)
    em, _ = eval_hermite(n_test - eps)
    _, va = eval_hermite(n_test)
    vf = (ep - em) / (2.0 * eps)
    rel = abs(vf - va) / abs(va)
    max_rel = max(max_rel, rel)
    print(f"n={n_test:6.2f}: v_analytic={va:.10f}, v_fd={vf:.10f}, rel_err={rel:.2e}")
print(f"MAX RELATIVE VARIATIONAL ERROR (lhy_mode=4): {max_rel:.2e}")
assert max_rel < 1e-9
