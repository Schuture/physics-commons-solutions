#!/usr/bin/env python3
"""Symbolic reduction of the GNP02 one-loop amplitudes at zero masses.

Use the fixed-invariant leading terms of Appendix B, cancel the mass
logarithms with symbolic mass ratios, then project the angular dependence.
The exact coefficients are checked against the ones used by the root solver.
"""
import json
from pathlib import Path

import numpy as np
import sympy as sp

import analyze_chiral_poles as acp
import su3_chpt_iam as iam


s, t, u, f0 = sp.symbols("s t u f0")
L1, L2, L3 = sp.symbols("L1 L2 L3", real=True)
Ls, Lt, Lu, Lmu = sp.symbols("Ls Lt Lu Lmu")
L_R, L_L = sp.symbols("L_R L_L")
pi = sp.pi


def derive_chiral_limit_amplitudes():
    # M_pi=lambda, M_K=r*lambda. Keep the three mass logs as
    # independent symbols to check cancellation before evaluating any r.
    # The divided difference in J_cl is the one in solution.md, Sec. 3.1.
    r = sp.Symbol("r", positive=True)
    cpi2 = sp.Integer(1)
    cK2 = r**2
    ce2 = (4 * r**2 - 1) / sp.Integer(3)
    log_r2, log_ce2 = sp.symbols("log_r2 log_ce2")

    def mu_over_M2(log_c2):
        return (Lmu + log_c2) / (32 * pi**2 * f0**2)

    def J_cl(Lx, c1_2, c2_2, log_c1, log_c2):
        if c1_2 == c2_2:
            return (2 - Lx + Lmu + log_c1) / (16 * pi**2)
        return (1 - Lx + Lmu + (c1_2 * log_c1 - c2_2 * log_c2) / (c1_2 - c2_2)) / (16 * pi**2)

    mu_pi_r = mu_over_M2(sp.Integer(0))
    mu_K_r = mu_over_M2(log_r2)
    mu_e_r = mu_over_M2(log_ce2)

    u_sub = -s - t

    # 1. pi+ pi- -> pi0 pi0
    T2_pipi = s / f0**2
    T4_pipi = (
        -mu_pi_r / (3 * f0**2) * (4 * s**2 - 4 * t * u)
        - mu_K_r / (6 * f0**2) * (s**2 - t * u)
        + 4 / f0**4 * ((2 * L1 + L3) * s**2 + L2 * (t**2 + u**2))
        + 1 / (576 * pi**2 * f0**4) * (-30 * s**2 + 21 * t * u)
        + 1 / (2 * f0**4) * (sp.Rational(1, 4) * s**2 * J_cl(Ls, cK2, cK2, log_r2, log_r2) + s**2 * J_cl(Ls, cpi2, cpi2, 0, 0))
        + 1 / (6 * f0**4) * (
            sp.Rational(1, 4) * t * (2 * s + t) * J_cl(Lt, cK2, cK2, log_r2, log_r2)
            + t * (t - u) * J_cl(Lt, cpi2, cpi2, 0, 0)
            + sp.Rational(1, 4) * u * (2 * s + u) * J_cl(Lu, cK2, cK2, log_r2, log_r2)
            + u * (u - t) * J_cl(Lu, cpi2, cpi2, 0, 0)
        )
    )

    # 2. K+ pi+ -> K+ pi+
    T2_kpi = -s / (2 * f0**2)
    T4_kpi = (
        2 / f0**4 * ((4 * L1 + L3) * t**2 + (2 * L2 + L3) * u**2 + 2 * L2 * s**2)
        + mu_pi_r / (24 * f0**2 * (cpi2 - cK2)) * (-2 * cK2 * (7 * s + 5 * u) * t - (26 * s**2 + 21 * s * u + 25 * u**2) * cpi2)
        + mu_K_r / (12 * f0**2 * (cpi2 - cK2)) * (cpi2 * (5 * s + 4 * u) * t + cK2 * (11 * s**2 + 12 * s * u + 7 * u**2))
        + mu_e_r / (72 * f0**2 * (ce2 - cpi2)) * (36 * (s - u) * u * ce2)
        + 1 / (1152 * f0**4 * pi**2) * (3 * (s - 10 * t) * t - 6 * s * u - 3 * u**2)
        - J_cl(Lu, cK2, cpi2, log_r2, 0) / (16 * f0**4) * (s - 5 * u) * u
        + J_cl(Lt, cpi2, cpi2, 0, 0) / (24 * f0**4) * t * (5 * t - 2 * s)
        + J_cl(Lt, cK2, cK2, log_r2, log_r2) / (24 * f0**4) * t * (4 * t - s)
        + J_cl(Lu, cK2, ce2, log_r2, log_ce2) / (432 * f0**4) * (-27 * (s - u) * u)
        + J_cl(Ls, cK2, cpi2, log_r2, 0) / (4 * f0**4) * s**2
    )

    # 3. pi0 eta -> pi0 eta
    T2_pieta = sp.Integer(0)
    T4_pieta = (
        - mu_K_r / (6 * f0**2) * (9 * (s**2 + s * u + u**2))
        + 4 / f0**4 * (2 * (L1 + L3 / 6) * t**2 + (L2 + L3 / 3) * (s**2 + u**2))
        + 1 / (576 * f0**4 * pi**2) * (-27 * (s**2 + s * u + u**2))
        + 1 / (6 * f0**4) * (sp.Rational(9, 4) * t**2 * J_cl(Lt, cK2, cK2, log_r2, log_r2))
        + 1 / (9 * f0**4) * (sp.Rational(81, 24) * s**2 * J_cl(Ls, cK2, cK2, log_r2, log_r2) + sp.Rational(81, 24) * u**2 * J_cl(Lu, cK2, cK2, log_r2, log_r2))
    )

    # 4. K+ K- -> K+ K-
    T2_4kch = -u / f0**2
    T4_4kch = (
        -mu_K_r / (6 * f0**2) * (5 * (s**2 + s * t + t**2) + 6 * u**2)
        + mu_pi_r / (2 * f0**2) * (-(11 * s**2 + 8 * s * t + 11 * t**2) / 24 + 9 * (s**2 + t**2) * cpi2 / (16 * (cK2 - cpi2)))
        + mu_e_r / (12 * f0**2) * (-81 * (s**2 + t**2) / 12 + 9 * (s**2 + t**2) * ce2 / (2 * (cpi2 - ce2)))
        + 4 / f0**4 * (2 * L2 * u**2 + (2 * L1 + L2 + L3) * (s**2 + t**2))
        + (186 * s * t - 177 * u**2) / (2304 * f0**4 * pi**2)
        + 1 / (2 * f0**4) * u**2 * J_cl(Lu, cK2, cK2, log_r2, log_r2)
        + 1 / (288 * f0**4) * (
            60 * s * (2 * s + t) * J_cl(Ls, cK2, cK2, log_r2, log_r2)
            + 54 * s**2 * J_cl(Ls, cpi2, ce2, 0, log_ce2)
            + 81 * s**2 * J_cl(Ls, ce2, ce2, log_ce2, log_ce2)
            + 3 * s * (11 * s + 4 * t) * J_cl(Ls, cpi2, cpi2, 0, 0)
            + 60 * t * (2 * t + s) * J_cl(Lt, cK2, cK2, log_r2, log_r2)
            + 54 * t**2 * J_cl(Lt, cpi2, ce2, 0, log_ce2)
            + 81 * t**2 * J_cl(Lt, ce2, ce2, log_ce2, log_ce2)
            + 3 * t * (11 * t + 4 * s) * J_cl(Lt, cpi2, cpi2, 0, 0)
        )
    )

    # 5. Kbar0 K0 -> K+ K-
    T2_4kneu = -u / (2 * f0**2)
    T4_4kneu = (
        -mu_K_r / (12 * f0**2) * (5 * s**2 - s * u + 8 * u**2)
        + mu_pi_r / (4 * f0**2) * (-(11 * s**2 + 4 * t**2 + 4 * s * (2 * t + u)) / 12 - 9 * (s**2 - 2 * t**2) * cpi2 / (8 * (cK2 - cpi2)))
        + mu_e_r / (12 * f0**2) * (-81 * s**2 / 12 - 9 * (s**2 - 2 * t**2) * ce2 / (2 * (cpi2 - ce2)))
        + 2 / f0**4 * ((4 * L1 + L3) * s**2 + 2 * L2 * u**2 + (2 * L2 + L3) * t**2)
        - 3 * (31 * s**2 + 4 * s * u + 16 * u**2) / (2304 * f0**4 * pi**2)
        + J_cl(Ls, cK2, cK2, log_r2, log_r2) / (6 * f0**4) * s * (s - u)
        - J_cl(Ls, cpi2, ce2, 0, log_ce2) / (432 * f0**4) * 81 * s**2
        + J_cl(Lu, cK2, cK2, log_r2, log_r2) / (4 * f0**4) * u**2
        + J_cl(Ls, cpi2, cpi2, 0, 0) / (96 * f0**4) * s * (7 * s - 4 * t)
        + J_cl(Lt, cpi2, cpi2, 0, 0) / (24 * f0**4) * t * (2 * s + t)
        + J_cl(Lt, cpi2, ce2, 0, log_ce2) / (216 * f0**4) * 81 * t**2
        + J_cl(Lt, cK2, cK2, log_r2, log_r2) / (24 * f0**4) * t * (s + 2 * t)
        + J_cl(Ls, ce2, ce2, log_ce2, log_ce2) / (288 * f0**4) * 81 * s**2
    )

    # 6. eta eta -> eta eta
    T2_4eta = sp.Integer(0)
    T4_4eta = (
        -mu_K_r / (18 * f0**2) * (81 * (t**2 - s * u))
        + 4 / f0**4 * (2 * L1 + 2 * L2 + L3) * (s**2 + t**2 + u**2)
        - 1 / (192 * pi**2 * f0**4) * (27 * (t**2 - s * u))
        + 1 / (6 * f0**4) * sum(sp.Rational(81, 12) * x**2 * J_cl(Lx, cK2, cK2, log_r2, log_r2) for x, Lx in [(s, Ls), (t, Lt), (u, Lu)])
    )

    # 7. Kbar0 eta -> Kbar0 eta
    T2_keta = 9 * t / (12 * f0**2)
    T4_keta = (
        1 / (3 * f0**4) * (2 * (12 * L1 + 5 * L3) * t**2 + (12 * L2 + L3) * (s**2 + u**2))
        - mu_pi_r / (48 * f0**2 * (cK2 - ce2)) * 3 * (s - u)**2 * cpi2
        - mu_K_r / (72 * f0**2 * (cK2 - ce2)) * (-81 * ce2 * t**2 + 18 * cK2 * (5 * t**2 - 2 * s * u))
        + mu_e_r / (144 * f0**2 * (cK2 - ce2)) * 27 * (s - u)**2 * ce2
        + 1 / (2304 * f0**4 * pi**2) * (-9 * (10 * t**2 + 2 * s * u))
        + 9 * t**2 * J_cl(Lt, cK2, cK2, log_r2, log_r2) / (16 * f0**4)
        + 1 / (32 * f0**4) * (
            3 * s * (s - u) * (J_cl(Ls, cK2, ce2, log_r2, log_ce2) + J_cl(Ls, cK2, cpi2, log_r2, 0))
            + 3 * u * (u - s) * (J_cl(Lu, cK2, ce2, log_r2, log_ce2) + J_cl(Lu, cK2, cpi2, log_r2, 0))
        )
    )

    # 8. Kbar0 eta -> Kbar0 pi0
    T2_ketakpi = -9 * t / (12 * sp.sqrt(3) * f0**2)
    T4_ketakpi = (
        mu_pi_r / (48 * sp.sqrt(3) * f0**2 * (cK2 - cpi2)) * (27 * s**2 + 18 * s * u + 27 * u**2) * cpi2
        - mu_K_r / (24 * sp.sqrt(3) * f0**2 * (cK2 - cpi2)) * (9*t**2*cpi2 + 18*(s-u)**2*cK2)
        - mu_e_r / (16 * sp.sqrt(3) * f0**2 * (cK2 - ce2)) * 3 * (s - u)**2 * ce2
        + 1 / (256 * sp.sqrt(3) * pi**2 * f0**4) * (2 * (2 * s + u) * (s + 2 * u))
        - L3 / (sp.sqrt(3) * f0**4) * (s**2 + 4 * s * u + u**2)
        - 3 * t**2 * J_cl(Lt, cK2, cK2, log_r2, log_r2) / (16 * sp.sqrt(3) * f0**4)
        + 1 / (288 * sp.sqrt(3) * f0**4) * (
            27 * s * (u - s) * J_cl(Ls, cK2, ce2, log_r2, log_ce2)
            + 9 * s * (9 * s + 3 * u) * J_cl(Ls, cK2, cpi2, log_r2, 0)
            + 27 * u * (s - u) * J_cl(Lu, cK2, ce2, log_r2, log_ce2)
            + 9 * u * (9 * u + 3 * s) * J_cl(Lu, cK2, cpi2, log_r2, 0)
        )
    )

    print("=== CHECKING EXACT CANCELLATION OF Lmu = log(eps^2/mu^2) AND log(r^2), log(ce^2) ===")
    amps = {
        "pipi": (T2_pipi, T4_pipi),
        "kpi": (T2_kpi, T4_kpi),
        "pieta": (T2_pieta, T4_pieta),
        "4kch": (T2_4kch, T4_4kch),
        "4kneu": (T2_4kneu, T4_4kneu),
        "4eta": (T2_4eta, T4_4eta),
        "keta": (T2_keta, T4_keta),
        "ketakpi": (T2_ketakpi, T4_ketakpi),
    }
    clean = {}
    for name, (a2,a4) in amps.items():
        # After s+t+u=0, all rational functions of the mass ratio
        # as well as log(lambda^2/mu^2), log(r^2) and log(ce^2) cancel.
        expr = sp.cancel(a4.subs(u, u_sub))
        assert not expr.has(Lmu, log_r2, log_ce2, r), (name, expr)
        assert not expr.atoms(sp.Float)
        print(f"  {name:8s}  no residual mass dependence")
        clean[name] = a2.subs(u,u_sub), expr
    return amps, clean


def project(pair, J, N_sym):
    """Take the exact moments in y=(1-cos(theta))/2, using explicit logs."""
    y, logy, log1y = sp.symbols("y logy log1y")
    substitutions = {t:-s*y, u:-s*(1-y), Ls:L_R, Lt:L_L+logy, Lu:L_L+log1y}
    def integrate(e):
        factor = 1 if J == 0 else 1-2*y
        poly = sp.Poly(sp.expand(e.xreplace(substitutions)*factor), y, logy, log1y)
        result = 0
        for (k,j,l), coeff in poly.terms():
            assert j+l <= 1
            moment = sp.Rational(1,k+1)
            if j:
                moment = -moment**2
            if l:
                moment = -sp.harmonic(k+1)*moment
            result += coeff*moment
        return sp.cancel(result/(16*N_sym*pi))
    return tuple(integrate(a) for a in pair)


def extract(rep, wave2, wave4):
    """Coefficient convention of Sec. 3.1, including the overall 1/pi."""
    al = sp.cancel(wave2 * (16*pi*f0**2)/s)
    B = sp.expand(sp.cancel(wave4 * pi * (16*pi*f0**2)**2 / s**2))
    br, bl = -B.diff(L_R), -B.diff(L_L)
    c1,c2,c3 = (sp.cancel(B.diff(v)/(16*pi**2)) for v in (L1,L2,L3))
    d = B.subs({L1:0, L2:0, L3:0, L_R:0, L_L:0})
    assert sp.expand(B - (d + 16*pi**2*(c1*L1+c2*L2+c3*L3) - br*L_R - bl*L_L)) == 0
    assert br == al**2
    assert (sp.Rational(3,32)*c1 + sp.Rational(3,16)*c2)/2 == br+bl
    coeffs = dict(alpha=al, bR=br, bL=bl, c1=c1, c2=c2, c3=c3, d=d)
    assert all(v.is_Rational for v in coeffs.values())
    for key, v in coeffs.items():
        assert float(v) == acp.CHIRAL_COEFFS[rep][key], (rep,key,v)
    print(rep, coeffs)
    return {key: str(v) for key,v in coeffs.items()}


def exact_chiral_limit_su3():
    _, clean = derive_chiral_limit_amplitudes()
    def amp(name, a=s, b=t, c=u):
        logs = {s:Ls,t:Lt,u:Lu}
        sub = {s:a,t:b,u:c,Ls:logs[a],Lt:logs[b],Lu:logs[c]}
        return sp.Matrix([v.xreplace(sub) for v in clean[name]])

    # (I,J)=(0,0). Normalizations and phases as in su3_chpt_iam.py.
    pp = amp("pipi")
    pt, pu = amp("pipi",t,s,u), amp("pipi",u,t,s)
    charged, neutral = amp("4kch"), amp("4kneu")
    k1, k2 = amp("kpi",u,s,t), amp("kpi",t,s,u)
    scalar = {
        (0,0):project(3*pp+pt+pu, 0, 2),
        (1,1):project(charged+neutral, 0, 1),
        (2,2):project(amp("4eta"), 0, 2),
        (0,1):project(sp.sqrt(3)*(k1+k2)/2, 0, 1),
        (0,2):project(sp.sqrt(3)*amp("pieta",t,s,u), 0, 2),
        (1,2):project(amp("keta",t,s,u), 0, 1),
    }
    v1 = sp.Matrix([sp.sqrt(3),2,1])/sp.sqrt(8)
    v8 = sp.Matrix([sp.sqrt(3),-1,-1])/sp.sqrt(5)
    O = sp.Matrix.hstack(v1,v8,v1.cross(v8))
    assert O.T*O == sp.eye(3)
    def matrix(i):
        return sp.Matrix(3,3,lambda j,k: scalar[min(j,k),max(j,k)][i])
    T2,T4 = [sp.simplify(O.T*matrix(i)*O) for i in (0,1)]
    assert T2.is_diagonal() and T4.is_diagonal()
    results = {rep: extract(rep,T2[i,i],T4[i,i]) for i,rep in enumerate(("1","8_s","27"))}

    # Vector octet cross-check in the two-channel (I,J)=(1,1) system.
    v = sp.Matrix([sp.sqrt(2),1])/sp.sqrt(3)
    entries = (project(pt-pu,1,2), project((k1-k2)/sp.sqrt(2),1,1),
               project(charged-neutral,1,1))
    eigenvalues = []
    for a,b,c in zip(*entries):
        mat = sp.Matrix([[a,b],[b,c]])
        val = sp.simplify((v.T*mat*v)[0])
        assert sp.simplify(mat*v-val*v) == sp.zeros(2,1)
        eigenvalues.append(val)
    results["8_a"] = extract("8_a", *eigenvalues)

    # Compare to equal positive masses at a fixed generic complex s.
    L = iam.LEC_SETS["GNP02_fit"]["L"]
    s0, M, F, mu = .25+.12j, .001, .080, .770
    mats = iam.T2_T4_matrix_I0J0(s0,M,M,M,F,L,mu,n_gl=48)
    O_num = np.array(O.evalf(), dtype=float)
    diag = [np.diag(O_num.T @ m @ O_num) for m in mats]
    errors = {}
    for i,rep in enumerate(("1","8_s","27")):
        ref = acp.chiral_t2_t4_irrep(s0,F,L,mu,rep)
        err = [float(abs(w[i]-r)/abs(r)) for w,r in zip(diag,ref)]
        assert err[0] < 8e-6 and err[1] < 7e-5
        errors[rep] = err
        print(f"{rep:4s}  M0=1 MeV, rel errors T2, T4: {err[0]:.4g}, {err[1]:.4g}")
    out = {"coefficients": results, "M0_1_MeV_relative_errors_T2_T4":errors}
    Path(__file__).with_name("chiral_coefficients.json").write_text(
        json.dumps(out, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    exact_chiral_limit_su3()
