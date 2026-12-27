#!/usr/bin/env python3
"""Optional exact algebra checks (SymPy) for the PDE proof and Sections 6 and 7.

This checks the identities, not the energy estimates or an existence theorem.
Use: python3 -B verify_identities.py
"""
from sympy import (
    Function, I, Integer, Matrix, Rational, Symbol, besselj, cos, diff, exp,
    expand, eye, factorial, gamma, hyper, series, simplify, sin, sqrt, symbols,
    trigsimp, zeros,
)


def vector(name, size=3):
    return Matrix(symbols(f"{name}0:{size}"))


def zero(name, residual):
    entries = list(residual) if isinstance(residual, Matrix) else [residual]
    for index, value in enumerate(entries):
        if expand(value) != 0:
            raise ArithmeticError(f"{name} component {index} gives {expand(value)}")
    print(f"{name} ({len(entries)} components) OK")


def curl(jacobian):
    return Matrix([jacobian[2, 1]-jacobian[1, 2],
                   jacobian[0, 2]-jacobian[2, 0],
                   jacobian[1, 0]-jacobian[0, 1]])


def eulerian_residuals():
    # Arbitrary values and arbitrary first spatial derivatives in (3.3).
    tau = symbols('tau', positive=True)
    v, b, d = vector('v'), vector('b'), vector('d')
    U = Matrix([tau, *v, *b, *d])
    g = Matrix(10, 3, lambda i, j: symbols(f"g_{i}_{j}"))
    gtau = g[0, :].T
    gv, gb, gd = g[1:4, :], g[4:7, :], g[7:10, :]
    DtU = Matrix([
        tau*gv.trace(),
        *(tau*gtau + gb*b + gd*d),
        *(gv*b - tau*curl(gd)),
        *(gv*d + tau*curl(gb))
    ])
    R = (U.dot(U)-1)/2
    J = tau*v - d.cross(b)
    zero("Projection of J", Matrix([b.dot(J)-tau*b.dot(v), d.dot(J)-tau*d.dot(v)]))
    grad_R = (Matrix([R]).jacobian(U)*g).T
    div_J = (J.jacobian(U)*g).trace()
    grad_bv = gb.T*v + gv.T*b
    grad_dv = gd.T*v + gv.T*d
    zero("(H) vector", J.jacobian(U)*DtU -
         (gv.trace()*J - gv.T*J + tau*grad_R))
    zero("(H) scalar", U.dot(DtU) -
         (tau*div_J + b.dot(grad_bv) + d.dot(grad_dv)))
    # Multiply through by tau^2 to check both physical curl equations.
    for physical, field, cross_term in [('B', b/tau, -d), ('D', d/tau, b)]:
        div = (field.jacobian(U)*g).trace()
        dt = field.jacobian(U)*(DtU - g*v)
        curl_rhs = curl((v.cross(field)+cross_term).jacobian(U)*g)
        zero(f"{physical} evolution", tau**2*(dt - curl_rhs + v*div))
    Q = tau**2*eye(3) + b*b.T + d*d.T
    xi = vector('xi')
    coupling = Matrix.vstack(Matrix([[0, *(Q*xi)]]),
                             Matrix.hstack(tau**2*xi, zeros(3)))
    symmetrizer = eye(4)
    symmetrizer[1:,1:] = Q/tau**2
    sym = symmetrizer*coupling
    zero("Symmetrized principal symbol of (H), scaled by tau", sym-sym.T)


def block(C, beta, delta, G):
    """Contract (5.6) with a ten-component gradient."""
    gv, gb, gd = G[1:4, :], G[4:7, :], G[7:10, :]
    return Matrix([-C.dot(gv), *(-C*G[0]-beta*gb-delta*gd),
                   *(-beta*gv+C.cross(gd)), *(-delta*gv-C.cross(gb))])


def constrained_lift():
    # p = i K, so q_tt = q_mm + p^2 (tau^2+d3^2) q.
    p, tau, v, b, d, q, qt, qm, qtm, qmm = symbols(
        "p tau v b d q qt qm qtm qmm", nonzero=True)
    tm, vm, bm, dm = symbols("tm vm bm dm")
    qtt = qmm+p**2*(tau**2+d**2)*q
    U = Matrix([tau,v,0,0,0,b,0,0,0,d])
    Um = Matrix([tm,vm,0,0,0,bm,0,0,0,dm])
    V = Matrix([0,0,d*q,0,tau*q,0,-qm/p,0,qt/p,0])
    Vm = V.jacobian(Matrix([tau,d,q,qm,qt]))*Matrix([tm,dm,qm,qmm,qtm])
    Vt = V.jacobian(Matrix([tau,d,q,qm,qt]))*Matrix([vm,bm,qt,qtm,qtt])
    # Linearized U block. The m-coefficient variation is delta beta_1=q.
    residual = (Vt + block(Matrix([1,0,0]),0,0,Vm)
                + block(zeros(3,1),q,0,Um) + block(Matrix([0,0,tau]),0,d,p*V))
    zero("(D) in (5.5)", residual)
    zero("(D) in (5.1), (5.7)", Matrix([V[1], p*V[3], qt-p*V[8], p*V[5]]))
    v0, b0, d0 = U[1:4,:], U[4:7,:], U[7:10,:]
    dv, db, dd = V[1:4,:], V[4:7,:], V[7:10,:]
    zero("(D) algebraic constraints", Matrix([
        U.dot(V), *(V[0]*v0+tau*dv-dd.cross(b0)-d0.cross(db)),
        V[0], db[0]-tau*q, dd[0]
    ]))
    zero("(D) divergence constraints", Matrix([qm+p*db[2], p*dd[2]]))


def physical_mode():
    """Check (D) directly in the physical Maxwell equations for tau > 0."""
    p, tau = symbols("p tau", nonzero=True)  # p = iK
    v, b, d, tm, vm, bm, dm = symbols("v b d tm vm bm dm")
    q, qt, qm, qtm, qmm = symbols("q qt qm qtm qmm")
    qtt = qmm+p**2*(tau**2+d**2)*q
    fields = Matrix([tau, v, b, d, q, qt, qm])
    fields_m = Matrix([tm, vm, bm, dm, qm, qtm, qmm])
    fields_t = Matrix([vm, tm, dm, bm, qt, qtt, qtm])

    def dt_eulerian(a):
        return a.jacobian(fields)*(fields_t-v*fields_m/tau)

    def grad(a):
        return Matrix.hstack(a.jacobian(fields)*fields_m/tau, zeros(3, 1), p*a)

    B, D, V = Matrix([0, b/tau, 0]), Matrix([0, 0, d/tau]), Matrix([v, 0, 0])
    E, H = tau*D+B.cross(V), tau*B+V.cross(D)
    dB = Matrix([q, 0, -qm/(p*tau)])
    dD = Matrix([0, qt/(p*tau), 0])
    dw = E.dot(dD)+H.dot(dB)
    dv = tau*(dD.cross(B)+D.cross(dB))-V*tau*dw
    zero("Physical (D) energy and velocity", Matrix([dw, *(dv-Matrix([0, d*q, 0]))]))
    dE = tau*dD+dB.cross(V)+B.cross(dv)
    dH = tau*dB+dv.cross(D)+V.cross(dD)
    zero("Physical (D) divergences", Matrix([grad(dB).trace(), grad(dD).trace()]))
    zero("Physical (D) Faraday", p*tau**3*(dt_eulerian(dB)+curl(grad(dE))))
    zero("Physical (D) Ampere", p*tau**3*(dt_eulerian(dD)-curl(grad(dH))))


def polarization_one():
    # Use (5.5) in block form to check every component of (7.2).
    p = symbols('p', nonzero=True)
    tau, v, b, d, tm, vm, bm, dm = symbols("tau v b d tm vm bm dm")
    X, Xm, Xt, Xmm, Xtm = symbols("X Xm Xt Xmm Xtm")
    h, hm, ht, hmm, htm = symbols("h hm ht hmm htm")
    r, rm, rt, rtm = symbols("r rm rt rtm")
    U = Matrix([tau,v,0,0,0,b,0,0,0,d])
    Um = Matrix([tm,vm,0,0,0,bm,0,0,0,dm])
    Ut = Matrix([vm,tm,0,0,0,dm,0,0,0,bm])
    # h denotes delta psi-bar. The density equation gives delta v_3=-r_t/p.
    D = tau*h+d*X
    V = Matrix([Xm-tau*r, Xt, 0, -rt/p, 0, -ht, 0, p*D, 0, -hm-d*r])
    # Substitute (7.2) and condition p=iK into the derivatives of V.
    Xtt = Xmm+p**2*d*D-tau*rm-2*tm*r
    htt = hmm+p**2*tau*D+d*rm+2*dm*r
    rtt = -p**2*(tau*Xm-tm*X-d*hm+dm*h-(tau**2+d**2)*r)
    jac = V.jacobian(Matrix([tau,b,d,X,Xm,Xt,h,hm,ht,r,rt]))
    Vm = jac*Matrix([tm,bm,dm,Xm,Xmm,Xtm,hm,hmm,htm,rm,rtm])
    Vt = jac*Matrix([vm,dm,bm,Xt,Xtm,Xtt,ht,htm,htt,rt,rtt])
    residual = (Vt+r*Ut+block(Matrix([1,0,0]),0,0,Vm)
                +block(Matrix([0,0,-p*X]),0,p*h,Um)
                +block(Matrix([0,0,tau]),0,d,p*V))
    zero("(7.2) in (5.5)", residual)
    zero("(7.2) in (5.1), (5.7)",
         Matrix([Xt-V[1], rt+p*V[3], p*V[8], p*ht+p*V[5]]))
    zero("(7.2) geometric and divergence constraints",
         Matrix([Xm-tau*r-V[0], V[4], V[7]-p*(tau*h+d*X),
                 p*V[6], p*hm+p*(V[9]+U[9]*r)]))


def crossing_identity():
    # Substitute general first spatial derivatives in (3.3). Multiply
    # the difference in (6.2) by sigma and use sigma^2=tau^2+b1^2+d1^2.
    tau, sigma = symbols('tau sigma', positive=True)
    b, d = vector("b"), vector("d")
    g = Matrix(10, 3, lambda i, j: symbols(f"g_{i}_{j}"))
    gv, gb, gd = g[1:4, :], g[4:7, :], g[7:10, :]
    Dt_tau = tau*gv.trace()
    Dt_v1 = tau*g[0,0] + (gb*b)[0] + (gd*d)[0]
    Dt_b1, Dt_d1 = (gv*b-tau*curl(gd))[0], (gv*d+tau*curl(gb))[0]
    theta = tau*Dt_tau+b[0]*Dt_b1+d[0]*Dt_d1
    longitudinal = tau*g[0,0]+b[0]*gb[0,0]+d[0]*gd[0,0]
    for e in (1, -1):
        lhs = sigma*Dt_v1-e*theta+e*sigma**2*gv[0,0]-sigma*longitudinal
        rhs = sum(sigma*(b[j]*gb[0,j]+d[j]*gd[0,j]) -
                  e*(b[0]*b[j]+d[0]*d[j])*gv[0,j] for j in (1, 2))
        rhs -= e*tau*(tau*(gv[1,1]+gv[2,2])+d[0]*curl(gb)[0]-b[0]*curl(gd)[0])
        zero(f"(6.2) sign {e:+d}", (lhs-rhs).subs(sigma**2, tau**2+b[0]**2+d[0]**2))


def energy_and_signs():
    u, up, w, wp, bp = symbols('u up w wp bp', nonzero=True)
    b = wp/w**2
    dE = 2*up*(-w**2*u)/w - wp*up**2/w**2 + wp*u**2 + 2*w*u*up
    dF = dE + bp*u*up + b*(up**2 - w**2*u**2)
    zero("Modified energy derivative", dF-bp*u*up)
    phi, psi, a, M, s = symbols("phi psi a M s", real=True)
    tau, v = cos(phi)*cos(psi), -sin(phi)*sin(psi)
    zero("(6.5)", Matrix([trigsimp(v+tau-cos(phi+psi)), trigsimp(v-tau+cos(phi-psi))]))
    # Use the two first-order angle increments a(M-1)s from Section 6.
    from sympy import pi
    wp = cos(pi/2+psi+a*(M-1)*s)
    wm = -cos(pi/2-psi+a*(M-1)*s)
    zero("(6.6) endpoint terms", Matrix([
        wp.subs(s,0)+sin(psi), wm.subs(s,0)+sin(psi),
        diff(wp,s).subs(s,0)+a*cos(psi)*(M-1),
        diff(wm,s).subs(s,0)-a*cos(psi)*(M-1)]))


def tricomi_bessel_model():
    """Verify the m=2 generalized Tricomi (Ruan-Witt-Yin eq. (2.5)) and Bessel ODE match."""
    s, K, w0, w1 = symbols("s K w0 w1", positive=True)
    # Both Bessel solutions sqrt(s)*J_{\pm 1/4}(K s^2/2) solve u'' + K^2 s^2 u = 0.
    for label, nu in [("u0 (nu=-1/4)", -Rational(1, 4)), ("u1 (nu=+1/4)", Rational(1, 4))]:
        u = sqrt(s) * besselj(nu, K * s**2 / 2)
        zero(f"Model ODE for {label}", simplify(diff(u, s, 2) + K**2 * s**2 * u))
    # Kummer reduction for V0, V1 in arXiv:1608.01826v1 eq. (2.5) with m=2:
    # z = 2*i*phi(s)*K = i*K*s^2, where w(z) solves Kummer's ODE z*w'' + (c-z)*w' - a*w = 0.
    z = I * K * s**2
    zs, zss = diff(z, s), diff(z, s, 2)
    for label, f, a, c in [
        ("Tricomi V0 (m=2)", Integer(1), Rational(1, 4), Rational(1, 2)),
        ("Tricomi V1 (m=2)", s, Rational(3, 4), Rational(3, 2)),
    ]:
        w2 = ((z - c) * w1 + a * w0) / z
        g = f * exp(-z / 2)
        gs, gss = diff(g, s), diff(g, s, 2)
        V = g * w0
        Vss = gss * w0 + 2 * gs * zs * w1 + g * (zss * w1 + zs**2 * w2)
        zero(f"Model ODE for {label}", simplify(Vss + K**2 * s**2 * V))
    # Power-series agreement of e^{-i y} Phi(nu+1/2, 2nu+1; 2 i y) with Gamma(nu+1)(y/2)^{-nu} J_nu(y).
    y = Symbol("y")
    for label, a, c, nu in [
        ("Kummer-Bessel V0 series", Rational(1, 4), Rational(1, 2), -Rational(1, 4)),
        ("Kummer-Bessel V1 series", Rational(3, 4), Rational(3, 2), Rational(1, 4)),
    ]:
        kummer_ser = series(exp(-I * y) * hyper([a], [c], 2 * I * y), y, 0, 8).removeO()
        bessel_ser = sum(
            (-1) ** n * (y / 2) ** (2 * n) * gamma(nu + 1) / (factorial(n) * gamma(n + nu + 1))
            for n in range(4)
        )
        zero(label, simplify(kummer_ser - bessel_ser))
    # Generalized Tricomi exponent m / (2*(m+2)) equals 1/4 at m = 2 (arXiv:1608.01826v1 eq. (2.13)).
    m = Integer(2)
    zero("Generalized Tricomi m=2 exponent", Rational(m, 2 * (m + 2)) - Rational(1, 4))


def curl_localization_3d():
    """Verify all 7 linearized constraints for the 3D curl data (G) in linearized_bound.md, including the cutoff annulus."""
    m, y, z, K = symbols("m y z K", real=True, positive=True)
    Phi, Psi = Function("Phi")(m), Function("Psi")(m)
    tau0 = cos(Phi) * cos(Psi)
    b2 = sin(Phi) * cos(Psi)
    d3 = cos(Phi) * sin(Psi)
    v1 = -sin(Phi) * sin(Psi)
    q0, q1 = Function("q0")(m), Function("q1")(m)
    zeta = Function("zeta")(y, z)
    p = I * K
    phase = exp(p * z)

    def dx1(f):
        return diff(f, m) / tau0

    def curl_x(A):
        return Matrix([
            diff(A[2], y) - diff(A[1], z),
            diff(A[0], z) - dx1(A[2]),
            dx1(A[1]) - diff(A[0], y),
        ])

    def div_x(A):
        return dx1(A[0]) + diff(A[1], y) + diff(A[2], z)

    dBE = curl_x(Matrix([0, -zeta * q0 / p * phase, 0]))
    dDE = curl_x(Matrix([zeta * q1 / (p**2 * tau0) * phase, 0, 0]))
    zero("(G) 3D Eulerian divergences", Matrix([simplify(div_x(dBE)), simplify(div_x(dDE))]))

    B0, D0, V0 = Matrix([0, b2 / tau0, 0]), Matrix([0, 0, d3 / tau0]), Matrix([v1, 0, 0])
    U0 = Matrix([tau0, v1, 0, 0, 0, b2, 0, 0, 0, d3])
    E0, H0 = tau0 * D0 + B0.cross(V0), tau0 * B0 + V0.cross(D0)
    drho = tau0 * (E0.dot(dDE) + H0.dot(dBE))
    dP = dDE.cross(B0) + D0.cross(dBE)
    dU = Matrix([0, *(tau0 * dP), *(tau0 * dBE), *(tau0 * dDE)]) - U0 * drho
    dbeta1, ddel1 = dBE[0], dDE[0]
    mom = (
        tau0 * dU[1:4, :] + V0 * dU[0]
        - dU[7:10, :].cross(Matrix([0, b2, 0]))
        - Matrix([0, 0, d3]).cross(dU[4:7, :])
    )
    zero("(G) 3D unit-sphere constraint", trigsimp(U0.dot(dU)))
    zero("(G) 3D momentum constraint", mom.applyfunc(trigsimp))
    zero("(G) 3D geometric relations (5.4)", Matrix([
        simplify(drho * tau0 + dU[0]),
        simplify(dU[4] - tau0 * dbeta1),
        simplify(dU[7] - tau0 * ddel1),
    ]))
    zero("(G) 3D flux divergences", Matrix([
        simplify(diff(dbeta1, m) + diff(dU[5] + drho * b2, y) + diff(dU[6], z)),
        simplify(diff(ddel1, m) + diff(dU[8], y) + diff(dU[9] + drho * d3, z)),
    ]))


if __name__ == '__main__':
    eulerian_residuals()
    crossing_identity()
    polarization_one()
    constrained_lift()
    physical_mode()
    energy_and_signs()
    tricomi_bessel_model()
    curl_localization_3d()
