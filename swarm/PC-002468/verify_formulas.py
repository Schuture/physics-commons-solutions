import numpy as np
from scipy.integrate import quad

def dot(a, b):
    return -a[0]*b[0] + a[1]*b[1] + a[2]*b[2] + a[3]*b[3]

def make_uvcd(Ap, Bp, V):
    # Ap, Bp are unit-time null 4-vectors (1, vec). V is null (observer direction).
    Z = dot(Ap, Bp)
    eu = 0.5 * Bp
    ev = 0.5 * Ap
    # Build orthonormal spacelike basis perpendicular to Ap, Bp
    u3 = Bp[1:]
    v3 = Ap[1:]
    c3 = np.cross(u3, v3)
    nc = np.linalg.norm(c3)
    if nc < 1e-12:
        # antiparallel or parallel; pick arbitrary perpendicular
        tmp = np.array([1.0, 0.0, 0.0]) if abs(u3[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        c3 = np.cross(u3, tmp)
        c3 /= np.linalg.norm(c3)
    else:
        c3 /= nc
    # d3 perpendicular to u3, v3? Wait: c3 is perp to both u3 and v3! What about the other perp vector?
    # A' = (1, v3), B' = (1, u3). A vector (t, w) perp to both satisfies -t + v3.w = 0 and -t + u3.w = 0.
    # So w = (u3 + v3) / something, t = (u3.w).
    s3 = u3 + v3
    if np.linalg.norm(s3) < 1e-12:
        # u3 = -v3, choose any perp to c3 and u3
        d3 = np.cross(c3, u3)
        d3 /= np.linalg.norm(d3)
        ed = np.array([0.0, d3[0], d3[1], d3[2]])
    else:
        # d = (t, alpha * s3): -t + alpha * u3.(u3+v3) = 0 -> t = alpha * (1 + u3.v3)
        # norm^2 = alpha^2 * [|s3|^2 - (1 + u3.v3)^2] = alpha^2 * [2 + 2 c - (1 + 2 c + c^2)] = alpha^2 * (1 - c^2)
        c = np.dot(u3, v3)
        alpha = 1.0 / np.sqrt(1.0 - c*c)
        ed = np.array([alpha * (1.0 + c), alpha * s3[0], alpha * s3[1], alpha * s3[2]])
    ec = np.array([0.0, c3[0], c3[1], c3[2]])
    # Check V^d = 0 rotation in (ec, ed)
    Vc = dot(V, ec)
    Vd = dot(V, ed)
    r = np.hypot(Vc, Vd)
    if r > 1e-15:
        ec_new = (Vc * ec + Vd * ed) / r
        ed_new = (-Vd * ec + Vc * ed) / r
        ec, ed = ec_new, ed_new
    # Covariant basis mapping: x = xu*eu + xv*ev + xc*ec + xd*ed
    # xu = (2/Z) Ap.x, xv = (2/Z) Bp.x, xc = ec.x, xd = ed.x
    return Z, eu, ev, ec, ed

def to_uvcd(x, Ap, Bp, Z, ec, ed):
    return np.array([2.0 * dot(Ap, x) / Z, 2.0 * dot(Bp, x) / Z, dot(ec, x), dot(ed, x)])

def h_coeff(Om, Ap, Bp, LA, LB, ctype):
    # Returns factor f in h_{ab} = (8 G mu sigma_{ab} / Z) * f
    # From 1609.01685 Eqs. (14)-(16): note overall minus sign in front of 8 G mu / Z.
    Z = dot(Ap, Bp)
    AO = dot(Ap, Om)
    BO = dot(Bp, Om)
    O2 = dot(Om, Om)
    if ctype == 'u':
        return -np.log((-LB * Z / 2.0 - AO) / (LB * Z / 2.0 - AO))
    elif ctype == 'v':
        return -np.log((-LA * Z / 2.0 - BO) / (LA * Z / 2.0 - BO))
    elif ctype == 'past':
        return -np.log((LB * Z / 2.0 + AO) * (LA * Z / 2.0 + BO) / (AO * BO - O2 * Z / 2.0))
    elif ctype == 'future':
        return -np.log((AO * BO - O2 * Z / 2.0) / ((LB * Z / 2.0 - AO) * (LA * Z / 2.0 - BO)))

def dh_coeff_uvcd(Om, Ap, Bp, LA, LB, ctype, Z, eu, ev, ec, ed):
    # Numerical derivative df/dx^gamma in uvcd coordinates
    eps = 1e-7
    basis = [eu, ev, ec, ed]
    grad = np.zeros(4)
    for g in range(4):
        fp = h_coeff(Om + eps * basis[g], Ap, Bp, LA, LB, ctype)
        fm = h_coeff(Om - eps * basis[g], Ap, Bp, LA, LB, ctype)
        grad[g] = (fp - fm) / (2.0 * eps)
    return grad

def F_analytic(kappa, V, xi, xf, Ap, Bp, LA, LB, ctype, Z, ec, ed):
    Om_i = kappa + 0.5 * xi * V
    Om_f = kappa + 0.5 * xf * V
    Vu = 2.0 * dot(Ap, V) / Z
    Vv = 2.0 * dot(Bp, V) / Z
    Vc = dot(ec, V)
    E_i = to_uvcd(Om_i - 0.5 * LA * Ap - 0.5 * LB * Bp, Ap, Bp, Z, ec, ed)
    E_f = to_uvcd(Om_f - 0.5 * LA * Ap - 0.5 * LB * Bp, Ap, Bp, Z, ec, ed)
    S_i = to_uvcd(Om_i + 0.5 * LA * Ap + 0.5 * LB * Bp, Ap, Bp, Z, ec, ed)
    S_f = to_uvcd(Om_f + 0.5 * LA * Ap + 0.5 * LB * Bp, Ap, Bp, Z, ec, ed)
    Oi = to_uvcd(Om_i, Ap, Bp, Z, ec, ed)
    Of = to_uvcd(Om_f, Ap, Bp, Z, ec, ed)
    F = np.zeros(4)
    if ctype == 'u':
        F[0] = (2.0 / Vu) * (np.log(abs(E_f[0] / E_i[0])) - np.log(abs(S_f[0] / S_i[0])))
    elif ctype == 'v':
        F[1] = (2.0 / Vv) * (np.log(abs(E_f[1] / E_i[1])) - np.log(abs(S_f[1] / S_i[1])))
    elif ctype == 'future':
        F[0] = (2.0 / Vu) * np.log(abs(E_f[0] / E_i[0]))
        F[1] = (2.0 / Vv) * np.log(abs(E_f[1] / E_i[1]))
        F[2] = -(2.0 / Vc) * np.log((Of[2]**2 + Oi[3]**2) / (Oi[2]**2 + Oi[3]**2))
        F[3] = -(4.0 / Vc) * np.arctan2((Of[2] - Oi[2]) * Oi[3], Oi[3]**2 + Of[2] * Oi[2])
    elif ctype == 'past':
        F[0] = -(2.0 / Vu) * np.log(abs(S_f[0] / S_i[0]))
        F[1] = -(2.0 / Vv) * np.log(abs(S_f[1] / S_i[1]))
        F[2] = +(2.0 / Vc) * np.log((Of[2]**2 + Oi[3]**2) / (Oi[2]**2 + Oi[3]**2))
        F[3] = +(4.0 / Vc) * np.arctan2((Of[2] - Oi[2]) * Oi[3], Oi[3]**2 + Of[2] * Oi[2])
    return F

def test_crossing(ctype, kappa, V, xi, xf, Ap, Bp, LA, LB):
    Z, eu, ev, ec, ed = make_uvcd(Ap, Bp, V)
    # Check signs of E, S, P1, P2
    Om_m = kappa + 0.5 * 0.5 * (xi + xf) * V
    E = Om_m - 0.5 * LA * Ap - 0.5 * LB * Bp
    S = Om_m + 0.5 * LA * Ap + 0.5 * LB * Bp
    P1 = Om_m - 0.5 * (LB * Bp - LA * Ap)
    P2 = Om_m - 0.5 * (-LB * Bp + LA * Ap)
    in_past = lambda x: (x[0] > 0) and (dot(x, x) < 0)
    print(f"ctype={ctype}: S={in_past(S)}, E={in_past(E)}, P1={in_past(P1)}, P2={in_past(P2)}")
    F_num = np.array([quad(lambda x: dh_coeff_uvcd(kappa + 0.5*x*V, Ap, Bp, LA, LB, ctype, Z, eu, ev, ec, ed)[g], xi, xf)[0] for g in range(4)])
    F_ana = F_analytic(kappa, V, xi, xf, Ap, Bp, LA, LB, ctype, Z, ec, ed)
    print("  F_num =", F_num)
    print("  F_ana =", F_ana)
    print("  diff  =", F_num - F_ana)
    # Check if negative of F_ana matches!
    print("  ratio =", np.where(np.abs(F_ana) > 1e-12, F_num / F_ana, 0.0))

# Construct valid geometry
Ap = np.array([1.0, 0.3, 0.4, np.sqrt(1 - 0.25)])
Bp = np.array([1.0, -0.5, 0.2, np.sqrt(1 - 0.29)])
V = np.array([1.0, 0.1, -0.7, np.sqrt(1 - 0.50)])
LA, LB = 0.2, 0.25

# Past crossing: S in past, E, P1, P2 not
test_crossing('past', np.array([0.8, 1.0, 0.5, 0.0]), V, 0.0, 0.05, Ap, Bp, LA, LB)
# Future crossing: S, P1, P2 in past, E not
test_crossing('future', np.array([1.15, 0.2, 0.1, 0.95]), V, 0.0, 0.05, Ap, Bp, LA, LB)
# u crossing: S, P1 in past, P2, E not
test_crossing('u', np.array([1.0, 0.0, 0.1, 0.9]), V, 0.0, 0.05, Ap, Bp, LA, LB)
# v crossing: S, P2 in past, P1, E not
test_crossing('v', np.array([1.0, 0.3, 0.1, 0.8]), V, 0.0, 0.05, Ap, Bp, LA, LB)
# Find explicit valid kappas for each type:
print("\n--- Searching clean kappas ---")
rng = np.random.default_rng(42)
found = set()
while len(found) < 4:
    k = np.array([rng.uniform(0.5, 3.0), rng.uniform(-1.5, 1.5), rng.uniform(-1.5, 1.5), rng.uniform(-1.5, 1.5)])
    xi, xf = 0.0, 0.02
    ok = True
    types = []
    for x in [xi, xf]:
        Om = k + 0.5 * x * V
        E = Om - 0.5 * LA * Ap - 0.5 * LB * Bp
        S = Om + 0.5 * LA * Ap + 0.5 * LB * Bp
        P1 = Om - 0.5 * (LB * Bp - LA * Ap)
        P2 = Om - 0.5 * (-LB * Bp + LA * Ap)
        ip = lambda y: (y[0] > 0) and (dot(y, y) < 0)
        if not (ip(S) and not ip(E)):
            ok = False; break
        if ip(P1) and ip(P2): types.append('future')
        elif (not ip(P1)) and (not ip(P2)): types.append('past')
        elif ip(P1) and not ip(P2): types.append('u')
        else: types.append('v')
    if ok and types[0] == types[1] and types[0] not in found:
        found.add(types[0])
        test_crossing(types[0], k, V, xi, xf, Ap, Bp, LA, LB)

# Also check Eq (A10) of 1903.06079 against direct Christoffel symbol!
print("\n--- Checking Delta N' formula vs direct Christoffel ---")
Z, eu, ev, ec, ed = make_uvcd(Ap, Bp, V)
# Arbitrary observer null vectors Abar, Bbar
Abar = np.array([1.0, 0.6, -0.3, np.sqrt(1 - 0.45)])
Bbar = np.array([1.0, -0.2, 0.8, -np.sqrt(1 - 0.68)])
Ab = to_uvcd(Abar, Ap, Bp, Z, ec, ed)
Bb = to_uvcd(Bbar, Ap, Bp, Z, ec, ed)
# Random covector F_gamma in uvcd
F = np.array([0.7, -1.3, 0.4, -0.9])
# Metric in uvcd: eta_{uv}=Z/4, eta_{cc}=eta_{dd}=1
eta = np.zeros((4,4)); eta[0,1] = eta[1,0] = Z/4; eta[2,2] = eta[3,3] = 1.0
etainv = np.zeros((4,4)); etainv[0,1] = etainv[1,0] = 4/Z; etainv[2,2] = etainv[3,3] = 1.0
# sigma_{ab} = 1/2 (A'_a B'_b + B'_a A'_b - eta_{ab} Z)
A_dn = eta @ np.array([0,2,0,0])
B_dn = eta @ np.array([2,0,0,0])
sig = 0.5 * (np.outer(A_dn, B_dn) + np.outer(B_dn, A_dn) - eta * Z)
# Note h_{ab,g} = (8 G mu / Z) sigma_{ab} F_g (with G mu = 1)
dh = (8.0 / Z) * np.einsum('ab,g->abg', sig, F)
# Gamma^l_{ab} = 1/2 eta^{lr} (h_{br,a} + h_{ra,b} - h_{ab,r})
Gam = 0.5 * np.einsum('lr,abg->lab', etainv, np.zeros((4,4,4)))
Gam = np.zeros((4,4,4))
for l in range(4):
    for a in range(4):
        for b in range(4):
            s = 0.0
            for r in range(4):
                s += etainv[l,r] * (dh[b,r,a] + dh[r,a,b] - dh[a,b,r])
            Gam[l,a,b] = 0.5 * s
# Delta N^l = 2 int x^l_{,uv} dx = 2 * (-1/4) Gamma^l_{ab} Ab^a Bb^b = -0.5 Gamma^l_{ab} Ab^a Bb^b
dN_direct = -0.5 * np.einsum('lab,a,b->l', Gam, Ab, Bb)
# Formula from 1903.06079 Eq (A10):
Av = np.array([0,2,0,0]); Bv = np.array([2,0,0,0])
F_up = etainv @ F
FA = np.dot(F, Ab); FB = np.dot(F, Bb)
star = Ab[2]*Bb[2] + Ab[3]*Bb[3]
dN_1903 = -((Ab[1]*Av + Ab[0]*Bv - 2*Ab)*FB + (Bb[1]*Av + Bb[0]*Bv - 2*Bb)*FA + F_up*star)
print("dN_direct =", dN_direct)
print("dN_1903   =", dN_1903)
print("ratio     =", dN_direct / dN_1903)
