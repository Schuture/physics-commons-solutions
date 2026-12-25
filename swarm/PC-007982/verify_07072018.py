import sympy as sp

b1, b2, z, PL, PR = sp.symbols('b1 b2 z PL PR')
b3 = -b1 - b2
bs = [b1, b2, b3]
bch = [b2 - b3, b3 - b1, b1 - b2]
Delta_b = sp.expand(sum(b**2 for b in bs))
beta_prod = sp.expand(b1*b2*b3)
betach_prod = sp.expand(bch[0]*bch[1]*bch[2])
l1, l2, l3 = sp.symbols('l1 l2 l3')
ls = [l1, l2, l3]
Mo = sp.Rational(1,3)*sum(bch[a]*ls[a] for a in range(3))
MMc = sp.expand(sp.cancel(beta_prod * sum(ls[a]/bs[a] for a in range(3))))
Mbf = l1 + l2 + l3

def N_beta_3(expr):
    return sp.expand(sp.Rational(1,3)*(bch[0]*b1*sp.diff(expr, b1) + bch[1]*b2*sp.diff(expr, b2)))

# Build Q_U (stripped of b^-l)
def build_Q(Lam_val, l1v, l2v, l3v):
    qs = [sp.Integer(1)]
    sub_l = {l1: l1v, l2: l2v, l3: l3v}
    Mo_v = sp.expand(Mo.subs(sub_l))
    for n in range(1, Lam_val):
        t1 = sp.expand(-sp.Rational(1,2)*N_beta_3(qs[n-1]) + Mo_v*qs[n-1])
        t2 = sp.Integer(0)
        if n >= 2:
            t2 = sp.expand(-(Delta_b/36)*(n-1)*(Lam_val - n + 2)*qs[n-2])
        qs.append(sp.expand(t1 + t2))
    return [sp.expand(qs[n] * sp.sqrt(2)**n * sp.factorial(Lam_val - 1) / (sp.factorial(n) * sp.factorial(Lam_val - 1 - n))) for n in range(Lam_val)]

# Eq (07072018-man02-18):
# (-PL N_beta - Mo PL + (sqrt(2)/3)*beta*MM*d_z + (sqrt(2)*Delta_b/36)*(N_PL + Mbf)*d_z + (betach/54)*d_PL*d_z^2) |V> = 0
# Remember |V> = b^-l * V_strip, and N_beta(b^-l * f) = b^-l * (N_beta(f) - Mo * f)!
# So -PL*N_beta - Mo*PL becomes -PL*(N_beta - Mo) - Mo*PL = -PL * N_beta(V_strip)!!
# WAIT: check! -PL*N_beta(b^-l * f) - Mo*PL*(b^-l * f) = b^-l*(-PL N_beta(f) + Mo PL f - Mo PL f) = -b^-l PL N_beta(f)!
# Test BOTH sign_M = +1 and -1 just in case!
for Lam_val in [1, 2, 3, 4, 5]:
    # Generic l1, l2, l3 = Lam_val - l1 - l2!
    qs = [sp.Integer(1)]
    sub_l = {l3: Lam_val - l1 - l2}
    Mo_v = sp.expand(Mo.subs(sub_l))
    MMc_v = sp.expand(MMc.subs(sub_l))
    for n in range(1, Lam_val):
        t1 = sp.expand(-sp.Rational(1,2)*N_beta_3(qs[n-1]) + Mo_v*qs[n-1])
        t2 = sp.Integer(0)
        if n >= 2:
            t2 = sp.expand(-(Delta_b/36)*(n-1)*(Lam_val - n + 2)*qs[n-2])
        qs.append(sp.expand(t1 + t2))
    Qs = [sp.expand(qs[n] * sp.sqrt(2)**n * sp.factorial(Lam_val - 1) / (sp.factorial(n) * sp.factorial(Lam_val - 1 - n))) for n in range(Lam_val)]
    Vs = sp.expand(sum(Qs[n] * (z*PL)**(Lam_val - n) / z for n in range(Lam_val)))

    # Apply stripped (07072018-man02-18) to Vs:
    dzV = sp.diff(Vs, z)
    d2zV = sp.diff(Vs, z, 2)
    eq18 = (
        -PL * N_beta_3(Vs)
        + (sp.sqrt(2)/3) * MMc_v * dzV
        + (sp.sqrt(2)*Delta_b/36) * (PL * sp.diff(dzV, PL) + Lam_val * dzV)
        + (betach_prod/54) * sp.diff(d2zV, PL)
    )
    print(f"Lam={Lam_val} (generic l1,l2!): eq(07072018-man02-18) =", sp.simplify(eq18))
    # Also test Metsaev's harmonic + D + J^{+-} eq: (N_z + 1 - N_PL) Vs = 0, (N_beta_hom + N_PL - Lam) Vs = 0
    eqD = sp.simplify(z*sp.diff(Vs, z) + Vs - PL*sp.diff(Vs, PL))
    eqJ = sp.simplify(b1*sp.diff(Vs, b1) + b2*sp.diff(Vs, b2) + PL*sp.diff(Vs, PL) - Lam_val*Vs)
    print(f"  D-sym={eqD}, J^{{+-}}-sym={eqJ}")
