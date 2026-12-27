#!/usr/bin/env python3
"""Exact convention and normalization checks for Secs. 5 and 7.

Compare with Frellesvig et al. (arXiv:1901.11510v2), then derive the
normalized reduced forms from the cut Gram matrix and GHLP coefficients.
All identities are rational, with S**2 = Delta. No kinematic samples.
"""
from pathlib import Path
import json
import re
import sympy as sp

HERE = Path(__file__).resolve().parent
v1, v2, v3, v4, v5, z, x, y, eps, S = sp.symbols("v1 v2 v3 v4 v5 z z10 z11 eps SQ")
A = v1 + v2 - v4
B = -v1*v2 + v1*v5 + v2*v3 - v3*v4 - v4*v5
C = -v3*v4*v5
q = A*z**2 + B*z + C
Delta = B**2 - 4*A*C
rp, rm = (-B + S)/(2*A), (-B - S)/(2*A)
omega = -eps * (1/z + q.diff(z)/q - 1/(z-v4))  # coefficient of dz

def check_zero(expr):
    """Clear denominators in the generic field and reduce the numerator mod S^2-Delta."""
    num, den = sp.together(expr).as_numer_denom()
    # Use sparse polynomials with SQ first, so the leading term of
    # SQ**2-Delta is SQ**2 even when its coefficients are multivariate.
    variables = (S, v1, v2, v3, v4, v5, z, x, y, eps)
    modulus = sp.Poly(S**2-Delta, *variables, domain=sp.QQ)
    def reduce_poly(a):
        return sp.Poly(a, *variables, domain=sp.QQ).rem(modulus)
    assert not reduce_poly(den).is_zero
    remainder = reduce_poly(num)
    assert remainder.is_zero, remainder.as_expr()

def compare_frellesvig():
    # Their incoming legs (1,2,3,4,5) are ours (4,5,1,2,3).
    # They use dot products. With k'_1=k_2+p123, k'_2=k_1+p123,
    # their (D9,D10,D11) = -(z9,z10,z11). Eqs. (15.2)-(15.8).
    # The following linear combinations specify the momenta to be squared.
    k1,k2,p1,p2,p3,p4 = sp.symbols("k1 k2 p1 p2 p3 p4")
    p123 = p1+p2+p3
    p5 = -p123-p4
    ours = (k1,k1+p1,k1+p1+p2,k1+p123,k2,k2+p123,k2+p123+p4,k1-k2,
            k1+p123+p4,k2+p1,k2+p1+p2)
    kp,kq = k2+p123,k1+p123
    theirs = (kp,kp+p4,kp+p4+p5,kp-kq,kq+p4+p5,kq+p4+p5+p1,
              kq+p4+p5+p1+p2,kq,kq+p4,kp+p4+p5+p1,kp+p4+p5+p1+p2)
    mapping = (6,7,5,8,1,2,3,4,9,10,11)
    for momentum,index in zip(theirs,mapping):
        assert sp.expand(momentum**2-ours[index-1]**2)==0
    u12, u23, u34, u45, u15 = [v/2 for v in (v4,v5,v1,v2,v3)]
    d, t = 4-2*eps, -z
    alpha, beta = d/2-3, 2-d/2
    a, b = 2*u12, 4*u12*u15*u23
    e = -2*(u12*u15-u45*u15+u12*u23-u23*u34+u34*u45)
    f = u12-u34-u45
    poly = b+e*t+f*t**2
    check_zero(a+t + (z-v4))
    check_zero(poly + q/2)
    check_zero(e**2-4*b*f-Delta/4)
    check_zero(q-A*(z-rp)*(z-rm))
    # Pull back the original connection (including the integer powers).
    pulled_back = alpha*(t.diff(z)/t + poly.diff(z)/poly) + beta*t.diff(z)/(a+t)
    check_zero(pulled_back - (omega-1/z-q.diff(z)/q))
    # B.16-B.19. Compare the three-variable polynomial as well.
    Y, Z = -x, -y
    P = (2*u12*u34*t*(2*u15-t)*(2*u45-Y)*Y - u34**2*t**2*(2*u45-Y)**2
         + 2*u34*t*(u45*t*(2*u45-Y)
                    -u12*(2*u45*(t+2*Y)+t*Y-2*u23*(2*u45+Y)))*Z
         - (u45*t*Z + u12*(t*Y+2*u23*Z-t*Z-2*u15*Y))**2)
    check_zero((d-7)/2-(-sp.Rational(3,2)-eps))
    # Compare the printed RHSs, ordering the actual means by stationarity
    # of (B.17), independently of any assignment in (B.23) and (B.24).
    rhs23 = ((u34-u12)*t + 2*u12*u15)/(t+2*u12)
    rhs24 = ((u45-u12)*t + 2*u12*u23)/(t+2*u12)
    return P, mapping, rhs23, rhs24

def check_gram(P):
    # T=2G_p and the doubled loop-external dot products on the eight cut.
    T = sp.Matrix([
        [0,v1,-A,v2-v4-v5],
        [v1,0,v2,v5-v2-v3],
        [-A,v2,0,v3],
        [v2-v4-v5,v5-v2-v3,v3,0],
    ])
    check_zero(T.det()-Delta)
    # The cyclic expression for the discriminant in GHLP (2.3).
    gram_ghlp = ((v1*v2+v2*v3-v3*v4+v4*v5-v5*v1)**2
                 - 4*v1*v2*v3*(v2-v4-v5))
    check_zero(gram_ghlp-Delta)
    U = sp.Matrix([[0,-v1,v1-v4,v4-z],[-x,x-y-v1,y+v1-v4,v4]])
    # The Schur complement of T in the doubled six-vector Gram matrix
    # is -2 mu. Thus det(G6_doubled) = 4 Delta det(mu).
    G6 = T.row_join(U.T).col_join(U.row_join(sp.zeros(2)))
    det6 = G6.det(method="domain-ge")
    check_zero(det6-4*P)
    F = det6/(4*Delta)
    mu = (U*T.adjugate()*U.T).applyfunc(sp.expand)/(2*Delta)
    m = -v1*v2*q/Delta
    check_zero(mu[0,0]-m)
    # Verify the quadratic crossing used to count the 4D solutions.
    w0 = sp.Matrix([-v5,-v3])
    Y = sp.Matrix([x,y])-w0
    H = sp.hessian(mu[1,1],(x,y))/2
    ell = sp.Matrix([mu[0,1].diff(t) for t in (x,y)])
    check_zero(mu[1,1] - (Y.T*H*Y)[0])
    check_zero(mu[0,1] - (ell.T*Y)[0] - z/2)
    detH = -v4**2/(4*Delta)
    check_zero(H[0,0]*H[1,1]-H[0,1]**2-detH)
    # A non-null covector ell at m=0 gives the two transverse solutions
    # per root of q used in Sec. 7.
    check_zero(m - (ell.T*H.adjugate()*ell)[0]/detH + z*(z-v4)/v4)
    # Hessian, stationary point and moments directly in (z10,z11).
    h = sp.hessian(F,(x,y))/2
    detA = v4*z*(z-v4)*m/(4*Delta)
    check_zero(h[0,0]*h[1,1]-h[0,1]**2-detA)
    center = sp.Matrix([((v4-v2)*z+v4*v5)/(2*(z-v4)),
                        ((v4-v1)*z+v4*v3)/(2*(z-v4))])
    loc = {x:center[0], y:center[1]}
    for t in (x,y):
        check_zero(F.diff(t).subs(loc))
    mean12 = -v4*m/(2*(z-v4))
    check_zero(mu[0,1].subs(loc)-mean12)
    delta = v4*z*m/(4*(z-v4))
    check_zero(F.subs(loc)-delta)
    # The squared kinematic prefactor: 1/G_p^2 /(det A_in * Delta_in).
    # Strip a common numerical 4 from its square root, fix orientation via S.
    pref = 16/(v4*S*z*m)
    check_zero(16*pref**2*detA*delta*(Delta/16)**2 - 1)
    check_zero(pref + 16*S/(v1*v2*v4*z*q))
    check_zero(-eps*delta.diff(z)/delta-omega)
    # Integration by parts gives <dX dX^T> = Delta_in A_in^-1/(2 eps-1).
    # With F=Delta_in+dX^T A_in dX the trace is over two coordinates.
    mean_det = delta*(1+2/(2*eps-1))
    check_zero(mean_det - (2*eps+1)/(2*eps-1)*delta)
    return center, m, mean12, mean_det, pref

def check_ghlp(center, m, mean12, mean_det, pref):
    coeff = json.loads((HERE/"ref_data/ghlp_pentabox_top.json").read_text())["top_coeffs"]
    syms = {str(a):a for a in (v1,v2,v3,v4,v5,eps,S)}
    # Compact numerators in Sec. 5.2 before any fiber integration.
    V = v1*v2*v4
    common = v1*v5-v2*v3+v3*v4-v4*v5
    compact = {
        "I_59": V/S*((v1-v3-v4)*z*x+z*(common+v1*v2)/4),
        "I_60": V*z,
        "I_61": V/S*(v3*(v4-z)*x+z*(common-v1*v2)/4),
    }
    forms = []
    for name in ("I_59", "I_60", "I_61"):
        numerator = 0
        for label, value in coeff[name].items():
            indices = label.split("_")[1:]
            assert indices[:8]==["1"]*8 and len(indices)==11
            isp = {"m1_m1_0": z*x, "m1_0_0": z, "0_m1_0": x}
            numerator += sp.sympify(value, locals=syms)*isp["_".join(indices[8:])]
        check_zero(numerator/eps**4-compact[name])
        forms.append(pref*numerator.subs(x,center[0])/eps**4)
    # Compare rational one-forms before any cohomological projection.
    e59 = 4*q.diff(z)/q - 8/(z-v4)
    e60 = -16*S/q
    e61 = 4*q.diff(z)/q - 8/z
    for derived,expected in zip(forms,(e59,e60,e61)):
        check_zero(derived-expected)
    check_zero(q.diff(z)/q - 1/(z-rp) - 1/(z-rm))
    check_zero(e60 - (-16/(z-rp)+16/(z-rm)))
    # Differences are multiples of omega with z-independent coefficients.
    # These are exact for d+omega. All I_j on the right have eps^4 stripped.
    check_zero(v4*S*pref*m + e59 + e61 + (8/eps)*omega)
    check_zero(v4*S*pref*mean12 - (e59-e61))
    M3 = (-3*e59+e61)/4
    check_zero(M3 - 4/(z-v4) - 2*omega/eps)
    det_form = S*pref*mean_det
    check_zero((2*eps-1)*det_form - (2*eps+1)*(M3-2*omega/eps))
    shifted = det_form / (eps*(2*eps+1)/2)
    check_zero(eps*(2*eps-1)*shifted/2 - (M3-2*omega/eps))

def check_log_connection():
    """Verify the cut DE by differentiating logarithms of moving punctures.

    This test uses the residue rows in the normalized convention. The
    input to check_ghlp is independent of the table in Atilde_W.txt.
    """
    # GHLP (4.3)-(4.9), on the same sheet as r_plus and r_minus.
    W = {1:v1, 2:v2, 3:v3, 4:v4, 5:v5, 16:-A,
         18:v1-v3-v4, 19:v2-v4-v5, 31:S}
    vs = [v1,v2,v3,v4,v5]
    for k in (1,2,4):
        a,b,c,d,e = vs[k:]+vs[:k]
        parity = a*b-b*c+c*d-a*e-d*e
        W[26+k] = (parity-S)/(parity+S)
    # Products, ratios and differences determine all six dlog distances.
    check_zero(rp*rm-W[3]*W[4]*W[5]/W[16])
    check_zero(rp/rm-W[30])
    check_zero((rp-v4)*(rm-v4)-W[4]*W[18]*W[19]/W[16])
    check_zero((rp-v4)/(rm-v4)-W[30]/(W[27]*W[28]))
    check_zero(rp-rm+W[31]/W[16])
    K = -v1*v2*v4*A/(4*Delta)
    check_zero(K-W[1]*W[2]*W[4]*W[16]/(4*W[31]**2))
    # Keep independent symbols for dlog W_i. Constant signs drop out.
    L = {i:sp.Symbol(f"L{i}") for i in W}
    P = L[3]+L[4]+L[5]-L[16]
    V = L[4]+L[18]+L[19]-L[16]
    T = L[30]-L[27]-L[28]
    distance = {(0,1):(P+L[30])/2, (0,2):(P-L[30])/2, (0,3):L[4],
                (1,2):L[31]-L[16], (1,3):(V+T)/2, (2,3):(V-T)/2}
    dlogK = L[1]+L[2]+L[4]+L[16]-2*L[31]
    R = sp.Matrix([[0,4,4,-8],[0,-16,16,0],[-8,4,4,0]])
    sigma = sp.Matrix([[-1,-1,-1,1]])
    # The last row is omega/eps, which represents zero.
    reduce_to_basis = R.col_join(sigma).inv()[:,:3]
    dA = -dlogK*sp.eye(3)
    for (a,b), dlog in distance.items():
        coeff = sigma[b]*R[:,a] - sigma[a]*R[:,b]
        dA += coeff*(reduce_to_basis[a,:]-reduce_to_basis[b,:])*dlog
    dA = dA.applyfunc(sp.expand)

    raw = (HERE/"ref_data/Atilde_W.txt").read_text().strip()
    table = [row.split(",") for row in re.split(r"\}\s*,\s*\{",raw[2:-2])]
    assert len(table)==61 and all(len(row)==61 for row in table)
    extract = json.loads((HERE/"ref_data/ghlp_pentabox_top.json").read_text())["block_3x3"]
    def parse(value):
        value = re.sub(r"Log\[W\[(\d+)\]\]", r"L\1", value)
        return sp.sympify(" ".join(value.split()),locals={str(s):s for s in L.values()})
    for i in range(3):
        for j in range(3):
            reference = parse(table[i+58][j+58])
            assert sp.expand(reference - parse(extract[i][j]))==0
            assert sp.expand(dA[i,j] - reference)==0, (i,j,dA[i,j],reference)
    return {"GHLP_block_matches":9, "distance_and_scale_identities":6,
            "dA_in_Li_eq_dlogWi":[[str(t) for t in row] for row in dA.tolist()]}


def main():
    polynomial, mapping, rhs23, rhs24 = compare_frellesvig()
    center, *gram = check_gram(polynomial)
    check_zero(rhs23+center[1])
    check_zero(rhs24+center[0])
    check_ghlp(center,*gram)
    connection = check_log_connection()
    result = {
        "status":"PASS",
        "moving_puncture_DE":connection,
        "method":"Symbolic rational identities in v1,...,v5,z,eps modulo SQ**2-Delta",
        "arXiv:1901.11510v2":{
            "equations":["15.2-15.8","B.16-B.19"],
            "their_legs_in_our_labels":[4,5,1,2,3],
            "their_D1_to_D11_as_negative_z_indices":mapping,
            "their_z":"-z9",
            "their_a_plus_z":"v4-z9",
            "their_quadratic":"-q(z9)/2",
            "alpha":"-1-eps","beta":"eps","connection_difference":"0",
            "their_B17_polynomial":"det(doubled six-vector Gram)/4 = Delta*det(mu)",
            "printed_RHS_B23_B24":["-y_star","-x_star"],
            "stationary_D10_D11_from_B17":["-x_star","-y_star"]
        },
        "stationary_z10_z11":[str(t) for t in center],
        "mu11": "-v1*v2*q(z9)/Delta",
        "r_plus_minus":"(-B +/- SQ)/(2*A)",
        "det_A_in":"v4*z9*(z9-v4)*mu11/(4*Delta)",
        "Delta_in":"v4*z9*mu11/(4*(z9-v4))",
        "rational_measure_factor":"16/(SQ*v4*z9*mu11)",
        "GHLP_compact_numerator_differences":["0","0","0"],
        "GHLP_reduced_form_differences":["0","0","0"],
        "insertion_cohomology_differences":{"mu11":"0","mu12":"0","det_mu":"0","shifted_scalar":"0"},
        "normalization":"eps^4*(2*eps-1)*SQ*I_D[det_mu]=(2*eps+1)*M3; eps^5*(2*eps-1)*SQ*I_(D+2)[1]=2*M3"
    }
    (HERE/"out_08_pentabox_match.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Frellesvig polynomial, Gram reduction, three GHLP forms, four insertions and 9 DE entries checked.")

if __name__ == "__main__":
    main()
