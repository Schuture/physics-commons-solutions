#!/usr/bin/env python3
"""Symbolic checks for Secs. 4, 5.2 and 6.

08 checks the GHLP numerator map separately. Here the inputs are the
residues of the reduced forms. Compare recursive intersections with
the residue formula, including contributions at infinity. Read the
massless limit of the one-mass box directly from Atilde_W.txt.
"""
import json
from pathlib import Path
import re
import sympy as sp
from baikov_intersection import intersection_matrix_1d

HERE = Path(__file__).resolve().parent
z, rp, rm, v, eps = sp.symbols("z9 r_p r_m v4 eps")


def strings(mat):
    return [[str(sp.factor(x)) for x in row] for row in mat.tolist()]


def check_basis(points, alpha, residues):
    """Verify the pairing and right duals for rational logarithmic forms."""
    u = sp.Matrix([1/(z-p) for p in points])
    omega = sp.cancel((sp.Matrix([alpha])*u)[0])
    forms = list((residues*u).applyfunc(sp.cancel))
    ext = residues.row_join(-residues*sp.ones(len(points),1))
    metric = sp.diag(*[1/a for a in alpha+[-sum(alpha)]])
    C = (ext*metric*ext.T).applyfunc(sp.cancel)
    assert intersection_matrix_1d(omega,forms,forms,z) == C
    dual_res = (C.inv().T * ext).applyfunc(sp.cancel)
    duals = list((dual_res[:,:-1]*u).applyfunc(sp.cancel))
    assert intersection_matrix_1d(omega,forms,duals,z) == sp.eye(len(forms))
    return C, forms, omega, duals, dual_res


def check_pentabox():
    pts = [0,rp,rm,v]
    alpha = [-eps,-eps,-eps,eps]
    R = sp.Matrix([[0,4,4,-8], [0,-16,16,0], [-8,4,4,0]])
    C, basis, omega, duals, Om = check_basis(pts,alpha,R)
    assert C == 32/eps*sp.Matrix([[1,0,-1],[0,-16,0],[-1,0,-3]])
    # These simplifications use exact forms in the opposite twist.
    simple = [-eps/(8*(z-v)), eps/32*(1/(z-rp)-1/(z-rm)), eps/(8*z)]
    for j,sign in enumerate([-1,0,1]):
        assert sp.cancel(duals[j]-simple[j]-sign*omega/16)==0
    assert intersection_matrix_1d(omega,basis,simple,z) == sp.eye(3)

    # M3 has an alternative representative with a nonzero residue at infinity.
    Rm = sp.Matrix([[0,-16,16,0],[-4,0,0,4],[0,0,0,4]])
    Cm, M, _, dualM, OmM = check_basis(pts,alpha,Rm)
    e59,e60,e61 = basis
    assert sp.cancel(M[0]-e60)==0
    assert sp.cancel(M[1]-(e61-e59)/2)==0
    assert sp.cancel((-3*e59+e61)/4 - M[2]-2*omega/eps)==0
    assert Cm == sp.Matrix([[-512,0,0],[0,0,16],[0,16,24]])/eps
    assert sp.cancel(dualM[2]-eps/4*(1/(z-v)-1/z))==0
    proj_M3 = intersection_matrix_1d(omega,[M[2]],simple,z)
    assert proj_M3 == sp.Matrix([[-sp.Rational(3,4),0,sp.Rational(1,4)]])

    # Include the residue at infinity of an arbitrary logarithmic input.
    c0, cp, cm, cv = sp.symbols("c0 cp cm cv")
    phi = c0/z + cp/(z-rp) + cm/(z-rm) + cv/(z-v)
    proj = intersection_matrix_1d(omega,[phi],dualM,z)
    target = sp.Matrix([[(cm-cp)/32,-(2*c0-cm-cp)/8,(c0+cv)/4]])
    assert (proj-target).applyfunc(sp.cancel) == sp.zeros(1,3)
    regular = proj.subs(cv,-c0-cp-cm).applyfunc(sp.factor)
    print("Pentabox dual pairings, simplified forms, and M basis checked.")
    return {
        "C_ghlp_universal": strings(C),
        "Omega_ghlp_res_over_eps": strings(Om[:,:-1]/eps),
        "C_mu_basis_universal": strings(Cm),
        "Omega_mu_basis_res_over_eps": strings(OmM[:,:-1]/eps),
        "Omega_mu_basis_res_oo_over_eps": [str(x) for x in OmM[:,-1]/eps],
        "universal_projector_simple_pole": strings(proj)[0],
        "universal_projector_dlog_oo_reg": strings(regular)[0],
        "M3_projected_onto_59_60_61": strings(proj_M3)[0],
        "normalization_checks": "See 08_pentabox_match.py for the measure and mu identities.",
    }


def check_pentagon_bubble():
    R = sp.Matrix([[1,-sp.Rational(1,2),-sp.Rational(1,2)],[0,-1,1]])
    C, _, omega, duals, _ = check_basis([0,rp,rm],[-eps]*3,R)
    assert C == sp.diag(-3/(2*eps),-2/eps)
    coeff = intersection_matrix_1d(omega,[1/z],duals,z)
    assert coeff == sp.Matrix([[sp.Rational(2,3),0]])
    print("Pentagon-bubble reduced pairing and coefficient of dz/z checked.")
    return {
        "C_universal_str": strings(C),
        "Omega_37": str(sp.factor(duals[0])),
        "Omega_38": str(sp.factor(duals[1])),
        "projection_of_dlog_z": strings(coeff)[0],
    }


def check_massless_limit():
    # W4=s, W5=t, W14=s-M^2, W19=M^2-s-t. At M^2=0 the sign
    # of W19 drops out of dlog(W19). Parse the four GHLP entries.
    text = (HERE/"ref_data/Atilde_W.txt").read_text().strip()
    rows = [row.split(",") for row in re.split(r"\}\s*,\s*\{",text[2:-2])]
    assert len(rows)==61 and all(len(row)==61 for row in rows)
    Ls,Lt,Lu = sp.symbols("Ls Lt Lu")
    letters = {"L4":Ls,"L5":Lt,"L14":Ls,"L19":Lu}
    def entry(i,j):
        val = re.sub(r"Log\[W\[(\d+)\]\]",r"L\1",rows[i-1][j-1])
        return sp.sympify(" ".join(val.split()),locals=letters)
    block = sp.Matrix([[entry(i,j) for j in (52,53)] for i in (52,53)])
    mats = [block.diff(l) for l in (Ls,Lt,Lu)]
    assert block == sum((m*l for m,l in zip(mats,(Ls,Lt,Lu))),sp.zeros(2))
    # Compare to the actual result of 02, which run_all.sh executes first.
    data = json.loads((HERE/"out_02_4pt_doublebox.json").read_text())["de_and_duals"]
    a_s,a_t,a_u = [sp.Matrix(data[name]) for name in ("a_s","a_t","a_u")]
    assert [a_s,a_t,a_u] == mats
    s,t = sp.symbols("s t")
    As,At = eps*(a_s/s+a_u/(s+t)), eps*(a_t/t+a_u/(s+t))
    curv = (As.diff(t)-At.diff(s)+As*At-At*As).applyfunc(sp.cancel)
    assert curv == sp.zeros(2)
    print("GHLP 52-53 massless limit equals the computed four-point block.")
    return {"a_s":strings(a_s),"a_t":strings(a_t),"a_u":strings(a_u),
            "matches_GHLP_52_53_at_M2_zero":True,"zero_curvature":True}


if __name__ == "__main__":
    out = {"status":"ALL_PASS",
           "pentabox_universal_symbolic":check_pentabox(),
           "pentagon_bubble_universal_symbolic":check_pentagon_bubble(),
           "four_pt_vs_ghlp_52_53_M0":check_massless_limit()}
    (HERE/"out_05_symbolic_proofs.json").write_text(json.dumps(out,indent=2)+"\n")
