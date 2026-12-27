#!/usr/bin/env python3
"""Closed paths and pointwise period duals for the reduced pentabox.

Compare two independent ways of computing the periods:
  (i) endpoint subtraction in 07, used to get the dual weights;
  (ii) direct complex line integration including the two monodromy caps.
The latter does not use endpoint subtraction. Vary mesh and cap radii.
"""
from pathlib import Path
from importlib import import_module
import json
import mpmath as mp
import sympy as sp

endpoints = import_module("07_independent_checks")
HERE = Path(__file__).resolve().parent

# Rows are 59,60,61. Columns are in *path order* (v4, r+, 0, r-).
R = [[-8, 4, 0, 4], [0, -16, 0, 16], [0, 4, -8, 4]]
SIGNS = [1, -1, -1, -1]


def symbolic_checks():
    """Endpoint boundaries in independent local fibers and the leading matrix."""
    m = sp.symbols("m0:4")
    # In each three-column block put the left CCW circle, the oriented
    # segment and the right CCW circle. Even for the same puncture the
    # bases on opposite sides lie in different stalks.
    boundary = sp.zeros(6,9)
    chains = sp.zeros(9,3)
    for i in range(3):
        boundary[2*i:2*i+2,3*i:3*i+3] = sp.Matrix(
            [[m[i]-1,-1,0],[0,1,m[i+1]-1]])
        chains[3*i:3*i+3,i] = sp.Matrix([1/(m[i]-1), 1, -1/(m[i+1]-1)])
    assert boundary*chains == sp.zeros(6,3)
    assert chains.rank() == 3 and boundary.rank() == 6
    # r_a/alpha_a - r_b/alpha_b, multiplied by epsilon.
    incidence = sp.Matrix([[1,-1,0,0],[0,1,-1,0],[0,0,1,-1]])
    lead = incidence * sp.diag(*SIGNS) * sp.Matrix(R).T
    assert lead.det() == -2048
    assert lead.inv()[1,:] == sp.Matrix([[0,sp.Rational(1,32),sp.Rational(1,32)]])
    # Convert the endpoint limits to functionals on an arbitrary
    # logarithmic one-form, retaining a possible pole at infinity.
    project = lead.inv()*incidence*sp.diag(*SIGNS)
    cv,cp,c0,cm = sp.symbols("c_v c_plus c_0 c_minus")
    finite = sp.Matrix([cv,cp,c0,cm])
    cinf = -sum(finite)
    via_cocycles = sp.Matrix([-cv/8+cinf/16,(cm-cp)/32,-c0/8-cinf/16])
    assert (project*finite-via_cocycles).applyfunc(sp.expand) == sp.zeros(3,1)
    assert project*sp.Matrix(R).T == sp.eye(3)
    assert project*sp.Matrix(SIGNS) == sp.zeros(3,1)
    assert project*sp.Matrix([4,0,0,0]) == sp.Matrix([-3,0,1])/4
    assert sp.Matrix(R)*sp.diag(*SIGNS)*sp.Matrix(R).T == 32*sp.Matrix(
        [[1,0,-1],[0,-16,0],[-1,0,-3]])
    # The normalized common-base difference has prefactor
    # eps/32*(1-i*pi*eps+...) on T_1 and eps/32*(1+O(eps^2)) on T_2.
    # At real kinematics the finite parts of Pi are real.
    assert (lead[1,:]+lead[2,:])/32 == sp.Matrix([[0,1,0]])
    imag_slope = -sp.pi*lead[1,:]/32
    assert imag_slope[0] == sp.pi/8
    return {"boundary_in_six_endpoint_fibers": [
                [int(x) for x in row] for row in (boundary*chains).tolist()],
            "eps_Pi_limit": [[int(t) for t in row] for row in lead.tolist()],
            "det_limit": int(lead.det()),
            "projectors_on_finite_residues_in_path_order": [
                [str(x) for x in row] for row in project.tolist()],
            "loop_difference_imaginary_slopes":[str(x) for x in imag_slope],
            "limit_inverse": [[str(t) for t in row] for row in lead.inv().tolist()]}


def data(v):
    a,b,c,d,e = v
    A, B, C = a+b-d, -a*b+a*e+b*c-c*d-d*e, -c*d*e
    delta = B**2-4*A*C
    r_plus = (-B+mp.sqrt(delta))/(2*A)
    r_minus = (-B-mp.sqrt(delta))/(2*A)
    pts = [d,r_plus,mp.mpf(0),r_minus]
    assert all(pts[j+1]>pts[j] for j in range(3))
    return pts, abs(-a*b*d*A/(4*delta))


def gauss(n):
    """Nodes and weights on [0,1] at current mp precision."""
    nodes, weights = mp.gauss_quadrature(n, "legendre")
    return [((node+1)/2, weight/2) for node,weight in zip(nodes, weights)]


def closed_periods(v, eps, rule, radius_fraction):
    """Return chain integrals of the four dlogs, ordered as in R.

    Inside interval i fix the positive real bases |z-p_j|. On a cap at p_k,
    replace the local log by log(radius)+i*angle. The other signed differences
    stay in the right half-plane. Both caps run counterclockwise.
    """
    pts, K = data(v)
    alphas = [eps*s for s in SIGNS]
    gaps = [pts[j+1]-pts[j] for j in range(3)]
    radii = [radius_fraction * min(gaps[max(j-1,0):min(j+1,3)]) for j in range(4)]
    assert 0 < radius_fraction < mp.mpf("0.5")
    H = mp.zeros(3,4)
    for i in range(3):
        lo = pts[i]+radii[i]
        hi = pts[i+1]-radii[i+1]
        mid = (lo+hi)/2
        def add(z, dz, k=None, theta=None):
            log_u = -eps*mp.log(K)
            for j, p in enumerate(pts):
                if j == k:
                    log_u += alphas[j]*(mp.log(radii[j])+mp.j*theta)
                else:
                    signed = z-p if j <= i else p-z
                    assert mp.re(signed)>0
                    log_u += alphas[j]*mp.log(signed)
            piece = dz * mp.exp(log_u)
            for j, p in enumerate(pts):
                H[i,j] += piece/(z-p)
        for a,b in ((lo,mid),(mid,hi)):
            for t,w in rule:
                add(a+t*(b-a),w*(b-a))
        for k, side in ((i,1),(i+1,-1)):
            cap_weight = side/mp.expm1(2*mp.pi*mp.j*alphas[k])
            for t,w in rule:
                theta = 2*mp.pi*t
                rel = side*radii[k]*mp.exp(mp.j*theta)
                add(pts[k]+rel, w*cap_weight*2*mp.pi*mp.j*rel, k, theta)
    return H


def common_base_loops(v, eps, rule):
    """Integrate the two root loops with stems from a common point.

    The second stem crosses above zero on a clockwise semicircle. This
    test uses q and q' directly, with no decomposition into intervals T_i.
    At the end of either root circle the return stem carries m times its
    outgoing load. The base point lies on the negative real axis.
    """
    (v4,rp,zero,rm), K = data(v)
    a,b,c,d,e = v
    A, B, C = a+b-d, -a*b+a*e+b*c-c*d-d*e, -c*d*e
    S = mp.sqrt(B**2-4*A*C)
    radius_p = min(rp-v4,-rp)/4
    radius_o = min(-rp,rm)/4
    radius_m = rm/4
    left, right = rp+radius_p, rm-radius_m
    base = (left-radius_o)/2
    assert left < base < -radius_o < zero < radius_o < right

    def form(z,dz,part,theta=0):
        # The initial positive bases are z-v4, z-rp, -z, rm-z.
        log_p = mp.log(radius_p)+mp.j*theta if part=="p" else mp.log(z-rp)
        log_m = mp.log(radius_m)+mp.j*theta if part=="m" else mp.log(rm-z)
        if part=="arc":
            log_o = mp.log(radius_o)-mp.j*theta
        elif part in ("right","m"):
            log_o = mp.log(z)-mp.j*mp.pi
        else:
            log_o = mp.log(-z)
        log_arg = mp.log(K)+log_p+log_m+log_o-mp.log(z-v4)
        u_dz = mp.exp(-eps*log_arg)*dz
        q = A*z*z+B*z+C
        term = 4*(2*A*z+B)/q
        return u_dz*mp.matrix([[term-8/(z-v4), -16*S/q, term-8/z]])

    def line(x,y,part):
        segment = mp.zeros(1,3)
        for t,w in rule:
            segment += form(x+(y-x)*t, (y-x)*w, part)
        return segment

    to_plus = line(base,left,"left")
    to_minus = line(base,-radius_o,"left")+line(radius_o,right,"right")
    cap_p, cap_m = mp.zeros(1,3), mp.zeros(1,3)
    for t,w in rule:
        theta = mp.pi*t
        z = -radius_o*mp.exp(-mp.j*theta)
        to_minus += form(z,-mp.j*z*mp.pi*w,"arc",theta)
        rot = mp.exp(2*mp.j*theta)
        jac = 2*mp.pi*mp.j*w*rot
        cap_p += form(rp+radius_p*rot, radius_p*jac,"p",2*theta)
        cap_m += form(rm-radius_m*rot,-radius_m*jac,"m",2*theta)
    m = mp.exp(-2*mp.pi*mp.j*eps)
    plus = cap_p+(1-m)*to_plus
    minus = cap_m+(1-m)*to_minus
    return -(plus-minus)/(64*mp.pi*mp.j)


def norm(a):
    return max(abs(x) for x in a)


def values(a):
    return [[mp.nstr(a[i,j],32) for j in range(a.cols)] for i in range(a.rows)]


def check(v, eps, rules):
    # Only the subtracted real integrals enter the inverse.
    P = endpoints.eval_periods(v,eps)
    weights = P**-1
    rows = []
    for n,denom in ((32,4),(80,4),(80,6)):
        H = closed_periods(v, eps, rules[n], mp.mpf(1)/denom)
        Q = H*mp.matrix(R).T
        dual = weights*Q
        # omega = nabla_omega(1). M3 is represented by 4*dlog(z-v4).
        exact_err = norm(H * (eps*mp.matrix(SIGNS)))
        M3_err = norm(weights*(4*H[:,0])-mp.matrix([-mp.mpf(3)/4,0,mp.mpf(1)/4]))
        # v4*S times the reduced mu11 and mu12 forms, in path order.
        mu11_err = norm(weights*(16*H[:,2])-mp.matrix([-1,0,-1]))
        mu12_err = norm(weights*(8*(H[:,2]-H[:,0]))-mp.matrix([1,0,-1]))
        row = {"nodes_per_piece":n, "radius_fraction":f"1/{denom}",
               "max_abs_period_difference":float(norm(Q-P)),
               "max_abs_duality_error":float(norm(dual-mp.eye(3))),
               "max_abs_period_of_omega":float(exact_err),
               "max_abs_mu11_projection_error":float(mu11_err),
               "max_abs_mu12_projection_error":float(mu12_err),
               "max_abs_M3_projection_error":float(M3_err)}
        rows.append(row)
        print(f"eps={mp.nstr(eps,8)}", row)
        if n == 80:
            assert max(row[k] for k in row if k.startswith("max_abs")) < 1.e-20
    # An example of a closed loop difference with one common initial branch.
    # Detour above 0 on the way from r+ to r-; see Sec. 5.2.
    m = mp.exp(-2*mp.pi*mp.j*eps)
    predicted = -(m-1)/(64*mp.pi*mp.j)*(P[1,:]+mp.exp(mp.pi*mp.j*eps)*P[2,:])
    loop_difference = common_base_loops(v,eps,rules[80])
    loop_error = norm(loop_difference-predicted)
    assert loop_error < mp.mpf("1e-20"), loop_error
    assert abs(loop_difference[0,0]) > mp.mpf("1e-5")
    return {"epsilon":mp.nstr(eps,25),"P_endpoint":values(P),
            "weights_P_inverse":values(weights),
            "normalized_common_base_loop_difference":values(loop_difference)[0],
            "max_abs_loop_vs_interval_error":float(loop_error),
            "direct_contour_checks":rows}


def main():
    mp.mp.dps = 50
    out = {"symbolic":symbolic_checks(), "working_digits":mp.mp.dps,
           "path_order":["v4","r+","0","r-"], "column_order":[59,60,61]}
    v = endpoints.make_seed1_v()
    out["v"] = [str(x) for x in v]
    out["punctures"] = [mp.nstr(x,25) for x in data(v)[0]]
    rules = {n:gauss(n) for n in (32,80)}
    for name, eps in (("real_1_over_7", mp.mpf(1)/7),
                      ("complex_1_over_7_plus_i_over_20",mp.mpf(1)/7 + mp.j/20)):
        out[name] = check(v,eps,rules)
    # Directly approach the regulator origin on the shared-base loops.
    # These tests use the unprojected rational GHLP forms on the arcs.
    out["loop_small_eps"] = []
    for power in (3,5):
        eps = mp.mpf(10)**(-power)
        direct = common_base_loops(v,eps,rules[80])
        slope = mp.im(direct[0,0])/eps
        error = abs(slope-mp.pi/8)
        assert error < 5*eps
        assert norm(direct-mp.matrix([[0,1,0]])) < 10*eps
        out["loop_small_eps"].append({
            "eps":str(eps), "nodes":80, "radius_fraction":"1/4",
            "imaginary_part_59_divided_by_eps":mp.nstr(slope,20),
            "absolute_difference_from_pi_over_8":float(error),
            "periods":values(direct)[0]})
    out["status"] = "PASS"
    (HERE/"out_09_closed_paths.json").write_text(json.dumps(out,indent=2)+"\n")
    print("Reduced pentabox closed paths and normalized periods passed.")

if __name__ == "__main__":
    main()
