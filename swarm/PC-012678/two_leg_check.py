"""Fixed-saddle comparison of the Model 3a minus EAdS leg and plus asymptotic ray.

Run with Python 3, mpmath, NumPy and SciPy. Both rays are reached from the
South Pole via the reference endpoint x_r + 6i (so the plus ray x_r + pi/2
lies in the upper homotopy class passing above the interior branch points
near 2.29 + 1.23i and 2.85 + 0.31i; see plus_ray_homotopy.py). The large
terms in I_a+I_ct are combined at high precision at Y=6. A regular system in
t=exp(-Y/3) then evolves the *sum* all the way to t=0. Independent checks use
the original, unscaled Taylor equations and a second step size. H=1.

The x_r used here is the original real endpoint coordinate at y_f=6.
The terminal complex sources are defined using abs(a), not a complex
power of a. Complex JSON numbers use [real, imaginary] throughout.
"""
import argparse
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

import complex_ode_models as cm

HEIGHTS = (6, 9, 12, 15, 18, 21, 24, 30, 36, 42, 48, 60)
NAMES = {-1: "minus", 0: "reference", 1: "plus"}
# Root of Im(a)=Im(phi)=0 at y_f=6. Verified against the original
# equations on every run. The original shooting method is in
# complex_ode_study.py, function run_model_3a.
THETA = "-2.172753677490918699029203594655476"
XR = "1.635585169684344165865769077937197"
LM = 4.0 / 3.0
MASS2 = 20.0 / 9.0


def as_pair(z):
    return [float(z.real), float(z.imag)]


def action(state):
    """Unscaled regulated primitive on the same analytic a branch."""
    _, a, _, phi, _, bare = state
    return bare - 2j * mp.pi**2 * (2*a**3 - 3*a + mp.mpf(2)/3 * a**3 * phi**2)


def initial_values(state, sign):
    # z^3 = exp(i(tau-x_r)) with log fixed by the continuation, Y = 6.
    z = mp.exp(-2 + sign * 1j * mp.pi/6)
    _, a, da, p, dp, _ = state
    h = 1j*da/a
    # The constraint determines the square-root branch in rhs().
    assert abs(h - 1) < mp.mpf("0.001")
    assert abs(cm.constraint_res_quad(a, da, p, dp, 3, mp.mpf(20)/9)/a**2) < mp.mpf("1e-22")
    start = np.array([z**3*a, p/z**4, -3*(1j*dp + mp.mpf(4)/3*p)/z**5,
                      action(state)], dtype=complex)
    # Direct differentiation of I+I_ct, before using the constraint.
    lam = mp.mpf(4)/3
    V = 3 + mp.mpf(10)/9*p*p
    Ry = 2j*mp.pi**2*a**3 * (2*V - 6/a**2 - 6*h + 3*h/a**2
                              - 3*lam*h*p**2/2 - lam*p*1j*dp)
    assert abs(rhs(complex(z), start)[3] + complex(3*Ry/z)) < 1e-10
    return start


def rhs(z, state):
    """Derivatives with respect to complex z, regular at z=0.

    U=z^3 a, P=phi/z^4, Q=dP/dz, R=I_a+I_ct.
    h=d(log a)/dy=1+z^6 S, dphi/dy=z^4 D.
    """
    U, P, Q, _ = state
    D = -LM*P - z*Q/3
    T = -1/U**2 + z**2*(D**2 + MASS2*P**2)/6
    S = T/(1 + np.sqrt(1 + z**6*T))
    dR = (1j*math.pi**2 * U**3 *
          (Q**2/3 - 18*z**2*S*(S + 1/U**2 - LM*z**2*P**2/2)))
    return np.array([-3*z**5*S*U, Q, -27*z**4*S*D, dR])


def integrate_tail(initial, sign, steps):
    """Integrate each ray independently, including its finite endpoint t=0."""
    phase = np.exp(sign*1j*math.pi/6)
    ts = [math.exp(-y/3) for y in HEIGHTS] + [0.]
    sol = solve_ivp(lambda t, state: phase*rhs(phase*t, state),
                    (ts[0], 0.), initial, t_eval=ts, method="DOP853",
                    max_step=ts[0]/steps, rtol=5e-14, atol=2e-15)
    if not sol.success or sol.y.shape[1] != len(ts):
        raise RuntimeError(sol.message)
    return dict(zip(HEIGHTS + ("UV",), sol.y.T))


def source(state, sign):
    U, P = state[:2]
    return abs(U)**LM * P * np.exp(sign*1j*math.pi*LM/2)


def refine_shot():
    """Reconstruct the stored 34-digit inputs from the main study's shot.

    At fixed y_f the x_r derivative is the time derivative at the endpoint.
    Only the phase column of the shooting Jacobian needs a second SP run.
    """
    model = json.loads(Path(__file__).with_name("data_ode_models.json").read_text(
        encoding="utf-8"))["model3a_m2_20_9"]
    with mp.workdps(58):
        th, xr = mp.mpf(model["theta0"]), mp.mpf(model["x_r"])
        delta = mp.mpf("1e-17")

        def endpoint(phase):
            phi0 = mp.mpf("0.8")*mp.exp(mp.j*phase)
            return cm.integrate_quad_from_sp(
                phi0, 3, mp.mpf(20)/9, [xr, xr+6j], order=36,
                tol_exp=-40, max_step=mp.mpf("0.38"))[-1]

        state = endpoint(th)
        displaced = endpoint(th + delta)
        jac = mp.matrix([[mp.im(displaced[k]-state[k])/delta,
                          mp.im(state[k+1])] for k in (1, 3)])
        step = mp.lu_solve(jac, mp.matrix([-mp.im(state[k]) for k in (1, 3)]))
        phase, x = mp.nstr(th+step[0], 34), mp.nstr(xr+step[1], 34)
        print("Refined arg(phi_0) and x_r:", phase, x)
        assert (phase, x) == (THETA, XR)


def fixed_saddle():
    mp.mp.dps = 48
    m2 = mp.mpf(20)/9
    xr = mp.mpf(XR)
    phi0 = mp.mpf("0.8")*mp.exp(1j*mp.mpf(THETA))
    opts = dict(order=28, tol_exp=-31, max_step=mp.mpf("0.5"))
    ref = cm.integrate_quad_from_sp(phi0, 3, m2, [xr, xr + 6j], **opts)[-1]
    residuals = [abs(float(mp.im(ref[j])/abs(ref[j]))) for j in (1,3)]
    assert max(residuals) < 1e-23
    raw = {0: ref}
    for sign in (-1, 1):
        raw[sign] = cm.integrate_quad_segment(
            ref, xr + sign*mp.pi/2 + 6j, 3, m2, **opts)
    return raw, {"mass_squared_over_H2": "20/9", "H": 1, "abs_phi_0": "0.8",
                 "arg_phi_0": THETA, "x_r": XR, "y_f": 6,
                 "b": float(mp.re(ref[1])), "chi": float(mp.re(ref[3])),
                 "relative_imaginary_parts": residuals}



def match_radius(state, sign, b):
    """Local complex Newton steps to a=-sign*i*b, on the original sheet.

    The result is a check of the geometric cut. No condition on which
    orientations the QFT would admit enters this root solve.
    """
    target = -sign*mp.j*b
    start = state[0]
    for _ in range(6):
        if abs(state[1]/target - 1) < mp.mpf("1e-34"):
            break
        delta = (target-state[1])/state[2]
        assert abs(delta) < mp.mpf("1e-3")
        state = cm.integrate_quad_segment(state, state[0]+delta, 3, mp.mpf(20)/9,
                                          order=20, tol_exp=-31)
    err = abs((state[1]/target)**2 - 1)
    assert err < mp.mpf("1e-29")
    return {
        "b_h": float(b), "x": float(mp.re(state[0])), "Y": float(mp.im(state[0])),
        "delta_x_from_ray": float(mp.re(state[0]-start)),
        "delta_Y_from_6": float(mp.im(state[0]-start)),
        "abs_relative_metric_error": float(err),
        "chi_h": as_pair(state[3]),
        "tilde_chi_h": as_pair(b**(mp.mpf(4)/3)*state[3]),
        "R": as_pair(action(state)),
    }


def raw_comparison(raw, rays):
    """Compare to untransformed, high-precision action subtraction.

    Avoid subtracting O(exp(3Y)) terms at arbitrarily large Y.
    """
    opts = dict(order=36, tol_exp=-40, max_step=mp.mpf("0.35"))
    comparisons = []
    for sign in (-1, 1):
        state = raw[sign]
        for y in (9, 12, 18, 24):
            state = cm.integrate_quad_segment(
                state, mp.mpc(raw[sign][0].real, y), 3, mp.mpf(20)/9, **opts)
            R = action(state)
            Rscaled = rays[sign][y][3]
            comparisons.append({"ray": NAMES[sign], "Y": y,
                                "abs_bare_action": float(abs(state[5])),
                                "raw_R": as_pair(R),
                                "abs_delta_R": float(abs(R - complex(Rscaled)))})
    return comparisons


def main():
    raw, shot = fixed_saddle()
    print("Fixed shot", shot, flush=True)
    matched = {NAMES[s]: match_radius(raw[s], s, mp.re(raw[0][1])) for s in (-1, 1)}
    print("Equal real radii", matched, flush=True)
    starts = {s: initial_values(raw[s], s) for s in raw}
    shot["outer_initial_data"] = {
        "z0": math.exp(-2), "U": as_pair(starts[0][0]),
        "P": as_pair(starts[0][1]), "Q": as_pair(starts[0][2]),
        "h": as_pair(1j*raw[0][2]/raw[0][1]),
    }
    rays = {s: integrate_tail(starts[s], s, 32) for s in starts}
    coarse = {s: integrate_tail(starts[s], s, 16) for s in starts}
    step_error = max(abs(rays[s][y][3] - coarse[s][y][3])
                     for s in rays for y in rays[s])
    c, alpha, beta, R0 = rays[0]["UV"]
    predicted = -math.pi**2/3 * c**3 * beta**2
    limits = {}
    for s in rays:
        U, P, Q, R = rays[s]["UV"]
        limits[NAMES[s]] = {"R": as_pair(R), "source": as_pair(source(rays[s]["UV"], s)),
                            "c_r": as_pair(U), "alpha_r": as_pair(P), "beta_r": as_pair(Q),
                            "abs_R_minus_reference": float(abs(R - R0))}
    print("Limits", limits, flush=True)
    print("Predicted scaled R_plus - R_minus", predicted, flush=True)
    print("Y  R_minus  R_plus  abs(gap)  abs(gap)*exp(Y/3)  log slope")
    rows = []
    previous = None
    for y in HEIGHTS:
        lo, hi = rays[-1][y], rays[1][y]
        gap = hi[3] - lo[3]
        scalar_gap = source(hi, 1) - source(lo, -1)
        scaled = gap*math.exp(y/3)
        rate = None if previous is None else math.log(previous[1]/abs(gap))/(y-previous[0])
        previous = (y, abs(gap))
        rows.append({
            "Y": y, "R_minus": as_pair(lo[3]), "R_plus": as_pair(hi[3]),
            "abs_gap": float(abs(gap)), "scaled_gap": as_pair(scaled),
            "scaled_abs_gap": float(abs(scaled)), "decay_rate": rate,
            "abs_scaled_gap_minus_prediction": float(abs(scaled - predicted)),
            "tilde_chi_minus": as_pair(source(lo, -1)), "tilde_chi_plus": as_pair(source(hi, 1)),
            "abs_source_gap": float(abs(scalar_gap)),
        })
        print(f"{y:2d}  {lo[3]:.10f}  {hi[3]:.10f}  {abs(gap):.9g}  "
              f"{abs(scaled):.10f}  {rate}", flush=True)
    comparisons = raw_comparison(raw, rays)
    max_raw = max(row["abs_delta_R"] for row in comparisons)
    max_UV = max(info["abs_R_minus_reference"] for info in limits.values())
    print(f"max |raw - regular|={max_raw:.3g}, max step change={step_error:.3g}, "
          f"max |R(0) - reference|={max_UV:.3g}", flush=True)
    assert max_raw < 1e-8 and max_UV < 1e-10 and step_error < 1e-10
    at24 = next(row for row in rows if row["Y"] == 24)
    assert abs(at24["decay_rate"] - 1/3) < 1e-5
    assert at24["abs_scaled_gap_minus_prediction"] < 1e-4
    assert all(rows[i]["abs_gap"] > rows[i+1]["abs_gap"] for i in range(len(rows)-1))
    assert abs(source(rays[1]["UV"], 1) - source(rays[-1]["UV"], -1)) > 1
    out = {
        "description": "Complex numbers use [real, imaginary]. R=I_a+I_ct. Gap=plus-minus. Y=H*y_h. Plus ray is in the upper homotopy class via x_r+6i (above interior branch points near 2.29+1.23i and 2.85+0.31i).",
        "shot": shot,
        "method": "mpmath dps=48, p=28 at Y=6. Compact DOP853 to z=0, 16 and 32 minimum steps. Raw p=36 check through Y=24.",
        "cut_at_b_h_equal_b": matched,
        "UV": limits,
        "arg_c_r": float(np.angle(c)),
        "predicted_scaled_gap": as_pair(predicted),
        "UV_sources_in_real_metric_frame": {
            NAMES[s]: as_pair(source(rays[s]["UV"], s)*np.exp(1j*LM*np.angle(c)))
            for s in (-1, 0, 1)
        },
        "predicted_scaled_abs_gap": float(abs(predicted)),
        "source_gap_limit_abs": float(abs(source(rays[1]["UV"], 1) - source(rays[-1]["UV"], -1))),
        "rows": rows,
        "max_R_step_change": float(step_error),
        "max_R_UV_difference_from_reference": max_UV,
        "max_R_raw_difference": max_raw,
        "raw_checks": comparisons,
    }
    Path(__file__).with_name("data_two_legs.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine-shot", action="store_true",
                        help="only reconstruct the two shooting inputs from data_ode_models.json")
    if parser.parse_args().refine_shot:
        refine_shot()
    else:
        main()
