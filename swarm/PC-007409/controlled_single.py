"""Controlled single-droplet PDE experiments:
1. Drift speed v(R) vs sharp-interface prediction D22 * Pe(theta) / R.
2. Shape deformation (aspect ratio) vs R.
3. Breakup threshold R_c, breakup time tau_break(A) (hence B(A)), and daughter-size fraction z = A1/A.
"""
import sys, json, time
import numpy as np
import os
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from nrch2d import NRCH2D
from droplets import segment_periodic, make_circular_droplet
from sharp_interface import circle_peclet, circle_rc, GAMMA


def run_single_droplet(R, D22, D_tilde, L=160.0, dx=1.0, dt=0.25, T_max=8000.0,
                       dt_check=50.0, seed=0, aspect_init=1.0, eps_m2=0.02):
    """Place a single circular (or m=2-perturbed) droplet in a periodic LxL box and evolve."""
    N = int(round(L / dx))
    dx = L / N
    sol = NRCH2D(N, N, L, L, D22=D22, D_tilde=D_tilde, dt=dt)
    rng = np.random.default_rng(seed)
    xs = (np.arange(N) + 0.5) * dx
    ys = (np.arange(N) + 0.5) * dx
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    ddx = ((X - 0.5 * L + 0.5 * L) % L) - 0.5 * L
    ddy = ((Y - 0.5 * L + 0.5 * L) % L) - 0.5 * L
    # Optional elliptical deformation + tiny m=2 noise
    ang = rng.uniform(0, 2.0 * np.pi)
    if aspect_init != 1.0:
        r = np.hypot(ddx / np.sqrt(aspect_init), ddy * np.sqrt(aspect_init))
    else:
        r = np.hypot(ddx, ddy)
    theta_p = np.arctan2(ddy, ddx)
    r_eff = r - eps_m2 * R * np.cos(2.0 * (theta_p - ang))
    amp = np.sqrt(max(0.3, 1.0 - (D_tilde ** 2) / D22))
    phi = amp * np.tanh((R - r_eff) / 1.4)
    # Small bulk noise (seed-dependent) so symmetric shapes break symmetry naturally
    phi += 0.01 * rng.uniform(-1.0, 1.0, (N, N))
    # Initialize psi in steady bulk + dipole kick along +x to set drift
    psi = (D_tilde / D22) * phi - 0.25 * ddx / max(R, 1.0) * np.exp(-0.5 * (r / (1.5 * max(R, 2.0))) ** 2)
    psi -= psi.mean()

    steps_chk = int(round(dt_check / dt))
    n_chk = int(round(T_max / dt_check))
    t = 0.0
    prev_x, prev_y = None, None
    speeds, aspects, areas = [], [], []
    broke = False
    dissolved = False
    t_break = None
    daughters = None
    # Track m=2 elongation ratio early vs late
    for k in range(1, n_chk + 1):
        phi, psi = sol.run(phi, psi, steps_chk)
        t += dt_check
        _, props = segment_periodic(phi, dx, dx, thresh=0.0, min_area=4.0)
        if len(props) == 0:
            dissolved = True
            break
        if len(props) >= 2:
            broke = True
            t_break = t
            # Daughter area fractions (sorted descending)
            as_ = sorted([p["area"] for p in props], reverse=True)
            daughters = [float(a / sum(as_)) for a in as_]
            break
        p0 = props[0]
        areas.append(p0["area"])
        aspects.append(p0["aspect"])
        if prev_x is not None:
            dx_c = ((p0["x"] - prev_x + 0.5 * L) % L) - 0.5 * L
            dy_c = ((p0["y"] - prev_y + 0.5 * L) % L) - 0.5 * L
            speeds.append(float(np.hypot(dx_c, dy_c) / dt_check))
        prev_x, prev_y = p0["x"], p0["y"]

    # Steady speed & aspect (skip first 200 time units transient if enough samples)
    skip = min(len(speeds) // 3, int(round(300.0 / dt_check)))
    v_ss = float(np.mean(speeds[skip:])) if len(speeds) > skip else (float(np.mean(speeds)) if speeds else 0.0)
    v_max = float(np.max(speeds)) if speeds else 0.0
    asp_ss = float(np.mean(aspects[skip:])) if len(aspects) > skip else (float(np.mean(aspects)) if aspects else 0.0)
    A_mean = float(np.mean(areas[:max(1, min(4, len(areas)))])) if areas else float(np.pi * R * R)
    return {
        "R": R, "A_init": A_mean, "d_init": float(np.sqrt(A_mean)),
        "D22": D22, "D_tilde": D_tilde, "L": L, "dx": dx, "dt": dt, "seed": seed,
        "broke": broke, "dissolved": dissolved, "t_break": t_break,
        "daughters": daughters, "v_ss": v_ss, "v_max": v_max, "aspect_ss": asp_ss,
        "aspect_max": float(np.max(aspects)) if aspects else 0.0,
        "n_samples": len(speeds),
    }


def main():
    D22 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.10
    D_tilde = float(sys.argv[2]) if len(sys.argv) > 2 else -0.18
    L = float(sys.argv[3]) if len(sys.argv) > 3 else 160.0
    dx = float(sys.argv[4]) if len(sys.argv) > 4 else 1.25
    th = -(D_tilde / D22) ** 2
    pe = circle_peclet(th)
    rc2 = circle_rc(th, 2) * (GAMMA / D22)
    print(f"=== Controlled single-droplet sweep: D22={D22}, D_tilde={D_tilde}, theta={th:.3f}, Pe_si={pe:.3f}, Rc2_si={rc2:.2f} ===")
    print(f"{'R':>5} {'A0':>7} {'v_ss':>8} {'v_si':>8} {'ratio':>6} {'asp':>5} {'broke':>6} {'t_brk':>7} {'daughters'}")
    results = []
    for R in [3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 18.0, 22.0, 28.0]:
        # Run 1 seed for intact/speed, 3 seeds if it breaks to get mean/std of t_break
        res = run_single_droplet(R, D22, D_tilde, L=L, dx=dx, dt=0.25, T_max=4000.0, dt_check=25.0, seed=0)
        results.append(res)
        v_si = D22 * pe / R
        print(f"{R:5.1f} {res['A_init']:7.1f} {res['v_ss']:8.4f} {v_si:8.4f} {res['v_ss']/v_si if v_si>0 else 0:6.3f} "
              f"{res['aspect_ss']:5.2f} {str(res['broke']):>6} {str(res['t_break']):>7} {res['daughters']}")
        if res["broke"]:
            for sd in [1, 2]:
                r2 = run_single_droplet(R, D22, D_tilde, L=L, dx=dx, dt=0.25, T_max=4000.0, dt_check=25.0, seed=sd)
                results.append(r2)
                print(f"  s={sd} {r2['A_init']:6.1f} {r2['v_ss']:8.4f} {'':8s} {'':6s} "
                      f"{r2['aspect_ss']:5.2f} {str(r2['broke']):>6} {str(r2['t_break']):>7} {r2['daughters']}")
    out_path = f"single_D22_{D22:.2f}_Dt_{abs(D_tilde):.3f}.json"
    json.dump(results, open(out_path, "w"), indent=2)
    print("Saved:", out_path)


if __name__ == "__main__":
    main()
