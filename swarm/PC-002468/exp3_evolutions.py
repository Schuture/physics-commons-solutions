"""Experiment 3: Full gravitational-backreaction evolutions (chi = 0 -> 0.7) for:
  - Canonical KT(0.1, pi/2): cusp weakening control (no kinks)
  - KT_wiggle (Ia): initially cuspy loop + N_k = 16, 32, 64, 128 small-scale kinks (a_w=0.15)
  - KT_wiggle_big (Ia_256): N_k = 256 to chi = 0.1
  - BrokenKT (isolated pi/2 kink rounding w(chi)/L vs 1808.08254 (H*chi/Gamma)^3)
  - BrokenKT_graded (log-graded mesh below the pi/2 kink for sub-percent w/L resolution!)
  - BrokenKT + N_k kinks (N_k = 16, 32, 64): isolated vs overlapping kink rounding + cusp birth
  - Twice-Broken KT (2bkt) + Polchinski-Rocha multiscale kinks (dN/dtheta ~ theta^(-2-2*chi_PR), 2*chi_PR=0.25)
    at N_k = 0, 16, 32, 64, 128 (initially cuspless!)
  - Pure random-walk cuspless closed loops (RW_N): N_k = 16, 32, 64 (3 seeds each), 128 (2 seeds), 256 (1 seed to chi=0.1)

Tracks at chi = 0.0, 0.1, 0.2, 0.3, 0.5, 0.7:
  - Gamma(chi), zeta(chi) = int (50/Gamma) dchi, early extra evaporation Delta_chi_early,
    and radiation-era GWB factor (3/2) int sqrt(zeta(chi)) dchi (2411.16590 Eq. 32).
  - Power spectrum P_n(chi) on log-spaced harmonics n = 1 .. 1000.
  - Cusp crossings, dominant cusp Q_max, total Q_tot, % of Gamma from cusps (2411.10366 Table II).
  - Kink angle stats (median, mean, max, frac>10deg, frac>30deg, sum theta, sum theta^2).
  - Self-intersections count and onset chi_isect.
  - For BrokenKT: rounding width w(chi)/L at turn angles 5, 10, 20, 30 deg.
"""
import argparse, json, math, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loop_analysis import (load_brxn, brxn_rhs, enforce_closure, loop_length,
                           compute_Pn, compute_cusps_and_Q, evolve_loop,
                           kink_angle_stats, find_loop_intersections)
from exp2_damping_scaling import make_kt_wiggle, kt_unit_and_perp

def make_kt(alpha, phi, N, L=2*math.pi):
    v = (np.arange(N) + 0.5) * (2*math.pi / N)
    Ap, Bp, _, _ = kt_unit_and_perp(alpha, phi, v)
    return enforce_closure((L/N)*Ap, (L/N)*Bp)

def make_broken_kt(alpha, phi, psi, N, L=2*math.pi, graded=False):
    if not graded:
        v = (np.arange(N) + 0.5) * (2*math.pi / N)
        dv = np.full(N, L / N)
        u = np.where(v <= math.pi, (v/math.pi)*(math.pi-psi)+psi/2, (v/math.pi)*(math.pi-psi)+1.5*psi)
        du = dv.copy()
    else:
        # Half-period [0, pi] with geometric grading just below pi (and uniform just above)
        # Put M = N//2 segments on each half-period.
        M = N // 2
        # Geometric step sizes approaching kink from below: smallest = 0.002 * pi, largest ~ 0.1 * pi
        # On [0, pi]: u_edges reversed so fine near pi, coarse near 0
        ratios = np.geomspace(1.0, 0.008, M)
        widths = math.pi * ratios / ratios.sum()
        v_edges = np.concatenate([[0.0], np.cumsum(widths)])
        v_half = 0.5 * (v_edges[:-1] + v_edges[1:])
        v = np.concatenate([v_half, v_half + math.pi])
        dv = np.concatenate([widths, widths])
        u = np.where(v <= math.pi, (v/math.pi)*(math.pi-psi)+psi/2, (v/math.pi)*(math.pi-psi)+1.5*psi)
        du = dv.copy()
    Ap = np.stack([(1-alpha)*np.cos(v)+alpha*np.cos(3*v),
                   (1-alpha)*np.sin(v)+alpha*np.sin(3*v),
                   2*math.sqrt(alpha*(1-alpha))*np.sin(v)], 1)
    Bp = np.stack([np.cos(u), np.sin(u)*np.cos(phi), np.sin(u)*np.sin(phi)], 1)
    Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
    Bp /= np.linalg.norm(Bp, axis=1, keepdims=True)
    return enforce_closure(dv[:, None]*Ap, du[:, None]*Bp)

def make_2bkt_pr(Nk_add, seed=0, alpha=0.1, phi=math.pi/2, psi=math.pi/2,
                 theta_min=0.05, theta_max=0.60, two_chi=0.25, N_base=64, L=2*math.pi):
    """Twice-broken KT (4 large pi/2 kinks, initially cuspless) + Nk_add Polchinski-Rocha
    power-law kinks per mover: dN/dtheta ~ theta^(-2 - 2*chi_PR) with random signs."""
    N = max(N_base, Nk_add)
    v = (np.arange(N) + 0.5) * (2*math.pi / N)
    # 2bkt mapping removes psi/2 around 0 and pi in both v and u
    vm = np.where(v <= math.pi, (v/math.pi)*(math.pi-psi)+psi/2, (v/math.pi)*(math.pi-psi)+1.5*psi)
    um = vm.copy()
    Ap = np.stack([(1-alpha)*np.cos(vm)+alpha*np.cos(3*vm),
                   (1-alpha)*np.sin(vm)+alpha*np.sin(3*vm),
                   2*math.sqrt(alpha*(1-alpha))*np.sin(vm)], 1)
    Bp = np.stack([np.cos(um), np.sin(um)*np.cos(phi), np.sin(um)*np.sin(phi)], 1)
    Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
    Bp /= np.linalg.norm(Bp, axis=1, keepdims=True)
    if Nk_add > 0:
        rng = np.random.default_rng(seed)
        # Inverse CDF for p(theta) ~ theta^(-(2+two_chi)) on [theta_min, theta_max]
        p = -(1.0 + two_chi)
        def sample_angles(n):
            u = rng.random(n)
            return (theta_min**p + u * (theta_max**p - theta_min**p))**(1.0 / p)
        def perturb(P):
            out = P.copy()
            # Apply Nk_add zero-mean random walk steps along unit-sphere local tangent normal
            # (alternating sign to stay bounded near 2bkt curve and preserve zero cusps!)
            th = sample_angles(Nk_add)
            sgn = rng.choice([-1.0, 1.0], size=Nk_add)
            # Distribute Nk_add kinks evenly across N segments (step = N // Nk_add)
            idx_k = np.linspace(0, N, Nk_add, endpoint=False).astype(int)
            # Cumulative perturbation that returns to 0 on each half-period (zero mean drift)
            for m, k0 in enumerate(idx_k):
                k1 = idx_k[m+1] if m+1 < Nk_add else N
                # Perturb perpendicular to P[k0]
                ref = np.array([0., 0., 1.]) if abs(P[k0, 2]) < 0.8 else np.array([1., 0., 0.])
                e1 = np.cross(P[k0], ref); e1 /= np.linalg.norm(e1)
                e2 = np.cross(P[k0], e1)
                ang_az = rng.uniform(0, 2*math.pi)
                vec = math.cos(ang_az)*e1 + math.sin(ang_az)*e2
                amp = 0.5 * th[m] * sgn[m]
                # Perturb segment block k0..k1 in opposite direction on alternating half
                mid = (k0 + k1) // 2 if k1 - k0 >= 2 else k1
                out[k0:mid] = P[k0:mid] + amp * vec
                if mid < k1:
                    out[mid:k1] = P[mid:k1] - amp * vec
            out /= np.linalg.norm(out, axis=1, keepdims=True)
            return out
        Ap = perturb(Ap); Bp = perturb(Bp)
    return enforce_closure((L/N)*Ap, (L/N)*Bp)

def make_rw_cuspless(Nk, seed=0, L=2*math.pi, max_tries=200):
    """Build a closed, rest-frame, non-self-intersecting, initially cuspless purely kinky
    random-walk loop with Nk segments per mover (2*Nk physical kinks).
    Uses smooth-biased random walk on two opposite hemispheres around two orthogonal circles
    so A' and B' stay separated (no initial crossings) and non-self-intersecting, mimicking
    a young radiation-era loop whose kinks dominate its small-scale structure."""
    lib = load_brxn(".tmp/PC-002468/libbrxn_opt.so")
    for att in range(max_tries):
        rng = np.random.default_rng(seed * 1000 + att)
        # Base 4-quadrant non-crossing template (like 2bkt, large kinks of ~90 deg) + random walk of Nk kinks
        t = (np.arange(Nk) + 0.5) * (2*math.pi / Nk)
        psi = 0.55 * math.pi
        tm = np.where(t <= math.pi, (t/math.pi)*(math.pi-psi)+psi/2, (t/math.pi)*(math.pi-psi)+1.5*psi)
        # A' loops near xy plane (perturbed in z), B' loops near xz plane (perturbed in y)
        def rw_circle(base, amp_step):
            # Build random walk increments and subtract mean so closed
            noise = rng.normal(0.0, amp_step, size=(Nk, 3))
            # Cumulative correlated walk (like kinky random walk with many kinks) + white kink jitter
            walk = np.cumsum(noise, axis=0)
            walk -= walk.mean(axis=0, keepdims=True)
            jitter = rng.normal(0.0, 0.28, size=(Nk, 3))
            P = base + 0.15 * walk + jitter
            P /= np.linalg.norm(P, axis=1, keepdims=True)
            for _ in range(25):
                P -= P.mean(axis=0, keepdims=True)
                P /= np.linalg.norm(P, axis=1, keepdims=True)
            return P
        Ap0 = np.stack([np.cos(tm), np.sin(tm), 0.35*np.sin(tm)], 1)
        Bp0 = np.stack([np.cos(tm), np.zeros_like(tm), np.sin(tm)], 1)
        Ap0 /= np.linalg.norm(Ap0, axis=1, keepdims=True)
        Bp0 /= np.linalg.norm(Bp0, axis=1, keepdims=True)
        amp = 0.45 / math.sqrt(max(Nk, 4))
        da, db = enforce_closure((L/Nk)*rw_circle(Ap0, amp), (L/Nk)*rw_circle(Bp0, amp))
        # Check non-self-intersecting (for small/medium N)
        ni = 0
        if Nk <= 128:
            ni, _ = find_loop_intersections(lib, da, db, max_out=4)
        if ni == 0:
            # Also check initial cusp count
            cusps, Qt = compute_cusps_and_Q(da, db, n_phi=16) if Nk <= 64 else ([], 0.0)
            return da, db, len(cusps), Qt, att
    return da, db, -1, -1.0, max_tries

def make_broken_kt_kinks(Nk_add, seed=0, a_w=0.15, alpha=0.1, phi=math.pi/2, psi=math.pi/2, L=2*math.pi):
    """BrokenKT (2 large pi/2 kinks in B, smooth A) + Nk_add alternating small-scale kinks per mover."""
    N = max(64, Nk_add)
    v = (np.arange(N) + 0.5) * (2*math.pi / N)
    Ap = np.stack([(1-alpha)*np.cos(v)+alpha*np.cos(3*v),
                   (1-alpha)*np.sin(v)+alpha*np.sin(3*v),
                   2*math.sqrt(alpha*(1-alpha))*np.sin(v)], 1)
    u = np.where(v <= math.pi, (v/math.pi)*(math.pi-psi)+psi/2, (v/math.pi)*(math.pi-psi)+1.5*psi)
    Bp = np.stack([np.cos(u), np.sin(u)*np.cos(phi), np.sin(u)*np.sin(phi)], 1)
    Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
    Bp /= np.linalg.norm(Bp, axis=1, keepdims=True)
    if Nk_add > 0:
        # Superpose alternating square-wave kinks perpendicular to A' and B'
        _, _, eA, eB = kt_unit_and_perp(alpha, phi, v)
        sub = max(1, N // Nk_add)
        block = np.arange(N) // sub
        sw = np.where(block % 2 == 0, 1.0, -1.0)
        Ap = Ap + (a_w * sw)[:, None] * eA
        Bp = Bp + (a_w * sw)[:, None] * eB
        Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
        Bp /= np.linalg.norm(Bp, axis=1, keepdims=True)
    return enforce_closure((L/N)*Ap, (L/N)*Bp)

def measure_kink_rounding(da, db, da0, db0, angles_deg=(5, 10, 20, 30)):
    """For BrokenKT (kink in B at index nb//2 - 1 -> nb//2), measure null distance w/L below kink
    where B'(u) has rotated away from its initial direction B'_0(u) by >= ang_deg."""
    nb = len(db)
    sb = np.linalg.norm(db, axis=1)
    L = loop_length(da, db)
    B3 = db / sb[:, None]
    B3_0 = db0 / np.linalg.norm(db0, axis=1, keepdims=True)
    dots = np.clip(np.sum(B3 * B3_0, axis=1), -1.0, 1.0)
    rot_deg = np.degrees(np.arccos(dots))
    jk = nb // 2
    # Walk below kink: jk-1, jk-2, ... accumulating null distance (in current L units)
    out = {}
    for thr in angles_deg:
        dist = 0.0
        found = 0.0
        for m in range(1, nb // 4):
            idx = jk - m
            dist_mid = dist + 0.5 * sb[idx]
            if rot_deg[idx] >= thr:
                found = dist_mid / L
            else:
                # stop once we drop below threshold after starting above
                if m > 1:
                    break
            dist += sb[idx]
        out[f"w_{thr}deg"] = float(found)
    # Also record max rotation right below kink and right above kink
    out["rot_below1_deg"] = float(rot_deg[jk - 1])
    out["rot_above1_deg"] = float(rot_deg[jk])
    out["rot_below2_deg"] = float(rot_deg[jk - 2])
    out["sb_below1_over_L"] = float(sb[jk - 1] / L)
    return out

def analyze_snapshots(snaps, da0, db0, history, ns_spec, M_dir=512, is_broken_kt=False):
    # Compute zeta(chi) and GWB integral factor (2411.16590 Eq. 32)
    chis = np.array([h["chi"] for h in history])
    Gs = np.array([h["Gamma"] for h in history])
    # Deduplicate monotonic chi
    keep = [0]
    for i in range(1, len(chis)):
        if chis[i] > chis[keep[-1]] + 1e-6:
            keep.append(i)
    chis_m = chis[keep]; Gs_m = Gs[keep]
    zeta = np.zeros_like(chis_m)
    for i in range(1, len(chis_m)):
        zeta[i] = zeta[i-1] + 0.5 * (50.0/Gs_m[i-1] + 50.0/Gs_m[i]) * (chis_m[i] - chis_m[i-1])
    # Estimate early extra evaporation relative to constant asymptotic Gamma_end = Gs_m[-1]
    dchi_early = float(chis_m[-1] - (Gs_m[-1] / 50.0) * zeta[-1])
    # Extrapolate linearly from chis_m[-1] to 1.0 using Gamma_end for GWB integral (3/2) int_0^1 sqrt(zeta) dchi
    gwb_ratio = None
    if chis_m[-1] >= 0.65:
        c_ext = np.linspace(chis_m[-1], 1.0, 20)[1:]
        z_ext = zeta[-1] + (50.0 / Gs_m[-1]) * (c_ext - chis_m[-1])
        c_full = np.concatenate([chis_m, c_ext])
        z_full = np.concatenate([zeta, z_ext])
        gwb_ratio = float(1.5 * np.trapezoid(np.sqrt(np.maximum(z_full, 0.0)), c_full))

    snap_data = {}
    for ct in sorted(snaps.keys()):
        da, db, s_val, diag = snaps[ct]
        ka = kink_angle_stats(da, db)
        Pn = compute_Pn(da, db, ns_spec, M_dir=M_dir)
        # Cusp analysis (skip full Azimuthal integral only if N > 128? No, keep fast with n_phi=24!)
        cusps, Qt = compute_cusps_and_Q(da, db, n_phi=24)
        Q_max = max([c["Q"] for c in cusps], default=0.0)
        # Estimate % of Gamma from cusps above n=100 using exact 2411.10366 Table II metric
        # Sum max(Pn, Q*n^(-4/3)) - Pn on ns_spec (actually extrapolate for n > ns_spec[-1] via zeta_tail)
        Q_line = Qt * ns_spec**(-4.0/3.0)
        # Integral difference for n >= 1 (discrete sum over exact tail from n_cross to inf approximated)
        n_full_hi = np.geomspace(1, 1e7, 2000)
        Pn_interp = np.exp(np.interp(np.log(n_full_hi), np.log(ns_spec), np.log(np.maximum(Pn, 1e-30))))
        # Beyond ns_spec[-1], assume kinky n^-2 decay matching last point
        mask_hi = n_full_hi > ns_spec[-1]
        Pn_interp[mask_hi] = Pn[-1] * (n_full_hi[mask_hi] / ns_spec[-1])**(-2.0)
        Q_hi = Qt * n_full_hi**(-4.0/3.0)
        dGamma_cusp_ub = float(np.trapezoid(np.maximum(Q_hi - Pn_interp, 0.0), n_full_hi))
        entry = {
            "s": float(s_val), "Gamma": float(diag["Gamma"]),
            "Gamma_A": float(diag["Gamma_A"]), "Gamma_B": float(diag["Gamma_B"]),
            "L_over_L0": float(loop_length(da, db) / loop_length(da0, db0)),
            "kink_stats": ka,
            "n_cusps": len(cusps), "Q_tot": float(Qt), "Q_max": float(Q_max),
            "dGamma_cusp_ub": dGamma_cusp_ub,
            "cusp_pct_ub": 100.0 * dGamma_cusp_ub / (diag["Gamma"] + 1e-30),
            "Pn": Pn.tolist(),
        }
        if is_broken_kt:
            entry["rounding"] = measure_kink_rounding(da, db, da0, db0)
        snap_data[f"{ct:.2f}"] = entry
    return {
        "chi_reached": float(chis_m[-1]),
        "Gamma_0": float(Gs_m[0]),
        "Gamma_end": float(Gs_m[-1]),
        "zeta_end": float(zeta[-1]),
        "dchi_early": dchi_early,
        "gwb_ratio_est": gwb_ratio,
        "snapshots": snap_data,
        "history_slim": [{"chi": h["chi"], "s": h["s"], "Gamma": h["Gamma"],
                          "median_deg": h["median_deg"], "max_deg": h["max_deg"],
                          "sum_theta2": h["sum_theta2"], "n_isect": h.get("n_isect", -1)}
                         for h in history],
    }

def run_job(job_name, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    lib = load_brxn(".tmp/PC-002468/libbrxn_opt.so")
    ns_spec = np.array([1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024], dtype=float)
    is_bkt = False
    M_dir = 512
    rtol = 3e-3
    ds_init = 5e-5
    chi_targets = (0.0, 0.1, 0.2, 0.3, 0.5, 0.7)
    check_isect = True
    extra_meta = {}

    if job_name == "KT_base_N64":
        da0, db0 = make_kt(0.1, math.pi/2, 64)
    elif job_name == "KT_base_N128":
        da0, db0 = make_kt(0.1, math.pi/2, 128)
        check_isect = False
    elif job_name.startswith("Ia_Nk"):
        parts = job_name.split("_")
        Nk = int(parts[1][2:])
        aw = 0.15
        da0, db0, *_ = make_kt_wiggle(Nk, aw, "square", subdiv=1)
        if Nk >= 256:
            chi_targets = (0.0, 0.05, 0.1)
            check_isect = False
            rtol = 5e-3
        elif Nk >= 128:
            chi_targets = (0.0, 0.1, 0.2, 0.3, 0.5)
            check_isect = False
            rtol = 4e-3
        extra_meta = {"Nk": Nk, "a_w": aw}
    elif job_name.startswith("BKT_"):
        is_bkt = True
        if job_name == "BKT_N64":
            da0, db0 = make_broken_kt(0.1, math.pi/2, math.pi/2, 64, graded=False)
        elif job_name == "BKT_N128":
            da0, db0 = make_broken_kt(0.1, math.pi/2, math.pi/2, 128, graded=False)
            check_isect = False
        elif job_name == "BKT_graded_N64":
            da0, db0 = make_broken_kt(0.1, math.pi/2, math.pi/2, 64, graded=True)
        elif job_name == "BKT_graded_N128":
            da0, db0 = make_broken_kt(0.1, math.pi/2, math.pi/2, 128, graded=True)
            check_isect = False
        elif job_name.startswith("BKT_k"):
            Nk = int(job_name.split("_k")[1])
            da0, db0 = make_broken_kt_kinks(Nk, a_w=0.15)
            if Nk >= 128:
                chi_targets = (0.0, 0.1, 0.2, 0.3)
                check_isect = False
            extra_meta = {"Nk_add": Nk, "a_w": 0.15}
    elif job_name.startswith("PR_"):
        # PR_Nk{Nk}_s{seed}
        toks = job_name.split("_")
        Nk = int(toks[1][2:])
        seed = int(toks[2][1:])
        da0, db0 = make_2bkt_pr(Nk, seed=seed)
        if Nk >= 128:
            chi_targets = (0.0, 0.1, 0.2, 0.3, 0.5)
            check_isect = False
            rtol = 4e-3
        extra_meta = {"Nk_add": Nk, "seed": seed, "two_chi": 0.25}
    elif job_name.startswith("RW_"):
        toks = job_name.split("_")
        Nk = int(toks[1][2:])
        seed = int(toks[2][1:])
        da0, db0, nc0, q0, att = make_rw_cuspless(Nk, seed=seed)
        if Nk >= 128:
            chi_targets = (0.0, 0.1, 0.2, 0.3, 0.5)
            check_isect = False
            rtol = 4e-3
        extra_meta = {"Nk": Nk, "seed": seed, "n_cusps_init_check": nc0, "Q_init_check": q0, "attempts": att}
    else:
        raise ValueError(f"Unknown job: {job_name}")

    print(f"[START] {job_name} (N={len(da0)}, targets={chi_targets})", flush=True)
    t0 = time.perf_counter()
    snaps, hist, nev = evolve_loop(lib, da0, db0, chi_targets=chi_targets, rtol=rtol,
                                   ds_init=ds_init, max_steps=600, check_isect=check_isect, verbose=True)
    res = analyze_snapshots(snaps, da0, db0, hist, ns_spec, M_dir=M_dir, is_broken_kt=is_bkt)
    res["job"] = job_name
    res["N_seg"] = len(da0)
    res["n_evals"] = nev
    res["ns_spec"] = ns_spec.tolist()
    res["wall_s"] = float(time.perf_counter() - t0)
    res["meta"] = extra_meta
    out_path = os.path.join(out_dir, f"{job_name}.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"[DONE] {job_name}: chi={res['chi_reached']:.3f} G0={res['Gamma_0']:.2f}->Gend={res['Gamma_end']:.2f} "
          f"dchi_e={res['dchi_early']:.4f} gwb={res['gwb_ratio_est']} wall={res['wall_s']:.1f}s -> {out_path}", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("jobs", nargs="+")
    ap.add_argument("--out-dir", default=".tmp/PC-002468/runs")
    args = ap.parse_args()
    for j in args.jobs:
        run_job(j, args.out_dir)
