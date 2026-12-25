#!/usr/bin/env python3
"""
Numerical geometric & singularity-complexity probe of explicit 3D finite-horizon
no-corner dispersing billiards on T^3 from Nandori & Toth (arXiv:2612.15017v1, Table 1).

Single CPU core, deterministic seeds.
Computes:
  1. Exact pairwise minimum obstacle separation tau_min and principal curvatures K_min, K_max.
  2. Trajectory statistics (20000 collisions): observed tau_min/tau_max/tau_mean,
     SRB entropy/Lyapunov sum chi_SRB = E[log det(I + tau B^+)], min/p1/median 1-step
     p-metric expansion, and max number of other balls passing within 1e-3 / 1e-2 of
     a free-flight segment (near-simultaneous grazing indicator).
  3. Local singularity cutting of 2D cone-unstable disks W in M^4 under T^n (n = 1..4),
     which by billiard time-reversal (q,p) -> (q,-p) equals cutting of 2D cone-stable
     disks under T^{-n}. Measures itinerary count K_{W,n} and Crofton-corrected perimeter
     Per(D_{W_i}) / delta across shrinking disk radii delta = 0.02, 0.005, 0.001, 0.0002
     and grid refinement grid_n = 41, 81, 121.
  4. Nested half-space cut width sum test in B_1(0) subset R^2 (obstruction O5).
"""
import itertools
import json
import math
import sys
import time
import numpy as np

def table_7balls():
    centers = [
        (0.0, 0.0, 0.0),
        (0.209, 0.483, 0.509), (0.483, 0.509, 0.209), (0.509, 0.209, 0.483),
        (0.494, 0.800, 0.514), (0.800, 0.514, 0.494), (0.514, 0.494, 0.800),
    ]
    radii = [2499/5000] + [1017/5000]*3 + [2069/10000]*3
    return np.array(centers, dtype=np.float64), np.array(radii, dtype=np.float64)

def table_8equal():
    raw = [
        (232, 1987, 1161), (1601, 1610, 131), (566, 966, 527), (601, 1962, 164),
        (1569, 607, 493), (1217, 582, 1493), (1247, 1579, 1131), (214, 991, 1527),
    ]
    centers = np.array(raw, dtype=np.float64) / 2000.0
    radii = np.full(len(raw), 33.0/125.0, dtype=np.float64)
    return centers, radii

def min_separation(centers, radii):
    K = len(radii)
    shifts = np.array(list(itertools.product([-1, 0, 1], repeat=3)), dtype=np.float64)
    dmin = 1e9
    pair = None
    for i in range(K):
        for j in range(K):
            for s in shifts:
                if i == j and np.all(s == 0):
                    continue
                dist = float(np.linalg.norm(centers[j] + s - centers[i]) - (radii[i] + radii[j]))
                if dist < dmin:
                    dmin = dist
                    pair = (i, j, [int(x) for x in s])
    return dmin, pair

def build_ball_copies(centers, radii, box_r):
    rng = range(-box_r, box_r + 1)
    shifts = np.array(list(itertools.product(rng, repeat=3)), dtype=np.float64)
    C_list, R_list, J_list, S_list = [], [], [], []
    for j in range(len(radii)):
        C_list.append(centers[j][None, :] + shifts)
        R_list.append(np.full(len(shifts), radii[j]))
        J_list.append(np.full(len(shifts), j, dtype=np.int64))
        S_list.append(shifts.astype(np.int64))
    return (np.vstack(C_list), np.concatenate(R_list),
            np.concatenate(J_list), np.vstack(S_list))

def next_collision_one(q, p, C_all, R_all, R2_all, J_all, S_all,
                       C_big=None, R_big=None, R2_big=None, J_big=None, S_big=None):
    d = C_all - q[None, :]
    b = d @ p
    dist2 = np.einsum("ij,ij->i", d, d)
    disc = b * b - (dist2 - R2_all)
    ok = (b > 1e-11) & (disc >= 0.0)
    if np.any(ok):
        ts = b[ok] - np.sqrt(disc[ok])
        pos = ts > 1e-11
        if np.any(pos):
            idx_ok = np.flatnonzero(ok)[pos]
            t_pos = ts[pos]
            m = int(np.argmin(t_pos))
            t_hit = float(t_pos[m])
            k = int(idx_ok[m])
            q_abs = q + t_hit * p
            n_new = (q_abs - C_all[k]) / R_all[k]
            cos_phi = max(0.0, float(-np.dot(p, n_new)))
            p_new = p + 2.0 * cos_phi * n_new
            p_new /= np.linalg.norm(p_new)
            near3 = int(np.sum((b > 1e-9) & (b < t_hit - 1e-9) & (dist2 - b * b < (R_all + 1e-3)**2)))
            near2 = int(np.sum((b > 1e-9) & (b < t_hit - 1e-9) & (dist2 - b * b < (R_all + 1e-2)**2)))
            return (t_hit, q_abs % 1.0, n_new, p_new, int(J_all[k]),
                    tuple(int(x) for x in S_all[k]), cos_phi, near3, near2, False)
    if C_big is not None:
        res = next_collision_one(q, p, C_big, R_big, R2_big, J_big, S_big)
        if res is not None:
            return res[:-1] + (True,)
    return None

def orthonormal_basis_perp(p):
    a = np.array([1.0, 0.0, 0.0]) if abs(p[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = a - np.dot(a, p) * p
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(p, e1)
    return e1, e2

def collision_operator_theta(p_out, n, radius, E_out):
    cos_phi = max(float(np.dot(p_out, n)), 1e-12)
    VU = E_out - np.outer(p_out, (n @ E_out) / cos_phi)
    return (2.0 * cos_phi / radius) * (VU.T @ VU)

def simulate_orbit(name, centers, radii, n_steps=20000, seed=42):
    rng = np.random.default_rng(seed)
    tau_min, pair = min_separation(centers, radii)
    K_min = float(1.0 / np.max(radii))
    K_max = float(1.0 / np.min(radii))
    C2, R2v, J2, S2 = build_ball_copies(centers, radii, 2)
    C4, R4v, J4, S4 = build_ball_copies(centers, radii, 4)
    R2sq, R4sq = R2v * R2v, R4v * R4v

    n0 = rng.normal(size=3); n0 /= np.linalg.norm(n0)
    q = (centers[0] + radii[0] * n0) % 1.0
    p = rng.normal(size=3); p /= np.linalg.norm(p)
    if np.dot(p, n0) < 0: p = -p
    _, q, n, p, j, _, _, _, _, _ = next_collision_one(q, p, C2, R2v, R2sq, J2, S2, C4, R4v, R4sq, J4, S4)
    E = np.column_stack(orthonormal_basis_perp(p))
    B_plus = np.eye(2) * K_min

    taus = np.empty(n_steps)
    cos_phis = np.empty(n_steps)
    log_det = np.empty(n_steps)
    lam_min = np.empty(n_steps)
    near3_max = 0
    near2_max = 0
    big_fallback = 0
    warmup = 200
    for step in range(n_steps + warmup):
        res = next_collision_one(q, p, C2, R2v, R2sq, J2, S2, C4, R4v, R4sq, J4, S4)
        if res is None:
            raise RuntimeError(f"Escaped box_r=4 in {name}")
        t_hit, q_new, n_new, p_new, j_new, _, c_new, nn3, nn2, used_big = res
        if used_big: big_fallback += 1
        M = np.eye(2) + t_hit * B_plus
        eig_M = np.linalg.eigvalsh(M)
        B_minus = np.linalg.solve(M, B_plus)
        E_new = E - 2.0 * np.outer(n_new, n_new @ E)
        Q_mat, _ = np.linalg.qr(E_new)
        R = Q_mat.T @ E_new
        B_plus_new = R @ B_minus @ R.T + collision_operator_theta(p_new, n_new, radii[j_new], Q_mat)
        B_plus_new = 0.5 * (B_plus_new + B_plus_new.T)
        if step >= warmup:
            k = step - warmup
            taus[k] = t_hit
            cos_phis[k] = c_new
            log_det[k] = math.log(max(float(eig_M[0] * eig_M[1]), 1e-30))
            lam_min[k] = float(eig_M[0])
            near3_max = max(near3_max, nn3)
            near2_max = max(near2_max, nn2)
        q, n, p, j, E, B_plus = q_new, n_new, p_new, j_new, Q_mat, B_plus_new

    lam_opt = 1.0 + 2.0 * tau_min * K_min
    return {
        "name": name,
        "K": len(radii),
        "tau_min_exact": tau_min,
        "tau_min_pair": pair,
        "K_min": K_min,
        "K_max": K_max,
        "tau_min_obs": float(taus.min()),
        "tau_max_obs": float(taus.max()),
        "tau_mean_obs": float(taus.mean()),
        "cos_phi_min_obs": float(cos_phis.min()),
        "chi_SRB_est": float(log_det.mean()),
        "chi_SRB_se": float(log_det.std() / math.sqrt(n_steps)),
        "lam_min_obs_p_metric": float(lam_min.min()),
        "lam_p01_p_metric": float(np.percentile(lam_min, 1)),
        "lam_median_p_metric": float(np.median(lam_min)),
        "optimistic_1step_p_bound": lam_opt,
        "n0_lower_bound_for_lam_gt_16": int(math.ceil(math.log(16.0) / math.log(lam_opt))),
        "near_grazing_1e-3_max": near3_max,
        "near_grazing_1e-2_max": near2_max,
        "fallback_beyond_box2": big_fallback,
        "n_steps": n_steps,
    }

def next_collision_batch(Q, P, C_all, R_all, R2_all, J_all, S_all):
    N = Q.shape[0]
    best_t = np.full(N, 1e9)
    best_k = np.full(N, -1, dtype=np.int64)
    M = len(R_all)
    chunk = 128
    for i0 in range(0, M, chunk):
        Cc = C_all[i0:i0+chunk]
        Rc2 = R2_all[i0:i0+chunk]
        d = Cc[None, :, :] - Q[:, None, :]
        b = np.einsum("nci,ni->nc", d, P)
        dist2 = np.einsum("nci,nci->nc", d, d)
        disc = b * b - (dist2 - Rc2[None, :])
        ok = (b > 1e-11) & (disc >= 0.0)
        ts = np.where(ok, b - np.sqrt(np.maximum(disc, 0.0)), 1e9)
        ts = np.where(ts > 1e-11, ts, 1e9)
        local_min = np.argmin(ts, axis=1)
        local_t = ts[np.arange(N), local_min]
        upd = local_t < best_t
        best_t[upd] = local_t[upd]
        best_k[upd] = i0 + local_min[upd]

    valid = best_k >= 0
    Q_new = np.zeros_like(Q)
    P_new = np.zeros_like(P)
    codes = np.full(N, -1, dtype=np.int64)
    if np.any(valid):
        kv = best_k[valid]
        tv = best_t[valid]
        q_abs = Q[valid] + tv[:, None] * P[valid]
        n_new = (q_abs - C_all[kv]) / R_all[kv][:, None]
        cos_phi = np.maximum(0.0, -np.einsum("ni,ni->n", P[valid], n_new))
        p_new = P[valid] + 2.0 * cos_phi[:, None] * n_new
        p_new /= np.linalg.norm(p_new, axis=1, keepdims=True)
        Q_new[valid] = q_abs % 1.0
        P_new[valid] = p_new
        s = S_all[kv]
        codes[valid] = J_all[kv] + 100*(s[:,0]+10) + 10000*(s[:,1]+10) + 1000000*(s[:,2]+10)
    return Q_new, P_new, codes, valid

def sample_disk_spec(centers, radii, rng, grazing_bias=False):
    K = len(radii)
    j0 = int(rng.integers(0, K))
    n0 = rng.normal(size=3); n0 /= np.linalg.norm(n0)
    if grazing_bias:
        C1, R1, _, _ = build_ball_copies(centers, radii, 1)
        q0 = (centers[j0] + radii[j0] * n0) % 1.0
        d = C1 - q0[None, :]
        dist = np.linalg.norm(d, axis=1)
        cand = np.flatnonzero((dist > radii[j0]*0.5) & (dist < 2.0) & (np.abs(d @ n0) > 0.05))
        if len(cand) > 0:
            k = int(rng.choice(cand))
            v = d[k]
            dv = float(np.linalg.norm(v))
            if dv > R1[k] + 1e-4:
                u = v / dv
                ang = math.asin(min(R1[k] / dv, 0.9999))
                w = np.cross(u, n0)
                if np.linalg.norm(w) < 1e-6:
                    w = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
                w -= np.dot(w, u) * u; w /= np.linalg.norm(w)
                z = np.cross(w, u)
                p0 = math.cos(ang) * u + math.sin(ang) * z
                if np.dot(p0, n0) < 0:
                    p0 = math.cos(ang) * u - math.sin(ang) * z
                if np.dot(p0, n0) >= 0.05:
                    return j0, n0, p0 / np.linalg.norm(p0)
    while True:
        p0 = rng.normal(size=3); p0 /= np.linalg.norm(p0)
        if np.dot(p0, n0) >= 0.35:
            return j0, n0, p0

def eval_unstable_disk_cuts(centers, radii, C_all, R_all, R2_all, J_all, S_all, specs, grid_n, delta, max_n=4):
    """
    Create small 2D diverging (cone-unstable!) disks W on obstacle boundaries:
      p_loc = normalize(p0 + (1/radius_j0) * du)   (positive wavefront curvature B^+ >= K_min > 0).
    Under forward map T^n, this equals time-reversed backward map T^{-n} on a 2D cone-stable disk.
    """
    u_vals = np.linspace(-delta, delta, grid_n)
    h = 2.0 * delta / (grid_n - 1)
    uu, vv = np.meshgrid(u_vals, u_vals, indexing="ij")
    in_disk = (uu * uu + vv * vv) <= delta * delta
    iu_d, iv_d = np.nonzero(in_disk)
    summary = {str(k): {"max_K": 0, "mean_K": 0.0, "max_per_over_delta": 0.0,
                        "mean_per_over_delta": 0.0, "K_list": [], "per_list": []}
               for k in range(1, max_n + 1)}

    for (j0, n0, p0) in specs:
        t1, t2 = orthonormal_basis_perp(n0)
        du = uu[in_disk][:, None] * t1[None, :] + vv[in_disk][:, None] * t2[None, :]
        n_loc = radii[j0] * n0[None, :] + du
        n_loc /= np.linalg.norm(n_loc, axis=1, keepdims=True)
        Q = (centers[j0][None, :] + radii[j0] * n_loc) % 1.0
        # Cone-unstable tilt: diverging front! (v_loc = p0 + K*du_tan, <du, dv> > 0)
        P = p0[None, :] + (1.0 / radii[j0]) * du
        P /= np.linalg.norm(P, axis=1, keepdims=True)
        alive = np.einsum("ni,ni->n", P, n_loc) > 0.02

        N_pts = len(iu_d)
        codes_hist = np.full((N_pts, max_n), -1, dtype=np.int64)
        for step in range(max_n):
            idx = np.flatnonzero(alive)
            if len(idx) == 0:
                break
            Qn, Pn, cd, ok = next_collision_batch(Q[idx], P[idx], C_all, R_all, R2_all, J_all, S_all)
            codes_hist[idx, step] = cd
            alive[idx] = ok
            Q[idx] = Qn
            P[idx] = Pn

        for step in range(1, max_n + 1):
            label_grid = np.full((grid_n, grid_n), -1, dtype=np.int64)
            seen = {}
            nxt = 0
            valid_s = np.all(codes_hist[:, :step] >= 0, axis=1)
            for p_idx in np.flatnonzero(valid_s):
                key = tuple(int(codes_hist[p_idx, s]) for s in range(step))
                lab = seen.get(key)
                if lab is None:
                    lab = nxt
                    seen[key] = nxt
                    nxt += 1
                label_grid[iu_d[p_idx], iv_d[p_idx]] = lab
            K_wn = nxt
            if K_wn == 0:
                max_per = 0.0
            else:
                per = np.zeros(K_wn, dtype=np.float64)
                pad = np.pad(label_grid, 1, constant_values=-1)
                c = pad[1:-1, 1:-1]
                for nb in (pad[:-2, 1:-1], pad[2:, 1:-1], pad[1:-1, :-2], pad[1:-1, 2:]):
                    diff = (c >= 0) & (nb != c)
                    if np.any(diff):
                        per += np.bincount(c[diff], minlength=K_wn)
                # Crofton pi/4 correction (for uncut disk of radius delta, yields ~2*pi)
                max_per = float((math.pi / 4.0) * per.max() * h / delta)
            s = summary[str(step)]
            s["K_list"].append(K_wn)
            s["per_list"].append(round(max_per, 3))
            s["max_K"] = max(s["max_K"], K_wn)
            s["max_per_over_delta"] = max(s["max_per_over_delta"], max_per)

    for step in range(1, max_n + 1):
        s = summary[str(step)]
        s["mean_K"] = float(np.mean(s["K_list"]))
        s["mean_per_over_delta"] = float(np.mean(s["per_list"]))
    return summary

def nested_halfspace_test():
    """Verify obstruction O5: nested half-space cuts of B_1(0) in R^2 can yield sum w_j >> 1."""
    def clip(poly, n, c):
        proj = poly @ n
        out = []
        m = len(poly)
        for i in range(m):
            a, b = poly[i], poly[(i+1) % m]
            da, db = proj[i] - c, proj[(i+1) % m] - c
            if da <= 0:
                out.append(a)
                if db > 0:
                    out.append(a + da / (da - db) * (b - a))
            elif db <= 0:
                out.append(a + da / (da - db) * (b - a))
        return np.array(out) if len(out) >= 3 else np.empty((0, 2))

    ang = np.linspace(0, 2 * math.pi, 1024, endpoint=False)
    base = np.stack([np.cos(ang), np.sin(ang)], axis=1)
    ga = math.pi * (3.0 - math.sqrt(5.0))
    out = {}
    for f in (0.05, 0.01):
        for N in (50, 200, 500, 2000):
            poly = base.copy()
            tot = 0.0
            for j in range(N):
                if len(poly) < 3:
                    break
                n = np.array([math.cos(j * ga), math.sin(j * ga)])
                pr = poly @ n
                c = pr.max() - f * (pr.max() - pr.min())
                tot += max(0.0, float(pr.max() - c))
                poly = clip(poly, n, c)
            out[f"f={f}_N={N}"] = round(tot, 4)
    return out

def main():
    t0 = time.time()
    results = {"nested_halfspace_O5": nested_halfspace_test()}
    print("=== Nested half-space width sum (O5) ===")
    print(json.dumps(results["nested_halfspace_O5"], indent=2))
    for name, fn in [("7balls_T3", table_7balls), ("8equal_T3", table_8equal)]:
        centers, radii = fn()
        orb = simulate_orbit(name, centers, radii, n_steps=20000, seed=42)
        C2, R2v, J2, S2 = build_ball_copies(centers, radii, 2)
        R2sq = R2v * R2v
        rng = np.random.default_rng(100)
        specs_graz = [sample_disk_spec(centers, radii, rng, grazing_bias=True) for _ in range(16)]
        res_tbl = {
            "orbit": orb,
            "graz_d0.02_g61": eval_unstable_disk_cuts(centers, radii, C2, R2v, R2sq, J2, S2, specs_graz, 61, 0.02, max_n=4),
            "graz_d0.005_g61": eval_unstable_disk_cuts(centers, radii, C2, R2v, R2sq, J2, S2, specs_graz, 61, 0.005, max_n=4),
            "graz_d0.001_g61": eval_unstable_disk_cuts(centers, radii, C2, R2v, R2sq, J2, S2, specs_graz, 61, 0.001, max_n=4),
            "graz_d0.0002_g61": eval_unstable_disk_cuts(centers, radii, C2, R2v, R2sq, J2, S2, specs_graz, 61, 0.0002, max_n=4),
            # Grid convergence check on the first 4 grazing disks at delta=0.005:
            "conv_d0.005_g41": eval_unstable_disk_cuts(centers, radii, C2, R2v, R2sq, J2, S2, specs_graz[:4], 41, 0.005, max_n=4),
            "conv_d0.005_g81": eval_unstable_disk_cuts(centers, radii, C2, R2v, R2sq, J2, S2, specs_graz[:4], 81, 0.005, max_n=4),
            "conv_d0.005_g121": eval_unstable_disk_cuts(centers, radii, C2, R2v, R2sq, J2, S2, specs_graz[:4], 121, 0.005, max_n=4),
        }
        results[name] = res_tbl
        print(f"=== {name} (elapsed {time.time()-t0:.1f}s) ===")
        print(json.dumps(orb, indent=2))
        for tag in ("graz_d0.02_g61", "graz_d0.005_g61", "graz_d0.001_g61", "graz_d0.0002_g61",
                    "conv_d0.005_g41", "conv_d0.005_g81", "conv_d0.005_g121"):
            ds = res_tbl[tag]
            print(f"  -- {tag} --")
            for k in ("1", "2", "3", "4"):
                print(f"    n={k}: max_K={ds[k]['max_K']:3d}, mean_K={ds[k]['mean_K']:5.2f}, max_Per/d={ds[k]['max_per_over_delta']:6.3f}, mean_Per/d={ds[k]['mean_per_over_delta']:6.3f}")

    out_path = sys.argv[1] if len(sys.argv) > 1 else "./.tmp/PC-011434/probe_results_v2.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} (total elapsed: {time.time()-t0:.1f}s)")

if __name__ == "__main__":
    main()
