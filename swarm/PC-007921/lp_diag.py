#!/usr/bin/env python3
"""Extended LP diagnostics (always-feasible L1 minimal force-balance violation
+ exact slip-direction LP + clamped parallel-plate wall rigidity test)."""
import os
import sys
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.optimize import linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_snapshots import load_snapshot
from rigidity3d import prepare_contacts, build_rigidity_matrix, UnionFind


def lp_min_unbalance(pos, radii, L, gamma, contacts, mu=1.0,
                     mode="all_true", sl_cone=True, fl_cone=False,
                     slip_dirs=None, n_gon=16, inner=False):
    """Always-feasible LP minimizing normalized residual ||R^T f||_1 / sum(f_n)
    subject to f_n >= 0, Coulomb cone, and sigma_xy = -f^T c_gamma / V = 1.
    Specifically minimizes sum(s_p + s_m) with A_eq f + s_p - s_m = 0, sum f_n free,
    normalized by setting sigma_xy = 1 (so opt=0 iff exact unilateral self-stress exists!).
    """
    edges, a_bar = prepare_contacts(pos, radii, L, gamma, contacts, mode=mode)
    if not edges:
        return {"feasible_exact": False, "min_l1_res": None}
    active = sorted({e["i"] for e in edges} | {e["j"] for e in edges})
    N_a = len(active)
    n2l = {g: l for l, g in enumerate(active)}
    dof = 6
    n_bal = dof * N_a

    # Build force variables
    offs = []
    nf = 0
    for e in edges:
        st = e["state"]
        has_cone = (st == 2) or (st == 3 and sl_cone) or (st == 1 and fl_cone)
        offs.append((nf, has_cone))
        nf += 3 if has_cone else 1

    # Variables: [f (nf), s_p (n_bal), s_m (n_bal)]
    nv = nf + 2 * n_bal
    er, ec, ev = [], [], []
    ur, uc, uv = [], [], []
    urow = 0
    ang = np.linspace(0.0, 2.0 * np.pi, n_gon, endpoint=False)
    mu_eff = mu * (np.cos(np.pi / n_gon) if inner else 1.0)

    for e, (off, has_cone) in zip(edges, offs):
        li, lj = n2l[e["i"]], n2l[e["j"]]
        n, t1, t2 = e["n"], e["t1"], e["t2"]
        my = e["m"][1]
        if has_cone:
            vecs = (n, t1, t2)
            for tc, tv in enumerate(vecs):
                for k in range(3):
                    er += [dof * li + k, dof * lj + k]
                    ec += [off + tc, off + tc]
                    ev += [-tv[k], tv[k]]
                if tc > 0:
                    nxt = np.cross(n, tv)
                    for k in range(3):
                        er += [dof * li + 3 + k, dof * lj + 3 + k]
                        ec += [off + tc, off + tc]
                        ev += [-(e["ell_i"] / a_bar) * nxt[k], -(e["ell_j"] / a_bar) * nxt[k]]
                er.append(n_bal); ec.append(off + tc); ev.append(-(L * my) * tv[0])
            for m in range(n_gon):
                ur += [urow, urow, urow]
                uc += [off, off + 1, off + 2]
                uv += [-mu_eff, np.cos(ang[m]), np.sin(ang[m])]
                urow += 1
        else:
            # normal only (or fixed slip dir if provided and st==3)
            f_vec = n.copy()
            t_vec = np.zeros(3)
            if e["state"] == 3 and slip_dirs is not None and (not sl_cone):
                sd = np.asarray(slip_dirs[e["orig_idx"]], dtype=float)
                sd = sd - np.dot(sd, n) * n
                nsd = np.linalg.norm(sd)
                if nsd > 1e-12:
                    t_vec = -mu * (sd / nsd)  # force on j per unit f_n
                    f_vec = n + t_vec
            for k in range(3):
                er += [dof * li + k, dof * lj + k]
                ec += [off, off]
                ev += [-f_vec[k], f_vec[k]]
            if np.any(t_vec != 0.0):
                nxt = np.cross(n, t_vec)
                for k in range(3):
                    er += [dof * li + 3 + k, dof * lj + 3 + k]
                    ec += [off, off]
                    ev += [-(e["ell_i"] / a_bar) * nxt[k], -(e["ell_j"] / a_bar) * nxt[k]]
            er.append(n_bal); ec.append(off); ev.append(-(L * my) * f_vec[0])

    # Slack variables for force+torque balance rows 0..n_bal-1
    for r_i in range(n_bal):
        er.append(r_i); ec.append(nf + r_i); ev.append(1.0)
        er.append(r_i); ec.append(nf + n_bal + r_i); ev.append(-1.0)

    A_eq = sp.coo_matrix((ev, (er, ec)), shape=(n_bal + 1, nv)).tocsc()
    b_eq = np.zeros(n_bal + 1)
    b_eq[n_bal] = 1.0  # unit positive sigma_xy * V
    A_ub = sp.coo_matrix((uv, (ur, uc)), shape=(urow, nv)).tocsc() if urow else None
    b_ub = np.zeros(urow) if urow else None

    c_obj = np.zeros(nv)
    c_obj[nf:] = 1.0  # minimize L1 residual of force & torque balance
    # Tiny tie-break on sum(f_n) to avoid unboundedness when residual=0
    for off, _ in offs:
        c_obj[off] = 1e-9

    bounds = []
    for off, has_cone in offs:
        bounds.append((0.0, None))
        if has_cone:
            bounds += [(None, None), (None, None)]
    bounds += [(0.0, None)] * (2 * n_bal)

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                  bounds=bounds, method="highs")
    if not res.success:
        return {"ok": False, "status": int(res.status), "msg": res.message}
    f_sol = res.x[:nf]
    l1_res = float(np.sum(res.x[nf:]))
    sum_fn = float(sum(f_sol[off] for off, _ in offs))
    # Also compute true residual normalized by sum_fn
    rel_l1 = l1_res / sum_fn if sum_fn > 0 else float("inf")
    return {
        "ok": True,
        "l1_res": l1_res,
        "sum_fn": sum_fn,
        "rel_l1": rel_l1,
        "exact_feasible": bool(rel_l1 < 1e-7),
    }


def analyze_clamped_y_walls(pos, radii, L, gamma, contacts, mode="frictional_true", tau=1e-8):
    """Test parallel-plate rheometer BC: cut y-wrapping edges (my != 0), clamp particles
    incident to cut y-edges to bottom wall (y near 0: u=w=0) and top wall (y near L: u=(dgamma*L,0,0), w=0),
    and test whether the bulk interior network transmits shear stress (rank blocks dgamma)!
    """
    all_edges, a_bar = prepare_contacts(pos, radii, L, gamma, contacts, mode=mode, open_bc=None)
    bot_wall, top_wall = set(), set()
    kept_edges = []
    for e in all_edges:
        my = e["m"][1]
        if my != 0:
            # e["j"] shifted by L*my relative to e["i"]
            if my > 0:
                bot_wall.add(e["j"])  # e["j"] has small y
                top_wall.add(e["i"])  # e["i"] has large y
            else:
                bot_wall.add(e["i"])
                top_wall.add(e["j"])
        else:
            kept_edges.append(e)
    # Remove any particle claimed by both walls (cannot happen unless L < 2*ro)
    both = bot_wall & top_wall
    bot_wall -= both
    top_wall -= both
    free_nodes = sorted(({e["i"] for e in kept_edges} | {e["j"] for e in kept_edges}) - bot_wall - top_wall)
    if not free_nodes or not (bot_wall and top_wall):
        return {"wall_blocks_shear": False, "n_free": len(free_nodes), "n_bot": len(bot_wall), "n_top": len(top_wall), "rel_perp": 0.0}

    n2l = {g: idx for idx, g in enumerate(free_nodes)}
    dof = 6
    D = dof * len(free_nodes)
    rr, cc, dd, cgam = [], [], [], []
    row = 0

    def add_wrow(e, vec_u, rot_i, rot_j):
        nonlocal row
        i, j = e["i"], e["j"]
        entries = []
        cg = 0.0
        if i in n2l:
            li = n2l[i]
            for k in range(3):
                if vec_u[k] != 0.0: entries.append((dof * li + k, -vec_u[k]))
            if rot_i is not None:
                for k in range(3):
                    if rot_i[k] != 0.0: entries.append((dof * li + 3 + k, rot_i[k]))
        elif i in top_wall:
            cg += -vec_u[0] * L
        if j in n2l:
            lj = n2l[j]
            for k in range(3):
                if vec_u[k] != 0.0: entries.append((dof * lj + k, vec_u[k]))
            if rot_j is not None:
                for k in range(3):
                    if rot_j[k] != 0.0: entries.append((dof * lj + 3 + k, rot_j[k]))
        elif j in top_wall:
            cg += vec_u[0] * L
        if not entries and cg == 0.0:
            return
        if entries:
            rn = float(np.sqrt(sum(v * v for _, v in entries)))
            inv_rn = 1.0 / rn
            for col, v in entries:
                rr.append(row); cc.append(col); dd.append(v * inv_rn)
            cgam.append(cg * inv_rn)
        else:
            # Direct top-to-bottom wall link: nonzero cg with zero free-DOF entries!
            cgam.append(1.0)
        row += 1

    for e in kept_edges:
        n, t1, t2 = e["n"], e["t1"], e["t2"]
        add_wrow(e, n, None, None)
        if e["nrows"] >= 2:
            nxt1 = np.cross(n, t1)
            add_wrow(e, t1, -(e["ell_i"] / a_bar) * nxt1, -(e["ell_j"] / a_bar) * nxt1)
        if e["nrows"] >= 3:
            nxt2 = np.cross(n, t2)
            add_wrow(e, t2, -(e["ell_i"] / a_bar) * nxt2, -(e["ell_j"] / a_bar) * nxt2)

    R_den = sp.coo_matrix((dd, (rr, cc)), shape=(row, D)).toarray()
    cg_vec = np.array(cgam)
    U, s, Vt = la.svd(R_den, full_matrices=True)
    s0 = float(s[0]) if len(s) else 0.0
    r = int(np.sum(s > tau * s0)) if s0 > 0 else 0
    cnorm = float(np.linalg.norm(cg_vec))
    rel_perp = float(np.linalg.norm(cg_vec - U[:, :r] @ (U[:, :r].T @ cg_vec))) / cnorm if cnorm > 0 else 0.0
    # Fraction of free nodes completely locked to the walls (zero motion in ker(R))
    V0 = Vt[r:, :].T
    locked = 0
    for idx in range(len(free_nodes)):
        if V0.shape[1] == 0 or np.linalg.norm(V0[dof * idx:dof * idx + dof, :]) < 1e-6:
            locked += 1
    return {
        "wall_blocks_shear": bool(rel_perp > max(10 * tau, 1e-7)),
        "rel_perp": rel_perp,
        "n_free": len(free_nodes), "n_bot": len(bot_wall), "n_top": len(top_wall),
        "n_locked_free": locked, "frac_locked": locked / len(free_nodes),
        "N0": D - r, "Nss": row - r,
    }


if __name__ == "__main__":
    p = sys.argv[1]
    meta, rad, pos, vel, ang, contacts, fn, ft = load_snapshot(p)
    L, gamma, mu = meta["L"], meta["gamma"], meta["mu_s"]
    print(f"=== {p} (phi={meta['phi']}, eta_r={meta['eta_r']:.1f}) ===")
    for lbl, kw in [
        ("fric_slide0", dict(mode="frictional_true", sl_cone=False, fl_cone=False)),
        ("fric_slipdir", dict(mode="frictional_true", sl_cone=False, fl_cone=False, slip_dirs=ft)),
        ("fric_static_cone", dict(mode="frictional_true", sl_cone=True, fl_cone=False)),
        ("all_true_cone", dict(mode="all_true", sl_cone=True, fl_cone=False)),
        ("all_stick_cone", dict(mode="all_stick", sl_cone=True, fl_cone=True)),
    ]:
        print(f"  LP_L1 {lbl:18s}:", lp_min_unbalance(pos, rad, L, gamma, contacts, mu=mu, **kw))
    for m in ("frictional_true", "frictional_all_stick"):
        print(f"  WALL_Y {m:20s}:", analyze_clamped_y_walls(pos, rad, L, gamma, contacts, mode=m))
