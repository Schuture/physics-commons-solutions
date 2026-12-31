"""
Self-contained diagnostics script for PC-007924 (reproduces in ~2 min):
  1. Generates soliton_snapshot_noperc.npz and soliton_snapshot_perc.npz (Nx=96, Nr=16, Lw_R=20).
  2. Feeds the exact 2D viscosity field eta(x,r) = tau_eff/gdot into the independent full 2D
     axisymmetric MAC Stokes solver (quantifies 1.5D vs 2D agreement, Uc_min/U, dP_rad, and
     u(r=0.98)/U up/FS/down ratios).
  3. Runs controlled full-pipe (Lw = L/R = 38.835) spontaneous outlet-lip nucleation at
     km=30, <tau_w>/tau_c = 2.00 (ZERO soliton seed, exit_lip_amp=0.8 vs control 0.0)
     for both noPerc and PERC.
Writes diagnostics_summary.json next to this script.
"""
import json, os, sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import sim_soliton as m
import stokes_2d_check as s2d


def analyze_snapshot(use_perc, tw_bar=2.0, Nx=96, Nr=16, Lw_R=20.0, t_end=10.0, save_npz=None):
    res = m.run_1p5d(tw_bar_ratio=tw_bar, L_pipe=0.2, kap_mult=100.0, gf=0.5, g0=0.5,
                     Nx=Nx, Nr=Nr, Lw_R=Lw_R, t_end=t_end, dt_max=0.04,
                     use_perc=use_perc, eps_mu=1e-2, verbose=False)
    x, r, tw, psi, phi, f_st, d, p, h = (
        res["x"], res["r"], res["tw"], res["psi"], res["phi"], res["f_st"], res["d"], res["params"], res["hist"]
    )
    dx = x[1] - x[0]; dr = r[1] - r[0]
    ix = np.argmax(tw); xc = float(x[ix]); tw_pk = float(tw[ix])
    tw_ex = np.maximum(tw - 1.0, 0.0)
    int_ex = np.cumsum(tw_ex) * dx
    frac = int_ex / int_ex[-1] if int_ex[-1] > 0 else np.zeros_like(tw)
    l_drop80 = float(np.interp(0.90, frac, x) - np.interp(0.10, frac, x))
    w50 = float(np.sum(tw > max(2.0, 0.5 * tw_pk)) * dx)
    w10 = float(np.sum(tw > max(2.0, 0.1 * tw_pk)) * dx)
    mk_h = (h[:, 0] >= 0.4 * h[-1, 0]) & (h[:, 1] > -Lw_R + 3.0)
    c_val = float(-np.polyfit(h[mk_h, 0], h[mk_h, 1], 1)[0])
    u_val = float(h[mk_h, 3].mean())
    gd_pk = d["gdot"][ix, :]
    d_sh_5 = float(np.sum(gd_pk > 0.05 * gd_pk.max()) * dr)
    d_sh_50 = float(np.sum(gd_pk > 0.50 * gd_pk.max()) * dr)
    d_phi_max = float(np.max(np.sum(phi[np.abs(x - xc) < 2.0, :] < 0.400, axis=1) * dr))
    dphi_pk = float(phi.max() - phi.min())
    tw_lam_up = float(np.median(tw[:max(3, ix - int(4 / dx))]))
    tw_lam_dn = float(np.median(tw[min(Nx - 3, ix + int(4 / dx)):]))
    if save_npz:
        np.savez_compressed(save_npz, x=x, r=r, tw=tw, psi=psi, phi=phi, f_st=f_st,
                            gdot=d["gdot"], Pp=d["Pp"], ux=d["ux"], ur=d["ur"],
                            u_val=u_val, c_val=c_val, tc=p["tc"], Uc0=p["Uc0"], C_D=p["C_D"])
    # Coupled 2D Stokes check on exact 1.5D viscosity field
    eta_2d = np.clip((tw[:, None] * r[None, :]) / np.maximum(d["gdot"], 1e-4), 0.1, 200.0)
    eta_lam = float(np.median(eta_2d[:max(3, ix - int(4 / dx)), -1]))
    eta_norm = np.clip(eta_2d / eta_lam, 0.2, 500.0)
    xlo = max(x[0] + 0.1, xc - 5.0); xhi = min(x[-1] - 0.1, xc + 5.0)
    interp = RegularGridInterpolator((x, r), eta_norm, bounds_error=False, fill_value=None)
    def eta_fn(xx, rr):
        xq = np.clip(np.broadcast_to(xx, np.broadcast(xx, rr).shape), x[0], x[-1])
        rq = np.clip(np.broadcast_to(rr, np.broadcast(xx, rr).shape), r[0], r[-1])
        return interp(np.stack([xq, rq], axis=-1))
    rs = s2d.solve_axi_stokes(Nx=100, Nr=25, x_min=xlo, x_max=xhi, eta_fn=eta_fn, dp_drive=40.0)
    Uc_prof = rs["u"][:, 0] / rs["U_mean"]
    tw_2d = rs["tau_w"]
    sc_tw = np.sum(tw[(x >= xlo) & (x <= xhi)]) * dx / (np.sum(tw_2d) * rs["dx"])
    tw_2d_s = tw_2d * sc_tw
    tw_2d_pk = float(tw_2d_s.max())
    tw_2d_w50 = float(np.sum(tw_2d_s > max(2.0, 0.5 * tw_2d_pk)) * rs["dx"])
    tw_2d_w10 = float(np.sum(tw_2d_s > max(2.0, 0.1 * tw_2d_pk)) * rs["dx"])
    dp_rad = (rs["p"][:, -1] - rs["p"][:, 0]) / tw_2d.max()
    u_2d_w = rs["u"][:, -1] / rs["U_mean"]
    ix2 = np.argmax(tw_2d_s); x2c = rs["xf"][ix2]
    u2_up = float(np.median(u_2d_w[rs["xf"] < x2c - 3.5]))
    u2_dn = float(np.median(u_2d_w[rs["xf"] > x2c + 3.5]))
    u2_fs = float(u_2d_w[ix2])
    return dict(
        use_perc=use_perc, u=round(u_val, 4), c=round(c_val, 4), c_over_u=round(c_val / u_val, 3),
        tw_pk=round(tw_pk, 2), tw_pk_Pa=round(tw_pk * p["tc"], 1), tw_up=round(tw_lam_up, 3), tw_dn=round(tw_lam_dn, 3),
        w50=round(w50, 3), w10=round(w10, 3), l_drop80=round(l_drop80, 3),
        d_sh_5=round(d_sh_5, 3), d_sh_50=round(d_sh_50, 3), d_phi_max=round(d_phi_max, 3),
        phi_min=round(float(phi.min()), 4), phi_max=round(float(phi.max()), 4), dphi=round(dphi_pk, 4),
        psi_max=round(float(psi.max()), 2), psi_max_Pa=round(float(psi.max() * p["tc"]), 1),
        gdw_nd=round(float(gd_pk[-1]), 2), gdw_phys_s=round(float(gd_pk[-1] * p["Uc0"] / 5.15e-3), 1),
        e_p=float(f"{d['e_p']:.2e}"), e_t=float(f"{d['e_t']:.2e}"), e_u=float(f"{d['e_u']:.2e}"),
        stokes2d_tw_pk=round(tw_2d_pk, 2), stokes2d_w50=round(tw_2d_w50, 2), stokes2d_w10=round(tw_2d_w10, 2),
        stokes2d_l_plug_18=round(float(np.sum(Uc_prof < 1.8) * rs["dx"]), 2),
        stokes2d_l_plug_15=round(float(np.sum(Uc_prof < 1.5) * rs["dx"]), 2),
        stokes2d_Uc_min_over_U=round(float(Uc_prof.min()), 3),
        stokes2d_dPrad_max=round(float(np.max(np.abs(dp_rad))), 3),
        stokes2d_u98_up=round(u2_up, 4), stokes2d_u98_fs=round(u2_fs, 4), stokes2d_u98_dn=round(u2_dn, 4),
        stokes2d_dn_over_up=round(u2_dn / u2_up, 3),
    )


def run_fullpipe_nucleation_pairs():
    L_pipe = 0.2
    R = 5.15e-3
    L_full = L_pipe / R  # 38.83495 R (full pipe length; zero truncation)
    Nx = int(round(L_full * 4))  # 155 (dx = 0.251 R)
    out = {}
    for variant, use_perc in [("noperc", False), ("perc", True)]:
        sub = {}
        for label, amp in [("exit_lip_0.8", 0.8), ("control_0.0", 0.0)]:
            r = m.run_1p5d(
                tw_bar_ratio=2.00, L_pipe=L_pipe, R=R, kap_mult=30.0, gf=0.5, g0=0.5,
                Nx=Nx, Nr=10, Lw_R=L_full, t_end=12.0, dt_max=0.04,
                use_perc=use_perc, eps_mu=1e-2, seed_mode="none",
                exit_lip_amp=amp, exit_lip_len=0.5, exit_lip_r=0.08, verbose=False,
            )
            h = r["hist"]
            idx_n = np.where(h[:, 4] >= 5.0)[0]
            nuc_t = float(h[idx_n[0], 0]) if len(idx_n) else None
            nuc_x = float(h[idx_n[0], 2]) if len(idx_n) else None
            sub[label] = dict(
                Lw_R=round(L_full, 3), Nx=Nx, Nr=10, dt_max=0.04,
                t_final=round(float(h[-1, 0]), 2), x_final=round(float(h[-1, 2]), 2),
                xc_final=round(float(h[-1, 1]), 2), u_final=round(float(h[-1, 3]), 3),
                tw_max_peak=round(float(h[:, 4].max()), 1),
                tw_max_final=round(float(h[-1, 4]), 1), w50_final=round(float(h[-1, 5]), 2),
                nuc_t=None if nuc_t is None else round(nuc_t, 2),
                nuc_x=None if nuc_x is None else round(nuc_x, 2),
                f_exit_final=round(float(r["f_st"][-1, -1]), 4),
                f_in_final=round(float(r["f_st"][0, -1]), 4),
                stopped_early=bool(r["stopped_early"]),
            )
            print(
                f"Full-pipe nucleation [{variant} {label}]: nuc_t={sub[label]['nuc_t']} @ x={sub[label]['nuc_x']}, "
                f"end t={sub[label]['t_final']} x={sub[label]['x_final']} u={sub[label]['u_final']} "
                f"tw={sub[label]['tw_max_final']} (pk={sub[label]['tw_max_peak']}) w50={sub[label]['w50_final']} "
                f"f_exit={sub[label]['f_exit_final']} f_in={sub[label]['f_in_final']}"
            )
        out[variant] = sub
    return out


def main():
    snaps = {
        "noperc": analyze_snapshot(False, t_end=10.0, save_npz=os.path.join(HERE, "soliton_snapshot_noperc.npz")),
        "perc":   analyze_snapshot(True,  t_end=6.0,  save_npz=os.path.join(HERE, "soliton_snapshot_perc.npz")),
    }
    print("Snapshots:", json.dumps(snaps, indent=2))
    nuc = run_fullpipe_nucleation_pairs()
    out = dict(snapshots_and_2d_stokes=snaps, nucleation_fullpipe_km30_tw200=nuc)
    with open(os.path.join(HERE, "diagnostics_summary.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {os.path.join(HERE, 'diagnostics_summary.json')}")


if __name__ == "__main__":
    main()
