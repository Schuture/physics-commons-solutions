#!/usr/bin/env python3
"""Builds compact evolving mixed PBH+CDM NFW halo grid files for halo_mc cosmo_halo mode."""
import argparse
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cosmology_hmf import (
    Gyr, cosmic_time_s, z_of_time_s, hmf_dn_dlnM, nfw_shells,
    correa_accretion_params, f_DM_frac,
)


def write_halo_grid(
    out_path, z_start=12.0, n_t=36, n_h=18, n_sh=10,
    M_min=1e4, M_max=1e15, f_pbh=1.0, m_pbh_Msun=30.0,
    xi_c=0.0, alpha=1.5, hmf_model="PS", include_iso=False,
):
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    t_start = float(cosmic_time_s(z_start))
    t_end = float(cosmic_time_s(0.0))
    t_edges = np.linspace(t_start, t_end, n_t + 1)
    if z_start > 15.0:
        # Log-spaced early times + linear late times for resolution at both z~30 and z~0!
        t_edges = np.geomspace(t_start, t_end, n_t + 1)
    t_mids = 0.5 * (t_edges[:-1] + t_edges[1:])
    z_mids = z_of_time_s(t_mids)

    lnM = np.linspace(np.log(M_min), np.log(M_max), n_h)
    M0s = np.exp(lnM)
    dlnM = lnM[1] - lnM[0]
    wM = np.full(n_h, dlnM); wM[0] *= 0.5; wM[-1] *= 0.5

    # Correa+2015 accretion history: M(z) = M0 * (1+z)^a * exp(b*z)
    # Note: for minihalos below 1e4 Msun formed from isocurvature fluctuations, use flat/early collapse!
    with open(out_path, "w") as fp:
        fp.write(f"{n_t} {n_h} {n_sh}\n")
        fp.write(" ".join(f"{t:.8e}" for t in t_edges) + "\n")
        for ih, M0 in enumerate(M0s):
            fp.write(f"{M0:.8e}\n")
            a_c, b_c = correa_accretion_params(max(M0, 1e4))
            for s in range(n_t):
                zs = float(z_mids[s])
                dn = float(hmf_dn_dlnM(
                    M0, zs, f_pbh, m_pbh_Msun, xi_c=xi_c, alpha=alpha,
                    model=hmf_model, include_ad=True, include_iso=include_iso,
                ))
                # Evaluate NFW profile at the instantaneous mass M(z) along Correa+2015 history
                # (for isocurvature minihalos M0 < 1e4, halo already collapsed early so M(z) ~ M0!)
                if M0 >= 1e4:
                    M_z = M0 * ((1.0 + zs) ** a_c) * np.exp(b_c * zs)
                    M_z = float(np.clip(M_z, 1e-3 * M0, M0))
                else:
                    M_z = float(M0)
                sh = nfw_shells(M_z, zs, n_shells=n_sh, r_min_frac=1e-3)
                fp.write(f"{dn * wM[ih]:.8e}\n")
                for i in range(n_sh):
                    fp.write(f"{sh['M_shell'][i]:.8e} {sh['rho_env'][i]:.8e} {sh['v_disp'][i]:.8e}\n")
    print(f"[build_halo_grid] wrote {out_path} ({n_t}t x {n_h}h x {n_sh}sh, z_start={z_start}, hmf={hmf_model}, iso={include_iso})")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out_dir", default=os.path.join(os.path.dirname(__file__), "..", "..", "..", ".tmp", "pc009009"))
    args = p.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    # 1. Standard adiabatic 1e4..1e15 Msun, z=12->0 (matches 2512.12227!)
    write_halo_grid(os.path.join(args.out_dir, "halo_ad_z12_PS.txt"), z_start=12.0, n_t=32, n_h=18, n_sh=10, M_min=1e4, M_max=1e15, hmf_model="PS", include_iso=False)
    write_halo_grid(os.path.join(args.out_dir, "halo_ad_z12_ST.txt"), z_start=12.0, n_t=32, n_h=18, n_sh=10, M_min=1e4, M_max=1e15, hmf_model="ST", include_iso=False)
    # Refined grid for convergence check (20 shells, 24 halos, 48 timesteps)
    write_halo_grid(os.path.join(args.out_dir, "halo_ad_z12_PS_fine.txt"), z_start=12.0, n_t=48, n_h=24, n_sh=20, M_min=1e4, M_max=1e15, hmf_model="PS", include_iso=False)
    # 2. Extended z=30->0 with PBH isocurvature minihalos for f_PBH=1, 0.1, 0.01 (Poisson & xi_c=1.0)
    for f, xi_c, tag in [
        (1.0, 0.0, "f1_xi0"),
        (0.1, 0.0, "f01_xi0"),
        (0.01, 0.0, "f001_xi0"),
        (0.1, 1.0, "f01_xi1"),
        (0.01, 1.0, "f001_xi1"),
    ]:
        M_lo = max(60.0 / (f * f_DM_frac), 1e2)
        write_halo_grid(
            os.path.join(args.out_dir, f"halo_iso_z30_{tag}.txt"),
            z_start=30.0, n_t=32, n_h=20, n_sh=10,
            M_min=M_lo, M_max=1e15, f_pbh=f, m_pbh_Msun=30.0,
            xi_c=xi_c, alpha=1.5, hmf_model="PS", include_iso=True,
        )
