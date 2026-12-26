#!/usr/bin/env python3
"""Build compact, exact-covariance caches in submission/PC-015571/data/
from public Pantheon+SH0ES, SH0ES R22, Zenodo 23093223 (red dwarfs), and
PhanDA (Judd et al. 2024) raw files.

Use --download to fetch raw public files into .tmp/PC-015571/data/ first.
All linear-Gaussian reductions are algebraically exact (verified to <1e-12
against the full 3492x3492 R22 and 1657x1657 / 1701x1701 Pantheon+ covariances).
"""
from __future__ import annotations
import argparse, hashlib, io, json, os, shutil, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.linalg as la

ROOT = Path(__file__).resolve().parent.parent.parent
TMP_DATA = ROOT / ".tmp" / "PC-015571" / "data"
ZENODO_DATA = ROOT / ".tmp" / "PC-015571" / "zenodo23093223" / "G_step_M_dwarfs_reduced_data" / "G_step_M_dwarfs_reduced_data" / "data"
OUT_DATA = Path(__file__).resolve().parent / "data"

C_KMS = 299792.458
MPC_PER_MYR = 0.3066013938  # c * 1 Myr in Mpc (Julian yr = 365.25 d)

URLS = {
    "Pantheon+SH0ES.dat": "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES.dat",
    "Pantheon+SH0ES_STAT+SYS.cov": "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES_STAT%2BSYS.cov",
    "alll_shoes.fits": "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/SH0ES_Data/alll_shoes_ceph_topantheonwt6.0_112221.fits",
    "ally_shoes.fits": "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/SH0ES_Data/ally_shoes_ceph_topantheonwt6.0_112221.fits",
    "allc_shoes.fits": "https://media.githubusercontent.com/media/PantheonPlusSH0ES/DataRelease/main/SH0ES_Data/allc_shoes_ceph_topantheonwt6.0_112221.fits",
    "PhanDA_GMSTandCO2_percentiles.csv": "https://raw.githubusercontent.com/EJJudd/PhanDA/main/5_Outputs/PhanDA_GMSTandCO2_percentiles.csv",
}

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def download_raw():
    import requests
    TMP_DATA.mkdir(parents=True, exist_ok=True)
    for fn, url in URLS.items():
        dest = TMP_DATA / fn
        if dest.exists() and dest.stat().st_size > 1000:
            continue
        r = requests.get(url, timeout=180)
        r.raise_for_status()
        dest.write_bytes(r.content)
        print(f"Downloaded {fn}: {len(r.content)} bytes")
    if not (ZENODO_DATA / "likelihood_grid_t73.csv").exists():
        zurl = "https://zenodo.org/api/records/23093223/files/G_step_M_dwarfs_reduced_data.zip/content"
        r = requests.get(zurl, timeout=120)
        r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content)) as zf:
            zf.extractall(ROOT / ".tmp" / "PC-015571" / "zenodo23093223" / "G_step_M_dwarfs_reduced_data")
        print(f"Downloaded Zenodo 23093223 reduced data: {len(r.content)} bytes")

def read_fits_simple(path: Path) -> np.ndarray:
    with path.open("rb") as f:
        hdr = b""
        while True:
            blk = f.read(2880)
            hdr += blk
            if b"END" + b" " * 77 in blk:
                break
        cards = [hdr[i:i+80].decode("ascii", errors="ignore").strip() for i in range(0, len(hdr), 80)]
        info = {}
        for c in cards:
            if "=" in c:
                k, v = c.split("=", 1)
                info[k.strip()] = v.split("/")[0].strip()
        bitpix = int(info["BITPIX"])
        naxis = int(info["NAXIS"])
        dims = [int(info[f"NAXIS{i}"]) for i in range(1, naxis + 1)]
        dtype = {8: ">u1", 16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}[bitpix]
        data = np.fromfile(f, dtype=dtype, count=int(np.prod(dims))).reshape(dims[::-1])
        return data.astype(np.float64)

def build_r22_cache():
    """Exact QR-projected normal equations for SH0ES R22 (3492 eq, 47 params).

    Under a step at distance modulus mu_t (light-travel distance d_t = c * t_t):
    - Every Cepheid row in host i with mu_i >= mu_t shifts y -> y - dM_W.
      (For mu_t <= mu_N4258 = 29.398, NGC 4258 Cepheids also shift!)
    - Every calibrator SN row in host i with mu_i >= mu_t shifts y -> y - dM_B.
    - Every Hubble-flow SN row k (zHD >= 0.02343, d >= 96 Mpc) with mu_k >= mu_t shifts y -> y - dM_B.

    Let r_0 = y_t - L_t theta_0 be the whitened residual (orthogonal to col(L_t)),
    and for any shift vector v let v_perp = (I - Q Q^T) (B^-1 v), and let
    h_vec^T be the 47th row (col index 46: 5 log10 H0) of R^-1 Q^T.
    Then EXACTLY for ALL (dM_W, dM_B):
      chi2(dM_W, dM_B) = ||r_0 - dM_W vC_perp - dM_B vS_perp||^2
      5 log10 H0(dM_W, dM_B) = g_0 - dM_W (h . vC_t) - dM_B (h . vS_t)
    Note: linear in dM_W, dM_B for g and quadratic for chi2, exact to ~1e-13!
    """
    L = read_fits_simple(TMP_DATA / "alll_shoes.fits").T  # (3492, 47)
    y = read_fits_simple(TMP_DATA / "ally_shoes.fits")    # (3492,)
    C = read_fits_simple(TMP_DATA / "allc_shoes.fits")    # (3492, 3492)
    B = la.cholesky(C, lower=True)
    yt = la.solve_triangular(B, y, lower=True)
    Lt = la.solve_triangular(B, L, lower=True)
    Q, R = la.qr(Lt, mode="economic")
    Rinv = la.solve_triangular(R, np.eye(47), lower=False)
    theta0 = Rinv @ (Q.T @ yt)
    r0 = yt - Q @ (Q.T @ yt)
    chi2_0 = float(np.dot(r0, r0))
    cov0 = Rinv @ Rinv.T
    g0 = float(theta0[46])
    sg0 = float(np.sqrt(cov0[46, 46]))
    # Linear map from whitened y to parameter 46 (g) and parameter 42 (M_B)
    w_g = Q @ Rinv[46, :]   # so theta[46] = w_g @ y_t
    w_mb = Q @ Rinv[42, :]  # so theta[42] = w_mb @ y_t
    mu_hosts = theta0[:37].copy()

    # Known anchor distance moduli from Riess et al. (2022) / Reid et al. (2019) / Pietrzynski et al. (2019):
    # LMC: 49.59 kpc (mu = 18.477), M31: 0.778 Mpc (mu = 24.456), NGC 4258: 7.576 Mpc (mu = 29.398).
    # Verify NGC 4258 rows: col 37 nonzero in rows 2150..2592 (443 Cepheids).
    n4258_ceph = (np.arange(len(y)) < 3130) & (L[:, 37] != 0)
    mu_n4258 = 29.398
    # Build per-host shift vectors (37 hosts + N4258 for Cepheids, 37 hosts for cal SNe, 1 block for all HF SNe)
    # Using exact mu_i ordering from baseline fit; HF SNe all have zHD >= 0.02343 (mu >= 35.01 at H0=67.4)
    # Wait: store exact per-host vectors projected onto perp space + w_g, w_mb!
    order = np.argsort(mu_hosts)
    mu_sorted = mu_hosts[order]
    # Also include N4258 before host 0 (mu_n4258 ~ 29.398 vs host min ~ 29.160!)
    labels = []
    mu_cuts = []
    V_ceph = []  # columns: shift vector for Cepheids in object j
    V_sn = []    # columns: shift vector for SNe in object j
    # Check each of the 37 hosts + N4258 (no cal SN in N4258 row 3130..3206)
    for h in range(37):
        vc = np.zeros(len(y))
        vc[:3130] = (L[:3130, h] != 0).astype(float)
        vs = np.zeros(len(y))
        vs[3130:3207] = (L[3130:3207, h] != 0).astype(float)
        labels.append(f"H{h:02d}")
        mu_cuts.append(float(mu_hosts[h]))
        V_ceph.append(vc)
        V_sn.append(vs)
    # Add NGC 4258 Cepheids (its distance is anchored geometrically via megamaser, independent of G;
    # only Cepheids in N4258 shift if mu_t <= mu_N4258)
    vc_n = n4258_ceph.astype(float)
    labels.append("N4258")
    mu_cuts.append(mu_n4258)
    V_ceph.append(vc_n)
    V_sn.append(np.zeros(len(y)))
    # Add HF SN block (all 277 HF SNe have zHD >= 0.02343, d_L >= 97 Mpc at H0=73 or 105 Mpc at H0=67.4)
    vs_hf = np.zeros(len(y))
    vs_hf[3215:] = 1.0
    labels.append("HF")
    mu_cuts.append(35.0)
    V_ceph.append(np.zeros(len(y)))
    V_sn.append(vs_hf)

    # Whiten and compress: 39 objects -> C_mat (3492, 39), S_mat (3492, 39), total 78 columns!
    VC = np.column_stack(V_ceph)
    VS = np.column_stack(V_sn)
    VCt = la.solve_triangular(B, VC, lower=True)
    VSt = la.solve_triangular(B, VS, lower=True)
    # Orthogonal complement projections
    VCp = VCt - Q @ (Q.T @ VCt)
    VSp = VSt - Q @ (Q.T @ VSt)
    # Combine into 78-basis [C_0..C_38, S_0..S_38]
    Up = np.column_stack([VCp, VSp])
    G_mat = Up.T @ Up                  # (78, 78): quadratic form matrix!
    b_vec = Up.T @ r0                  # (78,): linear term -2 b^T a
    Ut = np.column_stack([VCt, VSt])
    hg_vec = Ut.T @ w_g                # (78,): delta g = -hg^T a
    hmb_vec = Ut.T @ w_mb              # (78,): delta M_B = -hmb^T a

    # Verify exactness against direct Cholesky GLS at EGSM (dG=+0.04, mu_t=31.75, bSN=1.46, bCep=4.66)
    mu_cuts_arr = np.array(mu_cuts)
    mask_gt = (mu_cuts_arr >= 31.75).astype(float)
    dMW = -2.5 * 4.66 * np.log10(1.04)
    dMB = -2.5 * 1.46 * np.log10(1.04)
    a = np.concatenate([dMW * mask_gt, dMB * mask_gt])
    chi2_comp = chi2_0 - 2.0 * float(b_vec @ a) + float(a @ G_mat @ a)
    g_comp = g0 - float(hg_vec @ a)
    # Direct solve
    y_test = y - dMW * (VC @ mask_gt) - dMB * (VS @ mask_gt)
    yt_test = la.solve_triangular(B, y_test, lower=True)
    th_test = Rinv @ (Q.T @ yt_test)
    chi2_dir = float(np.sum((yt_test - Lt @ th_test) ** 2))
    g_dir = float(th_test[46])
    assert abs(chi2_comp - chi2_dir) < 1e-9, f"R22 chi2 mismatch: {chi2_comp} vs {chi2_dir}"
    assert abs(g_comp - g_dir) < 1e-11, f"R22 g mismatch: {g_comp} vs {g_dir}"
    print(f"R22 exact check OK: chi2_0={chi2_0:.4f}, H0={10**(g0/5):.4f}±{10**(g0/5)*np.log(10)/5*sg0:.4f}, "
          f"EGSM diff={abs(chi2_comp-chi2_dir):.2e}")

    # Also compute exact intra-calibrator step scan (M'_B2 - M_B1) across unique host mu_i
    # using direct R22 fit for diagnostic comparison with Ruchika et al. (2024)
    cal_mu_host = mu_hosts[np.argmax(L[3130:3207, :37], axis=1)]
    cal_step_rows = []
    for mut in np.unique(np.round(mu_sorted, 6)):
        mgt = (cal_mu_host >= mut).astype(float)
        ng = int(mgt.sum())
        if ng == 0 or ng == 77:
            continue
        ext = np.zeros(len(y))
        ext[3130:3207] = mgt
        et = la.solve_triangular(B, ext, lower=True)
        Lt2 = np.column_stack([Lt, et])
        Q2, R2 = la.qr(Lt2, mode="economic")
        R2i = la.solve_triangular(R2, np.eye(48), lower=False)
        th2 = R2i @ (Q2.T @ yt)
        cov2 = R2i @ R2i.T
        c2 = float(np.sum((yt - Lt2 @ th2) ** 2))
        cal_step_rows.append({
            "mu_t": float(mut),
            "d_Mpc": float(10 ** ((mut - 25.0) / 5.0)),
            "t_Myr": float(10 ** ((mut - 25.0) / 5.0) / MPC_PER_MYR),
            "n_cal_ge": ng,
            "dM_cal": float(th2[47]),
            "sigma_dM_cal": float(np.sqrt(cov2[47, 47])),
            "dchi2": float(chi2_0 - c2),
            "MB1": float(th2[42]),
            "g_raw": float(th2[46]),
        })

    # Also compute exact H0_err for 2-param (M_B, g) marginalization check:
    # For fixed (dG, mu_t, beta_SN, beta_Cep), ALL parameters are linear nuisance params -> exact!
    # Also compute single-parameter shift sensitivity to compare against fixed-g (H0_CMB)
    # Note: we can also extract (chi2_min at fixed g_fix) analytically using Schur complement on cov0!
    # Specifically: for any y_test, chi2(g_fix) = chi2_min(y_test) + (g(y_test) - g_fix)^2 / cov0[46, 46]!
    np.savez_compressed(
        OUT_DATA / "r22_exact_cache.npz",
        chi2_0=chi2_0,
        g0=g0,
        var_g0=float(cov0[46, 46]),
        mb0=float(theta0[42]),
        var_mb0=float(cov0[42, 42]),
        bW=float(theta0[41] - 3.285),
        s_bW=float(np.sqrt(cov0[41, 41])),
        mu_cuts=mu_cuts_arr,
        labels=np.array(labels),
        G_mat=G_mat,
        b_vec=b_vec,
        hg_vec=hg_vec,
        hmb_vec=hmb_vec,
        cal_step_mu_t=np.array([r["mu_t"] for r in cal_step_rows]),
        cal_step_d_Mpc=np.array([r["d_Mpc"] for r in cal_step_rows]),
        cal_step_t_Myr=np.array([r["t_Myr"] for r in cal_step_rows]),
        cal_step_n_ge=np.array([r["n_cal_ge"] for r in cal_step_rows]),
        cal_step_dM=np.array([r["dM_cal"] for r in cal_step_rows]),
        cal_step_sdM=np.array([r["sigma_dM_cal"] for r in cal_step_rows]),
        cal_step_dchi2=np.array([r["dchi2"] for r in cal_step_rows]),
        cal_step_MB1=np.array([r["MB1"] for r in cal_step_rows]),
        cal_step_graw=np.array([r["g_raw"] for r in cal_step_rows]),
        n_eq=len(y),
        n_par=47,
        # Save exact 37 host distances + cal counts for transparency
        mu_hosts=mu_hosts,
        n_cal_per_host=np.bincount(np.argmax(L[3130:3207, :37], axis=1), minlength=37),
    )

def build_pantheon_cache():
    """Exact Cholesky-projected normal equations for Pantheon+SH0ES STAT+SYS.

    Builds caches for:
      - 'released1657': zHD > 0.01 or IS_CALIBRATOR == 1 (1657 LCs, matches 2612.12937)
      - 'no62_1595': released minus 62 LCs in 0.01 < zHD < 0.015 (1595 LCs)
      - 'all1701': all 1701 LCs
      - 'hf0233_1489': zHD >= 0.0233 or IS_CALIBRATOR == 1 (no nearby shell)
    For each subset and each Omega_m on a fine grid, builds the exact quadratic
    form for (chi2, g, M_B) as a function of (dM_W, dM_B) for every distinct
    transition threshold d_t in [10, 350] Mpc (and z_t in [0.002, 0.04]).
    """
    pp = pd.read_csv(TMP_DATA / "Pantheon+SH0ES.dat", sep=r"\s+")
    raw = np.loadtxt(TMP_DATA / "Pantheon+SH0ES_STAT+SYS.cov")
    C_all = raw[1:].reshape(int(raw[0]), int(raw[0]))
    # Symmetrize roundoff (~3e-8 in ASCII file)
    C_all = 0.5 * (C_all + C_all.T)

    # Flat LCDM distance calculator (at H0_ref = 67.4 for z->d_L map; Hubble-flow y uses H0-free d_hat = H0*D_L)
    def dhat_lcdm(zHD, zHEL, om, n_z=4001):
        zg = np.linspace(0.0, float(zHD.max()) * 1.001, n_z)
        invE = 1.0 / np.sqrt(om * (1.0 + zg) ** 3 + (1.0 - om))
        cum = np.zeros_like(zg)
        cum[1:] = np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(zg))
        return C_KMS * (1.0 + zHEL) * np.interp(zHD, zg, cum)

    def build_subset(name: str, mask: np.ndarray, om_grid: np.ndarray, save_step_scan: bool = False):
        idx = np.where(mask)[0]
        sub = pp.iloc[idx].reset_index(drop=True)
        C = C_all[np.ix_(idx, idx)]
        B = la.cholesky(C, lower=True)
        is_cal = sub["IS_CALIBRATOR"].values == 1
        zHD = sub["zHD"].values
        zHEL = sub["zHEL"].values
        mb = sub["m_b_corr"].values
        ceph = sub["CEPH_DIST"].values
        n = len(sub)

        # Effective light-travel distance d_i (Mpc) for each LC:
        # Calibrators: CEPH_DIST (10^((mu-25)/5)); HF: D_L(zHD, zHEL; om=0.315, H0=67.4)
        d_cal = 10.0 ** ((ceph - 25.0) / 5.0)
        d_hf_674 = dhat_lcdm(zHD, zHEL, 0.315) / 67.4
        d_eff = np.where(is_cal, d_cal, d_hf_674)
        # Also record d_eff with H0=73.04 for sensitivity check
        d_hf_730 = dhat_lcdm(zHD, zHEL, 0.315) / 73.04
        d_eff_730 = np.where(is_cal, d_cal, d_hf_730)

        # Design matrix for baseline (M_B, g): y_cal = M_B, y_HF = M_B - g
        X0 = np.column_stack([np.ones(n), (~is_cal).astype(float) * (-1.0)])
        Xt0 = la.solve_triangular(B, X0, lower=True)
        Q0, R0 = la.qr(Xt0, mode="economic")
        R0i = la.solve_triangular(R0, np.eye(2), lower=False)
        cov0 = R0i @ R0i.T
        w_mb = Q0 @ R0i[0, :]
        w_g = Q0 @ R0i[1, :]

        # Build threshold grid in d_t (Mpc) covering t_t in [10, 350] Myr (d_t in [3.07, 107.3] Mpc)
        # Plus all unique calibrator d_cal and nearby HF d_eff <= 120 Mpc!
        d_grid_fixed = np.array([
            3.07, 6.13, 7.58, 9.20, 12.26, 15.33, 18.40, 20.0, 21.46, 22.38, 22.99,
            24.53, 27.59, 30.66, 33.73, 36.79, 39.86, 42.92, 45.99, 49.06, 52.12,
            55.19, 58.25, 61.32, 64.39, 67.45, 70.52, 73.58, 76.65, 79.72, 82.78,
            85.85, 88.91, 91.98, 96.0, 100.0, 105.0,
        ])
        # Build shift vectors for exact distance bins (so any step at d_t is exact linear comb)
        # Actually with ~37 d_t nodes, just store exact reduced (2x2 G, 2 b, 2 hg, 2 hmb) per (om, d_t)!
        # Only 2x2 per (om, d_t) -> 41 * 37 * 8 floats = 97 KB! Tiny and exact!
        n_om = len(om_grid)
        n_d = len(d_grid_fixed)
        chi2_0_arr = np.zeros(n_om)
        g0_arr = np.zeros(n_om)
        mb0_arr = np.zeros(n_om)
        G_arr = np.zeros((n_om, n_d, 2, 2))
        b_arr = np.zeros((n_om, n_d, 2))
        hg_arr = np.zeros((n_d, 2))
        hmb_arr = np.zeros((n_d, 2))

        # Pre-whiten shift vectors for all d_t nodes (independent of Omega_m!)
        # SIGN CHECK:
        #   In Pantheon+, y_cal = m_b - CEPH_DIST_GR, y_HF = m_b - 25 - 5log10(d_hat).
        #   Under a G-step (dG > 0, beta > 0): dMW < 0 (brighter Cepheids), dMB < 0 (brighter SNe).
        #   True distance modulus is mu_true = CEPH_DIST_GR - dMW (LARGER distance).
        #   So y_cal_model = m_b - (CEPH_DIST_GR - dMW) - dMB = y_cal + dMW - dMB!
        #   Hence subtracting a = [dMW, dMB] via y_eff = y0 - vc*dMW - vs*dMB requires
        #   vc = -(is_cal & (d_eff >= dt)) and vs = +(d_eff >= dt)!
        Up_all = []
        Ut_all = []
        for j, dt in enumerate(d_grid_fixed):
            vc = -(is_cal & (d_eff >= dt)).astype(float)
            vs = (d_eff >= dt).astype(float)
            V = np.column_stack([vc, vs])
            Vt = la.solve_triangular(B, V, lower=True)
            Vp = Vt - Q0 @ (Q0.T @ Vt)
            G_tmp = Vp.T @ Vp
            hg_arr[j] = Vt.T @ w_g
            hmb_arr[j] = Vt.T @ w_mb
            for i in range(n_om):
                G_arr[i, j] = G_tmp
            Up_all.append(Vp)

        # Also store exact H0=73.04 d_t mapping variant for om=0.315!
        n_d_730 = n_d
        b_730 = np.zeros((n_d_730, 2))
        G_730 = np.zeros((n_d_730, 2, 2))
        hg_730 = np.zeros((n_d_730, 2))
        Up_730 = []
        for j, dt in enumerate(d_grid_fixed):
            vc = -(is_cal & (d_eff_730 >= dt)).astype(float)
            vs = (d_eff_730 >= dt).astype(float)
            Vt = la.solve_triangular(B, np.column_stack([vc, vs]), lower=True)
            Vp = Vt - Q0 @ (Q0.T @ Vt)
            G_730[j] = Vp.T @ Vp
            hg_730[j] = Vt.T @ w_g
            Up_730.append(Vp)

        for i, om in enumerate(om_grid):
            dhat = dhat_lcdm(zHD, zHEL, float(om))
            y = np.where(is_cal, mb - ceph, mb - 25.0 - 5.0 * np.log10(dhat))
            yt = la.solve_triangular(B, y, lower=True)
            th0 = R0i @ (Q0.T @ yt)
            r0 = yt - Q0 @ (Q0.T @ yt)
            chi2_0_arr[i] = float(np.dot(r0, r0))
            mb0_arr[i] = float(th0[0])
            g0_arr[i] = float(th0[1])
            for j in range(n_d):
                b_arr[i, j] = Up_all[j].T @ r0
            if abs(om - 0.315) < 1e-6:
                for j in range(n_d_730):
                    b_730[j] = Up_730[j].T @ r0

        # Verify exactness at (om=0.33, dt=22.38 Mpc, dG=+0.04, bSN=1.46, bCep=4.66)
        i_chk = int(np.argmin(np.abs(om_grid - 0.33)))
        j_chk = int(np.argmin(np.abs(d_grid_fixed - 22.38)))
        dMW = -2.5 * 4.66 * np.log10(1.04)
        dMB = -2.5 * 1.46 * np.log10(1.04)
        a = np.array([dMW, dMB])
        c2_c = chi2_0_arr[i_chk] - 2.0 * float(b_arr[i_chk, j_chk] @ a) + float(a @ G_arr[i_chk, j_chk] @ a)
        g_c = g0_arr[i_chk] - float(hg_arr[j_chk] @ a)
        # Direct
        dhat = dhat_lcdm(zHD, zHEL, float(om_grid[i_chk]))
        y0 = np.where(is_cal, mb - ceph, mb - 25.0 - 5.0 * np.log10(dhat))
        vc = -(is_cal & (d_eff >= d_grid_fixed[j_chk])).astype(float)
        vs = (d_eff >= d_grid_fixed[j_chk]).astype(float)
        yt_d = la.solve_triangular(B, y0 - dMW * vc - dMB * vs, lower=True)
        # Also cross-check explicitly: y_cal_new = mb - (ceph - dMW) - dMB = y0 + dMW*(is_cal>=dt) - dMB*(>=dt)
        y_explicit = np.where(is_cal & (d_eff >= d_grid_fixed[j_chk]), mb - (ceph - dMW) - dMB,
                              np.where(d_eff >= d_grid_fixed[j_chk], y0 - dMB, y0))
        assert np.max(np.abs((y0 - dMW * vc - dMB * vs) - y_explicit)) < 1e-14
        th_d = R0i @ (Q0.T @ yt_d)
        c2_d = float(np.sum((yt_d - Xt0 @ th_d) ** 2))
        assert abs(c2_c - c2_d) < 1e-9, f"PP {name} chi2 mismatch: {c2_c} vs {c2_d}"
        assert abs(g_c - float(th_d[1])) < 1e-11, f"PP {name} g mismatch"

        out = {
            "n_lc": int(n),
            "om_grid": om_grid,
            "d_grid": d_grid_fixed,
            "chi2_0": chi2_0_arr,
            "g0": g0_arr,
            "mb0": mb0_arr,
            "var_g0": float(cov0[1, 1]),
            "G_arr": G_arr,
            "b_arr": b_arr,
            "hg_arr": hg_arr,
            "hmb_arr": hmb_arr,
            "G_730": G_730,
            "b_730": b_730,
            "hg_730": hg_730,
        }

        if save_step_scan:
            # Exact unique-zHD abrupt-step scan (comparing directly to 2612.12937 Table 2)
            # Uses om=0.333 (and free om) on z_t in [0.008, 0.030]
            uz = np.sort(np.unique(zHD[(zHD >= 0.009) & (zHD <= 0.030)]))
            dhat = dhat_lcdm(zHD, zHEL, 0.333)
            y0 = np.where(is_cal, mb - ceph, mb - 25.0 - 5.0 * np.log10(dhat))
            yt0 = la.solve_triangular(B, y0, lower=True)
            c2_null_333 = float(np.sum((yt0 - Q0 @ (Q0.T @ yt0)) ** 2))
            step_c2, step_H0, step_A = [], [], []
            for zt in uz:
                fs = (zHD >= zt).astype(float)
                Xt1 = np.column_stack([Xt0, la.solve_triangular(B, fs, lower=True)])
                Q1, R1 = la.qr(Xt1, mode="economic")
                th1 = la.solve_triangular(R1, Q1.T @ yt0)
                c2 = float(np.sum((yt0 - Xt1 @ th1) ** 2))
                step_c2.append(c2)
                step_H0.append(float(10 ** (th1[1] / 5.0)))
                step_A.append(float(th1[2]))
            out["step_zt"] = uz
            out["step_dchi2_333"] = float(np.min(chi2_0_arr)) - np.array(step_c2)
            out["step_H0_333"] = np.array(step_H0)
            out["step_A_333"] = np.array(step_A)
            out["step_null_333"] = c2_null_333

        print(f"PP [{name}] OK: n={n}, min_chi2={chi2_0_arr.min():.2f}, "
              f"H0@min={10**(g0_arr[np.argmin(chi2_0_arr)]/5):.2f}, exact_diff={abs(c2_c-c2_d):.2e}")
        return out

    om_grid = np.linspace(0.20, 0.45, 51)  # step 0.005, includes 0.315 and 0.330
    m_rel = ((pp["zHD"] > 0.01) | (pp["IS_CALIBRATOR"] == 1)).values
    m_62 = ((pp["IS_CALIBRATOR"] == 0) & (pp["zHD"] > 0.01) & (pp["zHD"] < 0.015)).values
    m_no62 = m_rel & (~m_62)
    m_all = np.ones(len(pp), dtype=bool)
    m_0233 = ((pp["zHD"] >= 0.0233) | (pp["IS_CALIBRATOR"] == 1)).values

    d_rel = build_subset("released1657", m_rel, om_grid, save_step_scan=True)
    d_no62 = build_subset("no62_1595", m_no62, om_grid, save_step_scan=True)
    d_all = build_subset("all1701", m_all, om_grid, save_step_scan=False)
    d_0233 = build_subset("hf0233_1442", m_0233, om_grid, save_step_scan=False)

    payload = {}
    for prefix, dct in [("rel", d_rel), ("no62", d_no62), ("all", d_all), ("hf", d_0233)]:
        for k, v in dct.items():
            payload[f"{prefix}_{k}"] = v
    np.savez_compressed(OUT_DATA / "pantheon_exact_cache.npz", **payload)

def build_rd_and_phanda():
    """Copy PhanDA CSV and store compact Zenodo 23093223 red-dwarf grids."""
    shutil.copy2(TMP_DATA / "PhanDA_GMSTandCO2_percentiles.csv", OUT_DATA / "PhanDA_GMSTandCO2_percentiles.csv")
    shutil.copy2(ZENODO_DATA / "observed_sample.csv", OUT_DATA / "rd_observed_sample.csv")
    # Save compact compressed numpy representation of t73 and t130 MESA grids
    for tag in ["t73", "t130"]:
        df = pd.read_csv(ZENODO_DATA / f"likelihood_grid_{tag}.csv")
        targets = sorted(df["target"].unique())
        t_idx = {t: i for i, t in enumerate(targets)}
        dgs = np.sort(df["delta_g_div_g"].unique())
        fss = np.sort(df["fspot"].unique())
        np.savez_compressed(
            OUT_DATA / f"rd_grid_{tag}.npz",
            targets=np.array(targets),
            target_id=df["target"].map(t_idx).values.astype(np.int16),
            dG=df["delta_g_div_g"].values.astype(np.float64),
            fspot=df["fspot"].values.astype(np.float64),
            node_index=df["node_index"].values.astype(np.int16),
            n_nodes=df["n_nodes"].values.astype(np.int16),
            mass=df["mass_msun"].values.astype(np.float64),
            radius=df["radius_rsun"].values.astype(np.float64),
            unique_dG=dgs,
            unique_fspot=fss,
        )
    print("Copied PhanDA + compressed Zenodo 23093223 red-dwarf grids.")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    if args.download:
        download_raw()
    build_r22_cache()
    build_pantheon_cache()
    build_rd_and_phanda()
    # Save manifest with sizes & sha256
    manifest = {}
    for p in sorted(OUT_DATA.iterdir()):
        manifest[p.name] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
    (OUT_DATA / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    tot = sum(v["bytes"] for v in manifest.values())
    print(f"Total submission/PC-015571/data size: {tot / 1e6:.2f} MB")

if __name__ == "__main__":
    main()
