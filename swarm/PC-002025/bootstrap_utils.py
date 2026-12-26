"""Bootstrap-aware chi^2 / tension / mu_min analysis against NPLQCD (2406.09273)
publish_data.h5 (300 mu_I points, 2000 bootstraps, full correlated covariance!).
"""
import os
import numpy as np
import h5py

MPI_PHYS = 0.13957039  # GeV, exact value used in 2406.09273

def load_nplqcd(path=None):
    if path is None:
        here = os.path.dirname(os.path.abspath(__file__))
        candidates = [
            os.environ.get('NPLQCD_H5', ''),
            os.path.join(here, 'publish_data.h5'),
            os.path.join(os.getcwd(), 'publish_data.h5'),
            os.path.join(here, '..', '..', '.tmp', 'papers', 'nplqcd_2406', 'anc', 'publish_data.h5'),
        ]
        for c in candidates:
            if c and os.path.exists(c):
                path = c
                break
        if path is None:
            raise FileNotFoundError(
                "NPLQCD publish_data.h5 not found. Download from "
                "https://arxiv.org/src/2406.09273v3/anc/publish_data.h5 "
                "and place in this folder or pass NPLQCD_H5=/path/to/publish_data.h5."
            )
    with h5py.File(path, 'r') as f:
        mu_I = f['chemical_potential'][:]          # GeV, mu_I^(NPLQCD) = 2*mu
        P = f['lattice/pressure'][:]               # (300, 2000), GeV^4
        eps = f['lattice/energy_density'][:]       # (300, 2000), GeV^4
        cs2 = f['lattice/speed_of_sound2'][:]      # (300, 2000)
    # Normalize P and eps by Stefan-Boltzmann gas P_SB = mu_I^4 / (32 pi^2) = mu^4 / (2 pi^2)
    P_SB = mu_I**4 / (32.0 * np.pi**2)
    P_rat = P / P_SB[:, None]
    eps_rat = eps / (3.0 * P_SB[:, None])
    return dict(mu_I=mu_I, mu=0.5*mu_I, P_SB=P_SB, P_rat=P_rat, eps_rat=eps_rat, cs2=cs2)

def correlated_chi2(mu_I_sub, data_boot, model_vals, reg_frac=1e-6):
    """Computes full correlated chi^2 using bootstrap covariance matrix with tiny
    eigenvalue regularization (necessary because 300 points come from a smooth
    interpolation of discrete isospin-charge ensembles, so Cov is low-rank!).
    Also reports:
      - chi2_diag: uncorrelated diagonal chi^2 (standard conservative check)
      - chi2_svd:  correlated chi^2 on well-conditioned subspace (eval > reg_frac * max_eval)
      - max_pull:  max |model - mean| / sigma across the selected range
      - mean_pull: RMS |model - mean| / sigma
    """
    mean = np.mean(data_boot, axis=1)
    diff = data_boot - mean[:, None]
    cov = (diff @ diff.T) / (data_boot.shape[1] - 1)
    std = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    r = model_vals - mean
    pulls = r / std
    chi2_diag = float(np.sum(pulls**2))
    # SVD/eigendecomposition of correlation matrix for scale-free conditioning!
    D_inv = 1.0 / std
    corr = cov * D_inv[:, None] * D_inv[None, :]
    evals, evecs = np.linalg.eigh(corr)
    keep = evals > reg_frac * evals[-1]
    proj = evecs[:, keep].T @ pulls
    chi2_svd = float(np.sum(proj**2 / evals[keep]))
    dof_svd = int(np.sum(keep))
    return dict(
        n_pts=len(mu_I_sub),
        chi2_diag=chi2_diag,
        chi2_diag_per_pt=chi2_diag / len(mu_I_sub),
        chi2_svd=chi2_svd,
        dof_svd=dof_svd,
        chi2_svd_per_dof=chi2_svd / max(dof_svd, 1),
        rms_pull=float(np.sqrt(np.mean(pulls**2))),
        max_pull=float(np.max(np.abs(pulls))),
        signed_mean_pull=float(np.mean(pulls)),
    )

def theory_cs2_from_P(mu_arr, P_rat_arr):
    """Exact c_s^2 = (n_I / mu_I) / (dn_I / dmu_I) computed from P(mu) = P_SB(mu) * P_rat(mu)
    via high-order finite differences in ln(mu):
      Let f(u) = ln(P(e^u)) = 4u + ln(P_rat(e^u)).
      Since n_I ~ dP/dmu = P/mu * f'(u), dn_I/dmu = P/mu^2 * (f'' + f'*(f' - 1))
      => c_s^2 = f' / (f'' + f'*(f' - 1))!
      Check free gas: P_rat=1 => f'=4, f''=0 => c_s^2 = 4/(4*3) = 1/3! Exact!"""
    u = np.log(mu_arr)
    f = 4.0 * u + np.log(np.maximum(P_rat_arr, 1e-30))
    fp = np.gradient(f, u, edge_order=2)
    fpp = np.gradient(fp, u, edge_order=2)
    return fp / (fpp + fp * (fp - 1.0))

def theory_eps_rat_from_P(mu_arr, P_rat_arr):
    """Exact eps / eps_SB = (mu * dP/dmu - P) / (3 * P_SB) = (f' - 1) * P_rat / 3!
    Check free gas: f'=4, P_rat=1 => (4-1)*1/3 = 1! Exact!"""
    u = np.log(mu_arr)
    f = 4.0 * u + np.log(np.maximum(P_rat_arr, 1e-30))
    fp = np.gradient(f, u, edge_order=2)
    return (fp - 1.0) * P_rat_arr / 3.0

if __name__ == '__main__':
    d = load_nplqcd()
    print(f"Loaded NPLQCD: {len(d['mu_I'])} pts, mu_I in [{d['mu_I'][0]:.3f}, {d['mu_I'][-1]:.3f}] GeV")
    # Check effective rank of correlation matrix for mu_I >= 1.5 GeV (evenly strided subset)
    mask = d['mu_I'] >= 1.5
    sub_idx = np.where(mask)[0][::10]
    cov_s = np.cov(d['P_rat'][sub_idx])
    std_s = np.sqrt(np.diag(cov_s))
    corr_s = cov_s / (std_s[:, None] * std_s[None, :])
    ev = np.linalg.eigvalsh(corr_s)[::-1]
    print(f"Strided ({len(sub_idx)} pts >=1.5 GeV) corr eigenvalues:", np.round(ev[:8], 4))
