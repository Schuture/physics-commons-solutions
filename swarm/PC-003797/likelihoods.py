"""Self-contained public cosmology likelihood suite for PC-003797 and PC-013790.

Wraps official public datasets (no Zenodo access required):
  1. Planck 2018 low-ell TT (Commander native, ell=2..29)
  2. Planck SRoll2 low-ell EE (native lookup table, ell=2..29)
  3. Planck 2018 plik_lite high-ell TT/TE/EE (native; cut TT<=1000, TE/EE<=600 for P-ACT)
  4. ACT DR6 foreground-marginalized CMB-only (act_dr6_cmb_sacc.fits)
  5. SPT-3G D1 TnE lite via candl (196 bandpowers; internal tau prior NOT double-counted)
  6. ACT DR6 + Planck PR4 CMB lensing (act_dr6_lenslike v1.2, actplanck_baseline)
  7. DESI DR2 BAO (13 Gaussian data points + covariance)
  8. Pantheon+ uncalibrated SNe Ia (zHD > 0.01, exact analytic M_B marginalization)
     and Pantheon+SH0ES (IS_CALIBRATOR Cepheid hosts + Hubble flow)
  9. External compressed LSS S_8 priors (explicitly labeled as Gaussian/split-normal
     compressions, NOT full tomographic likelihoods):
       - DES Y6 3x2pt: S_8 = 0.789 +/- 0.012 (cited in arXiv:2607.13283 Sec. V.6)
       - KiDS-Legacy:  S_8 = 0.815 (+0.016 / -0.021) (cited in arXiv:2607.13283 fn. 11)
       - eRASS1:       S_8 = 0.85 +/- 0.01 (arXiv:2609.07834 Table 2)
       - SH0ES M_B:    M_B = -19.253 +/- 0.027 (arXiv:2505.08051 / 2607.13283)
       - SH0ES H_0:    H_0 = 73.04 +/- 1.04 km/s/Mpc

All chi2 values satisfy chi2 = -2 ln L (up to dataset-specific additive constants).
Calibration nuisance parameters (A_planck, A_act, P_act, Tcal, Ecal) can be profiled
internally with exact Gaussian priors:
  A_planck ~ N(1, 0.0025^2)
  A_act    ~ N(1, 0.003^2)   [or optionally tied A_planck = A_act]
  P_act    in [0.9, 1.1]
  Tcal     ~ N(1, 0.00360^2)
  Ecal     in [0.9, 1.1]
"""

from __future__ import annotations

import os
import warnings
from pathlib import Path
from typing import Dict, Iterable, Optional, Tuple

import numpy as np
from scipy.interpolate import InterpolatedUnivariateSpline
from scipy.io import FortranFile
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

T_CMB_UK = 2.7255e6
C_KM_S = 299792.458


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


class PlanckLowTT:
    """Native Python Planck 2018 Commander low-ell TT (ell=2..29)."""

    def __init__(self, data_dir: Path, lmin: int = 2, lmax: int = 29):
        self.lmin, self.lmax = lmin, lmax
        cov = np.loadtxt(data_dir / "cov.txt")[: lmax - 1, : lmax - 1]
        self._covinv = np.linalg.inv(cov)
        self._mu = np.ascontiguousarray(np.loadtxt(data_dir / "mu.txt")[: lmax - 1])
        mu_sigma = np.zeros(lmax + 1)
        mu_sigma[lmin:] = np.loadtxt(data_dir / "mu_sigma.txt")[: lmax - 1]

        spline_cl = np.loadtxt(data_dir / "cl2x_1.txt")[:, : lmax - 1]
        spline_val = np.loadtxt(data_dir / "cl2x_2.txt")[:, : lmax - 1]
        self._spline, self._dspline = [], []
        self._bounds = np.zeros((lmax - lmin + 1, 2))
        nbins = spline_val.shape[0]
        for i in range(lmax - lmin + 1):
            j = 0
            while abs(spline_val[j, i] + 5.0) < 1e-4:
                j += 1
            self._bounds[i, 0] = spline_cl[j + 2, i]
            j = nbins - 1
            while abs(spline_val[j, i] - 5.0) < 1e-4:
                j -= 1
            self._bounds[i, 1] = spline_cl[j - 2, i]
            sp = InterpolatedUnivariateSpline(spline_cl[:, i], spline_val[:, i])
            self._spline.append(sp)
            self._dspline.append(sp.derivative())
        self._offset = 0.0
        self._offset = self.loglike(mu_sigma, 1.0)

    def loglike(self, dl_tt: np.ndarray, A_planck: float = 1.0) -> float:
        th = dl_tt[self.lmin : self.lmax + 1] / (A_planck * A_planck)
        if np.any(th < self._bounds[:, 0]) or np.any(th > self._bounds[:, 1]):
            return -np.inf
        logl = 0.0
        x = np.empty_like(th)
        for i, (sp, dsp, cl) in enumerate(zip(self._spline, self._dspline, th)):
            d = float(dsp(cl))
            if d <= 0.0:
                return -np.inf
            logl += np.log(d)
            x[i] = float(sp(cl))
        delta = x - self._mu
        return float(logl - 0.5 * (delta @ self._covinv @ delta) - self._offset)

    def chi2(self, dl_tt: np.ndarray, A_planck: float = 1.0) -> float:
        return -2.0 * self.loglike(dl_tt, A_planck)


class PlanckSRoll2EE:
    """Native Python Planck SRoll2 low-ell EE (ell=2..29)."""

    def __init__(self, data_dir: Path):
        self._lmin, self._lmax, self._step = 2, 29, 0.0001
        self.probEE = np.loadtxt(data_dir / "sroll2_prob_table.txt")

    def loglike(self, dl_ee: np.ndarray, A_planck: float = 1.0) -> float:
        idx = (dl_ee[self._lmin : self._lmax + 1] / (A_planck * A_planck * self._step)).astype(int)
        if np.any(idx < 0) or np.any(idx >= self.probEE.shape[0]):
            return -np.inf
        return float(np.take_along_axis(self.probEE, idx[np.newaxis, :], 0).sum())

    def chi2(self, dl_ee: np.ndarray, A_planck: float = 1.0) -> float:
        return -2.0 * self.loglike(dl_ee, A_planck)


class PlanckPlikLite:
    """Native Python Planck 2018 plik_lite with optional ACT-cut multipole limits."""

    def __init__(self, data_dir: Path, lmax_cuts: Tuple[int, int, int] = (1000, 600, 600)):
        nbins = (215, 199, 199)
        tot = sum(nbins)
        offset_l = 30
        data = np.loadtxt(data_dir / "cl_cmb_plik_v22.dat")
        blmin = np.loadtxt(data_dir / "blmin.dat").astype(int) + offset_l
        blmax = np.loadtxt(data_dir / "blmax.dat").astype(int) + offset_l
        weights = np.loadtxt(data_dir / "bweight.dat")
        ls = np.arange(len(weights)) + offset_l
        # Convert D_ell = l(l+1)C_l/(2pi) -> C_l weights
        weights = weights * (2.0 * np.pi / (ls * (ls + 1.0)))
        self.weights = np.hstack((np.zeros(offset_l), weights))
        self.blmin = blmin
        self.blmax = blmax
        self.lmax = 2508

        f = FortranFile(data_dir / "c_matrix_plik_v22.dat", "r")
        cov = f.read_reals(dtype=float).reshape((tot, tot))
        cov = np.tril(cov) + np.tril(cov, -1).T

        # Precompute binning matrix M (tot x (lmax+1)) per spectrum for fast @
        self.nbins = nbins
        self.keep_masks = []
        keep_idx = []
        ix = 0
        for nbin, lcut in zip(nbins, lmax_cuts):
            inds = np.arange(nbin, dtype=int)
            keep = blmax[inds] <= lcut
            self.keep_masks.append(inds[keep])
            keep_idx.append(inds[keep] + ix)
            ix += nbin
        self.keep_idx = np.hstack(keep_idx)
        self.n_data = len(self.keep_idx)
        self.x_data = data[self.keep_idx, 1]
        cov_cut = cov[np.ix_(self.keep_idx, self.keep_idx)]
        self.invcov = np.linalg.inv(cov_cut)

        # Build sparse-like compact binning matrices for TT, TE, EE
        self.M = []
        for inds in self.keep_masks:
            m = np.zeros((len(inds), self.lmax + 1))
            for row, bi in enumerate(inds):
                m[row, blmin[bi] : blmax[bi] + 1] = self.weights[blmin[bi] : blmax[bi] + 1]
            self.M.append(m)

    def chi2(self, dl_tt: np.ndarray, dl_te: np.ndarray, dl_ee: np.ndarray, A_planck: float = 1.0) -> float:
        parts = [m @ d[: self.lmax + 1] for m, d in zip(self.M, (dl_tt, dl_te, dl_ee)) if m.shape[0] > 0]
        pred = np.concatenate(parts) / (A_planck * A_planck)
        diff = self.x_data - pred
        return float(diff @ self.invcov @ diff)


class ACTDR6Lite:
    """ACT DR6 foreground-marginalized CMB-only likelihood from SACC FITS."""

    def __init__(self, sacc_path: Path, ell_cuts: Optional[Dict[str, Tuple[float, float]]] = None):
        import sacc

        warnings.filterwarnings("ignore", message=".*sacc_ordering.*")
        if ell_cuts is None:
            ell_cuts = {"TT": (600, 6500), "TE": (600, 6500), "EE": (600, 6500)}
        sf = sacc.Sacc.load_fits(str(sacc_path))
        pol_dt = {"t": "0", "e": "e", "b": "b"}

        self.spec_meta = []
        keep_ind = []
        self.lmax_theory = 0
        for pol in ("TT", "TE", "EE"):
            t1, t2 = pol_dt[pol[0].lower()], pol_dt[pol[1].lower()]
            dt = f"cl_{t1}{t2}"
            for tr1, tr2 in sf.get_tracer_combinations(dt):
                lmin, lmax = ell_cuts[pol]
                ls, mu, ind = sf.get_ell_cl(dt, tr1, tr2, return_ind=True)
                mask = (ls >= lmin) & (ls <= lmax)
                if np.any(mask):
                    win = sf.get_bandpower_windows(ind[mask])
                    self.spec_meta.append({
                        "pol": pol.lower(),
                        "spec": mu[mask],
                        "win_T": win.weight.T.copy(),
                        "ls": win.values.astype(int).copy(),
                    })
                    keep_ind.append(ind[mask])
                    self.lmax_theory = max(self.lmax_theory, int(win.values.max()))
        idx_all = np.concatenate(keep_ind)
        self.data_vec = np.concatenate([m["spec"] for m in self.spec_meta])
        self.n_data = len(self.data_vec)
        cov = sf.covariance.covmat[np.ix_(idx_all, idx_all)]
        self.invcov = np.linalg.inv(cov)

    def _raw_pred(self, dl: Dict[str, np.ndarray]) -> np.ndarray:
        parts = []
        for m in self.spec_meta:
            arr = dl[m["pol"]]
            ls = m["ls"]
            vals = np.zeros(len(ls))
            ok = ls < len(arr)
            vals[ok] = arr[ls[ok]]
            parts.append(m["win_T"] @ vals)
        return np.concatenate(parts)

    def chi2(self, dl: Dict[str, np.ndarray], A_act: float = 1.0, P_act: float = 1.0) -> float:
        parts = []
        for m in self.spec_meta:
            arr = dl[m["pol"]]
            ls = m["ls"]
            vals = np.zeros(len(ls))
            ok = ls < len(arr)
            vals[ok] = arr[ls[ok]]
            scale = A_act * A_act
            if m["pol"][0] == "e":
                scale *= P_act
            if m["pol"][1] == "e":
                scale *= P_act
            parts.append((m["win_T"] @ vals) / scale)
        diff = self.data_vec - np.concatenate(parts)
        return float(diff @ self.invcov @ diff)


class SPT3GD1Lite:
    """SPT-3G D1 TnE lite likelihood (196 bandpowers) via candl, NO internal tau prior."""

    def __init__(self, yaml_path: Optional[Path] = None):
        import candl
        import spt_candl_data

        if yaml_path is None:
            yaml_path = Path(spt_candl_data.__file__).parent / "SPT3G_D1_TnE_v0" / "lite" / "SPT3G_D1_TnE_lite.yaml"
        # Suppress verbose candl banner
        import contextlib, io

        with contextlib.redirect_stdout(io.StringIO()):
            self.like = candl.Like(str(yaml_path))
        self.n_data = len(self.like.data_bandpowers)
        self.lmax_need = int(self.like.ells.max())
        self.invcov = np.linalg.inv(np.asarray(self.like.covariance, dtype=float))

    def chi2(self, dl: Dict[str, np.ndarray], Tcal: float = 1.0, Ecal: float = 1.0) -> float:
        # candl expects D_ell starting from ell=2!
        pars = {
            "Dl": {
                "TT": dl["tt"][2 : self.lmax_need + 1],
                "TE": dl["te"][2 : self.lmax_need + 1],
                "EE": dl["ee"][2 : self.lmax_need + 1],
            },
            "Tcal": float(Tcal),
            "Ecal": float(Ecal),
            "tau": 0.051,  # unused by chi_square (priors excluded)
        }
        return float(self.like.chi_square(pars))


class ACTPlanckLensing:
    """ACT DR6 + Planck PR4 CMB lensing likelihood (actplanck_baseline, v1.2)."""

    def __init__(self, data_dir: Path, variant: str = "actplanck_baseline", lmax: int = 4000):
        import act_dr6_lenslike as al

        self.al = al
        self.lmax = lmax
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.data_dict = al.load_data(
                variant=variant,
                lens_only=False,
                like_corrections=True,
                ddir=str(data_dir) + "/",
            )
        self.n_data = len(self.data_dict["data_binned_clkk"])

    def chi2(self, cl_raw: Dict[str, np.ndarray]) -> float:
        # act_dr6_lenslike expects C_ell (NO l(l+1)/2pi) in muK^2, and dimensionless C_L^{kk}
        # Note classy lensed_cl returns dimensionless C_ell (TT/EE/TE/BB) and C_L^{pp} (pp).
        lmax = min(self.lmax, len(cl_raw["tt"]) - 1, len(cl_raw["pp"]) - 1)
        ell = np.arange(lmax + 1, dtype=float)
        t2 = T_CMB_UK ** 2
        cl_tt = cl_raw["tt"][: lmax + 1] * t2
        cl_ee = cl_raw["ee"][: lmax + 1] * t2
        cl_te = cl_raw["te"][: lmax + 1] * t2
        cl_bb = cl_raw["bb"][: lmax + 1] * t2
        cl_kk = 0.25 * (ell * (ell + 1.0)) ** 2 * cl_raw["pp"][: lmax + 1]
        trim = min(2998, lmax)
        lnl = self.al.generic_lnlike(
            self.data_dict, ell, cl_kk, ell, cl_tt, cl_ee, cl_te, cl_bb, trim_lmax=trim
        )
        return float(-2.0 * lnl)


class DESIDR2BAO:
    """DESI DR2 BAO Gaussian likelihood (13 data points + full covariance)."""

    def __init__(self, data_dir: Path):
        rows = []
        with open(data_dir / "desi_gaussian_bao_ALL_GCcomb_mean.txt") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                z, val, qty = s.split()
                rows.append((float(z), float(val), qty))
        self.zs = np.array([r[0] for r in rows])
        self.mean = np.array([r[1] for r in rows])
        self.qtys = [r[2] for r in rows]
        self.cov = np.loadtxt(data_dir / "desi_gaussian_bao_ALL_GCcomb_cov.txt")
        self.invcov = np.linalg.inv(self.cov)
        self.n_data = len(self.mean)

    def chi2(self, cosmo) -> float:
        rs = cosmo.rs_drag()
        pred = np.empty(self.n_data)
        for i, (z, qty) in enumerate(zip(self.zs, self.qtys)):
            da = cosmo.angular_distance(z)
            dm = da * (1.0 + z)
            dh = C_KM_S / (cosmo.Hubble(z) * C_KM_S)  # Hubble(z) in Mpc^-1 => 1/H(z) in Mpc
            if qty == "DM_over_rs":
                pred[i] = dm / rs
            elif qty == "DH_over_rs":
                pred[i] = dh / rs
            elif qty == "DV_over_rs":
                pred[i] = (z * dm * dm * dh) ** (1.0 / 3.0) / rs
            else:
                raise ValueError(f"Unknown BAO quantity {qty}")
        diff = pred - self.mean
        return float(diff @ self.invcov @ diff)


class PantheonPlus:
    """Pantheon+ SNe Ia (uncalibrated zHD>0.01 analytic M_B marg., or +SH0ES Cepheids)."""

    def __init__(self, dat_path: Path, cov_path: Path, include_shoes: bool = False):
        with open(dat_path) as f:
            header = f.readline().strip().split()
        col = {k: i for i, k in enumerate(header)}
        raw = np.loadtxt(dat_path, skiprows=1, dtype=str)
        zhd = raw[:, col["zHD"]].astype(float)
        zhel = raw[:, col["zHEL"]].astype(float)
        mb = raw[:, col["m_b_corr"]].astype(float)
        is_cal = raw[:, col["IS_CALIBRATOR"]].astype(int)
        ceph = raw[:, col["CEPH_DIST"]].astype(float)

        with open(cov_path) as f:
            n = int(f.readline().strip())
        cov = np.loadtxt(cov_path, skiprows=1).reshape((n, n))

        if include_shoes:
            mask = (zhd > 0.023) | (is_cal == 1)
        else:
            mask = zhd > 0.01
        self.zhd = zhd[mask]
        self.zhel = zhel[mask]
        self.mb = mb[mask]
        self.is_cal = is_cal[mask]
        self.ceph = ceph[mask]
        self.include_shoes = include_shoes
        self.n_data = int(mask.sum())
        cov_sub = cov[np.ix_(mask, mask)]
        self.invcov = np.linalg.inv(cov_sub)
        self._ones = np.ones(self.n_data)
        self._cinv_1 = self.invcov @ self._ones
        self._denom = float(self._ones @ self._cinv_1)

    def chi2(self, cosmo, mb_prior: Optional[Tuple[float, float]] = None) -> float:
        # Compute model distance modulus mu = 5 log10((1+zhel)*(1+zhd)*d_A) + 25
        # Use vectorized background interpolation for speed.
        bg = cosmo.get_background()
        z_bg = bg["z"][::-1]
        chi_bg = bg["comov. dist."][::-1]  # Mpc
        chi = np.interp(self.zhd, z_bg, chi_bg)
        dl = (1.0 + self.zhel) * chi
        mu_th = 5.0 * np.log10(dl) + 25.0
        if self.include_shoes:
            mu_th = np.where(self.is_cal == 1, self.ceph, mu_th)
        delta = self.mb - mu_th  # = M_B + noise
        cinv_d = self.invcov @ delta
        b = float(self._ones @ cinv_d)
        c = float(delta @ cinv_d)
        if mb_prior is None:
            # Analytic profiling/marginalization over M_B (identical to chi2_min over M_B)
            return c - b * b / self._denom
        mu0, sig0 = mb_prior
        # Exact minimization of (delta - M)^T C^-1 (delta - M) + (M - mu0)^2 / sig0^2
        w0 = 1.0 / (sig0 * sig0)
        m_hat = (b + w0 * mu0) / (self._denom + w0)
        return c - 2.0 * m_hat * b + m_hat * m_hat * self._denom + w0 * (m_hat - mu0) ** 2


def s8_prior_chi2(s8: float, name: str) -> float:
    """External compressed S_8 priors (NOT full tomographic likelihoods)."""
    if name == "DES_Y6":
        return ((s8 - 0.789) / 0.012) ** 2
    if name == "KiDS_Legacy":
        # Split-normal S_8 = 0.815 (+0.016 / -0.021)
        sig = 0.016 if s8 >= 0.815 else 0.021
        return ((s8 - 0.815) / sig) ** 2
    if name == "KiDS_Legacy_sym":
        return ((s8 - 0.815) / 0.0185) ** 2
    if name == "eRASS1":
        return ((s8 - 0.85) / 0.01) ** 2
    raise ValueError(f"Unknown S8 prior: {name}")


class CosmologyLikelihoodSuite:
    """Loads all public likelihoods once and evaluates any requested subset."""

    def __init__(self, root: Optional[Path] = None, load_full_planck: bool = False):
        if root is None:
            root = _repo_root()
        src = root / ".tmp" / "src"
        self.low_tt = PlanckLowTT(src / "planck_2018_lowT")
        self.low_ee = PlanckSRoll2EE(src / "planck_sroll2_lowE")
        self.plik_cut = PlanckPlikLite(src / "planck_2018_pliklite_native", lmax_cuts=(1000, 600, 600))
        self.plik_full = (
            PlanckPlikLite(src / "planck_2018_pliklite_native", lmax_cuts=(2508, 1996, 1996))
            if load_full_planck
            else None
        )
        self.act_dr6 = ACTDR6Lite(src / "DR6-ACT-lite" / "act_dr6_cmbonly" / "data" / "act_dr6_cmb_sacc.fits")
        self.spt_d1 = SPT3GD1Lite()
        self.lensing = ACTPlanckLensing(src / "act_dr6_lenslike" / "act_dr6_lenslike" / "data" / "v1.2")
        self.desi_dr2 = DESIDR2BAO(src / "bao_data" / "desi_bao_dr2")
        self.pp = PantheonPlus(src / "Pantheon+SH0ES.dat", src / "Pantheon+SH0ES_STAT+SYS.cov", include_shoes=False)
        self.pps = PantheonPlus(src / "Pantheon+SH0ES.dat", src / "Pantheon+SH0ES_STAT+SYS.cov", include_shoes=True)

    @staticmethod
    def _class_to_dl_cl(cosmo, lmax: int = 4100) -> Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray]]:
        cl_raw = cosmo.lensed_cl(lmax)
        ell = cl_raw["ell"].astype(float)
        fac = ell * (ell + 1.0) / (2.0 * np.pi) * (T_CMB_UK ** 2)
        dl = {k: cl_raw[k] * fac for k in ("tt", "te", "ee", "bb")}
        return dl, cl_raw

    def evaluate_components(
        self,
        cosmo,
        cal: Optional[Dict[str, float]] = None,
        lmax: int = 4100,
        profile_cal: bool = True,
        tie_planck_act: bool = False,
        include_full_planck: bool = False,
    ) -> Dict[str, float]:
        """Compute individual chi2 contributions (with optional internal calibration profiling)."""
        dl, cl_raw = self._class_to_dl_cl(cosmo, lmax=lmax)
        if cal is None:
            cal = {"A_planck": 1.0, "A_act": 1.0, "P_act": 1.0, "Tcal": 1.0, "Ecal": 1.0}

        if profile_cal:
            # Profile ACT (A_act, P_act) + Planck (A_planck) jointly
            if tie_planck_act:
                def obj_pa(x):
                    a, p = x
                    if not (0.95 < a < 1.05 and 0.9 <= p <= 1.1):
                        return 1e12
                    return (
                        self.plik_cut.chi2(dl["tt"], dl["te"], dl["ee"], a)
                        + self.act_dr6.chi2(dl, a, p)
                        + ((a - 1.0) / 0.003) ** 2
                    )
                res_pa = minimize(obj_pa, [cal["A_act"], cal["P_act"]], method="Nelder-Mead",
                                  options={"xatol": 1e-5, "fatol": 1e-4, "maxiter": 200})
                a_act, p_act = float(res_pa.x[0]), float(res_pa.x[1])
                a_pl = a_act
                prior_pa = ((a_act - 1.0) / 0.003) ** 2
            else:
                def obj_pl(a):
                    a = float(a[0])
                    if not (0.95 < a < 1.05):
                        return 1e12
                    return (
                        self.plik_cut.chi2(dl["tt"], dl["te"], dl["ee"], a)
                        + ((a - 1.0) / 0.0025) ** 2
                    )
                res_pl = minimize(obj_pl, [cal["A_planck"]], method="Nelder-Mead",
                                  options={"xatol": 1e-5, "fatol": 1e-4, "maxiter": 100})
                a_pl = float(res_pl.x[0])

                def obj_act(x):
                    a, p = x
                    if not (0.95 < a < 1.05 and 0.9 <= p <= 1.1):
                        return 1e12
                    return self.act_dr6.chi2(dl, a, p) + ((a - 1.0) / 0.003) ** 2
                res_act = minimize(obj_act, [cal["A_act"], cal["P_act"]], method="Nelder-Mead",
                                   options={"xatol": 1e-5, "fatol": 1e-4, "maxiter": 200})
                a_act, p_act = float(res_act.x[0]), float(res_act.x[1])
                prior_pa = ((a_pl - 1.0) / 0.0025) ** 2 + ((a_act - 1.0) / 0.003) ** 2

            # Profile SPT (Tcal, Ecal) independently
            def obj_spt(x):
                t, e = x
                if not (0.95 < t < 1.05 and 0.9 <= e <= 1.1):
                    return 1e12
                return self.spt_d1.chi2(dl, t, e) + ((t - 1.0) / 0.00360) ** 2
            res_spt = minimize(obj_spt, [cal["Tcal"], cal["Ecal"]], method="Nelder-Mead",
                               options={"xatol": 1e-5, "fatol": 1e-4, "maxiter": 200})
            tcal, ecal = float(res_spt.x[0]), float(res_spt.x[1])
            prior_spt = ((tcal - 1.0) / 0.00360) ** 2
        else:
            a_pl, a_act, p_act, tcal, ecal = cal["A_planck"], cal["A_act"], cal["P_act"], cal["Tcal"], cal["Ecal"]
            prior_pa = ((a_act - 1.0) / 0.003) ** 2 if tie_planck_act else ((a_pl - 1.0) / 0.0025) ** 2 + ((a_act - 1.0) / 0.003) ** 2
            prior_spt = ((tcal - 1.0) / 0.00360) ** 2

        out = {
            "low_tt": self.low_tt.chi2(dl["tt"], a_pl),
            "low_ee": self.low_ee.chi2(dl["ee"], a_pl),
            "plik_cut": self.plik_cut.chi2(dl["tt"], dl["te"], dl["ee"], a_pl),
            "act_dr6": self.act_dr6.chi2(dl, a_act, p_act),
            "spt_d1": self.spt_d1.chi2(dl, tcal, ecal),
            "prior_pa": prior_pa,
            "prior_spt": prior_spt,
            "lensing": self.lensing.chi2(cl_raw),
            "desi_dr2": self.desi_dr2.chi2(cosmo),
            "pantheon_plus": self.pp.chi2(cosmo),
            "pantheon_plus_shoes": self.pps.chi2(cosmo),
            "pantheon_plus_mb": self.pp.chi2(cosmo, mb_prior=(-19.253, 0.027)),
            "A_planck": a_pl, "A_act": a_act, "P_act": p_act, "Tcal": tcal, "Ecal": ecal,
        }
        if include_full_planck and self.plik_full is not None:
            out["plik_full"] = self.plik_full.chi2(dl["tt"], dl["te"], dl["ee"], a_pl)
        return out

    def profile_dataset_chi2(
        self,
        cosmo,
        dataset: str,
        lmax: int = 4100,
        tie_planck_act: bool = False,
        s8_prior: Optional[str] = None,
    ) -> Tuple[float, Dict[str, float]]:
        """Profile calibrations specifically for the selected dataset combination."""
        dl, cl_raw = self._class_to_dl_cl(cosmo, lmax=lmax)
        use_spt = dataset in ("CMB_SPA", "CMB_SPA_DESI", "CMB_SPA_DESI_PP", "CMB_SPA_DESI_PPS", "SPT_ONLY")
        use_pact = dataset in ("P_ACT", "P_ACT_L", "P_ACT_L_DESI", "P_ACT_L_DESI_PP", "CMB_SPA", "CMB_SPA_DESI", "CMB_SPA_DESI_PP", "CMB_SPA_DESI_PPS")
        use_lens = dataset in ("P_ACT_L", "P_ACT_L_DESI", "P_ACT_L_DESI_PP", "CMB_SPA", "CMB_SPA_DESI", "CMB_SPA_DESI_PP", "CMB_SPA_DESI_PPS")
        use_desi = dataset in ("P_ACT_L_DESI", "P_ACT_L_DESI_PP", "CMB_SPA_DESI", "CMB_SPA_DESI_PP", "CMB_SPA_DESI_PPS")
        use_pp = dataset in ("P_ACT_L_DESI_PP", "CMB_SPA_DESI_PP")
        use_pps = dataset == "CMB_SPA_DESI_PPS"

        tot = 0.0
        parts: Dict[str, float] = {}
        if use_pact:
            # Precompute raw binned theory vectors once (100x faster Nelder-Mead calibration profiling!)
            pl_raw = np.concatenate([m @ d[: self.plik_cut.lmax + 1] for m, d in zip(self.plik_cut.M, (dl["tt"], dl["te"], dl["ee"])) if m.shape[0] > 0])
            act_raw_parts = []
            act_n_e = []
            for m in self.act_dr6.spec_meta:
                arr = dl[m["pol"]]; ls = m["ls"]
                vals = np.zeros(len(ls)); ok = ls < len(arr); vals[ok] = arr[ls[ok]]
                act_raw_parts.append(m["win_T"] @ vals)
                act_n_e.append(np.full(len(m["spec"]), (1 if m["pol"][0] == "e" else 0) + (1 if m["pol"][1] == "e" else 0), dtype=int))
            act_raw = np.concatenate(act_raw_parts)
            act_ne = np.concatenate(act_n_e)
            pl_data, pl_icov = self.plik_cut.x_data, self.plik_cut.invcov
            act_data, act_icov = self.act_dr6.data_vec, self.act_dr6.invcov

            if tie_planck_act:
                def obj_pa(x):
                    a, p = x
                    if not (0.95 < a < 1.05 and 0.9 <= p <= 1.1):
                        return 1e12
                    d1 = pl_data - pl_raw / (a * a)
                    d2 = act_data - act_raw / ((a * a) * (p ** act_ne))
                    return float(d1 @ pl_icov @ d1 + d2 @ act_icov @ d2 + ((a - 1.0) / 0.003) ** 2)
                res = minimize(obj_pa, [1.0, 1.0], method="Nelder-Mead",
                               options={"xatol": 1e-5, "fatol": 1e-4, "maxiter": 200})
                a_pl = a_act = float(res.x[0]); p_act = float(res.x[1])
                parts["prior_pa"] = ((a_act - 1.0) / 0.003) ** 2
            else:
                def obj_pl(x):
                    a = float(x[0])
                    if not (0.95 < a < 1.05):
                        return 1e12
                    d1 = pl_data - pl_raw / (a * a)
                    return float(d1 @ pl_icov @ d1 + ((a - 1.0) / 0.0025) ** 2)
                res_pl = minimize(obj_pl, [1.0], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-4, "maxiter": 100})
                a_pl = float(res_pl.x[0])
                def obj_act(x):
                    a, p = x
                    if not (0.95 < a < 1.05 and 0.9 <= p <= 1.1):
                        return 1e12
                    d2 = act_data - act_raw / ((a * a) * (p ** act_ne))
                    return float(d2 @ act_icov @ d2 + ((a - 1.0) / 0.003) ** 2)
                res_act = minimize(obj_act, [1.0, 1.0], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-4, "maxiter": 200})
                a_act, p_act = float(res_act.x[0]), float(res_act.x[1])
                parts["prior_pa"] = ((a_pl - 1.0) / 0.0025) ** 2 + ((a_act - 1.0) / 0.003) ** 2
            parts["low_tt"] = self.low_tt.chi2(dl["tt"], a_pl)
            parts["low_ee"] = self.low_ee.chi2(dl["ee"], a_pl)
            d1 = pl_data - pl_raw / (a_pl * a_pl)
            d2 = act_data - act_raw / ((a_act * a_act) * (p_act ** act_ne))
            parts["plik_cut"] = float(d1 @ pl_icov @ d1)
            parts["act_dr6"] = float(d2 @ act_icov @ d2)
            parts["A_planck"] = a_pl; parts["A_act"] = a_act; parts["P_act"] = p_act
            tot += parts["low_tt"] + parts["low_ee"] + parts["plik_cut"] + parts["act_dr6"] + parts["prior_pa"]
        if use_spt:
            def obj_spt(x):
                t, e = x
                if not (0.95 < t < 1.05 and 0.9 <= e <= 1.1):
                    return 1e12
                return self.spt_d1.chi2(dl, float(t), float(e)) + ((float(t) - 1.0) / 0.00360) ** 2
            res_s = minimize(obj_spt, [1.0, 1.0], method="Nelder-Mead",
                             options={"xatol": 1e-4, "fatol": 1e-3, "maxiter": 120})
            tcal, ecal = float(res_s.x[0]), float(res_s.x[1])
            parts["spt_d1"] = self.spt_d1.chi2(dl, tcal, ecal)
            parts["prior_spt"] = ((tcal - 1.0) / 0.00360) ** 2
            parts["Tcal"] = tcal; parts["Ecal"] = ecal
            tot += parts["spt_d1"] + parts["prior_spt"]
            if dataset == "SPT_ONLY":
                tau = cosmo.pars.get("tau_reio", 0.051)
                parts["prior_tau"] = ((tau - 0.051) / 0.006) ** 2
                tot += parts["prior_tau"]
        if use_lens:
            parts["lensing"] = self.lensing.chi2(cl_raw)
            tot += parts["lensing"]
        if use_desi:
            parts["desi_dr2"] = self.desi_dr2.chi2(cosmo)
            tot += parts["desi_dr2"]
        if use_pp:
            parts["pantheon_plus"] = self.pp.chi2(cosmo)
            tot += parts["pantheon_plus"]
        if use_pps:
            parts["pantheon_plus_shoes"] = self.pps.chi2(cosmo)
            tot += parts["pantheon_plus_shoes"]
        if s8_prior is not None:
            s8 = cosmo.sigma8() * (cosmo.Omega_m() / 0.3) ** 0.5
            parts[f"s8_{s8_prior}"] = s8_prior_chi2(s8, s8_prior)
            tot += parts[f"s8_{s8_prior}"]
        return float(tot), parts
