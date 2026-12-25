"""General N-electron 3D direct constrained search (PC-011187) via multiplicative
density-gauge projection in Variational Monte Carlo (VMC).

Fast 1-electron-cached Metropolis sampling + correlated-reweighting Newton dual solver
for phi(r) = sum_{mu=1}^{M_phi} alpha_mu b_mu(r).

Supports N=3 (Li 2S) and N=4 (Be 1S) with nested correlated ansatzes:
  - Level 0: single Slater determinant + density-gauge phi(r)
  - Level 1: single Slater determinant + exact Kato e-e cusp Pade Jastrow + phi(r)
  - Level 2: multidet CSF (e.g. Be 1s^2[c0 2s^2 + c1/sqrt(3)(2px^2+2py^2+2pz^2)]) + Kato Jastrow + phi(r)
  - Level 3: extended FCI multi-determinant expansion + Kato Jastrow + phi(r)
"""
import argparse
import json
import math
import os
import time
import numpy as np
from pyscf import gto, scf, fci
from pyscf.fci import cistring
from scipy.interpolate import interp1d


def flyvbjerg_petersen(x, min_blocks=8):
    x = np.asarray(x, dtype=np.float64)
    mean = float(np.mean(x))
    errs = [float(np.std(x, ddof=1) / math.sqrt(len(x)))]
    y = x.copy()
    while len(y) >= 2 * min_blocks:
        m = len(y) // 2
        y = 0.5 * (y[:2 * m:2] + y[1:2 * m:2])
        errs.append(float(np.std(y, ddof=1) / math.sqrt(m)))
    return mean, float(max(errs))


def build_phi_basis(M_phi, Z):
    """Well-conditioned smooth Chebyshev radial basis T_k(s(r)), k=1..M_phi, in the
    rational variable s(r) = (r^2 - r0^2)/(r^2 + r0^2) in [-1, 1] (with r0 = 2.0/Z).

    Properties:
      - C^infty smooth at r=0 (s'(0)=0, zero Laplacian singularity).
      - Bounded on [0, inf) (zero tail blowup).
      - Nearly orthogonal under Be/Li radial densities (Hessian cond ~ O(10), no noise amplification!).
    """
    r0 = 2.0 / max(Z, 1.0)
    r02 = r0 * r0

    def eval_T_and_derivs(s, K):
        # T_0..T_K, T'_0..T'_K, T''_0..T''_K via exact 3-term recurrence
        T = np.empty(s.shape + (K + 1,))
        Tp = np.empty_like(T)
        Tpp = np.empty_like(T)
        T[..., 0] = 1.0; Tp[..., 0] = 0.0; Tpp[..., 0] = 0.0
        if K >= 1:
            T[..., 1] = s; Tp[..., 1] = 1.0; Tpp[..., 1] = 0.0
        for k in range(2, K + 1):
            T[..., k] = 2.0 * s * T[..., k - 1] - T[..., k - 2]
            Tp[..., k] = 2.0 * T[..., k - 1] + 2.0 * s * Tp[..., k - 1] - Tp[..., k - 2]
            Tpp[..., k] = 4.0 * Tp[..., k - 1] + 2.0 * s * Tpp[..., k - 1] - Tpp[..., k - 2]
        return T[..., 1:], Tp[..., 1:], Tpp[..., 1:]

    def eval_b_1e(r):
        r2 = r * r
        s = (r2 - r02) / (r2 + r02)
        T, _, _ = eval_T_and_derivs(s, M_phi)
        return T

    def eval_b_deriv(r):
        r2 = r * r
        den = r2 + r02
        s = (r2 - r02) / den
        # ds/dr = 4 r0^2 r / den^2
        ds = 4.0 * r02 * r / (den * den)
        # d2s/dr2 = 4 r0^2 (r0^2 - 3 r^2) / den^3
        d2s = 4.0 * r02 * (r02 - 3.0 * r2) / (den * den * den)
        # 3D Laplacian of s(r): d2s/dr2 + (2/r) ds/dr = 4 r0^2 (3 r0^2 - r^2) / den^3 (smooth at r=0!)
        lap_s = 4.0 * r02 * (3.0 * r02 - r2) / (den * den * den)
        T, Tp, Tpp = eval_T_and_derivs(s, M_phi)
        db = Tp * ds[..., None]
        lap = Tpp * (ds * ds)[..., None] + Tp * lap_s[..., None]
        return T, db, lap

    return eval_b_1e, eval_b_deriv, np.array([r0])


def exact_radial_target_moments(mol, dm1_ao, eval_b_1e, r_max=18.0, n_quad=180):
    from numpy.polynomial.legendre import leggauss
    x, wx = leggauss(n_quad)
    rs = 0.6
    delta = 2.0 * rs / r_max
    r = rs * (1.0 + x) / (1.0 - x + delta)
    w = wx * rs * (2.0 + delta) / (1.0 - x + delta) ** 2
    dirs = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=float)
    n_r = np.zeros(n_quad)
    for d in dirs:
        ao = mol.eval_gto("GTOval_sph", r[:, None] * d[None, :])
        n_r += np.einsum("pi,ij,pj->p", ao, dm1_ao, ao)
    n_r /= len(dirs)
    n_r = np.maximum(n_r, 0.0)
    wt = 4.0 * math.pi * r * r * w
    N_int = float(np.sum(wt * n_r))
    b = eval_b_1e(r)
    t = np.sum((wt * n_r)[:, None] * b, axis=0) / N_int
    mean_inv_r = float(np.sum(wt * n_r / r) / N_int)
    return t, N_int, r, w, n_r, mean_inv_r


def load_or_build_atom(symbol, spin, basis, n_det_max=20, det_thresh=0.005, cache_dir="data"):
    os.makedirs(cache_dir, exist_ok=True)
    cache_path = os.path.join(cache_dir, f"vmc_sys_{symbol}_{basis}.npz")
    mol = gto.Mole()
    mol.atom = f"{symbol} 0 0 0"
    mol.spin = spin
    mol.basis = basis
    mol.unit = "Bohr"
    mol.verbose = 0
    mol.build()

    if os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        mo_sub = d["mo_sub"]
        dets = json.loads(str(d["dets_json"]))
        dm1_ao = d["dm1_ao"]
        dm1_hf = d["dm1_hf"]
        meta = json.loads(str(d["meta_json"]))
    else:
        mf = scf.RHF(mol) if spin == 0 else scf.ROHF(mol)
        mf.conv_tol = 1e-12
        mf.kernel()
        mo = mf.mo_coeff
        cis = fci.FCI(mf)
        cis.conv_tol = 1e-12
        e_fci, civec = cis.kernel()
        nmo = mo.shape[1]
        na, nb = mol.nelec
        dm1_mo = cis.make_rdm1(civec, nmo, (na, nb))
        dm1_ao = mo @ dm1_mo @ mo.T
        t_ao = mol.intor("int1e_kin")
        v_ao = mol.intor("int1e_nuc")
        T_fci = float(np.einsum("ij,ji->", t_ao, dm1_ao))
        Vne_fci = float(np.einsum("ij,ji->", v_ao, dm1_ao))
        Vee_fci = float(e_fci - T_fci - Vne_fci)
        dm1_hf = mf.make_rdm1()
        if dm1_hf.ndim == 3:
            dm1_hf = dm1_hf[0] + dm1_hf[1]
        T_hf = float(np.einsum("ij,ji->", t_ao, dm1_hf))
        Vne_hf = float(np.einsum("ij,ji->", v_ao, dm1_hf))
        Vee_hf = float(mf.e_tot - T_hf - Vne_hf)
        stra = cistring.make_strings(range(nmo), na)
        strb = cistring.make_strings(range(nmo), nb)
        bits = lambda s: [i for i in range(nmo) if (s >> i) & 1]
        flat = np.abs(civec).ravel()
        order = np.argsort(flat)[::-1]
        raw_dets = []
        for k in order[:n_det_max]:
            ia, ib = divmod(int(k), len(strb))
            c = float(civec[ia, ib])
            if k != order[0] and abs(c) < det_thresh:
                break
            raw_dets.append((c, bits(int(stra[ia])), bits(int(strb[ib]))))
        used = sorted(set(o for _, oa, ob in raw_dets for o in (oa + ob)))
        omap = {o: i for i, o in enumerate(used)}
        dets = [[c, [omap[o] for o in oa], [omap[o] for o in ob]] for c, oa, ob in raw_dets]
        mo_sub = mo[:, used].copy()
        meta = {
            "symbol": symbol, "spin": spin, "basis": basis, "Z": float(mol.atom_charge(0)),
            "nelec": [int(na), int(nb)], "N": int(na + nb),
            "E_hf": float(mf.e_tot), "T_hf": T_hf, "Vne_hf": Vne_hf, "Vee_hf": Vee_hf, "F_hf": T_hf + Vee_hf,
            "E_fci": float(e_fci), "T_fci": T_fci, "Vne_fci": Vne_fci, "Vee_fci": Vee_fci, "F_fci": T_fci + Vee_fci,
        }
        np.savez(cache_path, mo_sub=mo_sub, dets_json=json.dumps(dets), dm1_ao=dm1_ao,
                 dm1_hf=dm1_hf, meta_json=json.dumps(meta))
    return {"mol": mol, "mo_sub": mo_sub, "dets": dets, "dm1_ao": dm1_ao, "dm1_hf": dm1_hf, **meta}


def det_val_grad_lap(orb, dorb, laporb, occ):
    M = orb.shape[0]
    ns = len(occ)
    if ns == 1:
        k = occ[0]
        return orb[:, 0, k], dorb[:, 0, :, k][:, None, :], laporb[:, 0, k][:, None]
    i0, i1 = occ[0], occ[1]
    a, b = orb[:, 0, i0], orb[:, 0, i1]
    c, d = orb[:, 1, i0], orb[:, 1, i1]
    D = a * d - b * c
    gD = np.empty((M, 2, 3))
    gD[:, 0, :] = dorb[:, 0, :, i0] * d[:, None] - dorb[:, 0, :, i1] * c[:, None]
    gD[:, 1, :] = a[:, None] * dorb[:, 1, :, i1] - b[:, None] * dorb[:, 1, :, i0]
    lD = np.empty((M, 2))
    lD[:, 0] = laporb[:, 0, i0] * d - laporb[:, 0, i1] * c
    lD[:, 1] = a * laporb[:, 1, i1] - b * laporb[:, 1, i0]
    return D, gD, lD


class DensityGaugeVMC:
    def __init__(self, sys_info, M_phi=8, use_dets=1, use_jastrow=True, j_b=1.0, j_d2=0.0):
        self.sys = sys_info
        self.mol = sys_info["mol"]
        self.Z = sys_info["Z"]
        self.na, self.nb = sys_info["nelec"]
        self.N = sys_info["N"]
        self.mo = sys_info["mo_sub"]
        self.dets = sys_info["dets"][:use_dets]
        self.det_c = np.array([d[0] for d in self.dets], dtype=np.float64)
        self.det_c /= np.linalg.norm(self.det_c)
        self.occ_u = [d[1] for d in self.dets]
        self.occ_d = [d[2] for d in self.dets]
        self.M_phi = M_phi
        self.use_jastrow = use_jastrow
        self.j_b = j_b
        self.j_d2 = j_d2
        self.eval_b_1e, self.eval_b_deriv, self.zetas = build_phi_basis(M_phi, self.Z)
        self.t_target, self.N_int, self.r_grid, self.w_grid, self.n_target, self.mean_inv_r = (
            exact_radial_target_moments(self.mol, sys_info["dm1_ao"], self.eval_b_1e)
        )
        self.p_t_fn = interp1d(
            self.r_grid, 4.0 * math.pi * self.r_grid ** 2 * self.n_target / self.N_int,
            bounds_error=False, fill_value=0.0,
        )
        self.a_cusp = np.zeros((self.N, self.N))
        for i in range(self.N):
            for j in range(self.N):
                if i == j:
                    continue
                same = (i < self.na and j < self.na) or (i >= self.na and j >= self.na)
                self.a_cusp[i, j] = 0.25 if same else 0.5

    def eval_mo_1e(self, re):
        return self.mol.eval_gto("GTOval_sph", re) @ self.mo

    def eval_slater_from_mo(self, mo, det_c=None):
        cvec = self.det_c if det_c is None else det_c
        mo_u = mo[:, :self.na, :]
        mo_d = mo[:, self.na:, :]
        Phi = np.zeros(mo.shape[0])
        for c, ou, od in zip(cvec, self.occ_u, self.occ_d):
            if self.na == 2:
                Du = mo_u[:, 0, ou[0]] * mo_u[:, 1, ou[1]] - mo_u[:, 0, ou[1]] * mo_u[:, 1, ou[0]]
            else:
                Du = mo_u[:, 0, ou[0]]
            if self.nb == 2:
                Dd = mo_d[:, 0, od[0]] * mo_d[:, 1, od[1]] - mo_d[:, 0, od[1]] * mo_d[:, 1, od[0]]
            else:
                Dd = mo_d[:, 0, od[0]]
            Phi += c * Du * Dd
        return Phi

    def eval_jastrow_sum_e(self, R, e, re, j_b, j_d2):
        if not self.use_jastrow:
            return np.zeros(R.shape[0])
        tot = np.zeros(R.shape[0])
        for j in range(self.N):
            if j == e:
                continue
            d = re - R[:, j, :]
            rij = np.sqrt(np.sum(d * d, axis=-1))
            x = rij / (1.0 + j_b * rij)
            tot += self.a_cusp[e, j] * x + j_d2 * x * x
        return tot

    def sample(self, alpha, n_walkers=2000, n_burn=100, n_steps=120, stride=4, step_size=0.32,
               j_b=None, j_d2=None, det_c=None, seed=0, R_init=None):
        rng = np.random.default_rng(seed)
        b = self.j_b if j_b is None else j_b
        d2 = self.j_d2 if j_d2 is None else j_d2
        cvec = self.det_c if det_c is None else det_c
        if R_init is None:
            # Two-scale core/valence initial distribution (core ~ 1/Z, valence ~ 1.5 bohr)
            R = rng.normal(0.0, 1.3, size=(n_walkers, self.N, 3))
            R[:, 0, :] *= 0.25 / max(self.Z / 4.0, 0.5)
            if self.N >= 2:
                R[:, self.na, :] *= 0.25 / max(self.Z / 4.0, 0.5)
        else:
            R = R_init.copy()

        mo = np.empty((n_walkers, self.N, self.mo.shape[1]))
        phi_e = np.empty((n_walkers, self.N))
        for e in range(self.N):
            mo[:, e, :] = self.eval_mo_1e(R[:, e, :])
            r_e = np.sqrt(np.sum(R[:, e, :] ** 2, axis=-1))
            phi_e[:, e] = self.eval_b_1e(r_e) @ alpha
        Phi = self.eval_slater_from_mo(mo, cvec)
        log_Phi2 = 2.0 * np.log(np.maximum(np.abs(Phi), 1e-300))

        def sweep(step_cur, scale=1.0):
            nonlocal Phi, log_Phi2
            acc_tot = 0
            s_eff = step_cur * scale
            for e in range(self.N):
                re_old = R[:, e, :]
                re_new = re_old + rng.normal(0.0, s_eff, size=(n_walkers, 3))
                mo_old_e = mo[:, e, :].copy()
                mo_new_e = self.eval_mo_1e(re_new)
                mo[:, e, :] = mo_new_e
                Phi_new = self.eval_slater_from_mo(mo, cvec)
                lP2_new = 2.0 * np.log(np.maximum(np.abs(Phi_new), 1e-300))
                r_new = np.sqrt(np.sum(re_new * re_new, axis=-1))
                phi_new_e = self.eval_b_1e(r_new) @ alpha
                dJ = self.eval_jastrow_sum_e(R, e, re_new, b, d2) - self.eval_jastrow_sum_e(R, e, re_old, b, d2)
                dlogp = (lP2_new - log_Phi2) + 2.0 * dJ + (phi_new_e - phi_e[:, e])
                acc = np.log(rng.random(n_walkers)) < dlogp
                R[acc, e, :] = re_new[acc]
                mo[acc, e, :] = mo_new_e[acc]
                mo[~acc, e, :] = mo_old_e[~acc]
                phi_e[acc, e] = phi_new_e[acc]
                Phi[acc] = Phi_new[acc]
                log_Phi2[acc] = lP2_new[acc]
                acc_tot += int(np.sum(acc))
            return acc_tot

        step = step_size
        for it in range(n_burn):
            sc = 0.45 if (it % 3 == 0) else (2.2 if (it % 3 == 1) else 1.0)
            ac = sweep(step, scale=sc)
            if it < n_burn // 2 and (it + 1) % 12 == 0:
                rate = ac / (n_walkers * self.N)
                if rate < 0.35:
                    step *= 0.85
                elif rate > 0.65:
                    step *= 1.15
        samples = []
        acc_tot = 0
        for it in range(n_steps):
            sc = 0.45 if (it % 3 == 0) else (2.2 if (it % 3 == 1) else 1.0)
            acc_tot += sweep(step, scale=sc)
            if (it + 1) % stride == 0:
                samples.append(R.copy())
        return np.concatenate(samples, axis=0), R, acc_tot / (n_steps * n_walkers * self.N), float(step)

    def solve_phi_newton(self, alpha0=None, j_b=None, j_d2=None, det_c=None,
                         n_walkers=2000, n_steps=40, stride=4, max_outer=14, tol=3e-4, seed=1):
        alpha = np.zeros(self.M_phi) if alpha0 is None else alpha0.copy()
        R_state = None
        step_size = 0.55
        last_err = np.inf
        for outer in range(max_outer):
            n_burn = 100 if outer == 0 else 32
            R_pool, R_state, acc, step_size = self.sample(
                alpha, n_walkers=n_walkers, n_burn=n_burn, n_steps=n_steps, stride=stride,
                step_size=step_size, j_b=j_b, j_d2=j_d2, det_c=det_c, seed=seed + outer * 17, R_init=R_state,
            )
            r_all = np.linalg.norm(R_pool, axis=-1)
            F = np.mean(self.eval_b_1e(r_all.ravel()).reshape(len(R_pool), self.N, self.M_phi), axis=1)
            S = len(F)
            alpha_ref = alpha.copy()
            for inner in range(15):
                lw = self.N * (F @ (alpha - alpha_ref))
                lw -= np.max(lw)
                w = np.exp(lw); w /= np.sum(w)
                ess = 1.0 / float(np.sum(w * w))
                mu = w @ F
                g = mu - self.t_target
                last_err = float(np.max(np.abs(g)))
                if last_err < tol or ess < 0.55 * S:
                    break
                Fc = F - mu[None, :]
                H = self.N * ((Fc * w[:, None]).T @ Fc)
                H[np.diag_indices_from(H)] += 1e-4 * np.maximum(np.diag(H), 1.0)
                try:
                    step = -np.linalg.solve(H, g)
                except np.linalg.LinAlgError:
                    step = -np.linalg.lstsq(H, g, rcond=1e-8)[0]
                max_lw = float(np.max(np.abs(self.N * (F @ step))))
                damp = min(1.0, 0.8 / max(max_lw, 1e-12))
                alpha = alpha + damp * step
            if last_err < tol and outer >= 1:
                break
        return alpha, R_state, last_err, float(step_size)

    def local_energies(self, R, alpha, j_b=None, j_d2=None, det_c=None):
        M = R.shape[0]
        b = self.j_b if j_b is None else j_b
        d2 = self.j_d2 if j_d2 is None else j_d2
        cvec = self.det_c if det_c is None else det_c
        coords = R.reshape(M * self.N, 3)
        ao_all = self.mol.eval_gto("GTOval_sph_deriv2", coords)
        mo = (ao_all[0] @ self.mo).reshape(M, self.N, -1)
        dx = (ao_all[1] @ self.mo).reshape(M, self.N, -1)
        dy = (ao_all[2] @ self.mo).reshape(M, self.N, -1)
        dz = (ao_all[3] @ self.mo).reshape(M, self.N, -1)
        dmo = np.stack([dx, dy, dz], axis=2)
        lapmo = ((ao_all[4] + ao_all[7] + ao_all[9]) @ self.mo).reshape(M, self.N, -1)
        mo_u, mo_d = mo[:, :self.na], mo[:, self.na:]
        dmo_u, dmo_d = dmo[:, :self.na], dmo[:, self.na:]
        lmo_u, lmo_d = lapmo[:, :self.na], lapmo[:, self.na:]

        Phi = np.zeros(M)
        gPhi = np.zeros((M, self.N, 3))
        lPhi = np.zeros((M, self.N))
        for c, ou, od in zip(cvec, self.occ_u, self.occ_d):
            Du, gDu, lDu = det_val_grad_lap(mo_u, dmo_u, lmo_u, ou)
            Dd, gDd, lDd = det_val_grad_lap(mo_d, dmo_d, lmo_d, od)
            Phi += c * Du * Dd
            gPhi[:, :self.na, :] += (c * Dd)[:, None, None] * gDu
            gPhi[:, self.na:, :] += (c * Du)[:, None, None] * gDd
            lPhi[:, :self.na] += (c * Dd)[:, None] * lDu
            lPhi[:, self.na:] += (c * Du)[:, None] * lDd

        ok = np.abs(Phi) > 1e-13
        Ps = np.where(ok, Phi, 1e-13)
        g_lnPhi = gPhi / Ps[:, None, None]
        l_Phi = lPhi / Ps[:, None]

        if self.use_jastrow:
            diff = R[:, :, None, :] - R[:, None, :, :]
            r2 = np.sum(diff * diff, axis=-1) + np.eye(self.N)[None, :, :]
            rij = np.sqrt(r2)
            den = 1.0 + b * rij
            a = self.a_cusp[None, :, :]
            up = np.where(np.eye(self.N, dtype=bool)[None, :, :], 0.0, a / (den * den) + 2.0 * d2 * rij / (den ** 3))
            upp = np.where(np.eye(self.N, dtype=bool)[None, :, :], 0.0, -2.0 * a * b / (den ** 3) + 2.0 * d2 * (1.0 - 2.0 * b * rij) / (den ** 4))
            gJ = np.sum(up[..., None] * (diff / rij[..., None]), axis=2)
            lJ = np.sum(np.where(np.eye(self.N, dtype=bool)[None, :, :], 0.0, upp + 2.0 * up / rij), axis=2)
        else:
            gJ = np.zeros((M, self.N, 3))
            lJ = np.zeros((M, self.N))

        r = np.linalg.norm(R, axis=-1)
        _, db, lapb = self.eval_b_deriv(r)
        dphi_dr = db @ alpha
        lphi = lapb @ alpha
        gphi = (dphi_dr / np.maximum(r, 1e-12))[..., None] * R

        gG = gJ + 0.5 * gphi
        lG = lJ + 0.5 * lphi
        lap_psi = l_Phi + 2.0 * np.sum(g_lnPhi * gG, axis=-1) + np.sum(gG * gG, axis=-1) + lG
        T_L = -0.5 * np.sum(lap_psi, axis=1)
        T_ibp = 0.5 * np.sum((g_lnPhi + gG) ** 2, axis=(1, 2))
        Vne_L = -self.Z * np.sum(1.0 / np.maximum(r, 1e-12), axis=1)
        diff = R[:, :, None, :] - R[:, None, :, :]
        rij = np.sqrt(np.sum(diff * diff, axis=-1) + np.eye(self.N)[None, :, :])
        inv_rij = np.where(np.eye(self.N, dtype=bool)[None, :, :], 0.0, 1.0 / np.maximum(rij, 1e-12))
        Vee_L = 0.5 * np.sum(inv_rij, axis=(1, 2))
        return T_L[ok], T_ibp[ok], Vee_L[ok], Vne_L[ok], r[ok]

    def evaluate_state(self, alpha, j_b=None, j_d2=None, det_c=None,
                       n_walkers=2500, n_burn=80, n_steps=160, stride=4, seed=101, R_init=None):
        R_prod, _, acc, _ = self.sample(
            alpha, n_walkers=n_walkers, n_burn=n_burn, n_steps=n_steps, stride=stride,
            j_b=j_b, j_d2=j_d2, det_c=det_c, seed=seed, R_init=R_init,
        )
        T_l, Ti_l, Ve_l, Vn_l, r_l = [], [], [], [], []
        chunk = 10000
        for s in range(0, len(R_prod), chunk):
            tl, ti, ve, vn, rok = self.local_energies(R_prod[s:s + chunk], alpha, j_b=j_b, j_d2=j_d2, det_c=det_c)
            T_l.append(tl); Ti_l.append(ti); Ve_l.append(ve); Vn_l.append(vn); r_l.append(rok)
        T_a = np.concatenate(T_l); Ti_a = np.concatenate(Ti_l)
        Ve_a = np.concatenate(Ve_l); Vn_a = np.concatenate(Vn_l)
        F_a = T_a + Ve_a; E_a = F_a + Vn_a
        r_samp = np.concatenate(r_l).ravel()
        mom_err = float(np.max(np.abs(np.mean(self.eval_b_1e(r_samp), axis=0) - self.t_target)))

        edges = np.linspace(0.0, 8.0, 41)
        hist, _ = np.histogram(r_samp, bins=edges, density=True)
        p_bin = np.array([np.mean(self.p_t_fn(np.linspace(edges[i], edges[i + 1], 25))) for i in range(40)])
        l1_rad = self.N * float(np.sum(np.abs(hist - p_bin)) * (edges[1] - edges[0]))

        n_time = n_steps // stride
        def st(arr):
            if len(arr) == n_time * n_walkers:
                return flyvbjerg_petersen(arr.reshape(n_time, n_walkers).mean(axis=1), min_blocks=8)
            return flyvbjerg_petersen(arr, min_blocks=16)

        Tm, Te = st(T_a); Tim, Tie = st(Ti_a); Vm, Ve = st(Ve_a)
        Vnm, Vne = st(Vn_a); Fm, Fe = st(F_a); Em, Ee = st(E_a)
        return {
            "n_samples": int(len(F_a)), "acc_rate": acc,
            "T": Tm, "T_err": Te, "T_ibp": Tim, "T_ibp_err": Tie,
            "Vee": Vm, "Vee_err": Ve, "Vne": Vnm, "Vne_err": Vne,
            "Vne_target": self.sys["Vne_fci"], "Vne_err_vs_target": Vnm - self.sys["Vne_fci"],
            "F": Fm, "F_err": Fe, "E": Em, "E_err": Ee,
            "mom_linf": mom_err, "rad_l1": l1_rad,
        }


def selftest():
    t0 = time.time()
    sys_be = load_or_build_atom("Be", 0, "cc-pVTZ", n_det_max=20)
    print(f"Loaded Be cc-pVTZ ({time.time()-t0:.1f}s): E_HF={sys_be['E_hf']:.6f} F_HF={sys_be['F_hf']:.6f} | "
          f"E_FCI={sys_be['E_fci']:.6f} F_FCI={sys_be['F_fci']:.6f} Vne_FCI={sys_be['Vne_fci']:.6f} ndets={len(sys_be['dets'])}")
    print("  top 5 dets:", [(round(d[0], 4), d[1], d[2]) for d in sys_be["dets"][:5]])

    t1 = time.time()
    v0 = DensityGaugeVMC(sys_be, M_phi=8, use_dets=1, use_jastrow=False)
    e0 = v0.evaluate_state(np.zeros(8), n_walkers=2000, n_burn=80, n_steps=160, stride=4, seed=7)
    print(f"  Bare HF ({time.time()-t1:.1f}s): T={e0['T']:.4f}+/-{e0['T_err']:.4f} (ibp={e0['T_ibp']:.4f}, ref={sys_be['T_hf']:.4f}) "
          f"Vee={e0['Vee']:.4f}+/-{e0['Vee_err']:.4f} (ref={sys_be['Vee_hf']:.4f}) E={e0['E']:.4f}+/-{e0['E_err']:.4f} (ref={sys_be['E_hf']:.4f})")

    t1 = time.time()
    v1 = DensityGaugeVMC(sys_be, M_phi=8, use_dets=1, use_jastrow=True, j_b=1.2)
    alpha, Rs, merr, _ = v1.solve_phi_newton(n_walkers=2000, n_steps=32, max_outer=10, tol=4e-4, seed=11)
    e1 = v1.evaluate_state(alpha, n_walkers=2000, n_burn=60, n_steps=160, stride=4, seed=13, R_init=Rs)
    print(f"  DCS SD+J ({time.time()-t1:.1f}s): F={e1['F']:.4f}+/-{e1['F_err']:.4f} (FCI={sys_be['F_fci']:.4f}) "
          f"Vne={e1['Vne']:.4f} (err={e1['Vne_err_vs_target']:+.4f}) E={e1['E']:.4f}+/-{e1['E_err']:.4f} "
          f"mom={e1['mom_linf']:.2e} L1={e1['rad_l1']:.4f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
