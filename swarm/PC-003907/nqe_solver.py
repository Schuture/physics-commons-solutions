#!/usr/bin/env python3
"""Exact H-preconditioned Riemannian solver for quartic, cubic, and PHM NQEs
on harmonic and Hertzian sphere packings dumped by jam_nqe.

Preconditioning identity (exact):
  F_4(z)   = 2 ln kappa - ln chi,   grad F_4   = 4 (H z / kappa - r_4(z) / chi)
  F_3(z)   = 3 ln kappa - 2 ln|tau|, grad F_3  = 6 (H z / kappa - r_3(z) / tau)
  F_PHM(z) = 2 ln kappa - ln D,     grad F_PHM = 4 (H z / kappa - r_D(z) / D)
Multiplying -grad F_k by H^{-1} (strictly PD on zero-COM subspace) yields
the guaranteed descent direction:
  d_k(z) = c_k * H^{-1} r_k(z) - z,   c_k = kappa / (chi, tau, or D)
which eliminates the O(10^4 - 10^10) conditioning of H near unjamming!
"""
import struct, sys, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def load_packing(path):
    with open(path, "rb") as f:
        magic = f.read(8)
        assert magic == b"JAMPKG01", f"Bad magic {magic}"
        dim, N, hk = struct.unpack("<iii", f.read(12))
        L, alpha = struct.unpack("<dd", f.read(16))
        rad = np.frombuffer(f.read(8 * N), dtype="<f8").copy()
        pos = np.frombuffer(f.read(8 * N * dim), dtype="<f8").copy().reshape(N, dim)
    return dim, N, bool(hk), L, alpha, rad, pos

def build_contacts(dim, N, hk, L, alpha, rad, pos):
    # Fast cell list in pure numpy/python for N up to 65k
    rmax = 2.0 * float(rad.max())
    nc = max(1, int(np.floor(L / rmax)))
    if nc >= 3:
        # Use scipy cKDTree with PBC boxsize=L!
        from scipy.spatial import cKDTree
        pos_w = np.mod(pos, L)
        tree = cKDTree(pos_w, boxsize=L)
        pairs = tree.query_pairs(r=rmax, output_type="ndarray")
        if len(pairs) == 0:
            return None
        ii, jj = pairs[:, 0], pairs[:, 1]
    else:
        ii, jj = np.triu_indices(N, k=1)
    dx = pos[jj] - pos[ii]
    dx -= L * np.rint(dx / L)
    r2 = np.sum(dx * dx, axis=1)
    l0 = rad[ii] + rad[jj]
    mask = r2 < l0 * l0
    ii, jj, dx, r2, l0 = ii[mask], jj[mask], dx[mask], r2[mask], l0[mask]
    r = np.sqrt(r2)
    d = l0 - r
    keep = d > 0.0
    ii, jj, dx, r, l0, d = ii[keep], jj[keep], dx[keep], r[keep], l0[keep], d[keep]

    if hk and alpha == 2.0:
        g1 = -d
        g2 = np.ones_like(d)
        g3 = np.zeros_like(d)
        g4 = np.zeros_like(d)
        phi = 0.5 * d * d
    else:
        invl = 1.0 / l0
        x = d * invl
        phi = (1.0 / alpha) * (x ** alpha)
        g1 = -invl * (x ** (alpha - 1.0))
        g2 = (alpha - 1.0) * (invl ** 2) * (x ** (alpha - 2.0))
        g3 = -(alpha - 1.0) * (alpha - 2.0) * (invl ** 3) * (x ** (alpha - 3.0))
        g4 = (alpha - 1.0) * (alpha - 2.0) * (alpha - 3.0) * (invl ** 4) * (x ** (alpha - 4.0))

    ir = 1.0 / r
    psi1 = g1 * ir
    psi2 = g2 * ir**2 - g1 * ir**3
    psi3 = g3 * ir**3 - 3.0 * g2 * ir**4 + 3.0 * g1 * ir**5
    psi4 = g4 * ir**4 - 6.0 * g3 * ir**5 + 15.0 * g2 * ir**6 - 15.0 * g1 * ir**7
    return dict(i=ii, j=jj, dx=dx, r=r, l0=l0, ov=d, phi=phi, g1=g1, g2=g2,
                psi1=psi1, psi2=psi2, psi3=psi3, psi4=psi4)

def build_hessian(dim, N, ct):
    i, j = ct["i"].astype(np.int64), ct["j"].astype(np.int64)
    dx, psi1, psi2 = ct["dx"], ct["psi1"], ct["psi2"]
    K = psi2[:, None, None] * (dx[:, :, None] * dx[:, None, :])
    for a in range(dim):
        K[:, a, a] += psi1
    rows, cols, vals = [], [], []
    for a in range(dim):
        ia, ja = i * dim + a, j * dim + a
        for b in range(dim):
            ib, jb = i * dim + b, j * dim + b
            kab = K[:, a, b]
            rows.extend([ia, ja, ia, ja])
            cols.extend([ib, jb, jb, ib])
            vals.extend([kab, kab, -kab, -kab])
    ndof = N * dim
    H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(ndof, ndof)).tocsc()
    return 0.5 * (H + H.T)

class PackingOps:
    def __init__(self, dim, N, hk, L, alpha, rad, pos, build_lu=True, shift_rel=-1e-13):
        self.dim = dim
        self.N = N
        self.ndof = N * dim
        self.hk = hk
        self.L = L
        self.alpha = alpha
        self.rad = rad
        self.pos = pos
        self.ct = build_contacts(dim, N, hk, L, alpha, rad, pos)
        self.H = build_hessian(dim, N, self.ct)
        self.dmax = float(self.H.diagonal().max())
        self.tvecs = np.zeros((self.ndof, dim), dtype=np.float64)
        for a in range(dim):
            self.tvecs[a::dim, a] = 1.0 / np.sqrt(N)
        self.lu = None
        if build_lu:
            # Tiny positive shift lifts exact zero translational modes to +1e-13*dmax,
            # leaving all genuine modes lam >> 1e-10*dmax intact!
            self.shift_lu = 1e-13 * self.dmax
            self.lu = spla.splu((self.H + self.shift_lu * sp.eye(self.ndof, format="csc")).tocsc())
        # Precompute Jacobi diag for fallback CG
        self.hdiag = np.maximum(self.H.diagonal(), 1e-14 * self.dmax)

    def proj_com_unit(self, z):
        z = z.copy()
        z -= self.tvecs @ (self.tvecs.T @ z)
        return z / np.linalg.norm(z)

    def proj_com(self, z):
        return z - self.tvecs @ (self.tvecs.T @ z)

    def solve_H(self, rhs, rtol=1e-11):
        r = self.proj_com(rhs)
        if self.lu is not None:
            u = self.proj_com(self.lu.solve(r))
            # One step of iterative refinement if needed!
            res = self.proj_com(r - self.H @ u)
            if np.linalg.norm(res) > 1e-11 * np.linalg.norm(r):
                u = self.proj_com(u + self.lu.solve(res))
            return u
        # PCG fallback
        M = spla.LinearOperator((self.ndof, self.ndof), matvec=lambda x: x / self.hdiag)
        u, info = spla.cg(self.H, r, rtol=rtol, atol=0.0, maxiter=25000, M=M)
        return self.proj_com(u)

    def shear_modulus(self):
        vol = self.L ** self.dim
        ct = self.ct
        dx, dy = ct["dx"][:, 0], ct["dx"][:, 1]
        psi1, psi2 = ct["psi1"], ct["psi2"]
        c_born = float(np.sum(psi2 * (dx * dy) ** 2 + psi1 * dy ** 2))
        Xi = np.zeros((self.N, self.dim), dtype=np.float64)
        dg = np.zeros((len(dx), self.dim), dtype=np.float64)
        dg[:, 0] = psi2 * dx * dy * dx + psi1 * dy
        dg[:, 1] = psi2 * dx * dy * dy + psi1 * dx
        if self.dim == 3:
            dg[:, 2] = psi2 * dx * dy * ct["dx"][:, 2]
        np.add.at(Xi, ct["j"], -dg)
        np.add.at(Xi, ct["i"], dg)
        u = self.solve_H(Xi.ravel())
        mu_na = float(Xi.ravel() @ u) / vol
        return c_born / vol - mu_na, c_born / vol, mu_na

    def low_modes(self, k=10):
        if self.lu is not None:
            # Shift-invert with tiny negative shift? Wait: self.lu has +shift_lu (safe for lam >> 1e-12*dmax)
            # For exact shift-invert near 0, use self.lu directly: eigenvalues of (H + sI)^-1 with COM projected out are 1/(lam+s)!
            # Even better: positive shift +1e-13*dmax is strictly SPD! Wait: smallest lam is O(1e-7..1e-2) >> 1e-13!
            # And if lam_1 were ~1e-11, check residual!
            def mv(x):
                return self.proj_com(self.lu.solve(self.proj_com(x)))
            op = spla.LinearOperator((self.ndof, self.ndof), matvec=mv, dtype=np.float64)
            w_inv, V = spla.eigsh(op, k=k, which="LM", tol=1e-11)
            evals = np.empty(k)
            res = np.empty(k)
            for m in range(k):
                v = self.proj_com_unit(V[:, m])
                V[:, m] = v
                Hv = self.H @ v
                lam = float(v @ Hv)
                evals[m] = lam
                res[m] = np.linalg.norm(Hv - lam * v) / max(np.linalg.norm(Hv), 1e-30)
            ord_ = np.argsort(evals)
            return evals[ord_], V[:, ord_].T, res[ord_]
        # LOBPCG fallback
        rng = np.random.default_rng(0)
        X0 = self.proj_com(rng.standard_normal((self.ndof, k)))
        M = spla.LinearOperator((self.ndof, self.ndof), matvec=lambda x: x / self.hdiag)
        evals, V = spla.lobpcg(self.H, X0, Y=self.tvecs, M=M, largest=False, tol=1e-8, maxiter=2500)
        res = np.empty(k)
        for m in range(k):
            v = self.proj_com_unit(V[:, m])
            V[:, m] = v
            Hv = self.H @ v
            lam = float(v @ Hv)
            evals[m] = lam
            res[m] = np.linalg.norm(Hv - lam * v) / max(np.linalg.norm(Hv), 1e-30)
        ord_ = np.argsort(evals)
        return evals[ord_], V[:, ord_].T, res[ord_]

    def eval_scalars(self, z):
        ct = self.ct
        Z = z.reshape(self.N, self.dim)
        dz = Z[ct["j"]] - Z[ct["i"]]
        p = np.sum(ct["dx"] * dz, axis=1)
        b = np.sum(dz * dz, axis=1)
        p2 = p * p
        kappa = float(np.sum(ct["psi2"] * p2 + ct["psi1"] * b))
        tau = float(np.sum(ct["psi3"] * (p2 * p) + 3.0 * ct["psi2"] * p * b))
        chi = float(np.sum(ct["psi4"] * (p2 * p2) + 6.0 * ct["psi3"] * p2 * b + 3.0 * ct["psi2"] * b * b))
        D = float(np.sum(b * b))
        return kappa, tau, chi, D

    def eval_rhs(self, kind, z):
        # Returns (kappa, denom, rhs_vec) where rhs_vec = U^(4):::zzz (q), U^(3)::zz (c), sum b z_ij (phm)
        ct = self.ct
        Z = z.reshape(self.N, self.dim)
        dz = Z[ct["j"]] - Z[ct["i"]]
        p = np.sum(ct["dx"] * dz, axis=1)
        b = np.sum(dz * dz, axis=1)
        p2 = p * p
        kappa = float(np.sum(ct["psi2"] * p2 + ct["psi1"] * b))
        if kind == "quartic":
            denom = float(np.sum(ct["psi4"] * (p2 * p2) + 6.0 * ct["psi3"] * p2 * b + 3.0 * ct["psi2"] * b * b))
            cx = ct["psi4"] * (p2 * p) + 3.0 * ct["psi3"] * p * b
            cz = 3.0 * ct["psi3"] * p2 + 3.0 * ct["psi2"] * b
        elif kind == "cubic":
            denom = float(np.sum(ct["psi3"] * (p2 * p) + 3.0 * ct["psi2"] * p * b))
            cx = ct["psi3"] * p2 + ct["psi2"] * b
            cz = 2.0 * ct["psi2"] * p
        elif kind == "phm":
            denom = float(np.sum(b * b))
            cx = np.zeros_like(b)
            cz = b
        else:
            raise ValueError(kind)
        fe = cx[:, None] * ct["dx"] + cz[:, None] * dz
        rhs = np.zeros((self.N, self.dim), dtype=np.float64)
        np.add.at(rhs, ct["j"], fe)
        np.add.at(rhs, ct["i"], -fe)
        return kappa, denom, rhs.ravel()

    def cost(self, kind, kappa, denom):
        if kappa <= 0.0:
            return np.inf
        if kind in ("quartic", "phm"):
            if denom <= 0.0:
                return np.inf
            return 2.0 * np.log(kappa) - np.log(denom)
        else:
            if abs(denom) <= 1e-300:
                return np.inf
            return 3.0 * np.log(kappa) - 2.0 * np.log(abs(denom))

    def minimize_nqe(self, kind, z0, rtol=1e-10, max_iter=400):
        """H-preconditioned Riemannian Barzilai-Borwein + monotone safeguard solver.
        Direction d = c * H^{-1} r(z) - z is EXACTLY -M^{-1} grad F_k with M = (w/kappa) H SPD."""
        z = self.proj_com_unit(z0)
        kappa, denom, rhs = self.eval_rhs(kind, z)
        F = self.cost(kind, kappa, denom)
        if not np.isfinite(F):
            return dict(ok=False, z=z, iters=0, eq_res=np.inf)
        tau_sign = 1.0 if (kind != "cubic" or denom >= 0.0) else -1.0

        z_prev = None
        d_prev = None
        it = 0
        for it in range(1, max_iter + 1):
            Hz = self.H @ z
            c = kappa / denom
            res_vec = Hz - c * rhs
            eq_res = float(np.linalg.norm(res_vec) / max(np.linalg.norm(Hz), 1e-300))
            if eq_res < rtol:
                break
            u = self.solve_H(rhs)
            d = self.proj_com(c * u - z)
            w_scale = 6.0 if kind == "cubic" else 4.0
            dg = (w_scale / kappa) * float(res_vec @ d)
            if dg >= 0.0 or not np.isfinite(dg):
                break

            # Barzilai-Borwein step length in the H-metric (fallback to 1.0)
            step0 = 1.0
            if z_prev is not None:
                s_bb = z - z_prev
                y_bb = -(d - d_prev)  # change in preconditioned gradient -d
                sy = float(s_bb @ y_bb)
                yy = float(y_bb @ y_bb)
                ss = float(s_bb @ s_bb)
                if sy > 1e-18 and yy > 1e-24:
                    step0 = (sy / yy) if (it % 2 == 0) else (ss / sy)
                    step0 = float(np.clip(step0, 0.1, 4.0))

            # Try step0, then 1.0 if step0 != 1.0 failed, then backtrack
            accepted = False
            trials = [step0]
            if abs(step0 - 1.0) > 0.15:
                trials.append(1.0)
            for st_base in trials:
                step = st_base
                for _ in range(25):
                    zn = self.proj_com_unit(z + step * d)
                    kn, dn, rhsn = self.eval_rhs(kind, zn)
                    Fn = self.cost(kind, kn, dn)
                    sign_ok = (kind != "cubic") or (dn * tau_sign > 0.0)
                    if sign_ok and np.isfinite(Fn) and (Fn <= F + 1e-4 * step * dg):
                        z_prev, d_prev = z, d
                        z, kappa, denom, rhs, F = zn, kn, dn, rhsn, Fn
                        accepted = True
                        break
                    step *= 0.5
                if accepted:
                    break
            if not accepted:
                break

        # Orient cubic so tau < 0
        if kind == "cubic":
            _, t_chk, _, _ = self.eval_scalars(z)
            if t_chk > 0.0:
                z = -z
        kappa, tau, chi, D = self.eval_scalars(z)
        _, _, rhs_f = self.eval_rhs(kind, z)
        Hz = self.H @ z
        denom_f = chi if kind == "quartic" else (tau if kind == "cubic" else D)
        eq_res = float(np.linalg.norm(Hz - (kappa / denom_f) * rhs_f) / max(np.linalg.norm(Hz), 1e-300))
        return dict(ok=(eq_res < 1e-5), z=z, iters=it, eq_res=eq_res,
                    kappa=kappa, tau=tau, chi=chi, D_phm=D, F=F)

    def analyze_mode(self, z):
        ct = self.ct
        dim, N = self.dim, self.N
        Z = z.reshape(N, dim)
        n2 = np.sum(Z * Z, axis=1)
        Ne = float((n2.sum() ** 2) / np.sum(n2 * n2))
        dz = Z[ct["j"]] - Z[ct["i"]]
        p = np.sum(ct["dx"] * dz, axis=1)
        b = np.sum(dz * dz, axis=1)
        upar = p / ct["r"]
        uperp2 = np.maximum(0.0, b - upar * upar)
        f_perp2 = float(np.sum(uperp2) / max(np.sum(b), 1e-300))
        be = ct["psi2"] * p * p + ct["psi1"] * b
        dE = np.zeros(N, dtype=np.float64)
        np.add.at(dE, ct["i"], 0.25 * be)
        np.add.at(dE, ct["j"], 0.25 * be)
        # Contact breaking distances (along +z and -z)
        pos_m = upar > 0.0
        neg_m = upar < 0.0
        s_bp = float(np.min(ct["ov"][pos_m] / upar[pos_m])) if np.any(pos_m) else np.inf
        s_bn = float(np.min(ct["ov"][neg_m] / (-upar[neg_m]))) if np.any(neg_m) else np.inf
        f_neg_E = float(np.sum(-dE[dE < 0.0]) / max(np.sum(np.abs(dE)), 1e-300))

        # Core center: particle with lowest energy (or largest |z_i|^2 if all dE >= 0)
        core_i = int(np.argmin(dE)) if np.min(dE) < 0.0 else int(np.argmax(n2))
        dr_vec = self.pos - self.pos[core_i]
        dr_vec -= self.L * np.rint(dr_vec / self.L)
        dist = np.linalg.norm(dr_vec, axis=1)
        ord_ = np.argsort(dist)
        dist_s = dist[ord_]
        dE_s = dE[ord_]
        rmax = 0.5 * self.L
        in_box = dist_s <= rmax
        cum = np.cumsum(dE_s[in_box])
        ds = dist_s[in_box]
        if np.any(cum < 0.0):
            idx_min = int(np.argmin(cum))
            xi2 = float(ds[idx_min])
            after = np.where((np.arange(len(cum)) > idx_min) & (cum >= 0.0))[0]
            xi3 = float(ds[after[0]]) if len(after) > 0 else float(rmax)
        else:
            xi2, xi3 = 0.0, 0.0

        # Binned delta E(r) and r^{2(d-1)} <|z|^2>
        bw = 0.5
        nb = max(1, int(rmax / bw))
        bi = np.clip((dist / bw).astype(np.int64), 0, nb - 1)
        msk = dist < rmax
        cnt = np.bincount(bi[msk], minlength=nb)
        sumE = np.bincount(bi[msk], weights=dE[msk], minlength=nb)
        sumN2 = np.bincount(bi[msk], weights=n2[msk], minlength=nb)
        rmid = (np.arange(nb) + 0.5) * bw
        valid = cnt > 0
        avgE = np.zeros(nb)
        avgE[valid] = sumE[valid] / cnt[valid]
        xi1 = 0.0
        saw_neg = False
        for bidx in range(nb):
            if not valid[bidx]:
                continue
            if avgE[bidx] < 0.0:
                saw_neg = True
            elif saw_neg:
                xi1 = float(rmid[bidx])
                break
        if saw_neg and xi1 == 0.0:
            xi1 = float(rmax)
        avgN2 = np.zeros(nb)
        avgN2[valid] = sumN2[valid] / cnt[valid]
        rpow = avgN2 * (rmid ** (2.0 * (dim - 1)))
        xi_pi = float(rmid[int(np.argmax(rpow))]) if np.any(valid) else 0.0

        kappa, tau, chi, D = self.eval_scalars(z)
        s_c = (2.0 * kappa / abs(tau)) if abs(tau) > 1e-300 else np.inf
        # Check exact energy barrier along +z using harmonic-to-breaking curve:
        # U(s) = 0.5*kappa*s^2 + (1/6)*tau*s^3 + (1/24)*chi*s^4
        disc = 0.25 * tau * tau - (2.0 / 3.0) * kappa * chi
        s_s4 = np.inf
        if disc >= 0.0 and tau < 0.0 and abs(chi) > 1e-300:
            s_cand = (0.5 * (-tau) - np.sqrt(disc)) / ((1.0 / 3.0) * chi)
            if s_cand > 0.0:
                s_s4 = float(s_cand)
        return dict(kappa=kappa, omega=np.sqrt(max(kappa, 0.0)), tau=tau, chi=chi, D_phm=D,
                    Ne=Ne, chi_Ne=chi * Ne,
                    spm_ratio=(tau * tau / (kappa * chi)) if (kappa * chi > 0) else np.nan,
                    xi1=xi1, xi2=xi2, xi3=xi3, xi_pi=xi_pi,
                    f_neg_E=f_neg_E, f_perp2=f_perp2,
                    s_break_pos=s_bp, s_break_neg=s_bn, s_c=s_c, s_saddle_4=s_s4,
                    core_i=core_i)

    def dipole_response(self, contact_idx):
        ct = self.ct
        i, j = int(ct["i"][contact_idx]), int(ct["j"][contact_idx])
        n = ct["dx"][contact_idx] / ct["r"][contact_idx]
        f = np.zeros((self.N, self.dim), dtype=np.float64)
        f[j] = n
        f[i] = -n
        u = self.solve_H(f.ravel())
        return self.proj_com_unit(u), self.proj_com_unit(f.ravel())

if __name__ == "__main__":
    pk_path = sys.argv[1]
    t0 = time.time()
    dim, N, hk, L, alpha, rad, pos = load_packing(pk_path)
    ops = PackingOps(dim, N, hk, L, alpha, rad, pos, build_lu=(dim == 2 or N <= 5000))
    mu, mb, mna = ops.shear_modulus()
    evals, vecs, res = ops.low_modes(k=6)
    print(f"Loaded {pk_path}: dim={dim} N={N} nct={len(ops.ct['i'])} L={L:.6f} mu={mu:.8e} (setup+eig {time.time()-t0:.2f}s)")
    print("evals:", [f"{e:.6e}" for e in evals], "res:", [f"{r:.1e}" for r in res])
    for m in range(3):
        z0 = vecs[m]
        st0 = ops.analyze_mode(z0)
        print(f"  [harm {m}] w={st0['omega']:.6e} Ne={st0['Ne']:.2f} chi={st0['chi']:.4e} xi1={st0['xi1']:.2f} xi2={st0['xi2']:.2f} xi3={st0['xi3']:.2f} xi_pi={st0['xi_pi']:.2f} s_bp={st0['s_break_pos']:.3e} s_bn={st0['s_break_neg']:.3e} s_c={st0['s_c']:.3e}")
        t1 = time.time()
        rq = ops.minimize_nqe("quartic", z0, rtol=1e-10, max_iter=300)
        sq = ops.analyze_mode(rq["z"])
        ov_qh = abs(float(rq["z"] @ z0))
        print(f"  [quar {m}] ok={rq['ok']} it={rq['iters']} eq={rq['eq_res']:.1e} t={time.time()-t1:.3f}s w={sq['omega']:.6e} dw2={(sq['kappa']-st0['kappa'])/sq['kappa']:.4e} ov_h={ov_qh:.6f} Ne={sq['Ne']:.2f} chiNe={sq['chi_Ne']:.3f} xi1={sq['xi1']:.2f} xi2={sq['xi2']:.2f} xi3={sq['xi3']:.2f} xi_pi={sq['xi_pi']:.2f}")
        t1 = time.time()
        rc = ops.minimize_nqe("cubic", rq["z"] if rq["ok"] else z0, rtol=1e-10, max_iter=300)
        sc = ops.analyze_mode(rc["z"])
        ov_ch = abs(float(rc["z"] @ z0))
        ov_cq = abs(float(rc["z"] @ rq["z"]))
        print(f"  [cubi {m}] ok={rc['ok']} it={rc['iters']} eq={rc['eq_res']:.1e} t={time.time()-t1:.3f}s w={sc['omega']:.6e} w3/w4={sc['omega']/sq['omega']:.4f} ov_h={ov_ch:.6f} ov_q={ov_cq:.6f} Ne={sc['Ne']:.2f} spm={sc['spm_ratio']:.4f} xi1={sc['xi1']:.2f} s_bp={sc['s_break_pos']:.3e} s_c={sc['s_c']:.3e}")
        t1 = time.time()
        rp = ops.minimize_nqe("phm", z0, rtol=1e-10, max_iter=300)
        sp_ = ops.analyze_mode(rp["z"])
        ov_pq = abs(float(rp["z"] @ rq["z"]))
        print(f"  [phm  {m}] ok={rp['ok']} it={rp['iters']} eq={rp['eq_res']:.1e} t={time.time()-t1:.3f}s w={sp_['omega']:.6e} ov_q={ov_pq:.6f} ov_h={abs(float(rp['z']@z0)):.6f} Ne={sp_['Ne']:.2f} xi1={sp_['xi1']:.2f}")
