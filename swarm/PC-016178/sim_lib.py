"""Core simulation library for PC-016178:
Quantized topological pumping of coherently driven temporal Kerr solitons
in 1D coupled-ring lattices (coupled LLEs + discrete Ikeda map + FHS/BdG invariants).
"""
import ctypes
import os
import subprocess
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(_HERE, "lle_core.c")
_SO = os.path.join(_HERE, "liblle_core.so")


def _load_lib():
    if not os.path.exists(_SO) or os.path.getmtime(_SO) < os.path.getmtime(_SRC):
        subprocess.check_call(
            ["gcc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", _SO, _SRC, "-lm"]
        )
    lib = ctypes.CDLL(_SO)
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    lib.run_lle.argtypes = [
        dp, dp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        dp, dp, dp, dp, dp,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int,
        ctypes.c_int, dp, ctypes.c_int,
        ctypes.c_int, dp, dp, ctypes.c_int,
        ip, ip,
    ]
    lib.run_lle.restype = ctypes.c_int
    lib.run_ikeda.argtypes = [
        dp, dp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        dp, dp, dp, dp, dp,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        ctypes.c_int, dp, ctypes.c_int,
        ip,
    ]
    lib.run_ikeda.restype = ctypes.c_int
    return lib


_LIB = _load_lib()


def _cptr(arr):
    if arr is None:
        return ctypes.POINTER(ctypes.c_double)()
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def run_lle(
    A_init, model_type=1, q=3, pbc=1, loss_rate=1.0,
    d2=0.05, zeta0=4.9, d_zeta=2.0, J0=0.5, d_J=0.0,
    dis_z=None, dis_J=None, extra=None,
    f_vec=None, theta_start=0.0, theta_rate=0.04,
    dt=0.002, T=100.0, sample_every=200, snap_every=0,
):
    N, M = A_init.shape
    A_re = np.ascontiguousarray(A_init.real, dtype=np.float64).copy()
    A_im = np.ascontiguousarray(A_init.imag, dtype=np.float64).copy()
    if f_vec is None:
        f_re = np.zeros(N, dtype=np.float64)
        f_im = np.zeros(N, dtype=np.float64)
    else:
        f_re = np.ascontiguousarray(np.real(f_vec), dtype=np.float64)
        f_im = np.ascontiguousarray(np.imag(f_vec), dtype=np.float64)
    dz_a = None if dis_z is None else np.ascontiguousarray(dis_z, dtype=np.float64)
    dJ_a = None if dis_J is None else np.ascontiguousarray(dis_J, dtype=np.float64)
    ex_a = None if extra is None else np.ascontiguousarray(extra, dtype=np.float64)
    n_steps = int(round(T / dt))
    max_samples = n_steps // sample_every + 4
    hist = np.zeros((max_samples, 9), dtype=np.float64)
    if snap_every > 0:
        max_snaps = n_steps // snap_every + 4
        snap_re = np.zeros((max_snaps, N, M), dtype=np.float64)
        snap_im = np.zeros((max_snaps, N, M), dtype=np.float64)
    else:
        max_snaps = 0
        snap_re = None
        snap_im = None
    out_s = ctypes.c_int(0)
    out_sp = ctypes.c_int(0)
    bu = _LIB.run_lle(
        _cptr(A_re), _cptr(A_im), N, M, pbc, model_type, q,
        loss_rate, d2, zeta0, d_zeta, J0, d_J,
        _cptr(dz_a), _cptr(dJ_a), _cptr(ex_a), _cptr(f_re), _cptr(f_im),
        theta_start, theta_rate, dt, n_steps,
        sample_every, _cptr(hist), max_samples,
        snap_every, _cptr(snap_re), _cptr(snap_im), max_snaps,
        ctypes.byref(out_s), ctypes.byref(out_sp),
    )
    snaps = (snap_re[:out_sp.value] + 1j * snap_im[:out_sp.value]) if snap_every > 0 else None
    return bu, hist[:out_s.value], A_re + 1j * A_im, snaps


def run_ikeda(
    E_init, model_type=1, q=3, pbc=1,
    alpha=1e-3, theta_io=1e-3, D2=1e-4,
    delta0=4.9e-3, d_delta=2.0e-3, kappa0=0.5e-3, d_kappa=0.0,
    dis_d=None, dis_k=None, extra=None, Ein_vec=None,
    theta_start=0.0, dtheta_per_rt=4e-5,
    n_rt=10000, n_sub=1, sample_every=200,
):
    N, M = E_init.shape
    E_re = np.ascontiguousarray(E_init.real, dtype=np.float64).copy()
    E_im = np.ascontiguousarray(E_init.imag, dtype=np.float64).copy()
    Ein_re = np.ascontiguousarray(np.real(Ein_vec), dtype=np.float64)
    Ein_im = np.ascontiguousarray(np.imag(Ein_vec), dtype=np.float64)
    dd_a = None if dis_d is None else np.ascontiguousarray(dis_d, dtype=np.float64)
    dk_a = None if dis_k is None else np.ascontiguousarray(dis_k, dtype=np.float64)
    ex_a = None if extra is None else np.ascontiguousarray(extra, dtype=np.float64)
    max_samples = n_rt // sample_every + 4
    hist = np.zeros((max_samples, 9), dtype=np.float64)
    out_s = ctypes.c_int(0)
    bu = _LIB.run_ikeda(
        _cptr(E_re), _cptr(E_im), N, M, pbc, model_type, q,
        alpha, theta_io, D2, delta0, d_delta, kappa0, d_kappa,
        _cptr(dd_a), _cptr(dk_a), _cptr(ex_a), _cptr(Ein_re), _cptr(Ein_im),
        theta_start, dtheta_per_rt, n_rt, n_sub,
        sample_every, _cptr(hist), max_samples, ctypes.byref(out_s),
    )
    return bu, hist[:out_s.value], E_re + 1j * E_im


def lattice_params(model_type, N, q, th, zeta0, d_zeta, J0, d_J):
    j = np.arange(N)
    if model_type == 0:
        sgn = np.where(j % 2 == 0, 1.0, -1.0)
        z = zeta0 + sgn * d_zeta * np.sin(th)
        J = J0 - sgn * d_J * np.cos(th)
    elif model_type == 1:
        z = zeta0 + d_zeta * np.cos(2.0 * np.pi * j / q + th)
        J = np.full(N, J0, dtype=np.float64)
    else:
        raise ValueError(f"Unsupported model_type={model_type}")
    return z, J


def bloch_H(model_type, q, k, th, zeta0, d_zeta, J0, d_J):
    z, J = lattice_params(model_type, q, q, th, zeta0, d_zeta, J0, d_J)
    H = np.diag(z.astype(np.complex128))
    if q == 2:
        H[0, 1] = -J[0] - J[1] * np.exp(-1j * k)
        H[1, 0] = np.conj(H[0, 1])
    else:
        for m in range(q - 1):
            H[m, m + 1] = -J[m]
            H[m + 1, m] = -J[m]
        H[q - 1, 0] += -J[q - 1] * np.exp(1j * k)
        H[0, q - 1] += -J[q - 1] * np.exp(-1j * k)
    return H


def lowest_band_edge(model_type, N, q, th, zeta0, d_zeta, J0, d_J):
    z, J = lattice_params(model_type, N, q, th, zeta0, d_zeta, J0, d_J)
    H = np.diag(z)
    for n in range(N):
        H[n, (n + 1) % N] = -J[n]
        H[(n + 1) % N, n] = -J[n]
    return float(np.linalg.eigvalsh(H)[0])


def make_seed(N, M, d2, f, ev_seed, mode="dimer", center=4):
    phi = np.linspace(-np.pi, np.pi, M, endpoint=False)
    ev = max(float(ev_seed), 2.0)
    A = np.full((N, M), f / (1.0 + 1j * ev), dtype=np.complex128)
    pulse = np.sqrt(2.0 * ev) / np.cosh(phi / np.sqrt(d2 / ev))
    if mode == "dimer":
        A[center, :] += pulse
        A[(center + 1) % N, :] += pulse
    else:
        A[center, :] += pulse
    return A


def fhs_chern_and_wannier(model_type, q, d_zeta, J0, d_J, Nk=51, Nt=51):
    """Fukui-Hatsugai-Suzuki Chern numbers for all q bands + lowest-band Wannier center."""
    ks = np.linspace(0.0, 2.0 * np.pi, Nk, endpoint=False)
    thetas = np.linspace(0.0, 2.0 * np.pi, Nt, endpoint=False)
    all_vecs = np.zeros((q, Nk, Nt, q), dtype=np.complex128)
    evals = np.zeros((Nk, Nt, q), dtype=np.float64)
    for ik, k in enumerate(ks):
        for it, th in enumerate(thetas):
            w, v = np.linalg.eigh(bloch_H(model_type, q, k, th, 0.0, d_zeta, J0, d_J))
            evals[ik, it] = w
            for b in range(q):
                all_vecs[b, ik, it] = v[:, b]
    cherns = []
    for b in range(q):
        vb = all_vecs[b]
        fsum = 0.0
        for ik in range(Nk):
            ik1 = (ik + 1) % Nk
            for it in range(Nt):
                it1 = (it + 1) % Nt
                u1 = np.vdot(vb[ik, it], vb[ik1, it])
                u2 = np.vdot(vb[ik1, it], vb[ik1, it1])
                u3 = np.vdot(vb[ik1, it1], vb[ik, it1])
                u4 = np.vdot(vb[ik, it1], vb[ik, it])
                fsum += np.angle(u1 * u2 * u3 * u4)
        cherns.append(float(fsum / (2.0 * np.pi)))
    # Wannier center of lowest band in unit cells (periodic gauge)
    # Note: sign convention x_W = (i/2pi) int dk <u|d_k u> = -(1/2pi) Im ln prod <u_k | u_{k+dk}>
    # Verify sign matches actual pumping direction!
    mpos = np.arange(q) / float(q)
    dk = 2.0 * np.pi / Nk
    xw = np.zeros(Nt + 1)
    for it in range(Nt):
        prod = 1.0 + 0j
        for ik in range(Nk):
            ik1 = (ik + 1) % Nk
            v1 = all_vecs[0, ik, it] * np.exp(-1j * ks[ik] * mpos)
            v2 = all_vecs[0, ik1, it] * np.exp(-1j * (ks[ik] + dk) * mpos)
            prod *= np.vdot(v1, v2)
        xw[it] = -np.angle(prod) / (2.0 * np.pi)
    xw[Nt] = xw[0]
    xw_unw = np.unwrap(xw * 2.0 * np.pi) / (2.0 * np.pi)
    thetas_full = np.append(thetas, 2.0 * np.pi)
    gaps = [float(evals[:, :, b + 1].min() - evals[:, :, b].max()) for b in range(q - 1)]
    return dict(cherns=cherns, gaps=gaps, thetas=thetas_full, xw=xw_unw, evals_min=evals.min(axis=(0, 1)).tolist(), evals_max=evals.max(axis=(0, 1)).tolist())


def cw_low_branch(model_type, q, th, zeta0, d_zeta, J0, d_J, f, loss_rate=1.0):
    """Find the unit-cell-periodic lower CW steady state via continuation in f."""
    z, J = lattice_params(model_type, q, q, th, zeta0, d_zeta, J0, d_J)
    A = np.zeros(q, dtype=np.complex128)
    for s in np.linspace(0.05, 1.0, 20):
        fv = np.full(q, s * f, dtype=np.complex128)
        for _ in range(40):
            coup = J * np.roll(A, -1) + np.roll(J, 1) * np.roll(A, 1)
            F = -(loss_rate + 1j * z) * A + 1j * (np.abs(A) ** 2) * A + 1j * coup + fv
            if np.max(np.abs(F)) < 1e-13:
                break
            x, y = A.real, A.imag
            Jac = np.zeros((2 * q, 2 * q), dtype=np.float64)
            for n in range(q):
                Jac[n, n] = -loss_rate - 2.0 * x[n] * y[n]
                Jac[n, q + n] = z[n] - x[n] ** 2 - 3.0 * y[n] ** 2
                Jac[q + n, n] = -z[n] + 3.0 * x[n] ** 2 + y[n] ** 2
                Jac[q + n, q + n] = -loss_rate + 2.0 * x[n] * y[n]
                for m, Jnm in [((n + 1) % q, J[n]), ((n - 1) % q, J[(n - 1) % q])]:
                    Jac[n, q + m] += -Jnm
                    Jac[q + n, m] += Jnm
            dx = np.linalg.solve(Jac, np.concatenate([-F.real, -F.imag]))
            A = A + dx[:q] + 1j * dx[q:]
    coup = J * np.roll(A, -1) + np.roll(J, 1) * np.roll(A, 1)
    res = float(np.max(np.abs(-(loss_rate + 1j * z) * A + 1j * (np.abs(A) ** 2) * A + 1j * coup + f)))
    return A, res


def cw_bloch_bdg_check(model_type, q, d2, zeta0, d_zeta, J0, d_J, f, loss_rate=1.0, Nk=41, Nt=41, mu_max=32):
    """Check CW stability over all (k, th, mu) and compute FHS Chern number of the
    particle-like lowest BdG band around the periodic lower CW steady state."""
    ks = np.linspace(0.0, 2.0 * np.pi, Nk, endpoint=False)
    thetas = np.linspace(0.0, 2.0 * np.pi, Nt, endpoint=False)
    max_re = -1e9
    max_cw_I = 0.0
    max_res = 0.0
    min_bdg_gap = 1e9
    # Collect lowest particle-like eigenvector at mu=0 for FHS (using metric sigma_z)
    pvecs = np.zeros((Nk, Nt, 2 * q), dtype=np.complex128)
    sigma_z = np.diag(np.concatenate([np.ones(q), -np.ones(q)]))
    for it, th in enumerate(thetas):
        A_cw, res = cw_low_branch(model_type, q, th, zeta0, d_zeta, J0, d_J, f, loss_rate=loss_rate)
        max_res = max(max_res, res)
        max_cw_I = max(max_cw_I, float(np.max(np.abs(A_cw) ** 2)))
        I_cw = np.abs(A_cw) ** 2
        pair = A_cw ** 2
        for ik, k in enumerate(ks):
            Hk = bloch_H(model_type, q, k, th, zeta0, d_zeta, J0, d_J)
            # In equation i*dA/dtau = (H - i*gamma - |A|^2 + d2*mu^2)*A + i*f:
            # Linearizing delta A = u e^{-i E tau} + v* e^{i E* tau}:
            # E [u; v] = [[M, N], [-N*, -M*]] [u; v]
            # where M = H - i*gamma - 2*diag(|A|^2) + d2*mu^2, N = -diag(A^2).
            # Check growth rate: Im(E) > 0 means UNSTABLE (since e^{-i E tau} grows as e^{Im(E) tau}).
            # dA/dt = -i(H - |A|^2)A - gamma A -> i dA/dt = (H - |A|^2 - i gamma) A.
            # Yes! Im(E) = -gamma when A=0, so growth rate is Im(E)!
            M0 = Hk - 2.0 * np.diag(I_cw) - 1j * loss_rate * np.eye(q)
            N0 = -np.diag(pair)
            B0 = np.block([[M0, N0], [-np.conj(N0), -np.conj(M0)]])
            w0, v0 = np.linalg.eig(B0)
            # Track stability across mu
            for mu in (0, 2, 4, 6, 8, 12, 16, 24, mu_max):
                if mu == 0:
                    w = w0
                else:
                    disp = d2 * (mu ** 2) * np.eye(q)
                    Bm = np.block([[M0 + disp, N0], [-np.conj(N0), -np.conj(M0 + disp)]])
                    w = np.linalg.eigvals(Bm)
                mr = float(np.max(w.imag))
                if mr > max_re:
                    max_re = mr
            # Identify particle-like modes (u^dag u - v^dag v > 0) at mu=0
            norms = np.real(np.sum(np.conj(v0) * (sigma_z @ v0), axis=0))
            pidx = np.where(norms > 0)[0]
            if len(pidx) != q:
                # Fallback if Krein-degenerate
                return dict(max_re=max_re, max_cw_I=max_cw_I, max_res=max_res, bdg_chern=None, min_bdg_gap=0.0)
            order = pidx[np.argsort(w0[pidx].real)]
            # Lowest particle-like band (smallest Re(E))
            p_evals = w0[order].real
            if q >= 2:
                min_bdg_gap = min(min_bdg_gap, float(p_evals[1] - p_evals[0]))
            # Also check separation from ghost bands
            gidx = np.where(norms < 0)[0]
            if len(gidx) > 0:
                min_bdg_gap = min(min_bdg_gap, float(np.min(np.abs(w0[order[0]].real - w0[gidx].real))))
            # Symplectic-normalized eigenvector
            vec = v0[:, order[0]]
            nrm = np.sqrt(abs(float(np.real(np.vdot(vec, sigma_z @ vec)))))
            pvecs[ik, it] = vec / nrm

    # Biorthogonal/Krein FHS Chern number using sigma_z inner product <v1|sigma_z|v2>
    fsum = 0.0
    for ik in range(Nk):
        ik1 = (ik + 1) % Nk
        for it in range(Nt):
            it1 = (it + 1) % Nt
            u1 = np.vdot(pvecs[ik, it], sigma_z @ pvecs[ik1, it])
            u2 = np.vdot(pvecs[ik1, it], sigma_z @ pvecs[ik1, it1])
            u3 = np.vdot(pvecs[ik1, it1], sigma_z @ pvecs[ik, it1])
            u4 = np.vdot(pvecs[ik, it1], sigma_z @ pvecs[ik, it])
            fsum += np.angle(u1 * u2 * u3 * u4)
    return dict(
        max_re=max_re,
        max_cw_I=max_cw_I,
        max_res=max_res,
        bdg_chern=float(fsum / (2.0 * np.pi)),
        min_bdg_gap=min_bdg_gap,
    )
