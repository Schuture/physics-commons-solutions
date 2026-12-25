"""ctypes wrapper for libpolyipl.so (3D continuously polydisperse r^-10 soft spheres)."""
import ctypes
import os
import subprocess
import numpy as np

_DIR = os.path.dirname(os.path.abspath(__file__))
_SO_PATH = os.path.join(_DIR, "libpolyipl.so")
_CPP_PATH = os.path.join(_DIR, "polyipl.cpp")


def ensure_compiled():
    if not os.path.exists(_SO_PATH) or os.path.getmtime(_CPP_PATH) > os.path.getmtime(_SO_PATH):
        subprocess.check_call([
            "g++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC",
            "-o", _SO_PATH, _CPP_PATH
        ])


ensure_compiled()
_lib = ctypes.CDLL(_SO_PATH)

_c_dp = ctypes.POINTER(ctypes.c_double)
_c_ip = ctypes.POINTER(ctypes.c_int)
_c_vp = ctypes.c_void_p

_lib.sys_create.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_uint64]
_lib.sys_create.restype = _c_vp
_lib.sys_destroy.argtypes = [_c_vp]
_lib.sys_destroy.restype = None
_lib.sys_get_L.argtypes = [_c_vp]
_lib.sys_get_L.restype = ctypes.c_double
_lib.sys_get_sigma.argtypes = [_c_vp, _c_dp]
_lib.sys_set_sigma.argtypes = [_c_vp, _c_dp]
_lib.sys_get_pos.argtypes = [_c_vp, _c_dp]
_lib.sys_set_pos.argtypes = [_c_vp, _c_dp]
_lib.sys_get_force.argtypes = [_c_vp, _c_dp]
_lib.sys_get_energy.argtypes = [_c_vp]
_lib.sys_get_energy.restype = ctypes.c_double
_lib.sys_get_virial.argtypes = [_c_vp]
_lib.sys_get_virial.restype = ctypes.c_double
_lib.sys_swap_mc.argtypes = [_c_vp, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, _c_dp, _c_dp]
_lib.sys_fire_min.argtypes = [_c_vp, ctypes.c_double, ctypes.c_int]
_lib.sys_fire_min.restype = ctypes.c_int
_lib.sys_hessian_dense.argtypes = [_c_vp, _c_dp]
_lib.sys_hessian_coo.argtypes = [_c_vp, _c_ip, _c_ip, _c_dp, ctypes.c_int]
_lib.sys_hessian_coo.restype = ctypes.c_int
_lib.sys_hessian_vec.argtypes = [_c_vp, _c_dp, _c_dp]
_lib.sys_dimer_polish.argtypes = [_c_vp, _c_dp, ctypes.c_double, ctypes.c_int, _c_dp, _c_dp]
_lib.sys_dimer_polish.restype = ctypes.c_int
_lib.sys_run_cineb.argtypes = [
    _c_vp, _c_dp, _c_dp, ctypes.c_int, ctypes.c_double, ctypes.c_double,
    ctypes.c_int, ctypes.c_int, _c_dp, _c_dp, _c_dp
]
_lib.sys_run_cineb.restype = ctypes.c_int
_lib.sys_run_nvt_md.argtypes = [
    _c_vp, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    _c_ip, ctypes.c_int, _c_dp, _c_dp, _c_dp, _c_dp,
    ctypes.c_double, ctypes.c_int, ctypes.c_int
]
_lib.sys_run_md_until_q.argtypes = [
    _c_vp, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_double, ctypes.c_double, ctypes.c_int, _c_dp
]
_lib.sys_run_md_until_q.restype = ctypes.c_int
_lib.sys_run_umbrella_md.argtypes = [
    _c_vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_int, _c_dp, _c_dp,
    _c_dp, _c_dp, ctypes.c_int,
    _c_dp, ctypes.c_double,
    ctypes.c_double, ctypes.c_double,
    ctypes.c_double, ctypes.c_double,
    _c_ip, ctypes.c_double, ctypes.c_double,
    ctypes.c_int,
    _c_dp, _c_dp, _c_dp,
    _c_dp, _c_dp
]
_lib.sys_run_bc_traj.argtypes = [
    _c_vp, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    _c_dp, _c_dp, _c_dp, _c_dp
]
_lib.sys_aseer_scan.argtypes = [
    _c_vp, _c_ip, _c_ip, ctypes.c_int,
    ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_double, ctypes.c_double, ctypes.c_int,
    _c_dp, _c_ip
]
_lib.sys_aseer_scan.restype = ctypes.c_int


def _dp(arr):
    return arr.ctypes.data_as(_c_dp)


def _ip(arr):
    return arr.ctypes.data_as(_c_ip)


class PolyIPL:
    def __init__(self, N=1000, rho=0.58, seed=42):
        self.N = int(N)
        self.rho = float(rho)
        self._ptr = _lib.sys_create(self.N, self.rho, int(seed))
        self.L = float(_lib.sys_get_L(self._ptr))
        self.w_overlap = 0.3 * (self.rho ** (-1.0 / 3.0))

    def __del__(self):
        if getattr(self, "_ptr", None):
            _lib.sys_destroy(self._ptr)
            self._ptr = None

    def get_sigma(self):
        out = np.empty(self.N, dtype=np.float64)
        _lib.sys_get_sigma(self._ptr, _dp(out))
        return out

    def set_sigma(self, sigma):
        arr = np.ascontiguousarray(sigma, dtype=np.float64)
        _lib.sys_set_sigma(self._ptr, _dp(arr))

    def get_pos(self):
        out = np.empty((self.N, 3), dtype=np.float64)
        _lib.sys_get_pos(self._ptr, _dp(out))
        return out

    def set_pos(self, pos):
        arr = np.ascontiguousarray(pos, dtype=np.float64).reshape(-1)
        _lib.sys_set_pos(self._ptr, _dp(arr))

    def energy(self):
        return float(_lib.sys_get_energy(self._ptr))

    def virial(self):
        return float(_lib.sys_get_virial(self._ptr))

    def force(self):
        out = np.empty((self.N, 3), dtype=np.float64)
        _lib.sys_get_force(self._ptr, _dp(out))
        return out

    def swap_mc(self, n_sweeps, T, p_swap=0.2, adapt_sweeps=0):
        acc_tr = ctypes.c_double(0.0)
        acc_sw = ctypes.c_double(0.0)
        _lib.sys_swap_mc(self._ptr, int(n_sweeps), float(T), float(p_swap), int(adapt_sweeps),
                         ctypes.byref(acc_tr), ctypes.byref(acc_sw))
        return float(acc_tr.value), float(acc_sw.value)

    def fire_min(self, ftol=1e-10, max_steps=10000):
        return int(_lib.sys_fire_min(self._ptr, float(ftol), int(max_steps)))

    def hessian_dense(self):
        dim = 3 * self.N
        H = np.empty((dim, dim), dtype=np.float64)
        _lib.sys_hessian_dense(self._ptr, _dp(H))
        return H

    def hessian_vec(self, v):
        va = np.ascontiguousarray(v, dtype=np.float64).reshape(-1)
        out = np.empty_like(va)
        _lib.sys_hessian_vec(self._ptr, _dp(va), _dp(out))
        return out

    def dimer_polish(self, axis, ftol=1e-9, max_steps=2000):
        ax = np.ascontiguousarray(axis, dtype=np.float64).copy().reshape(-1)
        curv = ctypes.c_double(0.0)
        fnorm = ctypes.c_double(0.0)
        st = _lib.sys_dimer_polish(self._ptr, _dp(ax), float(ftol), int(max_steps),
                                   ctypes.byref(curv), ctypes.byref(fnorm))
        return int(st), ax.reshape(self.N, 3), float(curv.value), float(fnorm.value)

    def run_cineb(self, r_start, r_end, M=21, k_spring=5.0, ftol=1e-4, max_steps=3000, climb_start=150):
        rs = np.ascontiguousarray(r_start, dtype=np.float64).reshape(-1)
        re = np.ascontiguousarray(r_end, dtype=np.float64).reshape(-1)
        imgs = np.empty((M, self.N, 3), dtype=np.float64)
        en = np.empty(M, dtype=np.float64)
        mf = ctypes.c_double(0.0)
        imax = _lib.sys_run_cineb(
            self._ptr, _dp(rs), _dp(re), int(M), float(k_spring), float(ftol),
            int(max_steps), int(climb_start), _dp(imgs), _dp(en), ctypes.byref(mf)
        )
        return int(imax), imgs, en, float(mf.value)

    def run_nvt_md(self, n_steps, dt, T, tau_T, sample_steps, reset_vel=1, com_every=1000):
        ss = np.ascontiguousarray(sample_steps, dtype=np.int32)
        ns = len(ss)
        out_Q = np.empty(ns, dtype=np.float64)
        out_msd = np.empty(ns, dtype=np.float64)
        out_e = np.empty(ns, dtype=np.float64)
        out_T = np.empty(ns, dtype=np.float64)
        _lib.sys_run_nvt_md(
            self._ptr, int(n_steps), float(dt), float(T), float(tau_T),
            _ip(ss), int(ns), _dp(out_Q), _dp(out_msd), _dp(out_e), _dp(out_T),
            float(self.w_overlap), int(reset_vel), int(com_every)
        )
        return out_Q, out_msd, out_e, out_T

    def run_md_until_q(self, max_steps, dt, T, tau_T=0.5, q_target=np.e**-1, check_every=50):
        qf = ctypes.c_double(1.0)
        st = _lib.sys_run_md_until_q(
            self._ptr, int(max_steps), float(dt), float(T), float(tau_T),
            float(self.w_overlap), float(q_target), int(check_every), ctypes.byref(qf)
        )
        return int(st), float(qf.value)

    def run_umbrella_md(self, n_eq, n_prod, sample_every, dt, T, tau_T,
                        mode, r_ref, s0, k_s,
                        t_hat=None, path_imgs=None, path_xi=None, p_weights=None,
                        alpha_path=0.0, z_max=0.0, k_z=0.0,
                        spec_mask=None, r_cage=0.0, k_cage=0.0,
                        reset_vel=1, return_r_avg=False):
        n_samp = n_prod // sample_every
        out_s = np.empty(n_samp, dtype=np.float64)
        out_z = np.empty(n_samp, dtype=np.float64)
        out_u = np.empty(n_samp, dtype=np.float64)
        out_r_avg = np.empty((self.N, 3), dtype=np.float64) if return_r_avg else None
        cage_hits = ctypes.c_double(0.0)

        rr = np.ascontiguousarray(r_ref, dtype=np.float64).reshape(-1)
        th_ptr = _dp(np.ascontiguousarray(t_hat, dtype=np.float64).reshape(-1)) if t_hat is not None else ctypes.cast(0, _c_dp)
        if path_imgs is not None:
            pi = np.ascontiguousarray(path_imgs, dtype=np.float64)
            M_path = pi.shape[0]
            pi_ptr = _dp(pi)
            px = np.ascontiguousarray(path_xi, dtype=np.float64)
            px_ptr = _dp(px)
            pw = np.ascontiguousarray(p_weights, dtype=np.float64)
            pw_ptr = _dp(pw)
        else:
            M_path = 1
            pi_ptr = ctypes.cast(0, _c_dp)
            px_ptr = ctypes.cast(0, _c_dp)
            pw_ptr = ctypes.cast(0, _c_dp)
        sm_ptr = _ip(np.ascontiguousarray(spec_mask, dtype=np.int32)) if spec_mask is not None else ctypes.cast(0, _c_ip)
        ra_ptr = _dp(out_r_avg) if out_r_avg is not None else ctypes.cast(0, _c_dp)

        _lib.sys_run_umbrella_md(
            self._ptr, int(n_eq), int(n_prod), int(sample_every),
            float(dt), float(T), float(tau_T),
            int(mode), _dp(rr), th_ptr,
            pi_ptr, px_ptr, int(M_path),
            pw_ptr, float(alpha_path),
            float(s0), float(k_s),
            float(z_max), float(k_z),
            sm_ptr, float(r_cage), float(k_cage),
            int(reset_vel),
            _dp(out_s), _dp(out_z), _dp(out_u),
            ra_ptr, ctypes.byref(cage_hits)
        )
        return out_s, out_z, out_u, out_r_avg, float(cage_hits.value)

    def run_bc_traj(self, n_steps, sample_every, dt, T, tau_T, r_ref, t_hat):
        rr = np.ascontiguousarray(r_ref, dtype=np.float64).reshape(-1)
        th = np.ascontiguousarray(t_hat, dtype=np.float64).reshape(-1)
        sdot0 = ctypes.c_double(0.0)
        s_t = np.empty(n_steps // sample_every, dtype=np.float64)
        _lib.sys_run_bc_traj(
            self._ptr, int(n_steps), int(sample_every), float(dt), float(T), float(tau_T),
            _dp(rr), _dp(th), ctypes.byref(sdot0), _dp(s_t)
        )
        return float(sdot0.value), s_t

    def aseer_scan(self, pairs_a, pairs_b, k_spr=500.0, d_dr=0.02, dr_max=1.6,
                   ftol=1e-9, disp_thresh=0.05, max_out=3000):
        pa = np.ascontiguousarray(pairs_a, dtype=np.int32)
        pb = np.ascontiguousarray(pairs_b, dtype=np.int32)
        out_pos = np.empty((max_out, self.N, 3), dtype=np.float64)
        out_pidx = np.empty(max_out, dtype=np.int32)
        nf = _lib.sys_aseer_scan(
            self._ptr, _ip(pa), _ip(pb), int(len(pa)),
            float(k_spr), float(d_dr), float(dr_max),
            float(ftol), float(disp_thresh), int(max_out),
            _dp(out_pos), _ip(out_pidx)
        )
        return out_pos[:nf].copy(), out_pidx[:nf].copy()

    def mic(self, d):
        return d - self.L * np.round(d / self.L)


def periodic_voronoi_pairs(pos, L, sigma=None, r_max_fac=1.45):
    """Build exact periodic neighbor list using Delaunay/Voronoi on a padded box,
    or fast cutoff pairs for ASEER. Using cutoff r_ij < 1.35 * sigma_ij gives
    first-shell pairs; padded Voronoi matches Ji et al. (2025) exactly."""
    from scipy.spatial import Delaunay
    N = len(pos)
    pad = min(0.45 * L, 4.5)
    # Build tiled copy within [-pad, L+pad]^3
    coords = [pos]
    orig_idx = [np.arange(N, dtype=np.int32)]
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            for sz in (-1, 0, 1):
                if sx == 0 and sy == 0 and sz == 0:
                    continue
                sh = pos + np.array([sx, sy, sz], dtype=np.float64) * L
                mask = (
                    (sh[:, 0] >= -pad) & (sh[:, 0] <= L + pad) &
                    (sh[:, 1] >= -pad) & (sh[:, 1] <= L + pad) &
                    (sh[:, 2] >= -pad) & (sh[:, 2] <= L + pad)
                )
                if np.any(mask):
                    coords.append(sh[mask])
                    orig_idx.append(np.nonzero(mask)[0].astype(np.int32))
    all_pts = np.vstack(coords)
    all_orig = np.concatenate(orig_idx)
    tri = Delaunay(all_pts)
    simplices = tri.simplices
    pairs = set()
    for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
        u = simplices[:, a]
        v = simplices[:, b]
        keep = (u < N) | (v < N)
        iu = all_orig[u[keep]]
        iv = all_orig[v[keep]]
        neq = iu != iv
        iu, iv = iu[neq], iv[neq]
        lo = np.minimum(iu, iv)
        hi = np.maximum(iu, iv)
        pairs.update(zip(lo.tolist(), hi.tolist()))
    pa = np.array([p[0] for p in sorted(pairs)], dtype=np.int32)
    pb = np.array([p[1] for p in sorted(pairs)], dtype=np.int32)
    return pa, pb
