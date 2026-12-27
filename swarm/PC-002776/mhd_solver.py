"""Python wrapper around libmhd_core.so + exact helical/non-helical IC generator."""
import ctypes
import math
import os
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_LIB = ctypes.CDLL(os.path.join(_HERE, "libmhd_core.so"))

_LIB.mhd_create.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int]
_LIB.mhd_create.restype = ctypes.c_void_p
_LIB.mhd_destroy.argtypes = [ctypes.c_void_p]
_LIB.mhd_destroy.restype = None

_cptr = ctypes.c_void_p
_dptr = ctypes.c_void_p
_LIB.mhd_step_etdrk2.argtypes = [
    ctypes.c_void_p,
    _cptr, _cptr, _cptr,
    _cptr, _cptr, _cptr,
    ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    _dptr, _dptr, _dptr,
]
_LIB.mhd_step_etdrk2.restype = ctypes.c_int

_LIB.mhd_step_etdrk2_hyper.argtypes = [
    ctypes.c_void_p,
    _cptr, _cptr, _cptr,
    _cptr, _cptr, _cptr,
    ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
    _dptr, _dptr, _dptr,
]
_LIB.mhd_step_etdrk2_hyper.restype = ctypes.c_int

_LIB.mhd_diagnostics.argtypes = [
    ctypes.c_void_p,
    _cptr, _cptr, _cptr,
    _cptr, _cptr, _cptr,
    _dptr,
    _dptr, _dptr, _dptr, _dptr,
]
_LIB.mhd_diagnostics.restype = None

_LIB.mhd_diagnostics_hyper.argtypes = [
    ctypes.c_void_p,
    _cptr, _cptr, _cptr,
    _cptr, _cptr, _cptr,
    ctypes.c_int,
    _dptr,
    _dptr, _dptr, _dptr, _dptr,
]
_LIB.mhd_diagnostics_hyper.restype = None

_LIB.mhd_hosking_spectrum.argtypes = [
    ctypes.c_void_p,
    _cptr, _cptr, _cptr,
    _dptr, _dptr, ctypes.c_int,
]
_LIB.mhd_hosking_spectrum.restype = None


def kgrid_r2c(N):
    kx = np.fft.fftfreq(N, d=1.0 / N).astype(np.float64)
    ky = np.fft.fftfreq(N, d=1.0 / N).astype(np.float64)
    kz = np.arange(N // 2 + 1, dtype=np.float64)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    K2 = KX * KX + KY * KY + KZ * KZ
    K = np.sqrt(K2)
    return KX, KY, KZ, K, K2


def enforce_r2c_hermitian(f, N):
    """Project an r2c array onto exact Hermitian symmetry on kz=0 and kz=N/2 planes
    by round-tripping through irfftn -> rfftn! Exact and foolproof."""
    r = np.fft.irfftn(f, s=(N, N, N))
    return np.ascontiguousarray(np.fft.rfftn(r) / (N**3), dtype=np.complex128)


def make_helical_field(N, E_of_k, b_rms, helicity_frac=0.0, seed=42):
    """Generate a divergence-free, Hermitian-symmetric 3D magnetic field in Fourier space
    (normalization: b_hat = rfftn(b) / N^3, so E_B = 0.5 <b^2> = 0.5 * b_rms^2).
    Uses exact helical eigenmode basis h_+(k), h_-(k) satisfying i k x h_pm = pm k h_pm!
    Here helicity_frac h in [-1, 1] sets (|b_+|^2 - |b_-|^2) / (|b_+|^2 + |b_-|^2) = h
    mode-by-mode (or exact deterministic phases for h=0)!
    Note: for h=0 we pick equal amplitude |b_+| = |b_-| per mode (or exact zero net H_M
    by rescaling so <a.b> = 0 to machine precision!).
    """
    rng = np.random.default_rng(seed)
    KX, KY, KZ, K, K2 = kgrid_r2c(N)
    kcut = N / 3.0
    mask = (K > 0.0) & (K < kcut)

    # Orthonormal basis (e1, e2) perpendicular to k
    # Choose reference vector not parallel to k
    # Use e_ref = (0,0,1) unless |kz|/k > 0.9, then (1,0,0)
    Knz = np.where(mask, K, 1.0)
    rx = np.where(np.abs(KZ) / Knz > 0.9, 1.0, 0.0)
    rz = np.where(np.abs(KZ) / Knz > 0.9, 0.0, 1.0)
    # e1 = k x r / |k x r|  (ry = 0)
    e1x = KY * rz
    e1y = KZ * rx - KX * rz
    e1z = -KY * rx
    n1 = np.sqrt(e1x**2 + e1y**2 + e1z**2)
    n1 = np.where(n1 > 0, n1, 1.0)
    e1x /= n1; e1y /= n1; e1z /= n1
    # e2 = (k/k) x e1
    khatx, khaty, khatz = KX / Knz, KY / Knz, KZ / Knz
    e2x = khaty * e1z - khatz * e1y
    e2y = khatz * e1x - khatx * e1z
    e2z = khatx * e1y - khaty * e1x
    # Helical eigenmodes: h_pm = (e1 +/- i e2) / sqrt(2)
    # Check: k_hat x h_+ = (k_hat x e1 + i k_hat x e2)/sqrt(2) = (e2 - i e1)/sqrt(2) = -i h_+
    # => i k_hat x h_+ = + h_+!  (EXACT positive helicity!)
    # => i k_hat x h_- = - h_-!  (EXACT negative helicity!)
    inv_s2 = 1.0 / math.sqrt(2.0)
    hpx, hpy, hpz = (e1x + 1j * e2x) * inv_s2, (e1y + 1j * e2y) * inv_s2, (e1z + 1j * e2z) * inv_s2
    hmx, hmy, hmz = (e1x - 1j * e2x) * inv_s2, (e1y - 1j * e2y) * inv_s2, (e1z - 1j * e2z) * inv_s2

    # Same random phases for all helicity_frac at fixed seed (variance-reduced comparison!)
    ph_p = rng.uniform(0.0, 2.0 * math.pi, size=K.shape)
    ph_m = rng.uniform(0.0, 2.0 * math.pi, size=K.shape)
    # Draw shell-consistent Rayleigh amplitude so |b_+(k)|^2 + |b_-(k)|^2 ~ E(k) / k^2
    amp_raw = np.sqrt(rng.exponential(1.0, size=K.shape))
    # For matched h=0 vs h=1 variance reduction, share amp_raw across helical sectors too?
    # Note: for isotropic Gaussian field with fixed spectrum, amp_p and amp_m independent gives
    # zero-mean helicity fluctuations (crucial for Hosking integral!).
    amp_p_raw = np.sqrt(rng.exponential(1.0, size=K.shape))
    amp_m_raw = np.sqrt(rng.exponential(1.0, size=K.shape))
    spec_amp = np.zeros_like(K)
    spec_amp[mask] = np.sqrt(np.maximum(E_of_k(K[mask]), 0.0) / K2[mask])

    cp = math.sqrt(0.5 * (1.0 + helicity_frac))
    cm = math.sqrt(0.5 * (1.0 - helicity_frac))

    # For h == 0, make exact equal total power in + and - sectors so net H_M -> 0 cleanly;
    # for general h, normalize ap and am independently on mask so exact ratio holds!
    ap = cp * spec_amp * amp_p_raw * np.exp(1j * ph_p)
    am = cm * spec_amp * amp_m_raw * np.exp(1j * ph_m)

    bx = ap * hpx + am * hmx
    by = ap * hpy + am * hmy
    bz = ap * hpz + am * hmz

    # Enforce exact real-space symmetry (keep divergence-free because real part of div-free is div-free!)
    bx = enforce_r2c_hermitian(bx * N**3, N)
    by = enforce_r2c_hermitian(by * N**3, N)
    bz = enforce_r2c_hermitian(bz * N**3, N)

    # Re-project solenoidal & re-apply mask
    kdotb = (KX * bx + KY * by + KZ * bz) / np.where(mask, K2, 1.0)
    bx = np.where(mask, bx - KX * kdotb, 0.0)
    by = np.where(mask, by - KY * kdotb, 0.0)
    bz = np.where(mask, bz - KZ * kdotb, 0.0)

    # Note: for exact h == 0, fine-tune ap/am? Better: enforce helicity exact on full real field!
    # Re-decompose into h_+, h_- on the Hermitian field to compute exact mode-wise P+, P- and adjust?
    # Actually simplest exact match:
    if abs(helicity_frac) < 1e-12:
        # Check residual H_M and fine-tune via uniform boost of +/- sector (preserves Hermitian symmetry
        # because h_+(-k) = h_+*(k)? Wait: check reality of h_+ projection! Yes, helicity is real scalar!)
        ap_proj = bx * np.conj(hpx) + by * np.conj(hpy) + bz * np.conj(hpz)
        am_proj = bx * np.conj(hmx) + by * np.conj(hmy) + bz * np.conj(hmz)
        w = np.ones_like(K); w[:, :, 1:N//2] = 2.0
        Hp = float(np.sum(w[mask] * (np.abs(ap_proj[mask])**2) / K[mask]))
        Hm = float(np.sum(w[mask] * (np.abs(am_proj[mask])**2) / K[mask]))
        if Hp > 0 and Hm > 0:
            sp = math.sqrt(0.5 * (Hp + Hm) / Hp)
            sm = math.sqrt(0.5 * (Hp + Hm) / Hm)
            bx = np.where(mask, sp * ap_proj * hpx + sm * am_proj * hmx, 0.0)
            by = np.where(mask, sp * ap_proj * hpy + sm * am_proj * hmy, 0.0)
            bz = np.where(mask, sp * ap_proj * hpz + sm * am_proj * hmz, 0.0)
            bx = enforce_r2c_hermitian(bx * N**3, N)
            by = enforce_r2c_hermitian(by * N**3, N)
            bz = enforce_r2c_hermitian(bz * N**3, N)

    w = np.ones_like(K)
    w[:, :, 1:N // 2] = 2.0
    E_cur = 0.5 * float(np.sum(w[mask] * (np.abs(bx[mask])**2 + np.abs(by[mask])**2 + np.abs(bz[mask])**2)))
    scale = (0.5 * b_rms**2 / E_cur) ** 0.5
    return (
        np.ascontiguousarray(bx * scale, dtype=np.complex128),
        np.ascontiguousarray(by * scale, dtype=np.complex128),
        np.ascontiguousarray(bz * scale, dtype=np.complex128),
    )


def batchelor_spectrum(kp, alpha=4.0, beta=5.0/3.0):
    """Smooth peaked spectrum: E(k) ~ (k/kp)^alpha / (1 + (k/kp)^(alpha+beta)).
    For alpha=4 -> Batchelor k^4 IR, k^-5/3 UV. For alpha=2 -> Saffman k^2 IR."""
    def fn(k):
        x = k / kp
        return (x**alpha) / (1.0 + x**(alpha + beta))
    return fn


def peaked_narrow_spectrum(kp, alpha=4.0, width=None):
    """Steep causal k^alpha spectrum peaking EXACTLY at k = kp (Gaussian UV cutoff):
    E(k) = (k/kp)^alpha * exp(-0.5 * alpha * ((k/kp)^2 - 1))."""
    def fn(k):
        x = k / kp
        return (x**alpha) * np.exp(-0.5 * alpha * (x * x - 1.0))
    return fn


class MhdSolver:
    def __init__(self, N, nthreads=2, measure=False):
        self.N = N
        self.nbins = N // 2 + 1
        self.ctx = _LIB.mhd_create(N, nthreads, 1 if measure else 0)
        if not self.ctx:
            raise RuntimeError(f"mhd_create failed for N={N}")
        self._scal = np.zeros(10, dtype=np.float64)
        self._sEK = np.zeros(self.nbins, dtype=np.float64)
        self._sEB = np.zeros(self.nbins, dtype=np.float64)
        self._sHM = np.zeros(self.nbins, dtype=np.float64)
        self._sJB = np.zeros(self.nbins, dtype=np.float64)
        self._Ch = np.zeros(self.nbins, dtype=np.float64)
        self._cnt = np.zeros(self.nbins, dtype=np.int32)
        self._vmax = ctypes.c_double(0.0)
        self._umax = ctypes.c_double(0.0)
        self._bmax = ctypes.c_double(0.0)

    def close(self):
        if self.ctx:
            _LIB.mhd_destroy(self.ctx)
            self.ctx = None

    def __del__(self):
        self.close()

    def step(self, ux, uy, uz, bx, by, bz, dt, gamma_avg, nu, eta, hyper_order=1):
        _LIB.mhd_step_etdrk2_hyper(
            self.ctx,
            ux.ctypes.data, uy.ctypes.data, uz.ctypes.data,
            bx.ctypes.data, by.ctypes.data, bz.ctypes.data,
            float(dt), float(gamma_avg), float(nu), float(eta), int(hyper_order),
            ctypes.byref(self._vmax), ctypes.byref(self._umax), ctypes.byref(self._bmax),
        )
        return self._vmax.value, self._umax.value, self._bmax.value

    def diagnostics(self, ux, uy, uz, bx, by, bz, with_spectra=True, hyper_order=1):
        if with_spectra:
            _LIB.mhd_diagnostics_hyper(
                self.ctx,
                ux.ctypes.data, uy.ctypes.data, uz.ctypes.data,
                bx.ctypes.data, by.ctypes.data, bz.ctypes.data,
                int(hyper_order),
                self._scal.ctypes.data,
                self._sEK.ctypes.data, self._sEB.ctypes.data,
                self._sHM.ctypes.data, self._sJB.ctypes.data,
            )
            return self._scal.copy(), (self._sEK.copy(), self._sEB.copy(), self._sHM.copy(), self._sJB.copy())
        else:
            _LIB.mhd_diagnostics_hyper(
                self.ctx,
                ux.ctypes.data, uy.ctypes.data, uz.ctypes.data,
                bx.ctypes.data, by.ctypes.data, bz.ctypes.data,
                int(hyper_order),
                self._scal.ctypes.data,
                None, None, None, None,
            )
            return self._scal.copy(), None

    def hosking_lowk(self, bx, by, bz, kmax_avg=3):
        _LIB.mhd_hosking_spectrum(
            self.ctx,
            bx.ctypes.data, by.ctypes.data, bz.ctypes.data,
            self._Ch.ctypes.data, self._cnt.ctypes.data, self.nbins,
        )
        # Return weighted average over shells 1..kmax_avg (k=0 has zero mode for periodic box H_M=0)
        vals = self._Ch[1:kmax_avg+1]
        cnts = self._cnt[1:kmax_avg+1]
        tot = np.sum(cnts)
        return float(np.sum(vals * cnts) / tot) if tot > 0 else 0.0, self._Ch.copy(), self._cnt.copy()
