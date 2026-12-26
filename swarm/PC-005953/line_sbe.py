"""Batched evaluation of the 0 and 45 degree symmetry lines. See line_sbe.c."""
import ctypes as ct
from functools import lru_cache

import numpy as np

from paths import BIN_DIR
from params_theory import EV
from run_suite12 import run_jobs


@lru_cache(maxsize=1)
def _currents():
    lib = ct.CDLL(str(BIN_DIR / "line_sbe.so"))
    fun = lib.line_currents
    arr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    fun.argtypes = ([ct.c_int] + 4*[ct.c_double] + 4*[ct.c_int] +
                    2*[ct.c_double] + [ct.c_int] + 3*[arr])
    fun.restype = ct.c_double
    return fun


@lru_cache(maxsize=6)
def _dft(nc, spc, omega, qmin, qmax):
    """Same window, left-endpoint DFT convention and seven midpoint frequencies as mgo_sbe.c."""
    nt = nc*spc
    tmax = 0.5*nc*(2*np.pi/omega)
    dt = 2*tmax/nt
    t = -tmax + np.arange(nt)*dt
    q = np.arange(qmin, qmax+1, 2)
    freq = (q[:, None] - .35 + .70*(np.arange(7)+.5)/7).ravel()*omega
    window = np.cos(np.pi*t/(2*tmax))**2
    arg = np.outer(freq, t)
    return q, np.vstack((np.cos(arg), -np.sin(arg)))*window, freq*dt


def setting(lam, phi, F0, eg=7.8, vsp=1.9):
    """Match eval_point's harmonic orders and eight-decimal drive frequency."""
    assert phi in (0, 45)
    w = 45.56335/lam
    qmin = max(2, int(np.floor(eg/(w*EV)))//2*2)
    qmax = min(50, max(qmin+14, int(np.ceil((eg+16)/(w*EV)))//2*2))
    return dict(lam_nm=lam, phi_deg=phi, F0=F0, eg0_ev=eg, vsp_ev=vsp,
                qmin=qmin, qmax=qmax, omega_au=w, nb=2 if phi == 0 else 3)


def batched(r, shifts, t2, nk=64, spc=128, nc=16, nth=4, eps=.05):
    """Return pop, harmonic tables [full, adiabatic, inter, templates ...]."""
    assert r['phi_deg'] in (0, 45)
    omega = round(r['omega_au'], 8)
    dx = np.ascontiguousarray(shifts, dtype=np.float64)
    tt = np.ascontiguousarray(t2, dtype=np.float64)
    assert 0 < dx.size <= 4096 and dx.ndim == 1 and dx.shape == tt.shape
    assert np.all(tt > 0) and 0 < nc*spc <= 10000
    cur = np.zeros((nth, nc*spc, 3+dx.size))
    pop = _currents()(int(r['phi_deg'] == 45), r['eg0_ev'], r['vsp_ev'],
                      r['F0'], omega, nk, nc, spc, nth, eps, 2., dx.size, dx, tt, cur)
    q, dft, norm = _dft(nc, spc, omega, r['qmin'], r['qmax'])
    spec = dft @ cur
    real, imag = np.split(spec, 2, axis=1)
    power = (real**2 + imag**2)*norm[None, :, None]**2
    intensities = power.reshape(nth, len(q), 7, -1).sum(axis=2)*(.70/7)
    z = (intensities*np.exp(-2j*np.pi*np.arange(nth)/nth)[:, None, None]).mean(axis=0)
    tables = np.empty((3+dx.size, len(q), 4))
    tables[:, :, 0] = q
    tables[:, :, 1] = intensities.mean(axis=0).T
    tables[:, :, 2] = 2*np.abs(z.T)
    tables[:, :, 3] = -np.angle(z.T)
    return pop, tables


def reference(r, shifts, t2, nk=64, spc=128, nc=16, nth=4, eps=.05):
    """Alternative calculation by the original, unbatched C solver."""
    phi = np.deg2rad(r['phi_deg'])
    assert len(shifts) == len(t2)
    configs = [(0, 0, 2., 0.), (4, 0, 2., 0.), (0, 1, 2., 0.)]
    configs += [(3, 0, tt, dx) for dx, tt in zip(shifts, t2)]
    lines = [
        f"T {r['nb']} {r['eg0_ev']} {r['vsp_ev']} 0.0 {mode} 0 {r['F0']} "
        f"{r['omega_au']:.8f} {phi:.8f} {eps} {nc} {spc} {tt} {dx:.8f} 1 "
        f"{nk} 1 1 {r['qmin']} {r['qmax']} 2 {nth} {inter}\n"
        for mode, inter, tt, dx in configs]
    out = run_jobs(lines)
    return out[0][0], np.array([tab for _, tab in out])
