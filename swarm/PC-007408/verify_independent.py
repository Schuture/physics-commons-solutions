"""Independent pure-Python/NumPy pseudo-spectral solver for 1D stochastic Brauns-Marchetti NRCH.
Uses numpy.fft, 2/3-rule dealiasing, L-stable backward Euler on the linear operator, and an
independent peak counter (no code shared with nrch1d.c)."""
import numpy as np

def sim_nrch_py(L=200.0, N=256, dt=0.05, T=5000.0, D11=-1.0, D12=-0.2, D21=0.2, D22=0.1,
                kappa=1.0, D_phi=0.0, D_psi=0.0, ic_n=3, seed=42, stab_S=2.0, sample_dt=100.0,
                ic_type='wave', burn_in=1000.0, scheme='spec'):
    rng = np.random.default_rng(seed)
    dx = L / N
    x = (np.arange(N) + 0.5) * dx
    ms = np.fft.fftfreq(N) * N
    k = 2.0 * np.pi * ms / L
    if scheme == 'spec':
        k2 = k * k
        mask = (np.abs(ms) <= N // 3).astype(float)
    else:
        k2 = (4.0 / dx**2) * np.sin(np.pi * ms / N)**2
        mask = np.ones(N)

    # Implicit BE 2x2 matrix inverse per mode
    a00 = -k2 * (D11 + stab_S + kappa * k2)
    a01 = -k2 * D12
    a10 = -k2 * D21
    a11 = -k2 * D22
    m00 = 1.0 - dt * a00
    m01 = -dt * a01
    m10 = -dt * a10
    m11 = 1.0 - dt * a11
    det = m00 * m11 - m01 * m10
    i00, i01, i10, i11 = m11 / det, -m01 / det, -m10 / det, m00 / det

    reff = D11 - D12 * D21 / D22
    amp = np.sqrt(-reff) if reff < 0 else 0.3
    if ic_type == 'wave':
        lam = L / ic_n
        xr = np.mod(x, lam) - 0.5 * lam
        phi = amp * np.tanh((0.25 * lam - np.abs(xr)))
        xr_s = np.mod(x + 1.0, lam) - 0.5 * lam
        psi = (-D21 / D22) * amp * np.tanh((0.25 * lam - np.abs(xr_s)))
    else:
        phi = 0.01 * rng.standard_normal(N)
        psi = 0.01 * rng.standard_normal(N)
    phi -= phi.mean(); psi -= psi.mean()
    ph = np.fft.fft(phi); qh = np.fft.fft(psi)

    nsteps = int(round(T / dt))
    severy = max(1, int(round(sample_dt / dt)))
    ksmooth = np.exp(-0.5 * 1.5**2 * k**2)
    ns_phi = np.sqrt(2.0 * D_phi * dt / dx) / dx
    ns_psi = np.sqrt(2.0 * D_psi * dt / dx) / dx
    sp_phi = N * np.sqrt(D_phi * dt / L)
    sp_psi = N * np.sqrt(D_psi * dt / L)

    n_list, v_list, pol_list, k_list = [], [], [], []
    max_drift = 0.0

    for step in range(nsteps + 1):
        t = step * dt
        if step % severy == 0 and t >= burn_in:
            p = np.fft.ifft(ph).real
            q = np.fft.ifft(qh).real
            max_drift = max(max_drift, abs(p.mean()), abs(q.mean()))
            # Deterministic d_t phi and d_x phi
            p3h = np.fft.fft(p**3)
            dtph = -k2 * ((D11 + kappa * k2) * ph + D12 * qh + p3h)
            dxph = 1j * k * ph
            dphi2 = np.sum(np.abs(dxph)**2)
            vtw = -np.sum(np.conj(dxph) * dtph).real / dphi2 if dphi2 > 1e-12 else 0.0
            pol = np.sum(np.conj(qh) * dxph).real / (N * N)
            # Threshold-free spectral mean k
            pwr = np.abs(ph[1:])**2
            km = float(np.sum(np.abs(k[1:]) * pwr) / np.sum(pwr)) if pwr.sum() > 0 else 0.0
            # Independent droplet count via smoothed positive excursions
            ps = np.fft.ifft(ph * ksmooth).real
            # Find runs above 0 whose max > 0.25 and length*dx >= 1.0 (periodic-aware)
            pos = ps > 0.0
            if np.all(pos) or not np.any(pos):
                nd = 0
            else:
                s0 = int(np.argmin(ps))
                psr = np.roll(ps, -s0)
                idx = np.where(psr > 0.0)[0]
                splits = np.where(np.diff(idx) > 1)[0] + 1
                runs = np.split(idx, splits)
                nd = sum(1 for r in runs if len(r)*dx >= 1.0 and psr[r].max() > 0.25)
            n_list.append(nd); v_list.append(vtw); pol_list.append(pol); k_list.append(km)
        if step == nsteps:
            break
        p = np.fft.ifft(ph).real
        nlh = np.fft.fft(p**3 - stab_S * p) * mask
        r0 = ph - dt * k2 * nlh
        r1 = qh
        if D_phi > 0 or D_psi > 0:
            if scheme == 'fv':
                if D_phi > 0:
                    jf = ns_phi * rng.standard_normal(N)
                    r0 = r0 + np.fft.fft(jf - np.roll(jf, 1))
                if D_psi > 0:
                    jq = ns_psi * rng.standard_normal(N)
                    r1 = r1 + np.fft.fft(jq - np.roll(jq, 1))
            else:
                # Conjugate-symmetric Fourier noise
                if D_phi > 0:
                    z = np.zeros(N, dtype=complex)
                    mmax = N // 3
                    m = np.arange(1, mmax + 1)
                    vals = sp_phi * np.abs(k[m]) * (rng.standard_normal(mmax) + 1j * rng.standard_normal(mmax))
                    z[m] = vals; z[-m] = np.conj(vals)
                    r0 = r0 + z
                if D_psi > 0:
                    z = np.zeros(N, dtype=complex)
                    mmax = N // 3
                    m = np.arange(1, mmax + 1)
                    vals = sp_psi * np.abs(k[m]) * (rng.standard_normal(mmax) + 1j * rng.standard_normal(mmax))
                    z[m] = vals; z[-m] = np.conj(vals)
                    r1 = r1 + z
        ph = (i00 * r0 + i01 * r1) * mask
        qh = (i10 * r0 + i11 * r1) * mask
        ph[0] = 0.0; qh[0] = 0.0
    return {
        'mean_n': float(np.mean(n_list)), 'std_n': float(np.std(n_list)),
        'mean_vtw': float(np.mean(v_list)), 'mean_pol': float(np.mean(pol_list)),
        'mean_abspol': float(np.mean(np.abs(pol_list))), 'k_mean': float(np.mean(k_list)),
        'max_drift': float(max_drift), 'n_samples': len(n_list)
    }

if __name__ == '__main__':
    print("Independent Python det check (L=200, D~=-0.20, n=3):", sim_nrch_py(T=4000, burn_in=3000, dt=0.05, ic_n=3, D_phi=0, D_psi=0))
    print("Independent Python stoch check (L=200, D=0.08, spec):", sim_nrch_py(T=10000, burn_in=2000, dt=0.05, ic_n=4, D_phi=0.08, D_psi=0.08, scheme='spec'))
