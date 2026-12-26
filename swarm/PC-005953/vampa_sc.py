"""Independent Vampa et al. (PRL 115, 193603, 2015) semiclassical saddle-point retrieval cross-check."""
from paths import DATA_DIR, BIN_DIR, json_safe
import json, os, subprocess, sys
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from params_theory import EV, A_LAT, init_mgo_params

def eg_vg_phi0(k, p, eg_shift=0.0):
    """Exact 2-band MgO Gamma-X dispersion Eg(k) and group velocity vg(k) = dEg/dk."""
    c, s = np.cos(0.5*k*A_LAT), np.sin(0.5*k*A_LAT)
    vps, vpp = p['vpp_s_OO'], p['vpp_p_OO']
    ev = p['ep'] + 4*(vps + vpp)*c + 4*vpp
    ec = p['es'] + 4*p['vss_Mg']*(2*c + 1)
    h = 2*p['vsp_OMg']*s
    dif = 0.5*(ec - ev)
    R = np.sqrt(dif*dif + h*h)
    dev = -2*(vps + vpp)*A_LAT*s
    dec = -4*p['vss_Mg']*A_LAT*s
    dh = p['vsp_OMg']*A_LAT*c
    vg = (dif*(dec - dev) + 2*h*dh) / R
    return 2*R + eg_shift, vg

def sc_trajectories(F0, omega, p, eg_shift=0.0, nb_pts=400):
    """Compute short-trajectory (tb, tr, Omega_q, Phi_sc) for F(t)=F0 cos(wt), A(t)=-(F0/w) sin(wt)."""
    T = 2*np.pi/omega
    # Birth times t_b in (0.002*T, 0.245*T): k(t) = A(t) - A(tb) goes negative, returns past T/4.
    tbs = np.linspace(0.002*T, 0.245*T, nb_pts)
    rows = []
    for tb in tbs:
        Atb = -(F0/omega)*np.sin(omega*tb)
        # Integrate x(t) = int_tb^t vg(A(s)-Atb) ds until sign change after turning point
        ts = np.linspace(tb, tb + 0.9*T, 450)
        kt = -(F0/omega)*np.sin(omega*ts) - Atb
        _, vg = eg_vg_phi0(kt, p, eg_shift)
        dt = ts[1] - ts[0]
        x = np.cumsum(0.5*(vg[:-1] + vg[1:])*dt)
        # Look for first zero crossing of x after it has gone meaningfully negative/positive
        if np.max(np.abs(x)) < 1e-3:
            continue
        sgn0 = np.sign(vg[1])
        # Find where sgn0 * x changes from >0 to <=0
        sx = sgn0 * x
        after_peak = np.argmax(sx)
        if after_peak < 3:
            continue
        tail = sx[after_peak:]
        neg = np.where(tail <= 0.0)[0]
        if len(neg) == 0:
            continue
        j = after_peak + neg[0]
        # Linear interpolate tr
        if j == 0:
            continue
        frac = sx[j-1] / (sx[j-1] - sx[j] + 1e-30)
        tr = ts[j] + frac * dt
        tau = tr - tb
        if tau > 0.65 * T:
            continue  # short trajectory branch only (recombination before next half-cycle)
        # Recombination energy and two-color phase integral: c_q = (i eps F0 / 2w) int_tb^tr vg(k(t)) exp(2iwt) dt
        t_int = np.linspace(tb, tr, 200)
        k_int = -(F0/omega)*np.sin(omega*t_int) - Atb
        eg_int, vg_int = eg_vg_phi0(k_int, p, eg_shift)
        E_rec = float(eg_int[-1])
        cq = 1j * np.trapezoid(vg_int * np.exp(2j*omega*t_int), t_int)
        # I_even(theta) ~ 1 - cos(2*theta + 2*arg(cq)) = 1 + cos(2*theta - (pi - 2*arg(cq)))
        phi_sc = float(np.angle(np.exp(1j*(np.pi - 2.0*np.angle(cq)))))
        rows.append((tb, tr, tau, E_rec, phi_sc))
    return rows

def sc_phase_at_q(q_arr, omega, F0, p, eg_shift=0.0):
    """Interpolate short-trajectory SC modulation phase at photon energies q*omega."""
    rows = sc_trajectories(F0, omega, p, eg_shift)
    if len(rows) < 5:
        return np.full(len(q_arr), np.nan)
    arr = np.array(rows)
    E_arr = arr[:, 3]
    # Keep monotonic short-trajectory branch up to max E_rec
    imax = int(np.argmax(E_arr))
    Eb = E_arr[:imax+1]
    phb = np.unwrap(arr[:imax+1, 4])
    # Sort ascending in E
    order = np.argsort(Eb)
    Eb, phb = Eb[order], phb[order]
    out = np.full(len(q_arr), np.nan)
    for i, q in enumerate(q_arr):
        eq = q * omega
        if Eb[0] <= eq <= Eb[-1]:
            out[i] = np.interp(eq, Eb, phb)
    return out

def main():
    p = init_mgo_params(4, 7.8, 1.90)
    # Cross-check Vampa SC retrieval against our SBE simulations at lam=1300 nm and 1600 nm!
    BIN = BIN_DIR / "mgo_sbe"
    out_rows = []
    for lam_nm in [1300, 1600, 2000]:
        omega = 45.56335 / lam_nm
        for F0 in [0.012, 0.015, 0.018, 0.021, 0.025, 0.030]:
            qmin = max(2, int(np.ceil(7.8 / (omega * EV))) // 2 * 2)
            qmax = min(40, int(np.floor(17.0 / (omega * EV))) // 2 * 2)
            qs = np.arange(qmin, qmax + 1, 2)
            # Run FULL and UNDRESSED SBE (2b = exact 4b Gamma-X)
            lines = [
                f"T 2 7.8 1.90 0.0 0 0 {F0} {omega:.8f} 0.0 0.05 16 128 2.0 0.0 1 64 1 1 {qmin} {qmax} 2 4 0\n",
                f"T 2 7.8 1.90 0.0 3 0 {F0} {omega:.8f} 0.0 0.05 16 128 2.0 0.0 1 64 1 1 {qmin} {qmax} 2 4 0\n",
            ]
            out = subprocess.check_output([BIN, "batch_stdin"], input="".join(lines).encode()).decode()
            blks = [np.array([[float(x) for x in r.split()] for r in b.strip().splitlines()[1:]]) for b in out.strip().split("JOB ")[1:]]
            df_f, df_u = blks
            A, B = df_f[:, 1], df_f[:, 2]
            mask = (B >= 1e-3 * np.max(B)) & (B / (A + 1e-30) >= 0.05)

            eg_grid = np.linspace(6.8, 8.8, 41)
            sc_grid = [sc_phase_at_q(qs, omega, F0, p, eg - 7.8) for eg in eg_grid]
            def fit_sc(obs_phi):
                chi = []
                for ph_m in sc_grid:
                    ok = mask & np.isfinite(ph_m)
                    if np.sum(ok) < 2:
                        chi.append(1e9); continue
                    # Allow constant global phase offset (dipole/quantum-tunneling offset) OR exact raw phase!
                    d = obs_phi[ok] - ph_m[ok]
                    # Optimal constant phase shift cancels mean circular angle (Vampa PRL 2015 checks slope/relative Phi_q!)
                    z = np.mean(np.exp(1j * d))
                    chi.append(float(np.sum(2.0 * (1.0 - np.cos(d - np.angle(z))))))
                idx = int(np.argmin(chi))
                return float(eg_grid[idx]), int(np.sum(mask & np.isfinite(sc_grid[idx]))), float(chi[idx])
            pf, nf, cf = fit_sc(df_f[:, 3])
            pu, nu, cu = fit_sc(df_u[:, 3])
            # Also raw (no offset) SC fit
            def fit_sc_raw(obs_phi):
                chi = []
                for ph_m in sc_grid:
                    ok = mask & np.isfinite(ph_m)
                    if np.sum(ok) < 2: chi.append(1e9); continue
                    chi.append(float(np.sum(2.0 * (1.0 - np.cos(obs_phi[ok] - ph_m[ok])))))
                return float(eg_grid[int(np.argmin(chi))])
            pf_r = fit_sc_raw(df_f[:, 3]); pu_r = fit_sc_raw(df_u[:, 3])
            rec = dict(lam_nm=lam_nm, F0=F0, P_sc_full=pf, P_sc_undr=pu, dP_sc_diff=pf-pu,
                       P_sc_raw_full=pf_r, P_sc_raw_undr=pu_r, n_ok=nf, chi_f=cf, chi_u=cu)
            out_rows.append(rec)
            print(f"lam={lam_nm} F={F0:.3f} (n={nf}): P_sc_full={pf:.2f} P_sc_undr={pu:.2f} (diff={pf-pu:+.2f}) | raw F={pf_r:.2f} U={pu_r:.2f}")
    os.makedirs(DATA_DIR, exist_ok=True)
    with open(DATA_DIR / "vampa_sc_crosscheck.json", "w") as f:
        json.dump(json_safe(out_rows), f, indent=1, allow_nan=False)

if __name__ == "__main__":
    main()
