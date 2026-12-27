"""Single-mode, zero-noise bias calculation.

Compare analytic linearized shifts with a local nonlinear least-squares
fit in frequency, damping rate and two *Cartesian* amplitude coordinates.
This avoids optimization over a physical amplitude of order 1e-22.
"""
import math
import numpy as np
from analyze_measurability import (W220_SCHW as OM, G220_SCHW as GM,
    qnm_220_kerr, interp_wf, load_wf, wave_name, build_td_like, M_SEC)
from tail_fit import tail


def mass_spin(w,g):
    """Invert the shifted prograde 220 fit used in the posted submission."""
    dQ = w/(2*g) - OM/(2*GM)
    chi = 1.-(1.+dQ/1.4187)**(-1./.4990)
    if abs(chi)>.9:
        raise ArithmeticError("fit outside the local 220 chart")
    return np.array([qnm_220_kerr(chi)[0]/w-1.,chi])


def jac_mass_spin():
    dchi = np.array([1.,-OM/GM])/(2*GM*1.4187*.4990)
    dmass = (1.1568*.1292*dchi - [1.,0.])/OM
    return np.stack([dmass,dchi])


def fit(tdl, dt, data, z0, two, compute_fixed=False):
    """Return the window SNR for a unit shift in either marginal error.

    Data and model are divided by the initial fundamental envelope.
    A common noise unit can also be factored out. Both operations cancel
    from the reported critical SNR. 'two' stacks both polarizations.
    """
    unit = tdl.scale if hasattr(tdl,'scale') else 1e-23
    def gram(X):
        X = np.asarray(X).T*unit
        if two:
            return tdl.gram(X.real) + tdl.gram(X.imag)
        return tdl.gram(X.real)
    p0 = np.array([OM,GM,z0.real,z0.imag])
    def step(p):
        w,g,x,y = p
        basis = np.exp((-g-1j*w)*dt)
        h = (x+1j*y)*basis
        X = [-1j*dt*h, -dt*h, basis, 1j*basis, data-h]
        G = gram(X)
        return G[:4,:4],G[:4,4],G[4,4]

    rho = math.sqrt(gram([data])[0,0])
    F,rhs,L = step(p0)
    cov = np.linalg.inv(F)
    delta = cov@rhs
    # Gauss-Newton local fit. The smallest displacements are much smaller
    # than the stopping tolerances of the originally used simplex.
    def iterate(fixed):
        p = p0.copy()
        H,b = F,rhs
        for n in range(80):
            if fixed:
                d = np.array([[OM,GM,0.,0.],[0.,0.,1.,0.],[0.,0.,0.,1.]])
                move = d.T @ np.linalg.solve(d@H@d.T,d@b)
            else:
                move = np.linalg.solve(H,b)
            p += move
            if max(abs(move)) < 2e-12:
                break
            H,b,_ = step(p)
        if max(abs(move))>5e-10 or p[1]<=0.:
            raise ArithmeticError(f"local QNM fit failed, step={move}")
        return p,n+1,float(max(abs(move)))

    p,it,err = iterate(False)
    df = p[:2]-p0[:2]
    J = jac_mass_spin()
    Cwg = cov[:2,:2]
    sig_wg = np.sqrt(np.diag(Cwg))
    Cmc = J@Cwg@J.T
    sig_mc = np.sqrt(np.diag(Cmc))
    dmc = mass_spin(*p[:2])
    def rc(d,s):
        return float(rho/np.max(np.abs(d)/s))
    result = dict(rho_crit_1sigma=rc(dmc,sig_mc),rho_crit_lsa=rc(J@delta[:2],sig_mc),
                  rho_crit_omega_gamma=rc(df,sig_wg),
                  shifts_M_chi=dmc.tolist(),sigma_M_chi_at_unit_snr=(rho*sig_mc).tolist(),
                  shifts_omega_gamma=df.tolist(),sigma_omega_gamma_at_unit_snr=(rho*sig_wg).tolist(),
                  fit_iterations=it,last_step=err)
    if compute_fixed:
        # A physically interpretable alternative for m=0 in Schwarzschild:
        # fit a common 1/M timescale, fixing spin at zero.
        pp,_,_ = iterate(True)
        v = np.array([OM,GM])
        sig = math.sqrt(1./(v@np.linalg.solve(Cwg,v)))
        result["rho_crit_M_fixed_spin"] = rho*sig/abs(OM/pp[0]-1.)
    return result


def biases(det,t,like,tp,key,wf=None,fix_spin=False):
    """Tail-only injection and (if supplied) corresponding numerical data."""
    radial = key.startswith('rad_')
    two = (det.is_lisa or det.name.endswith('-tri')) and not radial
    # A single interferometer is aligned with the linear polarization of
    # the tail. Transform the QNM and full data by the SAME angle.
    rot = 1. if radial or two else np.exp(-1j*tp['phi_t'])
    aq = tp['Aq15']*math.exp(-GM*(t[0]-15.))
    pq = tp['pq15']+OM*(t[0]-15.)
    z0 = rot*np.exp(-1j*pq)
    dt = t-t[0]
    h = z0*np.exp((-GM-1j*OM)*dt)
    injected = h + rot*np.exp(1j*tp['phi_t'])*tail(t,tp)/aq
    out = {'tail_only':fit(like,dt,injected,z0,two,fix_spin and radial)}
    if wf is not None:
        out['full_rwz'] = fit(like,dt,rot*interp_wf(*wf,t)/aq,z0,two,False)
    return out


def series(det,M,ts,db,keys,full=True,levels=None):
    """Share a covariance across all injections with the same gate and mass.

    Inclusive grids are diagnostics of endpoint sensitivity. Quote the two
    finest midpoint results, retaining both even when differences are small.
    """
    from analyze_measurability import record
    if levels is None:
        levels = (880,1760,3520,7040,14080)
    result = {k:dict(M_det=M,ts=ts,tend=800.,midpoint={},inclusive={}) for k in keys}
    waves = {k:load_wf(wave_name(k)) for k in keys} if full else {}
    for mid,ns in [(False,(220,880)),(True,levels)]:
        label = 'midpoint' if mid else 'inclusive'
        for n in ns:
            t,like = record(det,M,ts,800.,n,midpoint=mid)
            for k in keys:
                raw = waves.get(k) if mid and n in (1760,3520) else None
                v = biases(det,t,like,db[k],k,wf=raw,fix_spin=mid and n>=7040)
                result[k][label][str(n)] = v
    # Add refinements in cases sensitive to the start or to cancellation
    # between bias components. Retain the actual sequences in the output.
    for n in [28160,56320]:
        todo = []
        for k in keys:
            r = result[k]['midpoint']
            ns = sorted(map(int,r))
            if ns[-1]*2!=n:
                continue
            a,b = (r[str(i)]['tail_only'] for i in ns[-2:])
            metrics = ['rho_crit_1sigma']
            if 'rho_crit_M_fixed_spin' in a:
                metrics.append('rho_crit_M_fixed_spin')
            if max(abs(a[m]/b[m]-1) for m in metrics)>.02:
                todo.append(k)
        if todo:
            t,like = record(det,M,ts,800.,n,midpoint=True)
            for k in todo:
                result[k]['midpoint'][str(n)] = biases(det,t,like,db[k],k,fix_spin=True)
    for k,r in result.items():
        ns = sorted(map(int,r['midpoint']))
        a,b = (r['midpoint'][str(i)]['tail_only'] for i in ns[-2:])
        r['finest_pair'] = ns[-2:]
        r['range_crit'] = sorted([a['rho_crit_1sigma'],b['rho_crit_1sigma']])
        r['relative_change'] = abs(a['rho_crit_1sigma']/b['rho_crit_1sigma']-1)
        print(det.name,M,k,ts,ns[-2:],r['range_crit'],flush=True)
    return result


def main():
    import json
    import os
    from analyze_measurability import make_detectors, OUT_DIR, KEYS, save
    with open(os.path.join(OUT_DIR,'measurability_results.json')) as f:
        results = json.load(f)
    db = results['clean_tail_params']
    dets = make_detectors()
    output = {'best':{},'other_masses':{}}
    # The top rows use precisely the mass of the primary distance statistic.
    # Also show the masses in the review and in the original spectroscopy table.
    for dn in ['ET-D-tri','LISA','ET-10km-cryo-tri','CE-40km','CE-40km-LF']:
        det = dets[dn]
        groups = {}
        output['best'][dn] = {}
        for k in KEYS:
            M = results['best'][dn][k]['M_det']
            groups.setdefault(M,[]).append(k)
            output['best'][dn][k] = {}
        for M,ks in groups.items():
            for ts in (50,30):
                data = series(det,M,ts,db,ks)
                for k in ks:
                    output['best'][dn][k][str(ts)] = data[k]
        save('spectroscopy',output)
    for dn,masses in [('ET-D-tri',[20,50,100]),('LISA',[150000,450000,1500000])]:
        output['other_masses'][dn] = {}
        for M in masses:
            # Store matched controls separately, avoiding duplicate fits.
            ks = [k for k in KEYS if results['best'][dn][k]['M_det']!=M]
            if not ks:
                continue
            output['other_masses'][dn][str(M)] = series(dets[dn],M,50,db,ks,full=False)
            save('spectroscopy',output)


if __name__=='__main__':
    main()
