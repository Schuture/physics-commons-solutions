"""RWZ source controls tied to Martel, gr-qc/0311017, Appendix A and Table I.

Run after generate_waveforms.py. Historical data serve only as controls.
Use --circular to run just the flux test in a separate temporary directory.
"""
import argparse
import json
import math
import os
import subprocess

import numpy as np
import generate_waveforms as gw


def circular(source, dr, sigma, ell=2):
    """Flux at Scri+ from a circular geodesic. Table I folds in negative m."""
    r = 7.9456
    L = r/math.sqrt(r-3.)
    E = (r-2.)/math.sqrt(r*(r-3.))
    ts = np.arange(0.,801.,.25)
    y = np.ones_like(ts)
    # run_rwz chooses t_LR = 0 here (constant r). The source runs beyond
    # the final measured retarded time, so there is no turn-off in the test.
    d,_,_ = gw.run_rwz(ts, y*gw.rstar_fn(r), y*r, y*0., y*L, ts*r**-1.5, y*E,
                       ell,ell,sigma=sigma,dr=dr,Rm=80.,L_layer=300.,post_M=700.,
                       out_every=.5,ramp_T=150.,tag="flux_test",source=source,
                       rmin_override=-450.)
    # Use the evolved time derivative Pi. Do not differentiate a coarse
    # sample of the strain. Units of flux are (mu/M)^2.
    fac = math.factorial(ell+2)/math.factorial(ell-2)
    F = 2*fac*(d[:,4]**2+d[:,5]**2)/(16*math.pi)
    u = d[:,1]
    ref = {2:1.7063e-4,3:2.5471e-5}[ell]
    flux = float(np.mean(F[(u>400)&(u<=700)]))
    return dict(ell=ell,m=ell,source=source,dr=dr,sigma=sigma,reference=ref,flux=flux,
                fractional_change=flux/ref-1,first_half=float(np.mean(F[(u>400)&(u<=550)])),
                second_half=float(np.mean(F[(u>550)&(u<=700)])))


def source_comparisons(summary):
    """At D=100, L=0 the two unsmeared distributions coincide algebraically."""
    ts,rs,r,pr,L,phi,H = gw.integrate_radial(100.,dt=.25)
    def coeff(src):
        return np.array([gw.zerilli_FG(ri,pi,li,ei,2,0,fi,source=src)[:2]
                         for ri,pi,li,ei,fi in zip(r,pr,L,H,phi)])
    old,new = coeff('posted'),coeff('martel')
    with open(os.path.join(gw.HERE,'data','posted_controls.json')) as f:
        historical = json.load(f)['clean_tail_params']
    radial = {'max_scaled_FG_diff': (np.max(abs(new-old),axis=0)/np.max(abs(old),axis=0)).tolist(),
              'samples':len(ts)}
    # Re-evolve the historical radial source on the unchanged mesh, and
    # compare at identical absolute retarded times (no refitting of lag).
    wave,_,_ = gw.run_rwz(ts,rs,r,pr,L,phi,H,2,0,source='posted',
                          dr=.25,sigma=.4,L_layer=700.,post_M=900.,
                          out_every=.5,tag='radial_control')
    with np.load(os.path.join(gw.DATA_DIR,'rad_D100_l2m0.npz')) as data:
        assert str(data['source'])=='martel_A6'
        u = data['du']+data['u_peak_h']
        indices = np.searchsorted(wave[:,1],u)
        np.testing.assert_allclose(wave[indices,1],u,atol=1.e-10,rtol=0.)
        h0 = -2.*math.sqrt(24.)*wave[indices,2]
        radial['strain_samples'] = len(u)
        radial['max_diff_over_peak'] = float(max(abs(h0-data['h']))/max(abs(h0)))
    comparisons = {}
    for key,tp in historical.items():
        s = summary['radial_infalls'][key[4:]] if key.startswith('rad_') else summary['eccentric_plunges'][key]
        comparisons[key] = {k:s[k]/tp[k]-1 for k in ('h_peak','h_at_200M','h_at_400M','h_at_600M','A200')}
    return dict(radial_D100=radial, production_over_posted_minus_one=comparisons)


def eccentric_checks(summary):
    """Isolate source, width and spatial discretization effects at e=0.9."""
    e = summary['eccentric_plunges']['ecc_e0.9']
    tr = gw.integrate_orbit_rr(e['r0'],0.,e['pphi0'],nu=e['nu_traj'],dt=.25,tmax=20000.)
    tests = {}
    with open(os.path.join(gw.HERE,'data','posted_controls.json')) as f:
        old = json.load(f)['clean_tail_params']['ecc_e0.9']
    keys = ['h_peak','h_at_200M','h_at_400M','h_at_600M','p_t','A200','t_cross']
    tests['posted_dr025_sig040'] = {k:old[k] for k in keys}
    for label,dr,sig in [('same_grid',.25,.4),('production',.2,.2),('finer',.125,.2)]:
        if label=='production':
            meta = e
        else:
            d,t_lr,cfg = gw.run_rwz(*tr,2,2,sigma=sig,dr=dr,L_layer=700.,post_M=950.,
                                    out_every=.5,ramp_T=e['ramp_T'],tag='control_'+label)
            h = math.sqrt(24.)*(d[:,2]+1j*d[:,3])
            meta = gw.fit_qnm_tail(d[:,1],h,t_lr=t_lr)
        row = {k:meta[{'p_t':'p_tail_free','t_cross':'t_cross_strain_M'}.get(k,k)] for k in keys}
        row.update(dr=dr,sigma=sig)
        tests[label] = row
        print(label,row,flush=True)
    return tests


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--circular',action='store_true',help="only print circular fluxes")
    opt = ap.parse_args()
    source = os.path.join(gw.HERE,'rwz_hyp.c')
    if not os.path.exists(gw.RWZ_BIN) or os.path.getmtime(source)>os.path.getmtime(gw.RWZ_BIN):
        subprocess.run(['gcc','-O3','-march=native','-ffp-contract=off',source,'-lm','-o',gw.RWZ_BIN],check=True)
    cases = [('posted',.25,.4),('martel',.25,.4),('martel',.2,.2),('martel',.125,.2),
             ('martel',.125,.15),('martel',.2,.2,3)]
    results = []
    for case in cases:
        row = circular(*case)
        results.append(row)
        print(row,flush=True)
    if opt.circular:
        return
    with open(os.path.join(gw.HERE,'data','waveform_summary.json')) as f:
        summary = json.load(f)
    out = dict(circular_flux=results,**source_comparisons(summary))
    out['ecc_e0.9'] = eccentric_checks(summary)
    with open(os.path.join(gw.HERE,'data','results','source_checks.json'),'w') as f:
        json.dump(out,f,indent=2,allow_nan=False)


if __name__=='__main__':
    main()
