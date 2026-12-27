"""Algorithm cross-checks and conditional sensitivities, separate from sampling."""
import math
import json
import os
import numpy as np
import analyze_measurability as am
from spectroscopy import biases
from tail_fit import extract_clean_tail,tail
from noise import components,Fast,Dense
from review_controls import OriginalLike,compute_acf_toeplitz


def validation(dets,db):
    # Factor of two for white one-sided noise, and a tapered in-band burst
    # in ET-D for comparison to the usual Fourier matched-filter norm.
    n,dt,S = 100,.001,1e-48
    t = np.arange(n)*dt
    h = np.sin(2*np.pi*50*t)*1e-22
    r = np.r_[1.,np.zeros(n-1)]
    L = Fast(r,np.zeros((n,0)),math.sqrt(S/(2*dt)),None)
    w = dict(td=L.snr(h),analytic=math.sqrt(2*dt/S*sum(h**2)))
    d = dets['ET-D']
    t = np.linspace(0.,1.,512)
    h = 1e-22*np.exp(-((t-.5)/.1)**2)*np.cos(2*np.pi*60.*(t-.5))
    L = Fast(*components(d,len(t),1.,fl=5.))
    dt = t[1]-t[0]
    hf = np.fft.rfft(h)*dt
    f = np.fft.rfftfreq(len(t),dt)
    use = f>=5.
    colored = dict(td=L.snr(h),fd=math.sqrt(4*np.trapezoid(abs(hf[use])**2/d.psd(f[use]),f[use])))
    comparisons = {}
    for dn,M,key in [('ET-D-tri',50,'rad_D400'),('ET-10km-cryo-tri',20,'capture_n1'),
                     ('CE-40km',20,'ecc_e0.9'),('LISA',150000,'capture_n1'),
                     ('LISA',450000,'ecc_e0.9')]:
        det = dets[dn]
        tp = db[key]
        tag = f'{dn}_{M}_{key}'
        comparisons[tag] = {}
        for n in (440,3520):
            t = np.linspace(50.,800.,n)
            times = t*M*am.M_SEC
            G = components(det,n,times[-1]-times[0])
            L = Fast(*G)
            methods = dict(fast=L,refined=Fast(*components(det,n,times[-1]-times[0],refine=2)))
            if n==440:
                methods.update(dense=Dense(*G),
                    old_quadrature=OriginalLike(compute_acf_toeplitz(det,times)))
            rows = {}
            for name,like in methods.items():
                crit = biases(det,t,like,tp,key)['tail_only']['rho_crit_1sigma']
                h = tail(t,tp)*am.strain_scale(M,100.,mode='20' if key.startswith('rad') else '22')
                rho = math.sqrt(like.gram(h[:,None])[0,0])
                rows[name] = dict(crit=crit,rho=rho)
            comparisons[tag][str(n)] = rows
    return dict(white_noise=w,etd_burst=colored,methods=comparisons)


def fit_check(dets,db):
    """Independent direct least squares in the physical reporting chart.

    Use dense whitening, finite differences, log amplitude and phase. A
    trust-region step compares against the Cartesian Gauss-Newton solver.
    """
    from scipy.optimize import least_squares
    out = {}
    for dn,M,key in [('ET-D-tri',52,'rad_D400'),('ET-10km-cryo-tri',30,'capture_n1'),
                     ('CE-40km',20,'ecc_e0.9'),('LISA',450000,'ecc_e0.9'),
                     ('LISA',150000,'capture_n1')]:
        det = dets[dn]
        tp = db[key]
        t,L = am.record(det,M,50.,800.,880,dense=True)
        both = (det.is_lisa or dn.endswith('-tri')) and not key.startswith('rad')
        phi = tp['phi_t'] if dn.startswith('CE') else 0.
        def whiten(h):
            y = L.whiten(h.real*L.scale)
            if both:
                return np.r_[y,L.whiten(h.imag*L.scale)]
            return y
        def model(p):
            dm,spin,loga,dphi = p
            w,g = am.qnm_220_kerr(spin)
            z = tp['Aq15']*np.exp(loga-1j*(phi+tp['pq15']+dphi))
            return whiten(z*np.exp(-(g+1j*w)*(t-15.)/(1.+dm)))
        zero = np.zeros(4)
        data = model(zero)+whiten(tail(t,tp)*np.exp(1j*(tp['phi_t']-phi)))
        rho = np.linalg.norm(data)
        def residual(p):
            return (model(p)-data)/rho
        opt = least_squares(residual,zero,jac='3-point',xtol=1.e-14,gtol=1.e-14,ftol=1.e-14)
        if not opt.success:
            raise ArithmeticError(opt.message)
        step = np.eye(4)*1.e-6
        J = np.column_stack([(residual(v)-residual(-v))/(2.e-6) for v in step])
        sig = np.sqrt(np.diag(np.linalg.inv(J.T@J)))
        value = 1./max(abs(opt.x[:2])/sig[:2])
        _,fast = am.record(det,M,50.,800.,880)
        ref = biases(det,t,fast,tp,key)['tail_only']
        out[dn+'_'+key] = dict(M_det=M,direct=value,cartesian=ref['rho_crit_1sigma'],
                               direct_shifts=opt.x[:2].tolist(),cartesian_shifts=ref['shifts_M_chi'],
                               relative_change=abs(value/ref['rho_crit_1sigma']-1))
    return out


def rotations(dets,db):
    """Rephase the full complex numerical mode. Refit including phase."""
    rows = {}
    for dn in ('ET-D-tri','ET-10km-cryo-tri','CE-40km','CE-40km-LF','A+','LISA'):
        det = dets[dn]
        M = 150000 if det.is_lisa else 20
        data = {}
        t,l = am.record(det,M,50.,800.,880)
        for key in ('ecc_e0.9','ecc_e0.95','capture_n1'):
            du,h = am.load_wf(am.wave_name(key))
            tp = db[key]
            vals = []
            for phase in (0.,1.17,np.pi/2-tp['phi_t'],np.pi-tp['phi_t']):
                p = extract_clean_tail(du,h*np.exp(1j*phase))
                r = am.horizon(det,M,key,p,n=360,detail=True)
                b = biases(det,t,l,p,key)['tail_only']
                vals.append([r['DL_TD12_5_Mpc'],r['DL_noP2_5_Mpc'],
                             r['DL_sp05_Mpc'],r['DL_hann_5_Mpc'],b['rho_crit_1sigma']])
            vec = np.max(abs(np.array(vals)/vals[0]-1.),axis=0)
            data[key] = dict(zip(['D5','noP2','Dsp05','Hann','crit'],vec.tolist()))
        rows[dn] = data
    return rows


def sensitivities(dets,db,best):
    out = {}
    for dn in ('ET-D-tri','ET-10km-cryo-tri','CE-40km','LISA'):
        det = dets[dn]
        out[dn] = {}
        for key in ('rad_D400','capture_n1','ecc_e0.9','ecc_e0.95'):
            M = best[dn][key]['M_det']
            tp = db[key]
            fl2 = 1.e-4 if det.is_lisa else (5. if dn.startswith('ET') else 10.)
            x = {}
            configs = [('wall_1e11',dict(cap_fac=1.e11)),('baseline',{}),
                       ('wall_1e13',dict(cap_fac=1.e13)),('wall_1e15',dict(cap_fac=1.e15)),
                       ('raise_flow',dict(f_low=fl2))]
            if det.is_lisa:
                configs.append(('no_foreground',dict(include_confusion=False)))
            for tag,opts in configs:
                row = am.horizon(det,M,key,tp,n=1440,**opts)
                x[tag] = row['DL_TD12_5_Mpc']
            # Only a stress test: change fit bounds or late fitting interval,
            # recompute the extrapolation and crossing, hold mass fixed.
            du,h = am.load_wf(am.wave_name(key))
            t,l = am.record(det,M,50.,800.,3520)
            fit = {}
            for tag,upper,window in [('baseline',300,(350,850)),('wider_c',500,(350,850)),
                                     ('later',300,(400,850))]:
                p = extract_clean_tail(du,h,key.startswith('rad'),cap_c=upper,fit_window=window)
                row = am.horizon(det,M,key,p,n=1440)
                crit = biases(det,t,l,p,key)['tail_only']['rho_crit_1sigma']
                fit[tag] = dict(c=p['c_t'],p=p['p_t'],A200=p['A200'],t_cross=p['t_cross'],
                                D5=row['DL_TD12_5_Mpc'],crit50=crit)
            out[dn][key] = dict(M_det=M,wall_distances=x,raised_flow_Hz=fl2,fit=fit)
    return out


def main():
    with open(os.path.join(am.OUT_DIR,'measurability_results.json')) as f:
        results = json.load(f)
    db = results['clean_tail_params']
    dets = am.make_detectors()
    report = validation(dets,db)
    print('Covariance checks',report['white_noise'],report['etd_burst'],flush=True)
    report['fit_check'] = fit_check(dets,db)
    report['phase_rotation_max_rel'] = rotations(dets,db)
    report['sensitivities'] = sensitivities(dets,db,results['best'])
    am.save('diagnostics',report)


if __name__=='__main__':
    main()
