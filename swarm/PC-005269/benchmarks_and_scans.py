"""Generate results_data.json for PC-005269 on one CPU, without network access.

Run with --analytic for a quick table on stdout. No arguments rebuild the
microscopic tables, angular spectra, propagation, and numerical checks.
"""
import argparse
import json
import os
from pathlib import Path
import time

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np
import absorption as ab
import chiral_sfa as cs
import dispersion as disp
import maxwell_3d as m3
import three_color_and_capillary as tune

HERE = Path(__file__).resolve().parent
LAM, P, T, ETA = ab.WAVELENGTH, ab.P_BAR, ab.T_K, ab.ETA
W1 = 2*np.pi*disp.C_LIGHT / LAM
W_AU = cs.NM_TO_OMEGA_AU / (LAM*1.e9)
F0, R2, TAPER = .022, .08, .001
FOCUS = (60.e-6, np.deg2rad(1.), .0012)
WIDE = (tune.WIDE_WAIST, tune.TWO_ALPHA, .020)
HARMONICS = (16, 18, 20, 21, 22, 23, 26)
STATES = {'main': (P,T), 'dilute': (ab.DILUTE_BAR, ab.DILUTE_K),
          'formal': (ab.FORMAL_BAR, ab.FORMAL_K)}
# Grids (x, y, z, kx) for a centered slab. kx is the aperture quadrature order.
BASE = (384, 48, 121, 16)
FINE = (512, 64, 241, 24)
LONG = (512, 48, 401, 24)


def serialized(data):
    def convert(x):
        if isinstance(x, np.ndarray):
            return x.tolist()
        if isinstance(x, np.generic):
            return x.item()
        raise TypeError(type(x))
    return json.dumps(data, indent=2, default=convert, allow_nan=False) + '\n'


def losses(q):
    return [0., 20., 100., ab.proxy_Mb(q)]


def phase(q=22, m=0, alpha=FOCUS[1], w=FOCUS[0], p=P, T_K=T, eta=ETA, zeff=0.):
    return disp.analytic_crossing_phase_mismatch(q, m, alpha, LAM, p, eta,
                                                w01=w, T_K=T_K, xuv_zeff=zeff)


def phase_case(q=22, m=0, deg=1., waist_um=60., p=P, T_K=T, eta=ETA, zeff=0.):
    s = phase(q, m, np.deg2rad(deg), waist_um*1.e-6, p, T_K, eta, zeff)
    sigma = ab.proxy_Mb(q)
    return dict(q=q, m=m, photon_eV=ab.photon_eV(q),
                p_bar=p, T_K=T_K, eta=eta, alpha_deg=deg, waist_um=waist_um,
                zeff=zeff, **s, Lc_geom_um=1.e6*np.pi/abs(s['dk_geom']),
                slab=ab.slab_diagnostics(p,T_K,eta,sigma,s['dk_ch'],s['dk_ach']))


def state_summary(p, t):
    match = tune.operating_points(p,t)
    match.update(N_m3=disp.number_density(p,t), N_neutral_m3=(1-ETA)*disp.number_density(p,t),
                 psat_bar=ab.psat_bar(t), below_saturation=p < ab.psat_bar(t),
                 H22=phase_case(p=p, T_K=t), H22_by_sigma=[],
                 sigma_at_lengths_Mb={}, all_neutral_Labs_um={})
    for label, row, q, L in [('H22',match['H22'],22,FOCUS[2]),
                             ('wide_2c',match['wide_2c'],22,WIDE[2]),
                             ('three_color',match['three_color'],21,WIDE[2])]:
        c, a = (row['dk_B'],row['dk_A']) if q == 21 else (row['dk_ch'],row['dk_ach'])
        match[label+'_by_sigma'] = [ab.slab_diagnostics(p,t,row['eta'],s,c,a,L)
                                    for s in [*losses(q),325.]]
    for sigma in (20,100,ab.proxy_Mb(22)):
        match['all_neutral_Labs_um'][str(int(sigma))] = 1e6/ab.mu(p,t,0,sigma)
    for length_um in (353., 1000., 5270., 20000.):
        match['sigma_at_lengths_Mb'][str(int(length_um))] = ab.sigma_for_length_Mb(
            p,t,0,length_um*1.e-6)
    for cap in match['capillary']:
        if cap['possible']:
            cap['Labs_gas_um'] = 1e6/ab.mu(p,t,cap['eta'],ab.proxy_Mb(22))
    for label in ('unequal_m0','unequal_m2'):
        match[label]['Labs_um'] = 1e6/ab.mu(p,t,match[label]['eta'],ab.proxy_Mb(22))
    match['three_color']['pure_abs_phase_rad'] = (match['three_color']['dk_pure']*2 /
        ab.mu(p,t,match['three_color']['eta'],ab.proxy_Mb(21)))
    return match


def analytic_results():
    fit = np.array([2*disp.n_minus_1_carvone(lam) for lam in disp.CARVONE_LAMS])
    ip = cs.default_chiral_molecule()['Ip']
    up = F0**2/(4*W_AU**2)
    absorp = []
    for q in HARMONICS:
        E = ab.photon_eV(q)
        absorp.append(dict(q=q,energy_eV=E,
                           approximate_Mb=np.interp(E,ab.E_ANCHOR_EV,ab.SIGMA_ANCHOR_MB),
                           used_Mb=ab.proxy_Mb(q)))
    return dict(
        wavelength_nm=LAM*1e9, F0_au=F0, R2=R2, omega_au=W_AU, Ip_au=ip,
        I_peak_Wcm2=F0**2*cs.AU_INTENSITY_WCM2, Up_au=up, cutoff_q=(ip+3.17*up)/W_AU,
        vapor_fit=dict(A=ab.NIST_A,B=ab.NIST_B,C=ab.NIST_C,tsat_half_bar_K=ab.tsat_K(.5)),
        absorption=dict(source='Smialek et al. PCCP 2012, Fig. 11, 10.1039/C2CP22847E, limonene proxy',
                        MPI_Mainz_first_row_nm_cm2=[ab.DIRECT_NM,ab.DIRECT_CM2],
                        anchor_eV=ab.E_ANCHOR_EV,anchor_Mb=ab.SIGMA_ANCHOR_MB,values=absorp),
        density_fit=dict(lam_nm=disp.CARVONE_LAMS*1.e9, chi_ref=disp.CARVONE_CHI1,
                         S0=disp.CARVONE_S0, pole_nm=disp.CARVONE_LAM0*1.e9,
                         chi_fit=fit, residual_pct=100*(fit/disp.CARVONE_CHI1-1.)),
        thg_reference_only=disp.verify_2610_table1(),
        states={name:state_summary(*pt) for name,pt in STATES.items()},
        order_scan=[phase_case(q=q,m=q%2) for q in HARMONICS],
        angle_scan=[phase_case(deg=a) for a in (.25,.5,1.,2.,5.,10.,14.48)],
        waist_scan=[phase_case(waist_um=w) for w in (10.,20.,40.,60.,80.,160.,300.)],
        diffraction_scan=[phase_case(m=m) for m in (-4,-2,0,2,4)],
        pressure_scan=[phase_case(p=p,eta=e) for p in (.02,.05,.1,.2,.5) for e in (0.,.005,.01,.02)],
        xuv_scan=[phase_case(zeff=zeff) for zeff in (0.,2.,8.,16.)]
    )


def build_table(q, dtab, fine=False):
    """Short saddles on the plateau, phase Fourier synthesis, cubic interpolation."""
    fmin = max(.011,1.05*2*W_AU**1.5*np.sqrt((q-dtab.mol['Ip']/W_AU)/3.17))
    eps = [0.,.006,.014,.026,.055]
    if fine:
        eps = [0.,.003,.006,.010,.014,.020,.026,.038,.055]
    tab = m3.CanonicalSFATable(q, W_AU, dtab,
        F1_grid=np.linspace(fmin, .0225, 15 if fine else 11),
        eps_grid=np.array(eps), r2_grid=np.linspace(0.,.17 if q in (16,18) else .14, 7 if fine else 5),
        n_phi=16 if fine else 12, max_order=5 if fine else 3, trajectory='short')
    return tab


def table_record(tab):
    return dict(F=tab.F1_grid, eps=tab.eps_grid, ratio=tab.r2_grid, nphi=tab.n_phi,
                orders=tab.n2_list, saddle_samples=tab.saddle_samples,
                incomplete_pairs=tab.missing_saddle_pairs)


def crossing_source(tab, grid=BASE, geom=FOCUS, p=P, t=T, eta=ETA, taper=TAPER,
                    orders=None, z_override=None, span=2.4, phase0=0.):
    """Gaussian aperture quadrature in kx, FFT in y, plus two diagnostic directions."""
    q = tab.q
    nx, ny, nz, nk = grid
    waist, alpha, length = geom
    k1 = disp.gas_wavevector(W1, p, eta, T_K=t)
    fringe = k1*np.sin(alpha)
    u, weights = np.polynomial.legendre.leggauss(nk)
    m = q % 2
    # Window about kx=m*fringe. Diagnostics are a ray displaced by
    # 0.4*fringe and the central ray (both have ky=0).
    kx = fringe*(m+np.r_[.8*u, .4, 0.])
    x = np.linspace(-span*waist/2, span*waist/2, nx, endpoint=False)
    y = np.linspace(-span*waist/2, span*waist/2, ny, endpoint=False)
    z = np.linspace(-length/2, length/2, nz) if z_override is None else z_override
    src = m3.sample_crossing_source(q,tab,x,y,z,kx,F0,R2,alpha,LAM,waist,
                                   p_bar=p,eta=eta,T_K=t,phi21_0=phase0,
                                   taper=taper,orders=orders)
    if src['edge_max_au'] != 0.:
        raise ValueError('Source reaches an edge of the transverse box')
    src.update(weights=.8*fringe*weights[:,None]*src['ky'][1],
               grid=[nx,ny,len(z),nk], alpha_deg=np.rad2deg(alpha),
               waist_um=waist*1e6, dx_um=(x[1]-x[0])*1.e6, dy_um=(y[1]-y[0])*1.e6,
               p_bar=p,T_K=t,eta=eta,m=m,q=q,taper=taper)
    return src


def select_z(src, step):
    reduced = dict(src)
    reduced.update(P=src['P'][::step], z=src['z'][::step])
    reduced['grid'] = [*src['grid'][:2], len(reduced['z']), src['grid'][3]]
    return reduced


def measure(src, out):
    a, c = out['E_ach'], out['E_ch']
    if 'weights' in src:
        return dict(window=m3.observables(a[:,:-2],c[:,:-2],src['weights']),
                    ray=m3.observables(a[:,-2,0],c[:,-2,0]),
                    center=m3.observables(a[:,-1,0],c[:,-1,0]))
    return dict(axis=m3.observables(a[:,0,0], c[:,0,0]))


def take(obs, j):
    return {k:v[j] for k,v in obs.items()}


def slab_result(src, q, p, t, eta, sigma, fixed_exit=False, profile=False):
    mu = ab.mu(p,t,eta,sigma)
    out = m3.propagate_3d_maxwell(src,mu,fixed_exit=fixed_exit)
    measures = measure(src,out)
    key = 'window' if 'weights' in src else 'axis'
    row = dict(sigma_Mb=sigma, mu_per_m=mu,
               end={k:take(v,-1) for k,v in measures.items()})
    if mu > 0:
        row['Labs_um'] = 1.e6/mu
    if profile:
        row['curve'] = dict(L_mm=out['L']*1e3, **measures[key])
        row['curve']['CD_pct'] = [None, *measures[key]['CD_pct'][1:]]
    if 'weights' in src and q % 2 == 0:
        row['end']['center']['CD_pct'] = None  # zero by symmetry
    if out['L'][-1] > .019:
        ids = [np.argmin(abs(out['L']*1e3-i)) for i in (5.,10.,15.,20.)]
        delta = measures[key]['dI'][ids]
        row['samples'] = dict(L_mm=out['L'][ids]*1e3,dI=delta,ratio_to_5mm=delta/delta[0],
                              CD_pct=measures[key]['CD_pct'][ids])
    return row


def summarize_source(src, profile=False, sigmas=None):
    q,p,t,eta = [src[k] for k in ('q','p_bar','T_K','eta')]
    if sigmas is None:
        sigmas = losses(q)
    result = {k:src[k] for k in ('q','grid','p_bar','T_K','eta','alpha_deg','waist_um',
                                  'dx_um','dy_um','m','taper','edge_max_au') if k in src}
    result.update(length_mm=np.ptp(src['z'])*1e3,
                  dz_min_um=np.min(np.diff(src['z']))*1.e6 if len(src['z'])>1 else 0.,
                  dz_max_um=np.max(np.diff(src['z']))*1.e6 if len(src['z'])>1 else 0.)
    if 'weights' in src:
        result.update(kx_ray=src['kx'][-2], theta_ray_mrad=1.e3*np.arcsin(src['kx'][-2]/src['kq']),
                      kx_center=src['kx'][-1], halfwidth=.8*src['k1']*np.sin(np.deg2rad(src['alpha_deg'])))
    result['losses'] = [slab_result(src,q,p,t,eta,s,profile=profile) for s in sigmas]
    if profile:
        result['fixed_exit'] = [slab_result(src,q,p,t,eta,s,True,True) for s in sigmas]
    if 'weights' in src:
        result['thin_focus'] = slab_result(select_middle(src),q,p,t,eta,ab.proxy_Mb(q))['end']
        # Quantify the central node relative to the specified displaced ray.
        if q % 2 == 0:
            for row in result['losses']:
                end = row['end']
                row['center_to_ray_power'] = ((end['center']['Iach']+end['center']['Ich'])/
                                               (end['ray']['Iach']+end['ray']['Ich']))
    return result


def select_middle(src):
    i = int(np.argmin(abs(src['z'])))
    mini = dict(src)
    mini.update(z=src['z'][i:i+1],P=src['P'][i:i+1])
    return mini


def ray_slopes(tab, grid=BASE, h=1.e-6, z0=0.):
    """Local projected-polarization derivatives for the displaced H22 ray.

    The order filter selects the Fourier index conjugate to a *common*
    shift of the two second-harmonic phases. No plane-wave assignment to
    either transverse direction within that order is needed.
    """
    z = z0 + h*np.array([-1.,0.,1.])
    result = dict(z_um=z0*1.e6, h_um=h*1.e6)
    for orders, label in [((0,1),'plus'), ((0,-1),'minus'), (None,'sum')]:
        src = crossing_source(tab,grid,orders=orders,z_override=z)
        ray = src['P'][:,-2,0,:,0]
        k = src['kq'] + .5j * ab.mu(P,T,ETA,ab.proxy_Mb(22))
        kz = np.sqrt(k**2-src['kx'][-2]**2)
        residual = src['carriers'][0] - kz.real
        gradient = np.angle(ray[2]*np.conj(ray[0]))/(2*h)
        ach,ch = residual + gradient
        result[label] = dict(abs_P_ach=abs(ray[1,0]),abs_P_ch=abs(ray[1,1]),
               carrier_residual=residual, dk_ach=ach, dk_ch=ch, dk_slip=ach-ch,
               Lc_ch_mm=np.pi*1e3/abs(ch), Lc_ach_mm=np.pi*1e3/abs(ach),
               Lc_slip_mm=np.pi*1e3/abs(ach-ch))
    return result


def material_checks(dtab, tab):
    """A probe of the angular average plus an in-plateau interpolation test."""
    kr = np.array([1.2, -.35, .4])
    ki = np.array([.45, .15, -.25])
    quad = cs.sphere_quad(10, 20)
    ori = []
    for nt in (6,8,10,14):
        rotations, weights = cs.euler_grid(nt, 2*nt, 2*nt)
        R, S = cs.orientation_avg_pair(kr,ki,dtab.mol,rotations,weights,*quad)
        a, c = (R+S)/2, (R-S)/2
        ori.append(dict(n_theta=nt,n=len(weights),ach_norm=np.linalg.norm(a),ch_norm=np.linalg.norm(c)))
    for row in ori:
        for tag in ('ach','ch'):
            row[tag+'_err'] = abs(row[tag+'_norm']/ori[-1][tag+'_norm']-1.)
    a0,c0 = dtab.eval_pair(kr,ki)
    table_err = [np.linalg.norm(a0-a)/np.linalg.norm(a),np.linalg.norm(c0-c)/np.linalg.norm(c)]
    plane = cs.default_chiral_molecule(achiral=True)
    MR, MS = cs.orientation_avg_pair(kr,ki,plane,*cs.euler_grid(8,16,16),*quad)
    planar_ch = np.linalg.norm(.5*(MR-MS))
    voxel = []
    for F,ep,r,phi,gamma,th in [(.0162,.005,.035,.7,0.,.13), (.0174,-.019,.096,1.2,1.,-.05),
            (.0187,.012,.053,-.5,-.2,.11), (.0203,-.008,.064,-1.57,2.,.3),
            (.0218,.002,.021,1.57,-1.1,-.22)]:
        E1 = F*np.array([1.,0.,1j*ep])/np.sqrt(1+ep*ep)
        E1 = np.exp(1j*gamma)*m3.rotate_y(E1,np.cos(th),np.sin(th))
        E2 = r*F*np.exp(2j*gamma-1j*phi)
        da,dc,info = cs.solve_sfa_orbits(E1,np.array([0.,E2,0.]),W_AU,dtab.mol['Ip'],22,'short',dtab)
        if info['n_orbits'] != 2:
            raise ArithmeticError('Missing saddle at an interpolation probe')
        ai,ci = tab.eval_field(E1[None,:],np.array([E2]))
        voxel.append(dict(F=F,ep=ep,r=r,phi=phi,gamma=gamma,th=th,
            ach_relative=np.linalg.norm(ai[0]-da)/np.linalg.norm(da),
            ch_relative=np.linalg.norm(ci[0]-dc)/np.linalg.norm(dc)))
    return dict(orientation=ori, planar_ch=planar_ch, dipole_table_relative=table_err,
                direct_saddle_vs_interpolated=voxel)


def benchmark_kernel():
    """Nonuniform slabs, distinct carriers, large optical depth and zero limit.

    An independent analytic integral of a complex linear ramp tests both
    endpoint weights. An oblique pure-y probe also checks the longitudinal
    attenuation, prefactor, sign of detuning, and relative source phases.
    """
    z = .020 * (np.array([0.,.0001,.02,.173,.4,.92,1.]) - .37)
    f0, slope = 1.+.1j, 8.+3.j
    f = f0+slope*z
    rows = []
    for sigma,dk in [(0.,0.), (0.,-9999.), (20.,-9999.), (ab.proxy_Mb(22),447.), (400.,0.)]:
        mu = ab.mu(P,T,ETA,sigma)
        D = mu/2+1j*dk
        for fixed in [False, True]:
            calc = m3.integrate_slices(z,f,D,fixed)
            low = z[::-1] if fixed else np.full_like(z,z[0])
            high = np.full_like(z,z[-1]) if fixed else z
            L = high-low
            g0 = ab.transfer(L,dk,mu)
            g1 = (g0-L*np.exp(-D*L))/D if D != 0 else .5*L**2
            exact = (f0+slope*high)*g0 - slope*g1
            err = np.max(abs(calc-exact))/np.max(abs(exact))
            rows.append(dict(fixed_exit=fixed, sigma_Mb=sigma,dk=dk,
                             optical_depth=mu*np.ptp(z),max_norm_error=err))
    kq = disp.gas_wavevector(22*W1,P,ETA,T_K=T)
    k0q = 22*W1/disp.C_LIGHT
    kx = .45*kq
    kr = np.sqrt(kq**2-kx**2)
    carriers = kr+np.array([670.,-940.])
    constants = np.array([.7-1j,.15+.03j])
    src = dict(z=z,kx=np.array([kx]),ky=np.array([0.]),kq=kq,k0q=k0q,
               carriers=carriers,P=np.tile(constants,(len(z),1))[:,None,None,:,None],
               components=[1])
    mu = ab.mu(P,T,ETA,ab.proxy_Mb(22))
    kz = np.sqrt((kq+.5j*mu)**2-kx**2)
    a = m3.propagate_3d_maxwell(src,mu)
    exact = []
    for carrier,c in zip(carriers,constants):
        val = 1j*k0q**2*c/(2*disp.EPS0*kz)*np.exp(1j*(carrier-carriers[0])*z)
        exact.append(val*ab.transfer(z-z[0],carrier-kz.real,2*kz.imag))
    E = np.array([a['E_ach'][:,0,0,1],a['E_ch'][:,0,0,1]])
    err = np.max(abs(E-exact))/np.max(abs(E))
    if max([r['max_norm_error'] for r in rows]+[err]) > 1.e-9:
        raise ArithmeticError('Attenuated analytic integral mismatch')
    return dict(ramps=rows, oblique_relative=err)


def record_case(src, sigma):
    r = summarize_source(src, sigmas=[sigma])
    ray=r['losses'][0]['end']['ray']
    return dict(grid=r['grid'], dx_um=r['dx_um'],dy_um=r['dy_um'],dz_um=r['dz_max_um'],
                ray_power=ray['Iach']+ray['Ich'],
                taper_au=r['taper'],**r['losses'][0]['end']['window'],
                ray_CD_pct=r['losses'][0]['end']['ray']['CD_pct'])


def focus_cases(tab):
    """One change at a time and a finer combined grid for absorbing H22."""
    sigma = ab.proxy_Mb(22)
    src = crossing_source(tab)
    data = summarize_source(src,profile=True)
    control = {'base':record_case(src,sigma)}
    del src
    for tag,grid in [('coarse',(256,32,61,12)), ('x',(512,48,121,16)),
                     ('y',(384,64,121,16)), ('aperture',(384,48,121,24))]:
        control[tag] = record_case(crossing_source(tab,grid),sigma)
    # Increasing z counts. The same dense grid also tests an ordinary
    # trapezoidal integration of the attenuated y-polarized single ray.
    src = crossing_source(tab,(384,48,481,16))
    axial = []
    for step in (16,8,4,2,1):
        cut = select_z(src,step)
        r = record_case(cut,sigma)
        z = cut['z']
        k = cut['kq'] + .5j*ab.mu(P,T,ETA,sigma)
        kz = np.sqrt(k**2-cut['kx'][-2]**2)
        D = 1j*(cut['carriers'][0]-kz)
        ysrc = cut['P'][:,-2,0,:,0] * np.exp(-D*(z[-1]-z))[:,None]
        trap = np.sum((ysrc[:-1]+ysrc[1:])*.5*np.diff(z)[:,None],axis=0)
        r['trap_ray_power_raw'] = np.sum(abs(trap)**2) * abs(1j*cut['k0q']**2/(2*disp.EPS0*kz))**2
        axial.append(r)
    del src
    finer = crossing_source(tab,FINE)
    control['combined'] = record_case(finer,sigma)
    fine_summary = summarize_source(finer)
    power = axial[-1]['ray_power']
    for row in axial:
        row['trap_ray_power_over_fine'] = row.pop('trap_ray_power_raw')/power
        row['kernel_ray_power_over_fine'] = row['ray_power']/power
    del finer
    control['larger_box'] = record_case(crossing_source(tab,(480,60,121,16),span=3.),sigma)
    edge = [record_case(crossing_source(tab,taper=w),sigma) for w in (0.,.0005,.0015)]
    slopes = [ray_slopes(tab,h=h,z0=z0) for z0 in (0.,FOCUS[2]/2) for h in (2.e-6,1.e-6)]
    slopes_finer = [ray_slopes(tab,FINE,z0=z0) for z0 in (0.,FOCUS[2]/2)]
    dilute = summarize_source(crossing_source(tab,p=ab.DILUTE_BAR,t=ab.DILUTE_K))
    return data, dict(spatial=control,axial=axial,plateau_edge=edge,dense_summary=fine_summary,
                      slopes=slopes,slopes_fine=slopes_finer,dilute=dilute)


def wide_case(tab, analytical):
    """Keep the entrance fixed as in the original study. Also fix the exit
    and vary the upstream edge to distinguish saturation from phase rotation.
    """
    design = analytical['states']['main']
    d2 = design['wide_2c']
    d3 = design['three_color']
    def make_wide_source(grid):
        # Refine near both ends to resolve early growth in both conventions.
        half = WIDE[2]/2
        end_steps = np.arange(1,20)*5.e-6
        z = np.unique(np.round(np.r_[np.linspace(-half,half,grid[2]),
                                      -half+end_steps,half-end_steps],12))
        return crossing_source(tab,grid,WIDE,eta=d2['eta'],z_override=z)
    def toy_source(z,nxy):
        src = tune.sample_three_color(z,P,T,nxy=nxy)
        src.update(q=21,p_bar=P,T_K=T,eta=d3['eta'],alpha_deg=np.rad2deg(d3['alpha3_mrad']*.001),
                   grid=[nxy,nxy,len(z),1],waist_um=WIDE[0]*1.e6)
        return src
    src = make_wide_source(LONG)
    two = summarize_source(src, profile=True)
    three = summarize_source(toy_source(src['z'],64),profile=True)
    del src
    src = make_wide_source((768,64,801,32))
    two_fine = summarize_source(src, sigmas=[0.,20.,ab.proxy_Mb(22)])
    three_fine = summarize_source(toy_source(src['z'],96),sigmas=[0.,20.,ab.proxy_Mb(21)])
    return dict(two=two,three=three,two_fine=two_fine,three_fine=three_fine)


def calculate():
    data = dict(analytic=analytic_results(),kernel=benchmark_kernel())
    start = time.perf_counter()
    def report(msg):
        print(f'[{time.perf_counter()-start:7.1f} s] {msg}',flush=True)
    report('Analytic and absorption checks passed. Building molecular dipole table')
    dtab = cs.ChiralDipoleTable(cs.default_chiral_molecule(), n_th=8,n_ph=16,n_ch=16)
    data.update(sfa_tables={}, focused={})
    for q in (22,21,16,18,20,23,26):
        report(f'Building H{q} and propagating the selected modes')
        tab = build_table(q,dtab)
        data['sfa_tables'][str(q)] = table_record(tab)
        if q == 22:
            tab22 = tab
            data['focused']['22'], data['convergence'] = focus_cases(tab)
            report('20 mm, moving and fixed exits')
            data['wide'] = wide_case(tab,data['analytic'])
        else:
            data['focused'][str(q)] = summarize_source(crossing_source(tab))
        v = data['focused'][str(q)]['losses'][-1]['end']['window']['CD_pct']
        report(f'H{q}, absorbing contrast {v:.6g} %')
    report('Direct saddle, angular quadrature and fine lookup table checks')
    data['microscopic'] = material_checks(dtab,tab22)
    fine = build_table(22,dtab,fine=True)
    data['sfa_tables']['22_fine'] = table_record(fine)
    data['convergence']['fine_table'] = record_case(crossing_source(fine),ab.proxy_Mb(22))
    data['convergence']['fine_table_slopes'] = [ray_slopes(fine,z0=z0) for z0 in (0., FOCUS[2]/2)]
    report('Finished. Saving results_data.json')
    return data


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analytic',action='store_true',help='print input, analytic and kernel checks only')
    args = parser.parse_args()
    if args.analytic:
        print(serialized(dict(analytic=analytic_results(),kernel=benchmark_kernel())))
    else:
        (HERE/'results_data.json').write_text(serialized(calculate()))
