"""Offline audit of the numerical claims, using only the Python standard library.

No imports from the solver. This tests the gas, projection, phase and
absorption arithmetic independently, and checks saved observables and
convergence. Rebuilding the microscopic spectra requires the main script.
"""
import cmath
import json
import math as m
from pathlib import Path

HERE = Path(__file__).resolve().parent
H, C, E, KB = 6.62607015e-34, 299792458., 1.602176634e-19, 1.380649e-23
EPS, ME = 8.8541878128e-12, 9.1093837015e-31
LAM = 1770.e-9
K = 2*m.pi/LAM
ROOTS = [3.8317059702075125, 7.015586669815619, 10.173468135062722, 13.323691936314223]
GASES = dict(main=(.5,490), dilute=(.02,404), formal=(.5,404))
ORDERS = (16,18,20,21,22,23,26)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(actual, expected, label, tol=1.e-8, absolute=0.):
    if not m.isclose(actual,expected,rel_tol=tol,abs_tol=absolute):
        raise ValueError(f'{label}: {actual} differs from {expected}')


def density(p,t):
    return 1.e5*p/(KB*t)


def attenuation(p,t,eta,sigma):
    # Barn = 1e-24 cm². Convert megabarns to cm², then to m².
    return density(p,t)*(1-eta)*sigma*1.e-18*1.e-4


def pressure(t):
    return 10**(5.02972-2348.261/(t-33.473))


# Fit y=1/chi against x=(800 nm / wavelength)^2 without a fit library.
X, Y = [1,4,9], [1./v for v in (2.92e-5,3.52e-5,4.37e-5)]
B = (3*sum(x*y for x,y in zip(X,Y))-sum(X)*sum(Y))/(3*sum(x*x for x in X)-sum(X)**2)
A = (sum(Y)-B*sum(X))/3


def wave(j,p,t,eta,zeff=0):
    n = density(p,t)
    wavelength = LAM/j
    if wavelength>200e-9:
        offset = (p/.05)*(404/t)/(2*(A+B*(800*j/1770)**2))
    else:
        re = E**2/(4*m.pi*EPS*ME*C*C)
        offset = -n*re*wavelength**2*zeff/(2*m.pi)
    return j*K*(1.+(1-eta)*offset)-eta*n*E**2/(2*ME*EPS*C*C*j*K)


def phase_lengths(r):
    """Direct vector projection at a common output, including scanned m and q."""
    q,f = r['q'],r['m']
    angle, waist = m.radians(r['alpha_deg']), r['waist_um']*1e-6
    k1,k2,kq = [wave(j,r['p_bar'],r['T_K'],r['eta'],r['zeff']) for j in (1,2,q)]
    for j,k in zip(('k1','k2','kq'),(k1,k2,kq)):
        close(r[j],k,j,1.e-13)
    kx = f*k1*m.sin(angle)
    kz = m.sqrt((kq-kx)*(kq+kx))
    zR = m.pi*waist**2/LAM
    deltas = []
    for j,n in [('ch',q%2),('ach',1-q%2)]:
        pw = ((q-2*n)*k1+n*k2)*m.cos(angle)-kz
        value = pw - (q-2*n-1+n/2)/zR
        close(r['dk_'+j+'_pw'],pw,'carrier mismatch',absolute=2e-7)
        close(r['dk_'+j],value,'focal mismatch',absolute=2e-7)
        close(r['Lc_'+j],m.pi/abs(value),'individual phase length',2e-7)
        deltas.append(value)
    slip = deltas[1]-deltas[0]
    close(r['dk_slip'],slip,'pair slip',absolute=2e-7)
    close(r['Lc_slip'],m.pi/abs(slip),'slip length',2e-7)
    slab(r['slab'],r['p_bar'],r['T_K'],r['eta'],*deltas)


def slab(row,p,t,eta,ch,ach):
    mu = attenuation(p,t,eta,row['sigma_Mb'])
    close(row['mu_per_m'],mu,'attenuation')
    L = row['L_mm']*.001

    def F(dk):
        d = mu/2+1j*dk
        if abs(d*L) < 1e-6:
            return L*(1-d*L/2+(d*L)**2/6)
        return (1-cmath.exp(-d*L))/d

    close(row['Leff_um'],1e6*F(0).real,'matched length')
    close(row['matched_fraction_of_L2'],(F(0).real/L)**2,'attenuation of matched power')
    close(row['R_L'],abs(F(ach)*F(ch))/F(0).real**2,'interference factor',2e-6)
    if mu:
        close(row['Labs_um'],1e6/mu,'intensity length')
        close(row['Lfield_um'],2e6/mu,'field length')
        close(row['abs_slip_rad'],2*abs(ch-ach)/mu,'slip in one field length',absolute=1e-10)
        close(row['R_inf'],1./abs((1+2j*ch/mu)*(1+2j*ach/mu)),'asymptotic factor')
        close(row['matched_fraction_at_20mm'],((1-m.exp(-.01*mu))/(.01*mu))**2,'20 mm')
        close((1-m.exp(-mu*row['L90_matched_um']*5.e-7))**2,.9,'90% matched power')


def tuning(s,p,t):
    def check_zero(x):
        close(x,0.,'vector residual in 1/m',absolute=1.e-5)
    w = s['wide_2c']
    k1,k2,k22 = [wave(j,p,t,w['eta']) for j in (1,2,22)]
    ca = m.cos(m.radians(w['alpha_deg']))
    zr = m.pi*(300e-6)**2/LAM
    check_zero(22*k1*ca-k22-21/zr)
    close(w['Lc_slip_mm'],1e3*m.pi/((k2-2*k1)*ca+1.5/zr),'wide slip')
    for f in (0,2):
        u = s['unequal_m'+str(f)]
        k1,k2,k22 = [wave(j,p,t,u['eta']) for j in (1,2,22)]
        a,b = [m.radians(u[name]) for name in ('alpha1_deg','alpha2_deg')]
        kx = f*k1*m.sin(a)
        kz = m.sqrt(k22*k22-kx*kx)
        check_zero(kx-u['kx'])
        check_zero((f-4)*k1*m.sin(a)+k2*m.sin(b)-kx)
        check_zero(22*k1*m.cos(a)-kz)
        check_zero(20*k1*m.cos(a)+k2*m.cos(b)-kz)
        require(k2>2*k1,'minimal-exchange obstruction')
    r = s['three_color']
    k1,k2,k3,k4,k21 = [wave(j,p,t,r['eta']) for j in (1,2,3,4,21)]
    check_zero(15*k1+2*k3*m.cos(r['alpha3_mrad']*.001)-k21)
    check_zero(17*k1+k4-k21)
    require(k4>2*k2,'spectator mismatch')
    close(21*k1-k21,r['dk_pure'],'pure fundamental background')
    for cap in s['capillary']:
        u2 = ROOTS[cap['m2']-1]
        if cap['m2']==2:
            require(u2<2*ROOTS[0] and not cap['possible'],'TE02 sign')
            continue
        a = cap['a_um']*1e-6
        close(p*a*a/t,cap['pa2_over_T'],'radius scaling')
        b1,b2,b22 = [wave(j,p,t,cap['eta'])-u*u/(2*j*K*a*a)
                      for j,u in [(1,ROOTS[0]),(2,u2),(22,ROOTS[0])]]
        check_zero(b2-2*b1)
        check_zero(22*b1-b22)
        close(cap['Labs_gas_um'],1e6/attenuation(p,t,cap['eta'],250),'capillary bulk length')


def analytic(a):
    close(a['density_fit']['S0'],1./A,'Sellmeier amplitude')
    close(a['density_fit']['pole_nm'],800*m.sqrt(-B/A),'Sellmeier pole')
    close(pressure(a['vapor_fit']['tsat_half_bar_K']),.5,'saturation temperature')
    e0 = H*C/(116e-9*E)
    used = {}
    for r in a['absorption']['values']:
        en = r['q']*H*C/(LAM*E)
        sigma = 109.4888+(325-109.4888)*min((en-e0)/(18-e0),1.)
        close(r['energy_eV'],en,'photon energy')
        close(r['approximate_Mb'],sigma,'limonene interpolation')
        used[r['q']] = 10*round(sigma/10) if en<18 else 325
        close(r['used_Mb'],used[r['q']],'proxy rounding')
    require(set(used)==set(ORDERS),'harmonics missing')
    for tag,(p,t) in GASES.items():
        s = a['states'][tag]
        close(s['p_bar'],p,tag+' pressure')
        close(s['T_K'],t,tag+' temperature')
        close(s['psat_bar'],pressure(t),'Antoine pressure')
        require(s['below_saturation']==(p<pressure(t))==(tag!='formal'),'saturation check')
        close(s['N_m3'],density(p,t),'number density')
        for sig,v in s['all_neutral_Labs_um'].items():
            close(v,1e6/attenuation(p,t,0,float(sig)),'old neutral length')
        for length,v in s['sigma_at_lengths_Mb'].items():
            close(attenuation(p,t,0,v)*float(length)*1e-6,1,'inverse loss threshold')
        phase_lengths(s['H22'])
        tuning(s,p,t)
        for key in ('wide_2c','three_color','H22'):
            r = s[key]
            ch,ach = (r['dk_B'],r['dk_A']) if key=='three_color' else (r['dk_ch'],r['dk_ach'])
            for loss in s[key+'_by_sigma']:
                slab(loss,p,t,r['eta'],ch,ach)
        r = s['H22']
        print(f"{tag:7s}   p_sat = {s['psat_bar']:.5f} bar   "
              f"Lc = {r['Lc_ch']*1e3:.5f} mm   Ls = {r['Lc_slip']*1e3:.5f} mm   "
              f"Labs = {r['slab']['Labs_um']:.4f} um")
    for key,rows in a.items():
        if key.endswith('_scan'):
            for r in rows:
                phase_lengths(r)
    return used
