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
    require(used[21]==230 and used[22]==250,'central absorption inputs')
    for r in a['states']['formal']['H22_by_sigma'][1:]:
        require(r['Lfield_um']<353,'formal absorption check')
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
        u,w,c,h = s['unequal_m0'],s['wide_2c'],s['capillary'][1],s['three_color']
        print(f"          wide H22 {w['alpha_deg']:.5f} deg  "
              f"unequal {u['alpha1_deg']:.5f}, {u['alpha2_deg']:.5f} deg  "
              f"TE03 radius {c['a_um']:.3f} um   H21 {h['alpha3_mrad']:.4f} mrad")
    for key,rows in a.items():
        if key.endswith('_scan'):
            for r in rows:
                phase_lengths(r)
    return used


def check_observables(ia,ic,delta,cd):
    require(ia>=0 and ic>=0,'negative power')
    require(abs(delta)<=4*m.sqrt(ia*ic)*(1+1e-12),'Cauchy bound on interference')
    if cd is not None:
        close(cd,100*delta/(ia+ic),'contrast normalization',absolute=1.e-12)


def at_length(row, mm):
    c = row['curve']
    i = min(range(len(c['L_mm'])), key=lambda i:abs(c['L_mm'][i]-mm))
    close(c['L_mm'][i],mm,'sample length',absolute=1.e-12)
    return c['dI'][i]


def spectra(s,proxy,formal=False):
    p,t,eta = s['p_bar'],s['T_K'],s['eta']
    if formal:
        require((p,t)==GASES['formal'] and p>pressure(t),'formal control labelling')
    else:
        require(p<pressure(t),'production state exceeds saturation')
    require(s['losses'][-1]['sigma_Mb']==proxy[s['q']],'wrong absorption scenario')
    key = 'window' if 'thin_focus' in s else 'axis'
    for scan in ('losses','fixed_exit'):
        for i,row in enumerate(s.get(scan,[])):
            mu = attenuation(p,t,eta,row['sigma_Mb'])
            close(row['mu_per_m'],mu,'absorption coefficient')
            if mu:
                close(row['Labs_um'],1.e6/mu,'simulated intensity depth')
            for obs in row['end'].values():
                check_observables(obs['Iach'],obs['Ich'],obs['dI'],obs['CD_pct'])
            end = row['end'][key]
            if 'curve' in row:
                c = row['curve']
                require(all(len(vals)==s['grid'][2] for vals in c.values()),'spectrum size')
                require(c['CD_pct'][0] is None and c['dI'][0]==0,'zero-length limit')
                require(all(a<b for a,b in zip(c['L_mm'],c['L_mm'][1:])),'length ordering')
                close(c['L_mm'][-1],s['length_mm'],'slab length')
                for args in zip(c['Iach'],c['Ich'],c['dI'],c['CD_pct']):
                    check_observables(*args)
                for k,v in end.items():
                    close(c[k][-1],v,'trace endpoint')
                    close(s['losses'][i]['end'][key][k],v,'two exit conventions',tol=2e-7)
            if 'samples' in row:
                r = row['samples']
                for length,v,ratio in zip((5,10,15,20),r['dI'],r['ratio_to_5mm']):
                    if 'curve' in row:
                        close(v,at_length(row,length),'moving boundary sample')
                    close(ratio,v/r['dI'][0],'normalized trace')
                close(r['dI'][-1],end['dI'],'20 mm endpoint')


def numerical(d,proxy):
    k = d['kernel']
    require(max(r['max_norm_error'] for r in k['ramps'])<1e-11,'linear-source integral')
    require(k['oblique_relative']<1e-10,'oblique-source integral')
    for name,s in d['sfa_tables'].items():
        count = len(s['F'])*len(s['eps'])*(1+(len(s['ratio'])-1)*s['nphi']//2)
        require(count==s['saddle_samples'] and not s['incomplete_pairs'],name+' saddle check')
    c,w = d['convergence'], d['wide']
    for case in [*d['focused'].values(),*w.values(),c['dilute'],c['dense_summary']]:
        spectra(case,proxy)
    focused = d['focused']['22']
    ref = focused['losses'][0]['end']['window']
    denom = ref['Iach']+ref['Ich']
    print('Focused H22  sigma (Mb)    Y           J          C (%)')
    for r in focused['losses']:
        v = r['end']['window']
        print(f"             {r['sigma_Mb']:>8g}     {(v['Iach']+v['Ich'])/denom:9.6f} "
              f" {v['dI']/denom:12.5g}   {v['CD_pct']:+.6f}")
    for row in focused['fixed_exit'][1:]:
        ratios = [at_length(row,mm)/at_length(row,1.2) for mm in (.01,.05,.1)]
        print(f"  {row['sigma_Mb']:g} Mb, 10, 50, 100 um at the focused exit  "
              + ' '.join(f'{v:.6f}' for v in ratios))
    last = focused['losses'][-1]
    require(last['center_to_ray_power']<1e-25,'axial node')
    ref = last['end']['window']['CD_pct']
    close(ref,.2248424,'main H22 window',tol=1e-4)
    close(ref,c['spatial']['combined']['CD_pct'],'combined spatial grid',tol=.0002)
    close(ref,c['fine_table']['CD_pct'],'SFA refinement',tol=.01)
    for r in c['axial']:
        close(r['kernel_ray_power_over_fine'],r['ray_power']/c['axial'][-1]['ray_power'],
              'axial refinement')
    for r in c['slopes']+c['slopes_fine']+c['fine_table_slopes']:
        for tag in ('plus','minus','sum'):
            b = r[tag]
            close(b['dk_slip'],b['dk_ach']-b['dk_ch'],'source slope difference')
            for j in ('ach','ch','slip'):
                close(b['Lc_'+j+'_mm'],1000*m.pi/abs(b['dk_'+j]),'local length')
    for tag in ('two','three'):
        case = w[tag]
        proxy_row = case['fixed_exit'][-1]
        ratios = [at_length(proxy_row,mm)/at_length(proxy_row,20) for mm in (.01,.05,.1,5.)]
        require(abs(ratios[2]-1)<.001,'saturation test at 100 um')
        weak = case['fixed_exit'][1]
        require(abs(at_length(weak,1)/at_length(weak,20)-1)<.003,'saturation at 20 Mb')
        end = case['losses'][-1]['samples']['ratio_to_5mm'][-1]
        fine = w[tag+'_fine']['losses'][-1]['samples']['ratio_to_5mm'][-1]
        close(end,fine,'wide refinement',tol=.001)
        print(f"{tag} colours, fixed exit at 10, 50, 100, 5000 um  "
              + ' '.join(f'{v:.6f}' for v in ratios))
        print(f"  moving exit 20-to-5 mm ratio   {end:.6f}   refined {fine:.6f}")


def legacy():
    old = json.loads((HERE/'legacy_control.json').read_text())
    published = old['formal_coarse']['as_posted_lossless']['ratio_to_5mm']
    require([round(x,2) for x in published]==[1.,4.30,9.89,16.79],'posted trace')
    for label in ('formal','main'):
        s = old[label+'_fine']
        require(s['formal_only']==(label=='formal'),'historical gas label')
        for i,r in enumerate(s['losses']):
            close(r['mu_per_m'],attenuation(*GASES[label],s['eta'],r['sigma_Mb']),'historical loss')
            for x,y in zip(r['dI'],r['ratio_to_5mm']):
                close(x/r['dI'][0],y,'historical ratio')
            close(r['ratio_to_5mm'][-1],old[label+'_coarse']['losses'][i]['ratio_to_5mm'][-1],
                  'legacy grid comparison',tol=2.e-5)
        print('Posted source at',label,'density, 20-to-5 mm ratios',
              [round(r['ratio_to_5mm'][-1],6) for r in s['losses']])



def layer(d):
    r = json.loads((HERE/'exit_layer.json').read_text())
    for label,case in r['formal_only'].items():
        spectra(case,{22:250},formal=True)
        current = d['focused']['22'] if label=='base' else d['convergence']['dense_summary']
        for name in ['grid','p_bar','q','m','eta','waist_um','alpha_deg','taper','length_mm']:
            require(case[name]==current[name],'source geometry changed in formal control')
        ratios = []
        for row,main in zip(case['losses'],current['losses']):
            close(row['sigma_Mb'],main['sigma_Mb'],'formal control cross section')
            ratios.append(round(row['end']['window']['CD_pct'],6))
        print(f"Formal 404 K H22 {label} C (%) at 0, 20, 100, 250 Mb  {ratios}")
    close(r['dz_um'],.25,'direct integration step')
    close(r['exit_mm']-r['entrance_mm'],.24,'layer depth')
    slab = d['focused']['22']['fixed_exit'][-1]
    for case in r['cases']:
        sigma = case['sigma_Mb']
        close(case['mu_per_m'],attenuation(.5,490.,.005,sigma),'layer absorption')
        v = case['simpson'][-1]
        for field in ('dI','power'):
            fine = case['fine_trapezoid'][field]
            coarse = case['coarse_trapezoid'][field]
            close(v[field],(4*fine-coarse)/3,'intensity-level quadrature agreement',tol=1e-6)
        for obs in case['simpson']:
            close(obs['CD_pct'],100*obs['dI']/obs['power'],'layer contrast')
        print(f"Last 240 um at {sigma:g} Mb   power = {v['power']:.6f}  "
              f"dI = {v['dI']:.8g}   C = {v['CD_pct']:.6f} %")
        if sigma==250:
            full = slab['end']['window']
            close(full['Iach']+full['Ich'],v['power'],'truncated vs full intensity',tol=.0003)
            close(full['CD_pct'],v['CD_pct'],'truncated vs full contrast',tol=.0003)
            close(full['dI'],v['dI'],'truncated vs full difference',tol=.0003)
            for depth,obs in zip(case['depths_um'],case['simpson']):
                if depth%10==0:
                    close(obs['dI'],at_length(slab,depth*.001),'near-exit check',tol=.0005)



if __name__=='__main__':
    results = json.loads((HERE/'results_data.json').read_text())
    proxies = analytic(results['analytic'])
    numerical(results,proxies)
    legacy()
    layer(results)
    print('All numerical consistency checks passed.')
