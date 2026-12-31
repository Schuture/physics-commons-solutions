#!/usr/bin/env python3
"""Checks on the posted numbers, including tests independent of output formatting."""
import argparse
import json
from pathlib import Path
import numpy as np
from analyze import GRIDS, PRIMARY, RS, symmetric

def read(path):
    return np.atleast_1d(np.genfromtxt(path, names=True, dtype=None, encoding='utf8'))

def rows(data,**keys):
    mask = np.ones(len(data),dtype=bool)
    for name,val in keys.items():
        mask &= data[name] == val
    return data[mask]

def matched(data,**keys):
    x = rows(data,**keys)
    assert len(x)==len(RS) and np.array_equal(x['rs'],RS), keys
    return x

def compare_tables(other):
    for file in ('all_results.dat','angular_convergence.dat','direct_checks.dat','matrix_changes.dat'):
        a,b=read(file),read(other/file)
        assert a.dtype.names == b.dtype.names and a.shape==b.shape
        for key in a.dtype.names:
            if a[key].dtype.kind=='U':
                np.testing.assert_array_equal(a[key],b[key])
            else:
                np.testing.assert_allclose(a[key],b[key],rtol=1.e-7,atol=2.e-10)
    for name in ('rpa2_test_vc.dat','rpa6_vc.dat'):
        np.testing.assert_allclose(np.loadtxt(name),np.loadtxt(other/name),rtol=1.e-7,atol=1.e-9)
    old,quick = np.loadtxt('point_check.dat'),np.loadtxt(other/'point_check.dat')
    for row in quick:
        ref = old[(old[:,:8]==row[:8]).all(axis=1)]
        assert len(ref)==1
        np.testing.assert_allclose(ref[0],row,rtol=1.e-8,atol=1.e-10)
    print('Archive replay and independent 12/24-node on-shell checks passed.')

def original_basis_check(data):
    """Solve the gap equation before symmetrization, using left/right modes."""
    from scipy.linalg import eig
    with np.load('kernels.npz',allow_pickle=False) as z:
        nc,nr=GRIDS[PRIMARY][-1]
        k,w,mu=(z[PRIMARY+'_'+key] for key in ('k','w','mu'))
        weight=np.kron(z[PRIMARY+'_ww'],z[PRIMARY+'_wk'])
        inv=(mu-k[None,:]**2+1j*w[:,None]).ravel()
        i0=np.argmin(abs(k-np.sqrt(mu)))
        n=len(inv)
        def unpack(key):
            a=np.zeros((n,n))
            a[np.triu_indices(n)]=z[PRIMARY+'_'+key]
            return a+np.triu(a,1).T
        err=[]
        for j,row in enumerate(data):
            v,t,c=(unpack(key) for key in (f'reg{j}_v',f'reg{j}_t',f'{nc}_{nr}_c{j}'))
            sigma=z[f'{PRIMARY}_reg{j}_sigma']
            sigma=sigma-sigma[i0].real
            b=weight/abs(inv)**2
            vals,left,right=eig(-v*b,left=True,right=True)
            top=vals.real.argmax()
            assert abs(vals[top].imag)<1.e-10
            l,r=left[:,top].real,right[:,top].real
            l=l/(l@r)
            lam=vals[top].real
            shifts=[-l@term@(b*r) for term in (t,c)]
            shifts.append(2*lam*l@((sigma/inv).real*r))
            y=eig(-(v+t+c)*(weight/abs(inv-sigma)**2),right=False)
            actual=np.array([lam,*shifts,max(y.real)])
            expected=np.array([row[k] for k in ('lam0','dlam_tri','dlam_cr','dlam_sig2','lam_vc_full')])
            err.append(max(abs(actual-expected))/lam)
        print('Max original-basis discrepancy / lambda_0',float(max(err)))
        assert max(err)<1.e-9


def derivative_checks(data):
    # Compute the derivative as a symmetric difference of *new eigenvalues*.
    # No unperturbed eigenvectors or analytic derivatives enter this check.
    with np.load('kernels.npz',allow_pickle=False) as z:
        g=PRIMARY+'_'
        nc,nr=GRIDS[PRIMARY][-1]
        k,w,mu=z[g+'k'],z[g+'w'],z[g+'mu']
        i0=np.argmin(abs(k-np.sqrt(mu)))
        weights=np.sqrt(np.outer(z[g+'ww'],z[g+'wk']).ravel())
        n=len(weights)
        step=1.e-4
        err=[0.,0.,0.]
        for j,r in enumerate(data):
            prop=1/(1j*w[:,None]+mu-k*k).ravel()
            sigma=z[f'{g}reg{j}_sigma']
            sigma=sigma-sigma[i0].real
            v=symmetric(z[f'{g}reg{j}_v'],n)
            tr=symmetric(z[f'{g}reg{j}_t'],n)
            box=symmetric(z[f'{g}{nc}_{nr}_c{j}'],n)
            def perturbed(t,term):
                local=prop/(1-t*sigma*prop) if term==2 else prop
                a=weights*abs(local)
                interaction=v if term==2 else v+t*(tr if term==0 else box)
                return np.linalg.eigvalsh(-a[:,None]*interaction*a)[-1]
            for i,x in enumerate(('dlam_tri','dlam_cr','dlam_sig2')):
                fd=(perturbed(step,i)-perturbed(-step,i))/(2*step)
                err[i]=max(err[i],abs(r[x]-fd)/r['lam0'])
    print('Max derivative errors / lambda_0 (triangle, box, self-energy)',*map(float,err))
    assert max(err)<1.e-5

def differences(label,a,b):
    change=np.abs(a['dlam_cr']/b['dlam_cr']-1)*100
    d=np.abs(a['red_pct']-b['red_pct'])
    rv=np.abs(a['RV']-b['RV'])
    print(label, f"max |change|: box {max(change):.6g}%  D {max(d):.6g} pp  RV {max(rv):.6g}")
    return max(change),max(d),max(rv)

def stress_tests():
    """Audit the largest element changes in the 24 to 48 base sweep."""
    points=read('stress.dat')
    low=rows(points,nc=48)
    high=rows(points,nc=96)
    for name in ('i','j','rs','k','kp','w','wp'):
        np.testing.assert_array_equal(low[name],high[name])
    pairs=set(zip(low['i'],low['j']))
    assert len(low)==len(pairs)*len(RS)
    largest=set()
    interpolation=[]
    with np.load('kernels.npz',allow_pickle=False) as z:
        k,w=z['base_k'],z['base_w']
        sw=np.sqrt(np.outer(z['base_ww'],z['base_wk'])/
                   ((k*k-z['base_mu'])**2+w[:,None]**2)).ravel()
        for j,rs in enumerate(RS):
            a,b=[symmetric(z[f'base_{nc}_4_c{j}'],len(sw)) for nc in (24,48)]
            for multiplier in (1.,np.outer(sw,sw)):
                drift=abs(a-b)*multiplier
                ij=np.unravel_index(np.argmax(drift),a.shape)
                largest.add(ij)
            subset=rows(low,rs=rs)
            assert set(zip(subset['i'],subset['j']))==pairs
            i,l=subset['i'],subset['j']
            np.testing.assert_allclose(k[i%len(k)],subset['k'])
            np.testing.assert_allclose(k[l%len(k)],subset['kp'])
            np.testing.assert_allclose(w[i//len(k)],subset['w'])
            np.testing.assert_allclose(w[l//len(k)],subset['wp'])
            interpolation.extend(abs(subset['Vtab']-b[i,l]))
    assert largest.issubset(pairs),largest-pairs
    print('Selected entries include each largest weighted and unweighted change.')
    print('Max |accelerated - direct tabulated| at 48 nodes',float(max(interpolation)))
    print('Max |48 - 96| using tabulated W',float(max(abs(high['Vtab']-low['Vtab']))))
    print('Max |tabulated - direct W| at 96 nodes',float(max(abs(high['Vtab']-high['Vdirect']))))
    print('Max % change 48->96 / transfer table at 96',
          float(100*max(abs(low['Vtab']/high['Vtab']-1))),
          float(100*max(abs(high['Vtab']/high['Vdirect']-1))))
    assert max(interpolation)<5.e-5
    assert max(abs(low['Vtab']/high['Vtab']-1))<.005
    assert max(abs(high['Vtab']/high['Vdirect']-1))<.002

def shell_checks(tests):
    # This test keeps k=1 separate from the nearest external quadrature node.
    # The first line of point_check.dat reports the independent density solve.
    table=np.genfromtxt('point_check.dat',names=True,skip_header=1)
    exact=rows(table,exact=1,k=1,cutoff=60)
    assert len(exact)==1
    assert np.array_equal(exact['nc'],[24])
    print('k=1 uniform sum, even box at r=2 and 6',exact['even2'],exact['even6'])
    fixed=rows(table,exact=0,k=1,cutoff=60,nr=6,n_exact=12,n_high=6)
    np.testing.assert_array_equal(fixed['nc'],[8,12,16,24,32,48,64])
    for name in ('even2','even6'):
        np.testing.assert_allclose(fixed[name][-3:],exact[name][0],rtol=1.e-4)
        np.testing.assert_allclose(.5*(table[name.replace('even','plus')]+
                                        table[name.replace('even','minus')]),
                                   table[name],rtol=1.e-10)
    probe=read('probe.dat')
    for n in (12,24,48):
        a=matched(tests,grid='base',nc=n,nr=4,external='reg',ref='g0',momentum='both')
        b=rows(probe,loop=0,nc=n,nr=4,k=a['kstar'][0])
        assert len(b)==1
        np.testing.assert_allclose(a['Vcr0'][[5,7]],[b['even2'][0],b['even6'][0]],
                                   atol=5.e-5,rtol=0.)
    old=read('legacy_slices.dat')
    np.testing.assert_allclose(rows(old,nc=4,rs=6)['Vcr'],[38.92357],atol=1.e-5)
    np.testing.assert_allclose(rows(old,nc=5,rs=2)['Vcr'],[8.50165],atol=1.e-5)

def public_tables(main,record):
    """Compare the rounded figures readers see with the data they use."""
    import re
    def numeric_rows(text):
        result=[]
        for line in text.splitlines():
            cells=line.strip().strip('|').replace('−','-').split('|')
            if not line.strip().startswith('|') or not cells[0].strip()[:1].isdigit():
                continue
            result.append([float(cell.strip()) for cell in cells])
        return np.array(result)
    solution=Path('solution.md').read_text()
    # The ten numerical tables in paper order, ignoring prose between them.
    blocks=re.findall(r'(?:^\|[^\n]*\n)+',solution,flags=re.MULTILINE)
    assert len(blocks)==10
    history,shell,cutoffs,polar,angular,reference,sensitivity,paper,slices,gw=blocks
    paper=numeric_rows(paper)
    assert paper.shape==(8,10)
    fields=['rs','wp','lam0','dlam_tri','dlam_cr','dlam_sig2',
            'lam_vc_full','red_pct','RV','overlap']
    rounded={'wp':5.01e-4,'Z':5.01e-4,'red_pct':5.01e-3,'RV':5.01e-5,'overlap':5.01e-4}
    close=np.testing.assert_allclose
    def printed(observed,expected,keys):
        assert observed.shape==(len(expected),len(keys))
        for i,key in enumerate(keys):
            close(observed[:,i],expected[key],atol=rounded.get(key,1.e-12),
                  rtol=5.1e-5 if key=='dlam_sig2' else 5.1e-7,err_msg=key)
    printed(paper,main,fields)
    if Path('README.md').is_file():
        readme_text=Path('README.md').read_text()
        readme_rows=numeric_rows(readme_text)
        printed(readme_rows,main,fields[:9])
        for token in ('9.49% to 70.38%','0.0987 to 2.1751'):
            assert token in readme_text, f'README.md missing {token}'
        for pat in (r'11\.7%',r'31\.8%',r'55\.9%',r'62\.8%',r'64\.2%',
                    r'\b0\.104\b',r'\b0\.369\b',r'\b0\.840\b',r'\b1\.143\b',r'\b1\.723\b',
                    r'Holstein',r'phonon-plus-plasmon'):
            assert not re.search(pat,readme_text,re.I), f'README.md contains stale/withdrawn {pat}'
    dressed=rows(read('all_results.dat'),grid=PRIMARY,ref='gw0')
    printed(numeric_rows(gw),dressed,['rs','Z']+fields[2:])
    arrays=re.findall(r'\[([-.,e+ 0-9]+)\]',record['claim'])
    assert len(arrays)==4
    reply_rows=numeric_rows(Path('RESPONSE.md').read_text()) if Path('RESPONSE.md').is_file() else np.empty((0,0))
    for i,key in enumerate(('rs','dlam_cr','red_pct','RV')):
        vals=np.fromstring(arrays[[0,2,1,3][i]],sep=',')
        assert len(vals)==len(main)
        if reply_rows.shape==(len(main),4):
            np.testing.assert_allclose(reply_rows[:,i],vals,atol=1.e-12,rtol=1.e-12)
        np.testing.assert_allclose(vals,main[key],atol=rounded.get(key,1.e-12),
                                   rtol=5.1e-6 if key=='dlam_cr' else 0.)
    if Path('ISSUE.md').is_file():
        issue_text=Path('ISSUE.md').read_text()
        for token in ('9.49%','20.09%','32.48%','43.46%','53.89%','61.91%','67.43%','70.38%',
                      '0.0987','0.2213','0.3929','0.5915','0.8653','1.2301','1.7463','2.1751'):
            assert token in issue_text, f'ISSUE.md missing {token}'
        for stale in ('11.7%','55.9%','62.8%','64.2%','0.104','0.369','0.840','1.143','1.723'):
            assert stale not in issue_text, f'ISSUE.md still contains stale {stale}'
    old=read('legacy_test.dat')
    h=numeric_rows(history)
    keys=['nc','lam0','dlam_tri','dlam_cr','dlam_sig2','lam_vc_full','RV']
    close(h[:,[0,1,2,3,4,5,7]],np.column_stack([old[k] for k in keys]),atol=1.e-12)
    close(h[:,6],100*(1-old['lam_vc_full']/old['lam0']),atol=.05)
    pts=np.genfromtxt('point_check.dat',skip_header=1,names=True)
    for nc,v2,v6 in numeric_rows(shell):
        row=rows(pts,k=1,nc=nc,nr=6,cutoff=60,exact=0)[0]
        close([v2,v6],[row['even2'],row['even6']],atol=5.01e-6,rtol=0.)
    for cutoff,pmax,*values in numeric_rows(cutoffs):
        row=rows(pts,k=1,nc=48,nr=10,n_exact=24,n_high=8,cutoff=cutoff,pmax=pmax)[0]
        close(values,[row[f] for f in ('plus2','plus6','even2','even6')],atol=5.01e-4,rtol=0.)
    probe=read('probe.dat')
    polar=polar.replace('| base |','| 0 |').replace('| refined |','| 1 |')
    for nc,count,mode,v2,v6 in numeric_rows(polar):
        row=rows(probe,k=main['kstar'][0],nc=nc,np=count,loop=mode)[0]
        close([v2,v6],[row['even2'],row['even6']],atol=5.01e-6,rtol=0.)
    sweep=read('angular_convergence.dat')
    def sample(grid='base',nc=24,nr=4,external='reg'):
        return matched(sweep,grid=grid,nc=nc,nr=nr,external=external,ref='g0',momentum='both')
    a=numeric_rows(angular)
    base=sample()
    fine=sample('fine')
    close(a[:,0],RS)
    for col,run in enumerate((sample(nc=12),base,sample(nc=48),fine,main),1):
        close(a[:,col],run['dlam_cr'],rtol=5.1e-7,atol=1.e-12)
    for col,key in ((6,'red_pct'),(7,'RV')):
        close(a[:,col],abs(fine[key]-main[key]),rtol=5.1e-4,atol=2.e-11)
    r=numeric_rows(reference)
    for start,run in ((1,sample(external='raw')),(5,base)):
        printed(r[:,[0]+list(range(start,start+4))],run,['rs','lam0','dlam_cr','red_pct','RV'])
    variations=[sample(nr=6),fine,sample('wide'),sample('tri'),sample('tail')]
    changes=np.array([[float(s) for s in line.strip('|').split('|')[1:]]
                      for line in sensitivity.splitlines()[2:]])
    assert changes.shape==(len(variations),3)
    for actual,run in zip(changes,variations):
        expected=[max(abs(base['dlam_cr']/run['dlam_cr']-1))*100,
                  max(abs(base['red_pct']-run['red_pct'])),max(abs(base['RV']-run['RV']))]
        close(actual,expected,rtol=5.1e-4,atol=1.e-10)
    cuts=[]
    for rs,name in ((2,'rpa2_test_vc.dat'),(6,'rpa6_vc.dat')):
        for row in np.loadtxt(name)[[0,-1]]:
            cuts.append([rs,*row[1:5],sum(row[2:5])])
    close(numeric_rows(slices),cuts,rtol=0.,atol=5.01e-5)
    print('All ten paper tables, README summary, and result.json agree with the data.')

def table_checks():
    all_rows=read('all_results.dat')
    main=matched(all_rows,grid=PRIMARY,ref='g0')
    tests=read('angular_convergence.dat')
    assert np.all(np.isfinite(np.asarray(tests['RV'])))
    for data in (all_rows,tests):
        total=data['dlam_tri']+data['dlam_cr']+data['dlam_sig2']
        np.testing.assert_allclose(data['dlam_tot'],total,rtol=3.e-10,atol=1.e-12)
        np.testing.assert_allclose(data['RV'],abs(total)/data['lam0'],rtol=3.e-10,atol=1.e-12)
        np.testing.assert_allclose(data['red_pct'],100*(1-data['lam_vc_full']/data['lam0']),
                                   rtol=3.e-10,atol=1.e-9)
        assert max(data['residual']) < 1.e-10
        assert min(data['gap0'])>0 and min(data['gap2'])>0
    assert np.all(main['dlam_cr']<0) and np.all(main['dlam_tri']<0)
    assert np.all(main['red_pct']>0)
    np.testing.assert_array_equal(main['rs'][main['RV']>=1.],[2.,4.,6.])
    shell_checks(tests)
    print('Largest eigenpair residual',max(tests['residual']))
    check=read('direct_checks.dat')
    np.testing.assert_allclose(check['fast']-check['direct'],check['diff'],rtol=.01,atol=1.e-9)
    print('Max discrepancy with direct, uncompressed sums',max(abs(check['diff'])))
    assert max(abs(check['diff'])) < 5.e-5
    stress_tests()
    def get(grid,nc,nr=4,ext='reg',momentum='both'):
        return matched(tests,grid=grid,nc=nc,nr=nr,ref='g0',momentum=momentum,external=ext)
    for label,(_,cases,_) in GRIDS.items():
        ns=sorted(n for n,r in cases if r==4)
        for lo,hi in zip(ns,ns[1:]):
            x,y=get(label,lo),get(label,hi)
            for k in ('lam0','dlam_tri','dlam_sig2','nk','nw','T'):
                np.testing.assert_array_equal(x[k],y[k])
            dc,dd,dv=differences(f'{label} nc {lo}->{hi}',x,y)
            # Regression tolerances, not error bounds on the continuum limit.
            assert dc < .5 and dd < .2 and dv < .005
    norm=read('matrix_changes.dat')
    print('Largest relative weighted matrix change',max(norm['rel_Frobenius']))
    a=get('base',24)
    differences('box radial order 4->6',a,get('base',24,6))
    differences('internal refinement',a,get('fine',24))
    differences('external radial comparison',a,get('wide',24))
    differences('triangle angle only',a,get('tri',24))
    differences('internal frequency cutoff',a,get('tail',24))
    differences('old momentum copy',get('base',24,ext='raw',momentum='copy'),
                get('base',24,ext='raw'))
    loop=read('one_loop.dat')
    for grid in ('base','wide'):
        t=get(grid,24)
        direct=matched(loop,T=.01,nk=t['nk'][0],nw=12,nc1=24,restore=1)
        dev=max(abs(t['lam0']/direct['lam0']-1))
        print('One-loop table vs direct W',grid,float(dev))
        assert dev<.005
    for rs,name in ((2.,'rpa2_test_vc.dat'),(6.,'rpa6_vc.dat')):
        cut=np.loadtxt(name)
        assert cut.shape[1]==9
        ref=rows(main,rs=rs)[0]
        np.testing.assert_allclose(cut[0,4],ref['Vcr0'],rtol=1.e-10)
        print('Kernel slice',rs,'lowest',cut[0,2:5],'highest',cut[-1,2:5])
    old=read('legacy_test.dat')
    assert np.array_equal(old['nc'],[4,12])
    np.testing.assert_allclose(old['RV'],[.36855,.46383],atol=2.e-5)
    print('Legacy percentages',100*(1-old['lam_vc_full']/old['lam0']))
    derivative_checks(main)
    original_basis_check(main)
    return main

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compare',type=Path,help='replayed tables and quick point_check.py output')
    args=parser.parse_args()
    if args.compare:
        compare_tables(args.compare)
    data=table_checks()
    record=json.loads(Path('result.json').read_text())
    assert record['verdict']=='partial'
    for key in ('rs','wp','lam0','dlam_tri','dlam_cr','dlam_sig2','dlam_tot',
                'lam_vc_full','red_pct','RV','overlap'):
        np.testing.assert_allclose(record['sweep'][key],data[key],rtol=2.e-6,atol=1.e-9)
    public_tables(data,record)
    print('Numerical consistency checks passed.')
if __name__=='__main__':
    main()
