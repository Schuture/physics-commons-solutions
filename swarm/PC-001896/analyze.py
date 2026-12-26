#!/usr/bin/env python3
"""Assemble the compressed matrix archive and re-diagonalize every reported kernel.

./run_suite.sh first generates binary arrays. Only the upper triangles and
nonzero direct checks are retained in kernels.npz. All projections, overlaps,
residuals, matrix cuts and summary tables can then be regenerated with
OPENBLAS_NUM_THREADS=1 python3 analyze.py
"""
import argparse
from pathlib import Path
import numpy as np

# Each row names the external integration run and the separate box runs.
# The integer pair (angular order per polar angle, radial order per panel)
# in the final column selects the row for the headline figures.
GRIDS = {
    'base': ('outer12', [(12,4), (24,4), (48,4), (24,6)], (48,4)),
    'fine': ('outer12_fine', [(24,4),(48,4)], (48,4)),
    'wide': ('outer12_wide', [(24,4)], (24,4)),
    'warm': ('outer12_warm', [(24,4)], (24,4)),
    'tri': ('outer24', [(24,4)], (24,4)),
    'tail': ('outer12_tail', [(24,4)], (24,4)),
}
PRIMARY = 'fine'
RS = np.array([.03,.10,.25,.50,1.,2.,4.,6.])


def read_block(file, kind):
    data = np.fromfile(file, dtype=np.float64)
    assert np.all(np.isfinite(data)), file
    nk, nw, d = map(int, data[:3])
    mu, temp = data[3:5]
    n = nk * nw
    p = 5
    def take(*shape):
        nonlocal p
        size = int(np.prod(shape))
        p += size
        return data[p-size:p].reshape(shape)

    a = dict(mu=mu, T=temp, rs=take(d), k=take(nk), wk=take(nk), w=take(nw), ww=take(nw))
    assert np.array_equal(a['rs'], RS)
    b = {}
    tri = np.triu_indices(n)
    def pack(mat):
        assert np.max(np.abs(mat - mat.T)) < 1e-12
        return mat[tri]
    if kind == 'outer':
        for tag in ('raw','reg'):
            for j in range(d):
                for field in ('v','t'):
                    b[f'{tag}{j}_{field}'] = pack(take(n,n))
                b[f'{tag}{j}_sigma'] = take(n) + 1j*take(n)
        for j in (5,6):
            b[f'gw{j}_Z'] = take(1)[0]
            for field in ('g','sigma'):
                b[f'gw{j}_{field}'] = take(n) + 1j*take(n)
    elif kind == 'cross':
        for j in range(d):
            b[f'c{j}'] = pack(take(n,n))
            check = take(n,n)
            assert np.allclose(check,check.T)
            rows,cols = np.nonzero(np.triu(check))
            assert len(rows) > 0
            b[f'd{j}'] = np.array([rows,cols,check[rows,cols]])
    else:
        raise ValueError(kind)
    assert p == len(data), (file,p,len(data))
    return a,b

def assemble(directory,archive):
    store = {}
    for label,(outer,boxes,_) in GRIDS.items():
        suffix = '' if label in ('base','tri') else '_'+label
        meta,extra = read_block(directory/(outer+'.bin'),'outer')
        for key,value in {**meta,**extra}.items():
            # The triangle check uses the same frequency and k grids and
            # the exact same V1, Gref and box. Store only the changed arrays.
            if label=='tail' and key.endswith(('_sigma','_t')):
                value = store['base_'+key] + value
            if label in ('tri','tail') and not key.endswith(('_sigma','_t')):
                np.testing.assert_allclose(value,store['base_'+key],atol=1.e-12)
                continue
            store[f'{label}_{key}'] = value
        for nc,nr in boxes:
            meta2,values = read_block(directory/f'cross{nc}_{nr}{suffix}.bin','cross')
            for key in meta:
                assert np.array_equal(meta[key],meta2[key]), key
            if label!='tri':
                for key, value in values.items():
                    if label=='tail':
                        base=store[f'base_{nc}_{nr}_{key}']
                        if key.startswith('d'):
                            np.testing.assert_array_equal(base[:2],value[:2])
                            value[2] += base[2]
                        else:
                            value = value + base
                    store[f'{label}_{nc}_{nr}_{key}'] = value
    np.savez_compressed(archive,**store)

def symmetric(x,n):
    m = np.zeros((n,n))
    ii = np.triu_indices(n)
    m[ii] = x
    m[ii[1],ii[0]] = x
    return m

def outdated_momentum_copy(mat,nk):
    # Diagnostic only. The old loop computed (iw<=jw, ik<=jk) and copied
    # across a momentum swap even with the frequency order fixed.
    a,b = np.indices(mat.shape)
    return mat[nk*np.minimum(a//nk,b//nk)+np.minimum(a%nk,b%nk),
               nk*np.maximum(a//nk,b//nk)+np.maximum(a%nk,b%nk)]

def diag(v,sw):
    m = -sw[:,None]*v*sw[None,:]
    vals, vec = np.linalg.eigh(m)
    lam,phi = vals[-1],vec[:,-1]
    err = np.linalg.norm(m@phi-lam*phi)
    assert err < 1.e-10*max(1.,abs(lam))
    return lam,phi,err,lam-vals[-2]

def evaluate(meta,outer,box,j,ref='g0',prescription='reg',copy=False):
    k,w = meta['k'],meta['w']
    nk,nw = len(k),len(w)
    n = nk*nw
    i0 = np.argmin(abs(k-np.sqrt(meta['mu'])))
    label = f'{prescription}{j}'
    v = symmetric(outer[label+'_v'],n)
    t = symmetric(outer[label+'_t'],n)
    c = symmetric(box[f'c{j}'],n)
    if copy:
        c = outdated_momentum_copy(c,nk)
    if ref=='g0':
        g = 1/(1j*w[:,None] - k[None,:]**2 + meta['mu']).ravel()
        z = 1.
    else:
        assert prescription=='reg' and j in (5,6)
        label = f'gw{j}'
        g = outer[label+'_g']
        z = outer[label+'_Z']
    sig = outer[label+'_sigma']
    pin = sig[i0].real
    sig = sig - pin
    sw = np.sqrt(np.outer(meta['ww'],meta['wk']).ravel())*abs(g)
    sw2 = sw/abs(1-g*sig)
    l0,phi,res0,gap0 = diag(v,sw)
    f = sw*phi
    dt,dc = -f@(t@f),-f@(c@f)
    ds = l0*np.dot(phi**2,2*(g*sig).real)
    total = dt+dc+ds
    lv,_,resv,_ = diag(v+t+c,sw)
    l2,ph2,res2,gap2 = diag(v+t+c,sw2)
    out = dict(rs=RS[j],T=meta['T'],wp=4*np.sqrt((4/(9*np.pi))**(1/3)*RS[j]/(3*np.pi)),
               nk=nk,nw=nw,kstar=k[i0],Z=z,lam0=l0,dlam_tri=dt,dlam_cr=dc,dlam_sig2=ds,
               dlam_tot=total,lam_vc_vert=lv,lam_vc_full=l2,red_pct=100*(1-l2/l0),
               RV=abs(total)/l0,overlap=abs(phi@ph2),Vcr0=c[i0,i0],
               dmu2=pin,residual=max(res0,resv,res2),gap0=gap0,gap2=gap2)
    idx = np.arange(nw)*nk+i0
    gap=phi/sw
    gapvc=ph2/sw2
    cut=np.column_stack([np.arange(nw),w,v[idx,i0],t[idx,i0],c[idx,i0],
                         sig[idx].real,sig[idx].imag,gap[idx]/gap[i0],gapvc[idx]/gapvc[i0]])
    return out,cut

def save_rows(path, rows):
    columns = list(rows[0])
    with open(path,'w') as f:
        print('#',' '.join(columns),file=f)
        for row in rows:
            assert list(row)==columns
            print(' '.join(value if isinstance(value,str) else f'{value:.12g}'
                           for value in row.values()),file=f)

def produce(archive,directory):
    with np.load(archive,allow_pickle=False) as z:
        store={k:z[k] for k in z.files}
    directory.mkdir(exist_ok=True,parents=True)
    sweep,all_runs,checks,changes=[],[],[],[]
    for label,(outername,boxes,main) in GRIDS.items():
        pref = label+'_'
        a={key[len(pref):]:val for key,val in store.items() if key.startswith(pref)}
        if label in ('tri','tail'):
            a={**{key[5:]:val for key,val in store.items() if key.startswith('base_')},**a}
        # Measure the entire weighted box, separately from its projection.
        k,w,mu = a['k'],a['w'],a['mu']
        weight = np.sqrt(np.outer(a['ww'],a['wk']) / ((k**2-mu)**2+w[:,None]**2)).ravel()
        i,jj = np.triu_indices(len(weight))
        factor = weight[i]*weight[jj]*np.where(i==jj,1.,np.sqrt(2.))
        angular = sorted(nc for nc,nr in boxes if nr==4)
        for lo,hi in zip(angular,angular[1:]):
            for j,rs in enumerate(RS):
                m1 = a[f'{lo}_4_c{j}']
                m2 = a[f'{hi}_4_c{j}']
                drift = np.linalg.norm(factor*(m1-m2))/np.linalg.norm(factor*m2)
                changes.append(dict(grid=label,nc_lo=lo,nc_hi=hi,rs=rs,
                                    rel_Frobenius=drift,max_abs_V=np.max(np.abs(m1-m2))))
        for nc,nr in boxes:
            tag=f'{nc}_{nr}_'
            b={key[len(tag):]:val for key,val in a.items() if key.startswith(tag)}
            for j,rs in enumerate(RS):
                n=len(a['k'])*len(a['w'])
                ii,jj,actual=b[f'd{j}']
                est=symmetric(b[f'c{j}'],n)[ii.astype(int),jj.astype(int)]
                for r,s,t,u in zip(ii,jj,actual,est):
                    checks.append(dict(grid=label,nc=nc,nr=nr,rs=rs,i=r,j=s,
                                       direct=t,fast=u,diff=u-t))
                for method,ref,copy in [('reg','g0',False),('raw','g0',False),
                                        ('raw','g0',True),('reg','gw0',False)]:
                    if ref=='gw0' and j not in (5,6):
                        continue
                    vals,cut=evaluate(a,a,b,j,ref,method,copy)
                    row=dict(grid=label,nc=nc,nr=nr,external=method,ref=ref,
                             momentum='copy' if copy else 'both',**vals)
                    all_runs.append(row)
                    if (nc,nr)==main and method=='reg' and not copy:
                        sweep.append(row)
                        if label==PRIMARY and ref=='g0' and j in (5,7):
                            filename = 'rpa2_test_vc.dat' if j==5 else 'rpa6_vc.dat'
                            top=(f"grid={label} rs={rs:g} k=k'={vals['kstar']:.12g} T={vals['T']:.12g} "
                                 f"nc={nc} nr={nr} product-integrated diagonal\n"
                                 "iw w V1 Vtri Vcr sig2_re sig2_im Delta0 DeltaVC")
                            np.savetxt(directory/filename,cut,header=top,fmt='%.12g')
    if changes:
        save_rows(directory/'matrix_changes.dat',changes)
    save_rows(directory/'all_results.dat',sweep)
    save_rows(directory/'angular_convergence.dat',all_runs)
    save_rows(directory/'direct_checks.dat',checks)
    print('Largest direct matrix check difference',max(abs(r['diff']) for r in checks))
    print('Largest eigenpair residual',max(r['residual'] for r in all_runs))
    print('grid ref rs lam0 dlam_tri dlam_cr dlam_sig2 lam_vc_full red_pct RV Vcr0')
    for row in sweep:
        print(row['grid'],row['ref'],*(f"{row[x]:.8g}" for x in
            'rs lam0 dlam_tri dlam_cr dlam_sig2 lam_vc_full red_pct RV Vcr0'.split()))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--assemble',type=Path,help='directory with C++ output')
    parser.add_argument('--archive',type=Path,default=Path('kernels.npz'))
    parser.add_argument('--out',type=Path,default=Path('.'))
    args=parser.parse_args()
    if args.assemble:
        assemble(args.assemble,args.archive)
    produce(args.archive,args.out)
if __name__=='__main__':
    main()
