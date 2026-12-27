"""Independent quadrature of the last 240 um at the exit of the H22 slab.

The source and geometry are the same as in benchmarks_and_scans.py. Here we
integrate the full rapidly decaying integrand directly, using trapezoids and
Simpson's rule. This quadrature makes no calls to propagate_3d_maxwell or integrate_slices.
A separate control reruns the ordinary solver at the formal 404 K density.
"""
import json
from pathlib import Path
import benchmarks_and_scans as b  # sets single-thread dependencies
import numpy as np


def direct(src,sigma):
    """Compute window intensities explicitly for a y-directed polarization."""
    # Reverse the source so that each prefix starts at the fixed exit.
    z = src['z'][::-1]
    depth = z[0]-z
    h = depth[-1]/(len(depth)-1)
    mu = (1-b.ETA)*b.P*1e5/(b.disp.K_BOLTZMANN*b.T)*sigma*1.e-22
    k = src['kq']+.5j*mu
    kx = src['kx'][:-2,None]
    ky = src['ky'][None,:]
    kz = np.sqrt(k**2-kx**2-ky**2)
    # Squared norm of (I - K K^T / k^2) yhat, including the longitudinal part.
    projection = abs(kx*ky/k**2)**2 + abs(1-(ky/k)**2)**2 + abs(kz*ky/k**2)**2
    weight = src['weights']*projection*abs(src['k0q']**2/(2*b.disp.EPS0*kz))**2
    kernel = np.exp(1j*depth[:,None,None]*(kz-src['carriers'][0]))
    integrand = src['P'][::-1,:-2,:, :,0]*kernel[...,None]

    def fields(n,step):
        return (step*h)*(.5*(integrand[0]+integrand[n])+integrand[step:n:step].sum(axis=0))

    def obs(f):
        # Form I_R and I_S separately to cross-check the bilinear calculation.
        ir = np.sum(weight*abs(f[...,0]+f[...,1])**2)
        is_ = np.sum(weight*abs(f[...,0]-f[...,1])**2)
        return dict(power=(ir+is_)/2,dI=ir-is_,CD_pct=200*(ir-is_)/(ir+is_))

    result = dict(sigma_Mb=sigma,mu_per_m=mu,depths_um=[],simpson=[])
    for length in [5,10,20,30,50,100,200,240]:
        n = round(1.e-6*length/h)
        if n%2 or n>len(z)-1:
            raise ValueError('Simpson integration needs an even interval count')
        a = fields(n,1)
        c = fields(n,2)
        result['depths_um'].append(length)
        result['simpson'].append(obs((4*a-c)/3))
    result['fine_trapezoid'] = obs(a)
    result['coarse_trapezoid'] = obs(c)
    return result


def calculate():
    dtab = b.cs.ChiralDipoleTable(b.cs.default_chiral_molecule(),n_th=8,n_ph=16,n_ch=16)
    tab = b.build_table(22,dtab)
    z = np.linspace(.00036,.00060,961)
    src = b.crossing_source(tab,z_override=z)
    cases = [direct(src,s) for s in (200.,250.,300.)]
    grid = src['grid']
    del src
    # Same focused geometry, aperture, SFA table, ionization, and loss sweep
    # as in the main calculation. Keep these supersaturated controls separate.
    control = {}
    for tag,shape in [('base',b.BASE),('combined',b.FINE)]:
        ref = b.crossing_source(tab,grid=shape,p=b.ab.FORMAL_BAR,t=b.ab.FORMAL_K)
        control[tag] = b.summarize_source(ref)
        del ref
    return dict(grid=grid,entrance_mm=z[0]*1e3,exit_mm=z[-1]*1e3,
                dz_um=(z[1]-z[0])*1e6,
                cases=cases,formal_only=control)


if __name__=='__main__':
    checks = calculate()
    path = Path(__file__).resolve().with_name('exit_layer.json')
    path.write_text(json.dumps(checks,indent=2,allow_nan=False)+'\n')
    for row in checks['cases']:
        print(row['sigma_Mb'],'Mb',row['simpson'][-1])
