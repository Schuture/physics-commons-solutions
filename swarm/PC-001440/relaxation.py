"""Preconditioned limited-memory BFGS with forces and potential energy from LAMMPS.

LAMMPS is used as an energy/gradient evaluator only. The approximate inverse
Hessian is initialized using springs on the initial neighbour graph. Neither
the springs nor the regularizer enter the objective. Coordinates in Å.
"""
from __future__ import annotations
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
from validate_stgb import make_lmp


def wrap(x, box):
    x = x.copy()
    x[:, :2] %= box[:2]
    x[:, :2] = np.where(x[:, :2] >= box[:2], 0., x[:, :2])
    return x


def tree(x, box):
    return cKDTree(wrap(x, box), boxsize=[*box[:2], 0.])


def distances(x, nfe, box):
    fe, h = x[:nfe], x[nfe:]
    t = tree(fe, box)
    dfe = float(t.query(fe, k=2)[0][:,1].min())
    dh = t.query(h)[0]
    dhh = min(float(tree(h,box).query(h,k=2)[0][:,1].min()),min(box[:2])) if len(h)>1 else None
    return dict(fe_fe=dfe,fe_h=float(dh.min()),h_h=dhh,max_nearest_fe=float(dh.max()))


class Engine:
    """One p p f instance per potential. Rebuild the neighbour list at every evaluation."""
    def __init__(self, pot):
        self.pot, self.lmp, self.key = pot, None, None

    def close(self):
        if self.lmp is not None:
            self.lmp.close()
        self.lmp, self.key = None, None

    def setup(self, x, nfe, box):
        key = (nfe,len(x),*box)
        if self.key == key:
            return
        n = len(x)
        types = np.ones(n,dtype=np.int32)
        types[nfe:] = 2
        pos = wrap(x,box)
        if self.lmp is None:
            self.lmp = make_lmp(self.pot,box,pos,types,pbc='p p f')
            self.lmp.commands_list(['atom_modify sort 0 0.0','neighbor 0.35 bin',
                'neigh_modify every 1 delay 0 check no', 'thermo 1','thermo_style custom step pe'])
        else:
            l = self.lmp
            l.command('delete_atoms group all')
            if self.key[2:] != key[2:]:
                l.command(f'change_box all x final 0 {box[0]:.12f} y final 0 {box[1]:.12f} z final 0 {box[2]:.12f} units box')
            l.create_atoms(n,list(range(1,n+1)),types.tolist(),pos.ravel().tolist())
        self.lmp.command('run 0 post no')
        assert self.lmp.get_natoms() == n
        self.key = key
        self.box = box
        self.n = n

    def evaluate(self, x):
        l,n = self.lmp,self.n
        # With one rank the ID order can still change, e.g. after wrapping.
        ids = l.numpy.extract_atom('id')[:n] - 1
        l.numpy.extract_atom('x')[:n] = wrap(x,self.box)[ids]
        # No integrator is installed. This updates forces, neighbours and thermo.
        l.command('run 1 pre no post no')
        f = np.empty_like(x)
        f[l.numpy.extract_atom('id')[:n]-1] = l.numpy.extract_atom('f')[:n]
        return float(l.get_thermo('pe')),f


def preconditioner(x, nfe, box):
    i,j = tree(x,box).query_pairs(3.2,output_type='ndarray').T
    d = x[i]-x[j]
    d[:,:2] -= np.rint(d[:,:2]/box[:2])*box[:2]
    r = np.linalg.norm(d, axis=1)
    w = np.where(j<nfe, 1.35*np.exp(-2.*(r-2.52)),
                 np.where((i<nfe)&(r<2.25),1.7*np.exp(-2.*(r-1.8)),0.))
    m = coo_matrix((w,(i,j)),shape=(len(x),len(x))).tocsc()
    m = m + m.T
    diag = np.asarray(m.sum(axis=0)).ravel()
    diag += np.where(np.arange(len(x))<nfe,0.08,0.3)
    return splu((diags(diag)-m).tocsc()).solve


def minimize(engine, x, nfe, box, tol=0.003, limit=100):
    """Return energy, positions, max Cartesian force, evaluations, accepted iterations."""
    engine.setup(x,nfe,box)
    solve = preconditioner(x,nfe,box)
    pairs = []
    e,f = engine.evaluate(x)
    neval = 1
    for it in range(limit+1):
        if np.max(np.abs(f)) <= tol or it == limit:
            break
        # L-BFGS two-loop recursion with spring metric.
        q, alpha = f.copy(), []
        for s,y,rho in reversed(pairs):
            a = rho * np.vdot(s,q)
            alpha.append(a)
            q -= a*y
        d = solve(q)
        for (s,y,rho),a in zip(pairs,reversed(alpha)):
            d += s*(a-rho*np.vdot(y,d))
        d *= min(1., 0.24/np.linalg.norm(d,axis=1).max())
        # Strictly downhill line search. Limit displacement to avoid bad contacts.
        for _ in range(15):
            xn = x+d
            en,fn = engine.evaluate(xn)
            neval += 1
            if en <= e - 1.e-4*np.vdot(f,d):
                break
            d *= 0.5
        else:
            break
        y = f-fn
        sy = np.vdot(d,y)
        if sy > 1.e-13:
            pairs = pairs[-11:] + [(d,y,1./sy)]
        e,f,x = en,fn,xn
    return e,wrap(x,box),float(np.max(np.abs(f))),neval,it


def finish_cartesian(engine,x,nfe,box,tol=5.e-5,attempt=0):
    """Fallback for a stalled tight pass. Use unpreconditioned L-BFGS-B.

    Scale coordinates to limit the initial step. Accumulate admissible
    iterates so a failed last line search cannot lose an earlier tight state.
    """
    from scipy.optimize import minimize as scipy_minimize
    engine.setup(x,nfe,box)
    e0,f0=engine.evaluate(x)
    trace=[(e0,float(np.max(np.abs(f0))),x)]
    factor=(.05,.01,.005,.001)[attempt]
    def fun(u):
        y=x+factor*u.reshape(x.shape)
        e,f=engine.evaluate(y)
        trace.append((e,float(np.max(np.abs(f))),y))
        return e-e0,-factor*f.ravel()
    scipy_minimize(fun,np.zeros(x.size),jac=True,method='L-BFGS-B',
                   options={'gtol':factor*tol,'ftol':0.,'maxiter':300,'maxls':40,'maxcor':(12,24,32,48)[attempt]})
    eligible=[r for r in trace if r[0]<=e0+1.e-8 and r[1]<=1.e-4]
    if eligible:
        e,f,y=min(eligible,key=lambda a:a[0])
    else:
        e,f,y=min((r for r in trace if r[0]<=e0+1.e-8),key=lambda a:a[1])
    return e,wrap(y,box),f,len(trace)
