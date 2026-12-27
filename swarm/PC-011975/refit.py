"""Convergence-controlled, full-grid profile fits for PC-011975.

Parameter order: optional deviation, then 11 parameters for each source
in catalog order. The reported standard error is the *source* Fisher
width at the final point with the final noise PSD treated as fixed.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.optimize import minimize, lsq_linear
import lisa_model as lm
import derivatives as drv


class NoiseProfile:
    """Whittle likelihood with the original three noise scales and spline priors.

    Relative to nominal PSDs, each log PSD is log(sum_i w_i exp(a_i eta_i))
    plus a spline for A,E only. This gives exact first and second derivatives.
    """
    def __init__(self, f, K):
        self.basis = lm.make_bspline_basis(f, K)
        self.K = K
        self.nominal = lm.noise_psd_aet(f)
        self.components = [lm.noise_psd_aet(f, log_a_acc=-400., gal_on=False),
                           lm.noise_psd_aet(f, log_a_oms=-400., gal_on=False),
                           (lm.sky_avg_ae_transfer_sq(f)*lm.gal_foreground_psd(f), np.zeros(len(f)))]
        self.w = np.array(self.components) / np.array(self.nominal)
        self.alpha = np.array([2., 2., 1.])
        self.bound = np.array([2.5]*3 + [4.]*K)
        self.P = np.eye(3+K)
        diff = np.diff(np.eye(K), axis=0)
        self.P[3:,3:] = np.eye(K)/.8**2 + diff.T@diff/.35**2

    def terms(self, eta, power, second=True):
        v = self.w*np.exp(self.alpha*eta[:3])[:,None,None]
        base = v.sum(axis=0)
        q = np.log(base)
        if self.K:
            q[0] += eta[3:]@self.basis
        z = power*np.exp(-q)
        cost = z.sum()+2*q[0].sum()+q[1].sum()+.5*(eta@self.P@eta)
        if not second:
            return cost
        u = np.array([2.-z[0], 1.-z[1]])
        A = v/base*self.alpha[:,None,None]
        ga = np.concatenate((A[:,0], self.basis), axis=0)
        gt = A[:,1]
        g = ga@u[0]+self.P@eta
        g[:3] += gt@u[1]
        H = self.P + (ga*z[0])@ga.T
        H[:3,:3] += (gt*z[1])@gt.T
        for i in range(2):
            h = A[:,i]*u[i]
            H[:3,:3] += np.diag(self.alpha*h.sum(axis=1))-h@A[:,i].T
        return cost, g, H, q, ga, gt

    def solve(self, power, initial):
        """Bounded Newton solve, with active-set and line-search safeguards."""
        x = initial.copy()
        for it in range(100):
            obj, g, H, q, ga, gt = self.terms(x, power)
            active = ((x >= self.bound-1e-12) & (g < 0)) | ((x <= -self.bound+1e-12) & (g > 0))
            free = ~active
            HF = H[np.ix_(free,free)]
            pg = g[free]
            eig = np.linalg.eigvalsh(HF)[0]
            if eig < 1.e-5:
                HF = HF + (1.e-3-eig)*np.eye(len(pg))
            d = np.zeros_like(x)
            d[free] = -np.linalg.solve(HF,pg)
            score = float(np.sqrt(max(0., -d@g)))
            if score < 2.e-7 and eig > 0:
                break
            s = 1.
            for _ in range(30):
                xt = np.clip(x+s*d,-self.bound,self.bound)
                change = g@(xt-x)
                if change < 0 and self.terms(xt, power, False) <= obj+1e-4*change+1e-10:
                    break
                s *= .5
            else:
                # A projected step can point uphill near an active bound.
                def fg(y):
                    a,b,*_ = self.terms(y,power)
                    return a,b
                ans = minimize(fg, x, method='L-BFGS-B', jac=True,
                               bounds=list(zip(-self.bound, self.bound)),
                               options={'ftol':1e-15, 'gtol':1e-10, 'maxiter':500})
                xt = ans.x
            x = xt
        else:
            raise RuntimeError(f'PSD optimization failed: score={score}, x={x}')
        return obj, x, q, score, (ga,gt,free,HF)


@dataclass
class Fit:
    x: np.ndarray
    eta: np.ndarray
    q: np.ndarray
    obj: float
    cov: np.ndarray
    score: float
    noise_score: float
    iterations: int
    start_obj: float
    status: str

    @property
    def sigma(self):
        return float(np.sqrt(self.cov[0,0]))

    @property
    def z(self):
        return float(self.x[0]/self.sigma)

    def summary(self, gr=False, vectors=False):
        d = dict(logpost=-float(self.obj), initial_logpost=-float(self.start_obj),
                 iterations=self.iterations, score_norm=float(self.score),
                 psd_score_norm=float(self.noise_score), status=self.status)
        if not gr:
            d.update(mu=float(self.x[0]), sigma=self.sigma, z=self.z)
        if vectors:
            d.update(x=self.x.tolist(), eta=self.eta.tolist())
        return d


class Problem:
    """Fixed-PSD or profiled-PSD fit for fixed catalog size and one deviation."""
    def __init__(self, data, freqs, df, sources, key=None, target=0, psd=None, noise=None,
                 use_t=True, step_scale=8.):
        import run_experiments as re
        self.f, self.df = freqs, df
        self.data = np.array(data)
        self.sources = sources
        self.key, self.target, self.use_t = key, target, use_t
        self.step_scale = step_scale
        self.nb = int(key is not None)
        self.lo, self.hi = re.make_bounds_multi(sources, [key] if self.nb else [])
        self.noise = noise
        if noise is not None:
            assert psd is None and use_t
            psd = noise.nominal
        self.psd = psd if psd is not None else lm.noise_psd_aet(freqs)
        sae,st = self.psd
        self.w = np.sqrt(4*df/np.array([sae,sae,st]))
        if not self.use_t:
            self.w[2] = 0.

    def pack(self, dev=0., sources=None):
        return np.concatenate(([dev] if self.nb else [], *(self.sources if sources is None else sources)))

    def signal(self, x, jac=True, reference=False):
        J = np.empty((len(x),3,len(self.f)),np.complex128) if jac else None
        h = np.zeros_like(self.data)
        for i in range(len(self.sources)):
            start = self.nb+i*11
            p = x[start:start+11]
            key = self.key if i == self.target else None
            if reference:
                assert not jac
                h += np.asarray(lm.mbhb_tdi_demod(self.f,p,{key:x[0]} if key else None))
            else:
                a,da = drv.evaluate(self.f,p,key,x[0] if key else 0.,jac,self.step_scale)
                h += a
                if jac:
                    J[start:start+11] = da[:11]
                    if key:
                        J[0] = da[11]
        return h,J

    def _ring(self,x,i):
        start = self.nb+11*i
        p = x[start:start+11]
        key = self.key if i == self.target else None
        c = lm._demod_coefficients(p[0],p[1],p[2],p[3],p[6],p[7],
                                     x[0] if key=='dphi_m2' else 0.,
                                     x[0] if key=='dphi_0' else 0.,0.,
                                     x[0] if key=='df_220' else 0.,0.,True)
        return c[7],c

    def _q_normal(self,x,i):
        """Gradient of log f220, normal to a corner of the amplitude taper."""
        start = self.nb+11*i
        b = np.zeros_like(x)
        b[start] = -1.
        for j in range(start+1,start+4):
            d = np.zeros_like(x)
            d[j] = 1.e-5
            b[j] = math.log(self._ring(x+d,i)[0]/self._ring(x-d,i)[0])/2.e-5
        if i==self.target and self.key=='df_220':
            b[0] = 1./(1+x[0])
        return b

    def _corner_scores(self,x,J,fac,r):
        """At q=f_k the exp[-.55 max((f-q)/w,0)] factor has two slopes.
        Use their average for the local Fisher matrix and check the
        one-sided score interval instead of requiring a zero derivative.
        """
        edges = []
        for i in range(len(self.sources)):
            q,c = self._ring(x,i)
            k = int(round((q-self.f[0])/self.df))
            if k<0 or k>=len(self.f) or abs(self.f[k]-q) > 2.e-8*self.df:
                continue
            p = x[self.nb+11*i:self.nb+11*(i+1)]
            b = self._q_normal(x,i)
            injection = {self.key:x[0]} if self.nb and i==self.target else None
            h = np.asarray(lm.mbhb_tdi_demod(self.f,p,injection,include_33=False))[:,k]
            q0,w,scale,am = c[8],c[12],c[26],c[27]
            wt = .5*(1+math.tanh((q/q0-.88)/.16))
            insp = scale*q**(-7/6)*(1+.15*(c[4]*q)**(2/3))
            frac = wt*.85*am/((1-wt)*insp+wt*.85*am)
            # Difference of the derivatives for q below vs above f_k.
            jump = h*frac*.55*q/w*fac[:,k]
            J[:,:,k] += (.5 if q>=self.f[k] else -.5)*np.outer(b,jump)
            mag = float(np.vdot(jump,r[:,k]).real)
            if mag>0.:
                edges.append(mag*b)
        return edges

    def _corner_trials(self,x,sc,gn,M,score):
        """Small constrained steps onto a bin edge if smooth steps fail."""
        active = ((x <= self.lo+2e-10) & (gn < 0)) | ((x >= self.hi-2e-10) & (gn > 0))
        free = ~active
        V = np.zeros_like(M)
        V[np.ix_(free,free)] = np.linalg.inv(M[np.ix_(free,free)])
        s = V@gn
        for i in range(len(self.sources)):
            q = self._ring(x,i)[0]
            k = int(round((q-self.f[0])/self.df))
            if not (0 <= k < len(self.f)):
                continue
            delta = math.log(self.f[k]/q)
            b = self._q_normal(x,i)/sc
            n = V@b
            if n@b <= 0 or abs(delta) > 2.*score*math.sqrt(b@n):
                continue
            trial = x+(s+n*((delta-b@s)/(b@n)))/sc
            # q is exactly proportional to exp(-log_mc) at fixed eta, spins.
            trial[self.nb+11*i] += math.log(self._ring(trial,i)[0]/self.f[k])
            if np.all(trial>=self.lo) and np.all(trial<=self.hi):
                yield trial

    def point(self, x, eta, jac=True):
        """Negative log posterior, gradient with sign reversed, and local metrics."""
        h, J = self.signal(x,jac)
        r = self.w*(self.data-h)
        if self.noise is not None:
            p = .5*(r.real**2+r.imag**2)
            obj, eta, q, noise_score, parts = self.noise.solve(np.array([p[0]+p[1],p[2]]), eta)
            tau = np.exp(-.5*q)
            fac = self.w*np.array([tau[0],tau[0],tau[1]])
            r = fac*(self.data-h)
        else:
            obj = .5*(r.real**2+r.imag**2).sum()
            q, noise_score, fac = np.empty((0,0)), 0., self.w
        if not jac:
            return obj, eta
        J *= fac
        edges = self._corner_scores(x,J,fac,r)
        D = J.view(np.float64).reshape(len(x),-1)
        G = D@D.T
        g = D@r.view(np.float64).ravel()
        sc = np.sqrt(np.diag(G))
        M = G/np.outer(sc,sc)
        gn = g/sc
        V = np.linalg.inv(M)
        cov = V/np.outer(sc,sc)
        # At an active box bound the outward component is a KKT multiplier.
        active = ((x <= self.lo+2e-10) & (gn < 0)) | ((x >= self.hi-2e-10) & (gn > 0))
        free = ~active
        if edges:
            # Minimum inverse-Fisher norm within the allowable interval
            # between the left and right scores at a bin edge.
            C = np.array(edges)[:,free]/sc[free]
            L = np.linalg.cholesky(M[np.ix_(free,free)])
            a = lsq_linear(np.linalg.solve(L,C.T),np.linalg.solve(L,gn[free]),
                           bounds=(-.5,.5),method='bvls').x
            gn = gn - (a@np.array(edges))/sc
        gfree = gn[free]
        score = math.sqrt(max(0.,float(gfree@np.linalg.solve(M[np.ix_(free,free)],gfree))))
        # Optional Schur correction from profiling the PSD. The covariance
        # *reported* is conditional on the fitted PSD, as in the original.
        H = M
        if self.noise is not None:
            ga, gt, free, HF = parts
            mix = J.real*r.real + J.imag*r.imag
            cross = (mix[:,0]+mix[:,1])@ga.T
            cross[:,:3] += mix[:,2]@gt.T
            A = cross[:,free]/sc[:,None]
            S = M - A@np.linalg.solve(HF,A.T)
            if np.linalg.eigvalsh(S)[0] > 1.e-10:
                H = S
        return obj,eta,q,noise_score,score,cov,sc,gn,H,M,D,fac,r

    def _box_step(self, x, sc, mat, g):
        s = np.linalg.solve(mat,g)
        lower = (self.lo+1e-10-x)*sc
        upper = (self.hi-1e-10-x)*sc
        if np.all((lower <= s) & (s <= upper)):
            return s
        L = np.linalg.cholesky(mat)
        return lsq_linear(L.T, np.linalg.solve(L,g), bounds=(lower,upper),
                          method="bvls",tol=1.e-12).x

    def fit(self, x0, eta0=None, tol=5e-4, maxiter=80, verbose=False, damping=0., secants=True):
        """Accept steps only on improving the actual objective.

        Use an adaptive Levenberg term, a bounded least-squares step
        and a correction for curvature of the waveform along a search step.
        At fixed eta, decrease in the squared residual guarantees descent
        also after the next conditional minimization over eta.
        """
        x = np.array(x0)
        if np.any(x < self.lo) or np.any(x > self.hi):
            raise ValueError('Starting point outside bounds')
        if eta0 is None:
            eta0 = np.zeros(len(self.noise.bound) if self.noise else 0)
        eta = eta0.copy()
        status = 'iteration_limit'
        lam = damping
        hist = []
        prev = None
        for it in range(maxiter+1):
            obj,eta,q,noise_score,score,cov,sc,gn,H,M,D,fac,res = self.point(x,eta)
            if it == 0:
                start = obj
            if verbose:
                print(it,f'{obj:.10f}   |g|={score:.6g} LM={lam:g}',f'z={x[0]/math.sqrt(cov[0,0]):.6f}' if self.nb else '',
                      f'max dS/S={np.expm1(q[0]).max():.4g}' if self.noise else '', flush=True)
            if score < tol:
                status = 'score'
                break
            if it == maxiter:
                break
            accepted = False
            if score < .1:
                lam = 0.
            if secants and score < .3:
                lam = 0.
                # In curved, nearly degenerate directions the residual
                # second derivatives can slow Gauss-Newton considerably.
                # Learn these locally via safeguarded BFGS secant updates.
                if prev is not None:
                    hist.append((x-prev[0],prev[1]-sc*gn))
                prev = x,sc*gn
                hist = hist[-5:]
                for delta, grad_diff in hist:
                    dx = delta*sc
                    dy = grad_diff/sc
                    hdx = H@dx
                    if .04*(dx@hdx) < (dx@dy) < 20*(dx@hdx):
                        B = H+np.outer(dy,dy)/(dx@dy)-np.outer(hdx,hdx)/(dx@hdx)
                        if np.linalg.eigvalsh(B)[0] > 1.e-11:
                            H = B
            else:
                hist,prev = [],None
            for attempt in range(12):
                diag = np.eye(len(x))*lam
                s = self._box_step(x,sc,H+diag,gn)
                pred = gn@s-.5*s@M@s
                if pred <= 0.:
                    s = self._box_step(x,sc,M+diag,gn)
                    pred = gn@s-.5*s@M@s
                trial = np.clip(x+s/sc,self.lo+1.e-10,self.hi-1.e-10)
                for corr in range(2):
                    ht,_ = self.signal(trial,False)
                    rt = (self.data-ht)*fac
                    # Difference of squares, accumulated in whitened units.
                    gain = .5*np.sum((res.real-rt.real)*(res.real+rt.real)
                                      +(res.imag-rt.imag)*(res.imag+rt.imag))
                    if gain > max(0.,1.e-4*pred):
                        x, accepted = trial, True
                        if gain > .70*pred:
                            lam = lam/6 if lam >= 1.e-9 else 0.
                        elif gain < .15*pred:
                            lam = max(1.e-7,lam*2)
                        break
                    if corr or score < .01 or gain < -1000*pred:
                        break
                    # Project the nonlinear departure h(x+s)-h(x)-Js back
                    # onto the current tangent plane. This accelerates
                    # highly correlated changes of time, phase and sky.
                    err = D@(res-rt).view(float).ravel()/sc-M@s
                    adjust = np.linalg.solve(M+diag,err)
                    trial = np.clip(x+(s-adjust)/sc,self.lo+1.e-10,self.hi-1.e-10)
                if accepted:
                    break
                if not secants:
                    if attempt == 1 and score < .02:
                        break
                    lam = max(1.e-7,lam*6)
                    continue
                if attempt == 0 and score < .3:
                    for trial in self._corner_trials(x,sc,gn,M,score):
                        ht,_ = self.signal(trial,False)
                        rt = (self.data-ht)*fac
                        if np.vdot(rt,rt).real < np.vdot(res,res).real - 1.e-9:
                            x,accepted = trial,True
                            break
                    if accepted:
                        break
                    H = M
                    hist,prev = [],None
                    continue
                if attempt == 2 and score < .003:
                    break
                lam = min(1.e3,max(1.e-7,lam*6))
            if not accepted and secants and score < .3:
                # A high-curvature direction may need a fractional step
                # even very close to the peak (notably the 2 d RD 15 case).
                # Retain the original full step on all successful iterations.
                delta = self._box_step(x,sc,M,gn)/sc
                for fraction in (.5,.25,.125,.0625,.03125):
                    trial = x+fraction*delta
                    ht,_ = self.signal(trial,False)
                    rt = (self.data-ht)*fac
                    gain = .5*np.vdot(res-rt,res+rt).real
                    if gain > 1.e-9:
                        x,accepted = trial,True
                        break
            if not accepted:
                status = 'line_search'
                break
        return Fit(x,eta,q,obj,cov,score,noise_score,it,start,status)
