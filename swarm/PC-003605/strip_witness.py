"""Recover near-optimal currents for the one-layer broadside strip tests.

Reflection pairs about y=0 give real even and odd bases. The source is
even. The real part H and power form A preserve parity. We construct
directions from the numerical dual, then impose the global balance by a
single complex scaling. The independent replay tests the resulting vector
against the full matrix and an interior dual, without symmetry reduction.
"""
import numpy as np


def recover(U, s, b, C, psi, upper):
    """Here psi is the unshifted multiplier for extinction minus radiation."""
    n = len(s)
    if n%2:
        raise ValueError("Need an even number of y cells")
    half = np.eye(n)[:,:n//2]
    Q = (half+half[::-1])/np.sqrt(2.)
    P = (half-half[::-1])/np.sqrt(2.)
    H = (U+U.conj().T).real*.5
    A = (U-U.conj().T).imag*.5
    # Convert to the norm objective C*b*||p||^2 using real power.
    alpha, beta = psi.real, C-psi.imag
    Z = alpha*H+beta*A-C*b*np.eye(n)
    z = (alpha+1j*beta)*s
    ev, V = np.linalg.eigh(Q.T @ Z @ Q)
    od, D = np.linalg.eigh(P.T @ Z @ P)
    v, w = Q@V[:,0], P@D[:,0]
    directions = []

    # Minimum-norm stationary even component, omitting a nearly null mode.
    keep = ev>1.e-11
    basis = Q @ V[:,keep]
    p = .5*basis @ ((basis.T @ z)/ev[keep])
    directions.append(p)

    if min(ev[0],od[0])>1.e-11:
        # Interior case. A few Newton steps on the two balance residuals
        # refine the direction. We still use the original dual upper bound.
        He,Ae,se = Q.T@H@Q, Q.T@A@Q, Q.T@s
        for _ in range(5):
            Zp = alpha*He+beta*Ae-C*b*np.eye(len(se))
            x = np.linalg.solve(Zp, .5*(alpha+1j*beta)*se)
            current = Q@x
            directions.append(current)
            r = np.vdot(s,current)-np.vdot(current,U@current)
            B = np.column_stack([.5*se-He@x,.5j*se-Ae@x])
            hess = 2*(B.conj().T@np.linalg.solve(Zp,B)).real
            da, db = np.linalg.solve(hess,[r.real,r.imag])
            if max(abs(da),abs(db)) < 1.e-13:
                break
            alpha -= da
            beta -= db

    if od[0]<=1.e-11:
        # For p+sqrt(y)w, the optimal squared odd amplitude after rescaling
        # maximizes (X+y)/|p^H U p + y w^H U w|^2, since s^H w=0.
        X = np.vdot(p,p).real
        y = max(0., abs(np.vdot(p,U@p)/np.vdot(w,U@w)-X)-X)
        directions.append(p+np.sqrt(y)*w)

        if ev[0]<=1.e-11:
            # One near-null mode of each parity. Fix the total extra norm T
            # to reach the stationary value. Choose the phase of v so its
            # cross term is real, then solve the reactive equation for x.
            T = .5*np.vdot(z,p).real/(C*b)-X
            cross = np.vdot(v,H@p)
            hv,hw = v@H@v, w@H@w
            delta = np.vdot(s,p).real-np.vdot(p,H@p).real
            phase = np.exp(1j*np.angle(cross))
            for x in np.roots([hv-hw,2*abs(cross),T*hw-delta]):
                if abs(x.imag)<1e-9 and x.real**2<=T:
                    directions.append(p+phase*x.real*v+np.sqrt(T-x.real**2)*w)

    def balance(d):
        # The two global equalities are a single complex equation.
        return d*np.conj(np.vdot(s,d)/np.vdot(d,U@d))

    p = max(map(balance,directions),key=lambda d: np.vdot(d,d).real)
    residual = np.vdot(s,p)-np.vdot(p,U@p)
    score = C*b*np.vdot(p,p).real
    gap = (upper-score)/upper
    if abs(residual)>1e-8 or not -1e-8<=gap<2e-4:
        raise ArithmeticError(f"Strip witness residual={residual} gap={gap}")
    return dict(p_re=p.real.tolist(), p_im=p.imag.tolist(), achieved=score,
                abs_balance=abs(residual), relative_gap=gap)

