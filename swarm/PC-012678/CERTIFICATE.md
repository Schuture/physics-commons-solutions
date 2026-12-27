# Checks independent of the cutoff fits

Run `python3 certificate.py` with the supplied `data_two_legs.json`. The first two checks use rational arithmetic and need no numerical integrator. The final check compares saved numerical initial values with the bounds below. `fg_symbolic_proof.py` checks the differential equations and series identities in [the solution](solution.md).

## 1. Two cuts with identical endpoint and action

Use $H=1$, $V(0)=3$, $V'(0)=0$, $a=\sin\tau$ and $\phi=0$. For $N=1024$ take the endpoint $\pi/2+i\log N$ and the two splits $i\log n$ with $n=N-2,N-1$. In both cases the contour goes from $0$ to the split, then horizontally to $\pi/2+i\log n$, then forward along dS to the same endpoint. No branch or counterterm is varied.

Put $C_n=(n+n^{-1})/2$, $S_n=(n-n^{-1})/2$. The endpoint data are $(C_N,0)$. The cuts have $a=i S_n$, hence the negative induced metric $-S_n^2 d\Omega_3^2$. The radii increase strictly with $n$. The primitive of $F=3\sin^3\tau-3\sin\tau$ is $\cos^3\tau-1$ with zero SP value. The three leg actions divided by $4\pi^2$ add to
$$
 (C_n^3-1)+(-C_n^3+i S_n^3)+i(S_N^3-S_n^3)
    =-1+i S_N^3 .
$$
Thus the same exact real endpoint and the same full action allow two different finite radii. Increasing $N$ moves both cuts arbitrarily far into the asymptotic region with $S_n/C_N\to1$. This rules out determination of the cut by the endpoint equations alone. At first order in a scalar of mass squared 2 the additional check is $\chi_h/\chi=(1-iS_N)/(1+C_n)$, which also varies.

## 2. A common outer region for the quadratic comparison

This is a sufficient condition on **initial data at height six**, independent of the route from the SP to that point. Take $z=w^{1/3}$ and the regular $U,P,Q,R$ equations of §3.2 of the solution. Suppose that at $z_0=e^{-2}$, on the branch with $\operatorname{Re} h>0$,
$$
 0.48<|U_0|<0.50,\qquad
 9<|P_0|<10,\qquad 12<|Q_0|<14 .
$$
Then these equations give a single holomorphic continuation in $|z|<r=7/50$, including $z=0$. In particular both arcs from the reference point to $z_0 e^{\pm i\pi/6}$ and both rays inward to zero use the same primitive.

To see this, continue on straight segments from $z_0$ of length at most $2r$. Work first up to any exit from
$$
 0.45<|U|<0.55,\qquad |P|<15,\qquad |Q|<16 .
$$
On this set the definitions in §3.2 imply
$$
 |D_1|<21,\qquad |T|<9,\qquad |z^6T|<10^{-4},\qquad |S|<9 .
$$
The square root near $+1$ is analytic and its real part is positive. The changes of the first three unknowns on such a segment satisfy
$$
 \begin{aligned}
 |\Delta U| &\le 2r\,(3r^5\cdot9\cdot0.55)<0.001,\\
 |\Delta P| &\le 2r\cdot16<4.5,\\
 |\Delta Q| &\le 2r\,(27r^4\cdot9\cdot21)<0.6 .
 \end{aligned}
$$
These strict bounds preclude a first exit. The right side for $R'$ is bounded there and independent of $R$. The analytic ODE therefore continues on all such segments in the disk. Parameterizing by $z_0+s(z-z_0)$, $0\le s\le1$, the endpoint depends holomorphically on $z$ by local analytic dependence applied successively along a compact segment. It solves the original regular system near $z_0$ and hence throughout the disk by the identity theorem.

Consequently $U(0),P(0),Q(0)$ are nonzero and $R$ has just one value at zero. The equations give $U'=O(z^5)$ and $Q'=O(z^4)$. Thus $R'(0)=i\pi^2 U(0)^3 Q(0)^2/3$ and $R''(0)=0$, yielding the difference in Theorem 2. The two rays still give different factors $e^{\pm 2\pi i/3}$ in $|a|^{4/3}\phi$.

The stored shot lies well within the assumed ranges numerically. This last comparison does not enclose the exact SP solution by interval arithmetic. The bound concerns only the outer region $|z|<7/50$ reached from the reference point $x_r+6i$ — which places the plus ray $x_r+\pi/2$ in the upper homotopy class passing above the interior branch points near $2.29+1.23i$ and $2.85+0.31i$ (see `plus_ray_homotopy.py`) — and does not imply that the plus ray forms a regular EAdS filling or settle which saddles the gravitational integral selects.
