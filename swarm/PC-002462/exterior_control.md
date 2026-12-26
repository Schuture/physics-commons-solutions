# Linear extraction check at future null infinity

This is a check on the suppression measured in §3.1 of [the analysis](solution.md). For the same numerical particle evolution we compute the outgoing news at future null infinity in a second way. It uses the entire time history on one spherical surface instead of polynomial extrapolation from many surfaces. It shares the source, interior discretization, time origin and amplitude normalization with the primary calculation. It tests **only the extraction of the linear field**.

## Exterior equation

Write $x=r_*$, $f=1-2M/r$ and $U=(\sqrt{24}/2)\partial_t\Psi_{\rm even}$ per unit particle mass. Outside any of our inner surfaces of areal radius $R$, the source vanishes. The potential is stationary. Thus the time derivative satisfies the same homogeneous [Zerilli equation](https://arxiv.org/pdf/gr-qc/0502028) as the field,

$$
(\partial_t^2-\partial_x^2+fV_{\rm even})U=0.
$$

Use outgoing coordinates $\tau=t-x$ and $y=1-R/r$ with $0\le y\le1$. Define

$$
 a=\frac{f(1-y)^2}{R},\quad e=\frac{M(1-y)}{R},\qquad
 b=\frac{fV_{\rm even}}{a}
   =\frac{16(6+6e)+36e^2(4+2e)}{R(4+6e)^2}.
$$

Here $b$ is for $\ell=2$. Since the old spatial derivative at fixed $t$ is $a\partial_y-\partial_\tau$, the equation for $g=\partial_y U$ is

$$
 \partial_\tau g=\tfrac12[\partial_y(ag)-bU],\qquad
 U(\tau,y)=s(\tau)+\int_0^y g(\tau,z)\,dz .
$$

We supply $s(\tau)=U(\tau,0)$ at $R$ from the finite-difference evolution, starting at $t=0$. The initial outgoing ray $\tau=-x(R)$ has zero field because the initial fields vanish and the source starts inside $R$. At null infinity $a=0$ and $b=6/R$ are regular. The news there is $U(\tau,1)$. We need no incoming data at $y=1$.

## Discretization and controls

[exterior_control.py](exterior_control.py) uses Chebyshev–Lobatto nodes including both endpoints. With $D$ the differentiation matrix and $J$ the integration matrix from 0 to each node, evolve

$$
 \dot g=\tfrac12[D\,{\rm diag}(a)-{\rm diag}(b)J]g-\tfrac12 b\,s .
$$

We use a matrix exponential for a linearly interpolated $s$ over each time step, augmenting the state with $s,\dot s$ and setting $\ddot s=0$ on that step. The quantity evaluated at the outer node is $s+(Jg)_{\rm last}$. We use the same order-2 peak time, NR samples and RMS windows as in the corresponding polynomial calculation. The full histories are the arrays with suffix `history_300`, `history_627` and `history_1200` in [rwz_samples.npz](rwz_samples.npz).

Let $F_\infty$ be the resulting RMS. The entries below are $100(1-L_2/F_\infty)$, in percent, at radial degree 16. We use the nearest grid cell to the listed radius. Extra digits display changes under numerical tests.

| Interior $\Delta x$ | Radius label | $u=400$ | $u=480$ |
|---:|---:|---:|---:|
| 0.20 | 300 | 7.84998 | 10.48253 |
| 0.20 | 627 | 7.84987 | 10.48234 |
| 0.20 | 1200 | 7.84990 | 10.48236 |
| 0.125 | 300 | 7.85313 | 10.48602 |
| 0.125 | 627 | 7.85308 | 10.48595 |
| 0.125 | 1200 | 7.85309 | 10.48596 |

At the first setting $100(F_\infty/F-1)$ is −0.039% and −0.040% at the two times, where $F$ is the larger-radius cubic fit. At 150 it is +0.335%. [results_exterior.json](results_exterior.json) gives all checkpoints and variations to degree 8, degree 24 and twice the time step. These comparisons do not calibrate the error of the NR extrapolation.

As a separate code check, for $M=0$ the outgoing quadrupole
$U=H''+3H'/r+3H/r^2$ solves the flat radial equation, with $H(\tau)=\exp[-(\tau/15)^2/2]$. For $R=300$, $\tau\in[-200,400)$ and step sizes 0.2, 0.1 and 0.05, the maximum absolute difference from $H''$ at infinity, divided by $\max |H''|$, is $3.11\times10^{-6}$, $7.76\times10^{-7}$ and $1.94\times10^{-7}$. The error decreases by a factor of four per halving of the step, as expected for linear interpolation of the boundary history.

Run `python3 compare_orders.py` followed by `python3 exterior_control.py` to reproduce the check.
