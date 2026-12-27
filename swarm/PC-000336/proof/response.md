# Mean response at the Rayleigh scale

**Proved.** This appendix and [the pulse proof](pulse.md) obtain a transport statement with no logarithmic loss in distance, for particular preparations and a prescribed time. They use the same unmodulated Poisson laws as [Theorem X](rayleigh.md). The estimates here concern a finite-dimensional resolvent after eliminating the higher Fourier modes exactly. In the next appendix this is turned into an infinite-volume assertion for the actual Maxwell evolution.

**Method and credit.** The idea of using frequency localization to control resolvent fluctuations, then closing an equation for the averaged resolvent, is closely related to Black, Drogin and Hernández, [arXiv:2506.06468v2](https://arxiv.org/pdf/2506.06468v2) on the Anderson lattice model with Gaussian disorder. See [the literature notes](../refs/related.md). Here the random coefficient in the reduced equation is an operator depending nonlinearly on all the original inputs. The proof below uses single-cell resampling, a mixed kernel estimate and a bound on the covariance term. It does not assume a Gaussian identity, independence of the reduced entries, or a simple polarization branch.

## 1. The estimate

Use the hypotheses, notation and construction through (X21) in Theorem X with the following conventions. We only require $0<f\le F_*$ for any fixed finite $F_*$. Write
$$
 N\le N_0=2+\delta^{-1}+f+f^{-1}<2N,\quad N\ \text{dyadic},
 \qquad \ell=1+\log N,\quad L=N^{10},\quad r=\delta^2 f^3.
$$
Thus $N^{-5}\lesssim r\lesssim N^{-2}$ and $Lf\gtrsim N^9$. All assertions below are for sufficiently large $N$, with constants allowed to depend on $M,F_*$ and fixed cutoffs. Take $A$ sufficiently large and fixed, with the option to make it as large as desired. Choose $q$ in (X6) so that $\sqrt{1-q}$ is also smooth, for example by squaring a smooth nonnegative decreasing cutoff for $1-q$. Use this same high cutoff $Q(k)=q(|k|/(Af))$ and $a=1-Q$ for all auxiliary real frequencies $\nu\in[f/2,2f]$. At these frequencies use
$$
 \begin{split}
  Z_\nu(k)&=(|k|^2/\nu^2)(I-P(k))-I,\qquad
  G_\nu(k)=Q(k)\big((I-P(k))/(|k|^2/\nu^2-1)-P(k)\big),\\
  B&=\delta b,\qquad U=(I-G_\nu B)^{-1},\quad K=BU,\quad J=\mathbb E K,\\
  D(k)&=Z_\nu(k)-a(k)J(k),\quad d(k)=s_{\min}(D(k)),\quad
  V=\sqrt a(K-J)\sqrt a .                                            \tag{V1}
 \end{split}
$$
$P(k)$ is the longitudinal projection, zero at the origin. $J$ is a multiplier, $s_{\min}$ denotes the least singular value. Use $D,V$ on the space $\mathcal H$ of vector frequencies $|k|\le 2Af$ on the torus. Both are Hermitian. We extend operators on this space by zero on its orthogonal complement when taking spatial kernels. Write
$$
 R=(D-V-i\eta)^{-1},\qquad R_0=(D-i\eta)^{-1},\qquad
 \bar R=\mathbb E R,\qquad \eta>0.
$$
These are auxiliary inverses with a dimensionless imaginary part. The construction of $B$ on this torus uses the original Poisson data in its cube as in X, so its distribution is translation invariant, including non-grid translations. Thus $\bar R$ too is a multiplier.

**Response lemma.** There is a fixed $K_1$ such that for all $K_1 r\le\eta\le1$, all $\nu$ in the indicated range and all $k$ in $\mathcal H$,
$$
       \|\bar R(k)-R_0(k)\|\le \frac{C r}{(d(k)+\eta)^2},
       \qquad
       \sup_{x,y}\|\bar R(x,y)\|\le C f^3.                            \tag{V2}
$$
We use one argument for a multiplier and two for a kernel. The second bound uses cancellation in the **free** kernel $R_0(x,y)$. Taking absolute values on the Fourier side there would introduce an extra logarithm. The numerical tests for the proof are in [pulse.py](../code/pulse.py) and [the log](../data/pulse.log), together with the earlier tests for X.

### Inputs from X and useful variants

All estimates of X, Sections 1–4 apply at each fixed $\nu$ here. To spell out uniformity, the cutoff scale divided by $\nu$ lies in $[A/2,2A]$ so the symbols on rescaled annuli and their fixed derivatives obey (X12) with the same type of constants. The upper bound on $G_\nu$ becomes $1/((A/2)^2-1)$. Take $A/2$ large enough throughout (X8)–(X10). The initial choices of $N,L,\ell$ still meet the size and frequency inequalities of those sections. The split by $f$ for (X11) can use this same $f$, since the kernel lengths in (X13)–(X17) are fixed multiples of $1/f$. At each fixed $\nu$ and any preassigned fixed $B_*>0$ one can take
$$
  \tau=K_0 r\ell^2,\qquad
  w=(\tau+d)^{-1},\qquad
  \|w^{1/2} V w^{1/2}\|\le1/4                                      \tag{V3}
$$
on an event of probability at least $1-N^{-B_*}$. Indeed in (X19)–(X21) take $p=\lceil (B_*+100)\ell\rceil$ and $K_0$ sufficiently large depending on $B_*$. The exceptional $e^{-c\ell^3}$ is still negligible in that moment. The extra $\sqrt a$'s are contractions commuting with $w$. Below, events at different $\nu$ or $\eta$ do not need to be intersected.

We include the local event of (X11) in (V3). We may take $1\le m_j\lesssim\ell^3$ with $\mathbb E m_j^p\le C_p$ for every fixed $p$, by the truncated radii $b_j$ of (X17) and their tail, or $m_j=1$ in the other cases. Use the former definition even on the failure event in that regime. For the same $D_j=B_3(z_j)$ as in X, $v\in\mathcal H$, a useful strengthening on this event is
$$
  \|1_{D_j} U\sqrt a\,v\|^2
       \lesssim m_j\int_{\mathbb R^3}
              H_f(x-z_j)|v(x)|^2\,dx,\qquad
       H_f(x)=f^3(1+f|x|)^{-7/2},                                  \tag{V4}
$$
with a periodic lift on the right. In fact (X13) with exponent $7/4$ and radius $C/f$ bounds $U$ in this weighted norm by a constant. The periodized weight is comparable to $f^3(1+f d_T)^{-7/2}$ using $Lf\gg1$, where $d_T$ denotes torus distance to $z_j$. The same weighted bound holds for $\sqrt a$ by its smooth compactly supported rescaling and the weight ratio argument. This gives (V4) from (X17) for $f\le\ell^{-5}$. Otherwise $\delta\lesssim 1/N$. The bound for $1_{D_j}\sqrt a\,v$ follows by reproducing this field with the smooth low cutoff and applying Cauchy–Schwarz as in (X15), since $f\le F_*$. The extra term $1_{D_j}G_\nu B U\sqrt a\,v$ costs at most $C\delta f^{-3/2}$ times the square root of the integral in (V4), by (X13) again. This cost is bounded.

One consequence is useful when the operators on the two sides come from **different** good configurations $X,Y$. For any matrix $S$ on $\mathcal H$ we have
$$
 \|1_{D_j} U_X\sqrt a\, S\sqrt a\, U_Y^*1_{D_j}\|
       \lesssim\sqrt{m_j^X m_j^Y}\ \sup_{x,y}\|S(x,y)\| .             \tag{V5}
$$
Indeed for an input of norm one apply (V4) on the left, using the bounded total integral of $H_f$. At a point $x$ each component of the inner field $S\sqrt a\,U_Y^*1_{D_j}v$ can be estimated by applying (V4) to the adjoint row of the kernel, a vector in $\mathcal H$. Its sup norm is bounded by the displayed kernel supremum. This proves (V5).


## 2. The deterministic symbol is almost radial

Let $H_*=10\sqrt M$ with $A>4H_*$. For continuous $k$ define $J(k)$ using the multiplier $p\mapsto G_\nu(p+k)$, $p\in L^{-1}\mathbb Z^3$, in (V1) in place of $G_\nu$, taking the expected zero-to-zero block of the resulting operator $K_k$. For grid $k$ this agrees with $J$ by conjugation by the plane wave. It has the signed-permutation covariance on continuous momentum space by changing variables in this definition. In particular $J(0)=j_0 I$ and $J(-k)=J(k)$. Derivatives of order $i=1,2$ in $k,\nu$ cost $O(f^{-i})$ in norm, by the symbol bounds, (X6) and
$$
   \partial K_k=K_k(\partial G_{\nu,k})K_k,\qquad
                    G_{\nu,k}(p)=G_\nu(p+k).
$$
All these derivatives exist in operator norm by uniform smoothness of the multipliers at fixed parameters and bounded invertibility. The formula follows from the difference identity in (X7), with the same material. Below we need more than these smoothness bounds.

For a unit Fourier basis vector $v_k$ in the low space and any unit Fourier basis vector $v_p$ with $p\ne k$,
$$
               \mathbb E|\langle v_p,K v_k\rangle|^2
                       \lesssim \delta^2\ell^3 L^{-3}.                \tag{V6}
$$
Indeed the mean is zero. The scalar second moment about the mean is bounded by the sum of expected squared changes on replacing each input by its independent copy, by the conditional expectation martingale in the order of inputs and Jensen on its differences. For the change at $j$, (X7) bounds the squared change by
$C\delta^2\|1_{D_j}Uv_k\|^2\|1_{D_j}Uv_p\|^2$
using the **original** configuration. One local factor costs $C\ell^3 L^{-3}$ by (X11), the others sum to at most a constant by bounded overlap and (X6), regardless of $p$. On failure of the local event the same sum costs at most a constant, multiplied by its negligible probability. This proves (V6).

We claim for $|k|\le H_* f$
$$
     \|\nabla_k^2 J(k)\|\lesssim \delta^2\ell^3,\qquad
     \|J(k)-j_0 I\|+ f\|\nabla_k J(k)\|\le C\gamma,
     \qquad \gamma=\delta^2 f^2\ell^3 .                               \tag{V7}
$$
For the first bound let $v_0$ denote any unit constant Fourier mode. The second derivative consists of a term with $K_k(\partial^2 G_{\nu,k})K_k$ and two with $K_k(\partial G_{\nu,k})K_k(\partial G_{\nu,k})K_k$. The second symbol derivatives and squares of first derivatives are bounded by $C(f+|p|)^{-2}$ and vanish at $p=0$ here. Hence, by Cauchy–Schwarz and $\|K_k\|\le 2\delta$, it suffices to bound
$$
          \mathbb E\sum_{p\ne0}
           (f+|p|)^{-2}|\widehat{K_k v_0}(p)|^2
                      \lesssim \delta^2\ell^3 .
$$
First use a nearest grid shift $k'$ instead of $k$. For $0<|p|\le1$ apply (V6) to the corresponding off-diagonal entries, and sum using $L^{-3}\sum_{0<|p|\le1}|p|^{-2}\le C$, by integer shells. Outside, use the norm bound on $K_{k'}$. The change to $K_k$ costs squared error $O(\delta^4/(L^2 f^4))$ in this weighted sum by the uniform first derivative bound on $G_{\nu,k}$ and the difference identity. This is smaller than the required bound. The second estimate of (V7) follows by integration, since the first derivative at zero vanishes. In particular $\gamma=O(N^{-2}\ell^3)$ and $\gamma^2/r=\delta^2 f\ell^6=o(1)$. These estimates use the restriction $f\le F_*$.

## 3. Cancellation in the deterministic kernel

Here and for the rest of this proof first allow $r\le\eta\le1$. We prove
$$
                         \sup_{x,y}\|R_0(x,y)\|\le C f^3.            \tag{V8}
$$
Away from the annulus $1/2\le |k|/\nu\le 3\sqrt M$ the inverse is bounded by a constant, by (X9) and its proof. Insert a smooth radial cutoff one on this annulus and supported in $1/3<|k|/\nu<4\sqrt M$, where $a=1$. The part outside the cutoff costs $O(f^3)$ by the elementary momentum count. For the cutoff part replace the Fourier sum by an integral as follows.

Write $g(k)$ for the smooth cutoff times $R_0(k)$ in the extension of Section 2. On each frequency cube of side $1/L$ replace $g$ by its center value. The $L^1$ error is $O(f^3/(Lf\eta))$. Indeed the first derivative on the cube is bounded by
$C/(f(d_{\rm center}+\eta)^2)$
since $D$ is $C/f$-Lipschitz there and $1/(Lf)\ll\eta$. Here $d_{\rm center}$ uses the cube center. The sum bound needed is
$$
           L^{-3}\sum_{k\in\mathcal H}(d(k)+\eta)^{-2}
                     \lesssim f^3/\eta,                              \tag{V9}
$$
by (X9) and dyadic summation. Integrating the plane wave over each cube about the center gives the Fourier sum times the product of three factors $\sin(\pi z_j/L)/(\pi z_j/L)$, with $z=x-y$ chosen so $|z_j|\le L/2$. Each factor is at least $2/\pi$. It therefore suffices to bound the oscillatory integral, uniformly in the displacement.

Use polar variables $k=\nu s\omega$, $|\omega|=1$, and take the longitudinal line and the orthogonal two-plane at this **fixed** direction. The Jacobian and phase contribute $\nu^3s^2$ and $\exp(i t s)$, with arbitrary real $t$. We prove a constant bound on each radial integral after removing $\nu^3$. Put $n_0=\sqrt{1+j_0}$. Compress $J(\nu s\omega)$ to the two-plane as $J_T(s)$. In the decomposition into line and plane, the line block of $D-i\eta$ is $-1-J_{LL}(s)-i\eta$, with inverse of norm at most one. The off-diagonal entries cost $O(\gamma)$ by (V7). Let $T(s)$ be the inverse of the resulting Schur complement on the plane, and set
$$
             T_0(s)=\big((s^2-1-i\eta)I_2-J_T(n_0)\big)^{-1}.
$$
The inverse block $T(s)$ is the transverse compression of $R_0$. Its norm integrates to at most $C(1+|\log\eta|)$ and the squared norm to at most $C/\eta$ on this radial interval. Indeed the two upper eigenvalues of $D$ are strictly increasing there with increments bounded below by $c$ times the increase of $s$. The proof of (X9) applies with the direction fixed. On $s\ge1/3$ their plane projections still have squared length at least $3/4$ on their joint two-space by (V7) and separation of $s^2$ from zero. The change in $J$ is $O(\gamma)$ times the change in $s$. The remaining eigenvalue stays $\le-1$. This proves the integral bounds by summing level sets. The same bounds for $T_0$ follow by diagonalizing its constant Hermitian matrix.

The line and mixed blocks of $R_0$ therefore have bounded integrals of their norms, using the block inversion formulas with at most one $T(s)$ factor and at least one $O(\gamma)$ in the terms involving it. The plane-block replacement by $T_0$ costs at most
$$
 C\int \|T(s)\|\|T_0(s)\|
             \big(\gamma|s-n_0|+\gamma^2\big)\,ds
       \lesssim \gamma(1+|\log\eta|)+\gamma^2/\eta .
$$
Here the two errors in the Schur complement come from (V7) and the mixed block product. Use
$|s-n_0|\|T_0(s)\|\le C(1+\gamma\|T_0(s)\|)$
by the locations of its two real zero-detuning radii, then Cauchy–Schwarz. This replacement is bounded uniformly, even for coincident radii.

It remains to integrate the two diagonal entries after the constant unitary diagonalization. Each has the form
$$
                   \int e^{its}\psi(s)/(s^2-u^2-i\eta)\,ds
$$
with $1\le u\le\sqrt{1+2\delta}$ and $\psi$ a fixed smooth weight supported away from zero on the positive side. For a direct uniform bound take the root $\zeta=\sqrt{u^2+i\eta}$ with positive real and imaginary parts. Absorb $(s+\zeta)^{-1}$ in the weight, which stays uniformly bounded in $C^1$. Translate by $\operatorname{Re}\zeta$ and integrate on a fixed symmetric interval containing every translated support. Subtract the value of the weight at zero, which leaves an absolutely bounded integral. In the constant term the imaginary part of the pole kernel is integrable with integral $\le\pi$. For the odd part $x/(x^2+v^2)$, $v=\operatorname{Im}\zeta$, only the sine contributes. For $t\ne0$ the region $|x|\le1/|t|$ costs at most two by $|\sin(tx)|\le |tx|$. On the rest, integrate by parts using the sine primitive bounded by $1/|t|$. On each side the weight has supremum $\le|t|$ and variation at most twice this, by splitting at its extremum. This proves the uniform bound also for the odd part. Angular integration and the grid comparison prove (V8).


## 4. A fourth-power estimate on the low space

We need a gain of some fixed power of $N$ over a crude bound. For all $u\in\mathcal H$ we claim
$$
       \|u\|_{L^4}^4
         \lesssim f^3 \tau^{-1} N^{-1/4}\ell\
                    \|w^{-1/2}u\|_2^4.                             \tag{V10}
$$
Here all spatial norms are ordinary Lebesgue norms on the torus of side $L$. It suffices to work component by component. Split the Fourier expansion at $d(k)=s_0=N^{-1/4}$. For the part with $d>s_0$, the squared sup norm is bounded by $C f^3\ell\|w^{-1/2}u\|_2^2$ by (X10) and Cauchy–Schwarz. Multiply by the squared $L^2$ bound $s_0^{-1}\|w^{-1/2}u\|_2^2$ to obtain (V10), since $\tau\le s_0^2$ eventually.

For the low-detuning part split into the six sectors of (X9). Work on a single sector $\Omega$ intersected with $d\le s_0$. There $||k|-n_0\nu|\le C f s_0$ by (V7). Use Parseval on the **square** of the scalar field in this sector. Thus $p=k+k'$ for the two frequencies, each having the same sign of its dominant coordinate. In particular $|p|\gtrsim f$ and $|p|\lesssim f$ whenever the sum is nonempty. We have
$$
 \begin{split}
 &L^{-3}\sum_{k\in\Omega,\ p-k\in\Omega} w(k)w(p-k)
      \lesssim f^3 s_0\ell/\tau .                                    \tag{V11}
 \end{split}
$$
To see this, the two radial bounds give
$|2p\cdot k-|p|^2|\le C f^2 s_0$.
The number of possible grid **lines** parallel to the dominant axis is at most $C(Lf)^2 s_0$. Here are details of the geometry. Divide momenta by $f$. The scaled points are within $C s_0$ of a sphere of radius comparable to one, in a strip about a plane of width $C s_0$, and the absolute dominant coordinate is bounded below by a positive constant. Project onto the other two coordinates. Place disjoint squares of side $1/(Lf)$ at the projected grid points. All these squares lift onto the same signed graph of the sphere with bounded first derivatives, for large $N$, since the dominant coordinate there stays away from zero. The lifted points are within $C' s_0$ of the same plane by the graph bound and $1/(Lf)\ll s_0$. The area of such a spherical strip is $O(s_0)$ by polar integration about its normal, including a strip at a pole. Its projection does not increase area. This proves the line count. On each line (X9) bounds the sum of $w(k)$ by $C Lf\ell$, and $w(p-k)\le1/\tau$. This proves (V11).

For fixed $p$ in the Fourier convolution apply Cauchy–Schwarz with weights $w(k)w(p-k)$, including $L^{-3}$ for the squared convolution normalization. The other factor summed over $p$ is precisely the square of $\sum_{k\in\Omega}|\widehat u(k)|^2/w(k)$. Thus (V11) proves (V10) on that sector. Summing the bounded number of $L^4$ norms proves the claim. This argument needs no differentiable choice of eigenvectors.

## 5. Kernel concentration

Let $F_x$ be the low-space representative of evaluation at $x$ in any one of the three components, so $\langle F_x,u\rangle=u_i(x)$ using the inner product linear in its second argument. Its Fourier coefficients have norm $L^{-3/2}$ at each momentum. In particular $\|F_x\|\lesssim f^{3/2}$. On (V3), for all $r\le\eta\le1$,
$$
   \|w^{-1/2} R w^{-1/2}\|\lesssim \ell^2,\qquad
   \|w^{-1/2}R F_y\|^2\lesssim f^3\ell^5,\qquad
   \sup_{x,y}\|R(x,y)\|\lesssim f^3\ell^3 .                          \tag{V12}
$$
For $\eta\ge\tau$, the first bound holds even with a constant, by inverting $w^{1/2}(D-V-i\eta)w^{1/2}$ using the bound $(d+\tau)/\sqrt{d^2+\eta^2}\le\sqrt2$ for the free inverse and (V3). For $\eta<\tau$ write $R_\tau$ for the inverse at $\tau$, $z=i(\eta-\tau)$, and use
$R=R_\tau+zR_\tau^2+z^2 R_\tau R R_\tau$.
Here $\|R\|\le1/\eta$ and $\|w\|\le1/\tau$, so the extra factors cost $O(1+\tau/\eta)$. This gives the first bound, and the rest follow by $\|w^{1/2}F_x\|^2\lesssim f^3\ell$ from (X10). These estimates hold also for $R^*$.

Define $a_j(Y)=\|1_{D_j}U\sqrt a\,Y\|$ for a low vector $Y$. By (V4), Jensen with the integrable weight, and $m_j\lesssim\ell^3$,
$$
 \sum_j a_j(R F_y)^4
   \lesssim \ell^6\|R F_y\|_{L^4}^4
   \lesssim f^9\tau^{-1}N^{-1/4}\ell^{17}.                          \tag{V13}
$$
The sum over all periodically repeated unit cells of $H_f(x-z_j)$ is uniformly bounded for $0<f\le F_*$ by spatial shells. The second bound uses (V10) and (V12). Again it holds for the adjoint.

For each fixed $\nu,\eta$ as above put
$$
             P_*=\sup_{x,y}\|\bar R(x,y)\|/f^3 .
$$
We will use the following consequence of (V13),
$$
 \Pr\left\{\sup_{x,y}\|R(x,y)-\bar R(x,y)\|> f^3\right\}
                          \le N^{-100}.                             \tag{V14}
$$
The probability statement does not need a prior bound on $P_*$.

For proof let primes denote resampling the $j$-th independent cell. On the joint good event (V3) for the two configurations,
$$
 \begin{aligned}
 |\langle F_x,(R-R') F_y\rangle|
 &\le \delta\, a_j(R^* F_x)\ a_j'(R' F_y),\\
 a_j'(R' F_y)&\lesssim a_j(R F_y).
 \end{aligned}                                                      \tag{V15}
$$
For the first line use $R-R'=R(V-V')R'$ and (X7) in the orientation $K-K'=U^*(B-B')U'$. For the second, start with $U'\sqrt a R F_y$, whose local norm costs at most $C a_j(R F_y)$ by (X7). The change from $R$ to $R'$ here has norm bounded locally by
$$
 \|1_{D_j}U'\sqrt a R'\sqrt a\,U'^*1_{D_j}\|\ \delta\, a_j(R F_y)
        \lesssim m'_j f^3\ell^3\delta\, a_j(R F_y)
$$
using the opposite resolvent identity and (V5), (V12). The extra factor stays bounded, since $\delta f^3\ell^6=o(1)$. This proves (V15).

Here are moment details to control bad events under resampling. Apply (X19) for each real or imaginary part of the entry, as a one-dimensional Hermitian matrix. Take the fixed integer $p=10000$, and choose $B_*=10^7$ in (V3) throughout. The proxy in (X19) is half the sum of conditional expected squared changes given the original data. The part with both good is at most
$$
      C\delta^2 f^9\tau^{-1}N^{-1/4}\ell^{17}
                         \le C f^6 N^{-1/5}
$$
for large $N$, by (V13)–(V15), Cauchy–Schwarz in $j$ and $\tau=K_0 r\ell^2$. For the other part use $C f^3/\eta$ for each entry everywhere. By conditional Jensen and the triangle inequality the $L^p$ norm in probability of this part is at most
$$
       C L^3 f^6\eta^{-2}(2 N^{-B_*})^{1/p}
                               \le C f^6 N^{-100}.
$$
Thus the centered entry has $L^{2p}$ norm $\le C_p f^3 N^{-1/10}$. The constants are fixed. The derivative of any entry of the kernel in either position is at most $C f^4/\eta$ deterministically, by the Fourier coefficients of $F_x$ and $\|R\|\le1/\eta$. Use a position grid of mesh at most $N^{-8}$ with $\le C N^{108}$ pairs of points. The cost of moving to it is $o(f^3)$ since $f\le F_*$ and $\eta\gtrsim N^{-5}$. Markov with threshold $f^3/20$, summing over entries, real and imaginary parts and grid pairs, proves (V14).


## 6. Estimating the covariance

Use an independent copy of the input vector $X$. Let $X^{(j)}$ replace one coordinate, $X^{[j]}$ the first $j$ coordinates, with $X^{[0]}=X$. For any bounded Hilbert-valued functions $F,G$,
$$
 \mathbb E\langle F-\mathbb E F,G\rangle
   =\tfrac12\sum_j\mathbb E
      \langle F(X)-F(X^{(j)}),\,G(X^{[j-1]})-G(X^{[j]})\rangle .     \tag{V16}
$$
Indeed subtract the independent endpoint and telescope $G$. Swapping original and copy at the $j$-th coordinate reverses the sign of the $j$-th difference in $G$, so one can antisymmetrize $F$ in that coordinate.

Take two unit vectors $v_1,v_2$ at the same single Fourier mode $k$, with arbitrary polarizations. Apply (V16) to $F=Vv_1$, $G=Rv_2$, and denote the configurations on the right by $X,X',Y,Y'$ in the given order. In particular both pairs differ in the same cell. All four configurations have the original marginal law. Abbreviate $a_j^X(v)=\|1_{D_j}U_X\sqrt a\,v\|$, and similarly at the other configurations. We claim
$$
 \left|\mathbb E\langle V v_1,R v_2\rangle\right|
 \le C r(1+P_*)\left(\frac{\|\operatorname{Im}\bar R(k)\|}{\eta}\right)^{1/2}
            + C N^{-60}.                                           \tag{V17}
$$

Use the good events of (V3) for the four configurations and (V14) for $Y$. In the $j$-th term write
$$
 \begin{split}
     (V_X-V_{X'})v_1
       &=\sqrt a\, U_{X'}^*(B_X-B_{X'})U_X\sqrt a\,v_1,\\
     (R_Y-R_{Y'})v_2
       &=R_Y\sqrt a\, U_Y^*(B_Y-B_{Y'})U_{Y'}\sqrt a\, R_{Y'}v_2 .
 \end{split}
$$
Both coefficient changes are supported in $D_j$. Thus (V5) on the middle product, with $S=R_Y$ and the two outside operators from $X',Y$, bounds the magnitude of the inner product by
$$
 C\delta^2 f^3(1+P_*)\sqrt{m_j^{X'}m_j^Y}\ a_j^X(v_1)\ a_j^{Y'}(R_{Y'}v_2).
$$
For configurations failing one of these events, use the trivial bound $C/\eta$ on the inner product. After summing over $L^3$ coordinates the corresponding contribution in expectation is $\le C N^{-60}$, by (V14) and $r\gtrsim N^{-5}$.

For the first three factors after $1+P_*$ use $a_j^X(v_1)\le C\sqrt{m_j^X}L^{-3/2}$ by (V4). The expectation of $m_j^X m_j^{X'}m_j^Y$ is bounded by Hölder and the uniform third moments. Thus the square sum integrated over good events of the combined factor $\sqrt{m_j^{X'}m_j^Y}\, a_j^X(v_1)$ is bounded by a constant. For the remaining factor
$$
 \begin{aligned}
  \sum_j\mathbb E\,a_j^{Y'}(R_{Y'}v_2)^2
   &=\sum_j\mathbb E\,a_j^X(R_X v_2)^2
     \ \lesssim\ \mathbb E\|R_X v_2\|^2
      = \eta^{-1}\langle v_2,\operatorname{Im}\bar R\,v_2\rangle .
 \end{aligned}
$$
This uses identical marginals for each $j$, bounded overlap, (X6) and the exact identity $\operatorname{Im}R=(R-R^*)/(2i)=\eta R^*R$. The Fourier convention identifies the last matrix element with one for the $k$ block. Cauchy–Schwarz over probability and $j$ proves (V17). No replacement is assumed independent of the local environment in a term of (V16).

## 7. Continuation in the imaginary part

Use $\bar R=R_0+R_0\mathbb E[V R]$, so for $u=d(k)+\eta$ and $X_k=\|\bar R(k)-R_0(k)\|$,
$$
 X_k \le C u^{-1}
          \left(r(1+P_*)\sqrt{2/u^2+X_k/\eta}
                       +N^{-60}\right).
$$
Indeed $\|R_0(k)\|\le\sqrt2/u$ and $\|\operatorname{Im} R_0(k)\|\le 2\eta/u^2$, and (V17) is uniform in polarizations. Split the square root and absorb $X_k/2$ using the inequality $ab\le(a^2+b^2)/2$. Since $u$ is bounded and $r\gtrsim N^{-5}$ this gives
$$
     X_k\le C\,\frac{r(1+P_*)}{u^2}
                        \left(1+\frac{r(1+P_*)}{\eta}\right).         \tag{V18}
$$
The mean is a multiplier. Sum the norm differences in (V18) with normalization $L^{-3}$ and apply (V8)–(V9). The result is
$$
       P_*\le C_0+C_2\frac{r(1+P_*)}{\eta}
                         \left(1+\frac{r(1+P_*)}{\eta}\right).
$$
Take $C_0\ge1$ large enough also to dominate $P_*$ at $\eta=1$ by the elementary dimension and operator norm bounds. This function of $\eta$ is continuous on $[r,1]$ by the resolvent identity and finite dimension. For sufficiently large fixed $K_1$, the displayed inequality is impossible at $P_*=2 C_0$ if $\eta\ge K_1 r$. Starting from one and decreasing $\eta$ gives $P_*\le 2 C_0$ down to $K_1 r$. Substitution in (V18) proves (V2).

**Limits.** The proof gives a bound on the averaged response and on fluctuations of its spatial kernel at finite resolution. The regularization here is of a reduced equation at fixed real frequency. Taking $\eta$ to zero at fixed disorder and frequency has not been justified.

