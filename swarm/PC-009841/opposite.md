# A stable central spin expansion can have an exponentially divergent far tail

**Proved analytically.** This is a counterexample to using a second moment against a **fresh** Haar orientation after centering the full likelihood. It holds at fixed positive $\alpha,r$ with $\beta>1$ and exactly the empirical field law of [recenter.md](recenter.md). The moment has negative log rate near zero spin fraction but positive log rate at maximal spin. It is a restriction on that calculation. Methods exploiting dependence between the field and the actual circuit remain possible.

## 1. The moment being tested

Use the product $\nu$ of (1) in recenter.md for any deterministic sequence of amplitudes and labels with the empirical limit there, and $x$ from (4) there. Let $\Pi_n$ select total number $n$, even with $n/m\to x$. Put
\[
        p_n=\operatorname{tr}\nu\Pi_n,\qquad
        M_n=\Pi_n\nu\Pi_n/p_n,\qquad
        L(V)=D_n(m)\operatorname{tr}M_n V I_n V^\dagger .
\]
Here $I_n$ is the pure sector of the $k=\lceil\alpha m\rceil$ equally squeezed inputs as in [twocopy.md](twocopy.md), and $V$ an independent Haar unitary acting in that sector. This is the fixed-sector zero-source experiment with the centered detector. It has mean one. Take $p_n=e^{-o(m)}$. Such even numbers exist since the total has mean $mx+o(m)$ by (7) of recenter.md, variance $O(m)$ by the uniform one-site moment bound, and even mass tending to $1/2$. Indeed a positive fraction of sites have positive probabilities bounded below on both zero and one. For a nonzero clicked amplitude, the one-mode state (2) there is strictly positive on each finite number subspace. The rank-one subtraction saturates positivity with kernel precisely the coherent line at amplitude $\mu_i+(\mu_{0i}-\mu_i)/a\ne0$, by applying the displaced thermal inverse to the subtracted coherent vector. This follows by the geometric weights and equality in Cauchy–Schwarz. Compact intervals of positive field magnitudes with nonempty interior have positive clicked mass. The product of parity biases therefore decays exponentially, proving the assertion by number concentration and counting.

Use $p_I(J),p_F(J),p_M(J)$ as in (2) of twocopy.md with $M_n$ the measurement. In particular
\[
                     \mathbb E L^2=\sum_{J=0}^n R_J,\qquad
                           R_J=p_I(J)p_M(J)/p_F(J).               \tag{1}
\]
We prove both of the following.
* For each fixed $\beta>1$ there are $c,c_1>0$ such that
\[
       \limsup_{m\to\infty}m^{-1}\log R_J\le -c_1 y^2
                              \quad(J/m\to y,\ 0<y<c).            \tag{2}
\]
* There are fixed parameters in this same region with
\[
                            \lim m^{-1}\log R_n>0 .               \tag{3}
\]
Section 4 gives the first positive coefficient explicitly.

For (2) use the color generator $H_\theta=(e^{i\theta}a_1^\dagger a_2+e^{-i\theta}a_2^\dagger a_1)/2$ on each site. The trace of $M_n^{\otimes2}$ against the product of $e^{\sigma H_0}$ for real $\sigma\ge0$ is $\sum_J p_M(J)P_J(\cosh\sigma)$, with the Legendre formula of twocopy.md. It is bounded by $p_n^{-2}$ times
\[
                  \max_\theta\prod_i\operatorname{tr}
                            \nu_i^{\otimes2}e^{\sigma H_\theta}.
\]
Dephase both color totals in $\nu^{\otimes2}$ by integration. Each sector's trace against the positive test is nonnegative, and commuting the phases to the test only changes $\theta$. The one-site log trace has zero linear coefficient by centering, and quadratic coefficient at most $(n_i+n_i^2+|b_i|^2)/4$ by the variance in Section 3 of recenter.md. The cubic remainder is uniform at small $\sigma$ by the exponential moment of (2) there and $\|H_\theta\|\le N_{\rm site}/2$ on a given site total. A uniform small exponential moment follows by integrating the displaced thermal component with its bounded displacement. Use (3) of twocopy.md at $\sigma=2y/C_+$. Thus the measurement has upper log rate $-y^2/C_++O(y^3)$. The input-to-flat ratio has upper log rate $(1/B_0-1/(2A_0))y^2+O(y^4)$ by (5) there with density $x$. Now use (8) of recenter.md.

## 2. The exact maximal-spin rate

Write $|w\rangle$ for an unnormalized coherent vector, and $G$ for a standard circular complex Gaussian. Put
\[
     H_\sigma(E)=\mathbb E_G\left[
             \langle\sqrt{E/2}\,G|\sigma|\sqrt{E/2}\,G\rangle^2\right],
                      \qquad H(E)=\mathbb E\log H_{\nu_i}(E)      \tag{4}
\]
for a one-mode state $\sigma$ in the first formula and the target scalar field and bit law in the second. For vacuum the first function is one. We use sufficiently small fixed $u$ and $E\in[6/5,3/2]$ with a neighborhood. Suppose $\partial_{\log E}H(E)=2x$ has an interior solution $E_0$. We show
\[
 \begin{split}
     \lim m^{-1}\log R_n
          &= H(E_0)-2x\log E_0+I_1(x)-\tfrac12 I_\alpha(x),\\
    I_b(y)&=2D(b,x)-D(b,x+y)-D(b,x-y),\\
    D(b,v)&=(b+v)\log(b+v)-b\log b-v\log v . 
 \end{split}                                                       \tag{5}
\]
On two normalized number polynomials the maximal-spin spatial projection multiplies the polynomials with factor $\binom{2n}n^{-1/2}$ by testing coherent powers. Thus for $G_j=(k/2)_j/j!$,
\[
                    p_I(n)=\frac{\binom n{n/2}^2G_n}
                                        {\binom{2n}nG_{n/2}^2}.
\]
Stirling gives exactly the required input rate, and the flat rate follows from (2) of twocopy.md.

In (4) take four independent phases in the two bra and two ket arguments, multiplying the two resulting matrix elements. Use the same four phases at all sites, with independent $G$ at each site. Extract the coefficient of $n$ in each of the four powers (negative frequencies for bras). In the product it is
\[
                  (E/2)^{2n}\binom{2n}n p_n^2 p_M(n).            \tag{6}
\]
Indeed the Gaussian moment of the $2n$th tensor power against its adjoint is $(2n)!$ times the symmetric projection, and the two coherent coefficients on each side contribute a denominator $n!$. The factor $\binom{2n}n/2^{2n}$ is only polynomial.

For completeness we justify a saddle giving a matching lower bound in (6). One common phase drops out. The modulus of the site transform is bounded by the aligned value by Cauchy–Schwarz on each positive-operator matrix element and Hölder on the four diagonal kernels. On a fixed positive fraction of sites the ratio is at most $1-c\|\theta\|^2$ for the three remaining principal phases. To see this, choose a compact interval of positive field magnitudes on which the clicked one-site $01$ matrix element is nonzero. Indeed up to conjugation it is $\mu_{0i}R_i[t^2 e^{-t|\mu_i|^2}-e^{-|\mu_{0i}|^2}]/(1-R_i)$, nonzero at sufficiently large finite magnitudes. The diagonal coherent kernel has a nonzero first angular harmonic by its Taylor series at zero. On a small annulus in the test coordinate it is positive and smooth, since the kernel line in Section 1 has amplitude bounded away from zero there (choose the annulus closer to zero). Its rotations have pairwise integrated squared differences bounded below by a constant times squared principal phase differences. Near zero difference this follows by nonzero angular derivative, and at larger differences by compactness and the first harmonic. The arithmetic-geometric mean gap of the four squared diagonal kernels controls these squared differences on the annulus, by uniform upper and lower bounds and the quadratic gap near equality. Indeed the absolute product of the two matrix elements is at most the geometric mean of the four squared kernels by Cauchy–Schwarz. Integration proves the stated uniform modulus drop.

All fixed derivatives near alignment are bounded uniformly at fixed small $u$. A one-mode exponential moment with base larger than $4$ bounds diagonal coherent kernels by a constant times $e^{|w|^2/4}$ by the coherent series and Cauchy–Schwarz. A larger base also permits differentiation. Use sufficiently small $u$ for this bound. Aligned integrals are bounded away from zero since the uniform mean number bound puts a fixed positive probability on a bounded set of numbers, so integration of the diagonal kernel and Jensen suffice. Thus empirical means of the logs and their derivatives converge locally uniformly to their scalar expectations. After rotating each site's field to the real axis its number matrix has real entries. By conjugation and color exchange the four phase derivatives at alignment, divided by $i=\sqrt{-1}$ and reversing signs for the bras, each equal half the log-$E$ derivative. The two ket powers sum to the two bra powers by invariance in $G$. The phase Hessian is real by conjugation and uniformly negative definite in the three angles after dividing by $m$. Analytically continuing the phase that rotates both kets together gives strict positivity of the log-$E$ second derivative. Choose $E_m\to E_0$ to enforce the empirical derivative $2n/m$ exactly using this positivity. Fourier inversion at this radius has zero first phase derivative including the coefficient factors. Taylor within $\log m/\sqrt m$ gives a positive Gaussian integral times $1+o(1)$ with log remainder $O(\log^3m/\sqrt m)$. Outside use the strict modulus estimate. Consequently (6) has log rate $H(E_0)$, proving (5).


## 3. A family of fixed parameters

Use two small positive constants $c,u$ in this construction. Take
\[
  \ell=c u,\quad t=(1+u)^{-1},\quad
     \rho=(1+u)(1+\ell)-1,\quad
     z=\mathbb E\frac{Tt e^{-T}}{1-t e^{-T}},\quad T=\ell Y,
\]
where $Y$ is unit exponential. Set
\[
 X_u=1-z,\quad x=u X_u,\quad
  B=\frac{X_u^2(1+u)^2}{(1+x)^2},\quad
       w=\frac{B-x/\rho}{1-x/\rho},\qquad \alpha=x(1-w)/w.        \tag{7}
\]
This gives (5) of recenter.md and $w=x/(x+\alpha)$. First take $c$ small fixed, then $u$ sufficiently small depending on $c$. We use $u\downarrow0$ simply to establish a strict inequality on an open set of fixed parameters.

Indeed with $W=cY$ we have
\[
      X_u\to X=\mathbb E\frac1{1+W}
                 =1-c+2c^2+O(c^3),\qquad
      w\to w_0=\frac{X^2-X/(1+c)}{1-X/(1+c)}
                          =c/2+O(c^2).
\]
Use dominated convergence for $T/(e^T/t-1)$ and the finite expansion of the reciprocal with remainder bounded by $W^3$. Thus $0<w<1$, $0<\alpha<1$ and $\alpha(3+\rho)<2$ for the stated choices, since $\alpha$ is of order $u$ at fixed $c$. Choose $s=\rho/\alpha$ and positive squeezing accordingly. Then $q=\ell/(1+\ell)$ is strictly between zero and $p$. By (7), the scalar equation (5) of recenter.md, and the positive-root uniqueness in optimal.md applied at $f=1$, we are precisely at the field parameters (4) of recenter.md.

For a click, as $u\downarrow0$ at fixed $W$ the one-site state tends to the pure state
\[
               D_{-v}\frac{|1\rangle+\sqrt W\,|0\rangle}{\sqrt{1+W}},
                               \qquad v=\frac{\sqrt W}{1+W},     \tag{8}
\]
after rotating the field to the real axis. To see this displace back by $\mu_i$ in (2) of recenter.md. The subtracted normalized coherent amplitude in that frame is $-\sqrt{uT}=-u\sqrt W$, its weight is $1-u(1+W)+O_W(u^2)$, and the thermal state has first two probabilities $1-u+O(u^2)$ and $u+O(u^2)$. Expanding gives the projector in (8) before its displacement. Also $\mu_i\to-v$. These estimates give trace-norm convergence for fixed $W$, by the coherent series and geometric tail.

The convergence can be used inside (4) through two derivatives on the indicated compact radius interval, **uniformly after bounding the integrands**. Here are details as the subtraction denominator tends to zero. For any fixed $D_1>4$, the exponential moment at $D_1$ is uniformly bounded at clicks once $u$ is small, including all $T\ge0$. For $T\le1$ one has $1-R\asymp u+T$, $|\mu_i|,|\mu_{0i}|\le C$ and $|\mu_i-\mu_{0i}|=\sqrt{uT}$. The thermal displacement moment equals
\[
           [1-u(D_1-1)]^{-1}
             \exp[(D_1-1)|\mu_i|^2/(1-u(D_1-1))],
\]
by a Gaussian integral. Its difference from the subtracted term $R\exp[(D_1-1)|\mu_{0i}|^2]$ is $O(u+T)$ by the same bounds. Divide by $1-R$. For $T>1$ the thermal term alone suffices by positivity and bounded $\mu_i$. This proves the asserted uniform moment and hence the uniform coherent-kernel bounds of Section 2 (one can take $D_1$ larger for derivatives). Since $(1-R)/u\le1+W$ and a vacuum contributes zero to $H$, dominated convergence gives
\[
       H(E)/u\ \to\
               \mathbb E(1+W)\log H_*(E,W)                       \tag{9}
\]
through two derivatives. In (9) $H_*$ uses (8).

For this state a coherent kernel factor before taking the absolute square is
\[
            e^{-v^2/2-v\bar z}(\bar z+v+\sqrt W)/\sqrt{1+W}.
\]
Shift the integration variable in (4) by its tilted mean $-Ev$ to get the explicit answer
\[
 H_*(E,W)=
       \frac{e^{2(E-1)v^2}}{(1+W)^2}
             \left(\tfrac12 E^2+2E b^2+b^4\right),\qquad
                    b=\sqrt W+(1-E)v .                          \tag{10}
\]

## 4. Opposite signs

Use $u\downarrow0$ first and then $c\downarrow0$. Uniformly around the interval of Section 2, with two log-$E$ derivatives,
\[
 \begin{split}
  \lim_{u\downarrow0}\frac{H(E)-2x\log E}{u}
     &=-\log 2+c[4\log E-\log2+6E+16/E-20]+O(c^2).              \tag{11}
 \end{split}
\]
Indeed at zero $W$ the log of (10) is $2\log E-\log2$, and its first $W$ derivative there is $6E+16/E-20$. Differentiate the formula directly using $v^2=W/(1+W)^2$, $b^2=W(1+(1-E)/(1+W))^2$. The Taylor error in $(1+W)\log H_*$ is bounded by $C W^2$ also for $W\ge1$ by (10), including the two radius derivatives. Now use (9) and $X=1-c+O(c^2)$.

The order-$c$ expression in (11) has a strict minimum at $E=4/3$ with positive second derivative, by $4+6E-16/E=0$ in log coordinates. Hence for sufficiently small positive $c$ an interior critical point exists at $4/3+O(c)$ in the limit in (11). The two-derivative convergence in (9) gives an interior solution $E_0$ of Section 2 converging to this point as $u\downarrow0$. At $4/3$ the term $6E+16/E-20$ vanishes.

Finally, writing $h(w)=(1+w)\log(1+w)+(1-w)\log(1-w)$, the input and dimension part of (5) has limit
\[
         \lim_{u\downarrow0}\frac{I_1(x)-I_\alpha(x)/2}{u}
          =X\left[\log2+\frac{h(w_0)}{2w_0}\right]
          =\log2+c(1/4-\log2)+O(c^2).
\]
This follows by direct substitution in $I_b$, using $x/(\alpha+x)=w$ and $x/(1+x)\to0$. Combining with (11) yields
\[
     \lim_{c\downarrow0}\lim_{u\downarrow0}
        \frac{\lim_{m\to\infty}m^{-1}\log R_n}{uc}
          =4\log(4/3)-2\log2+\tfrac14>0 .                        \tag{12}
\]
The sign follows from $\log(9/8)<1/8$. This proves (3) for all small enough $c$ and all sufficiently small positive $u$ depending on $c$, with no numerical input.

A second moment can be dominated by rare events. Equation (12) refutes a bounded second-moment argument for the stated independent-rotation model, even with exact centering, and identifies which spin can break it. An estimator using additional spectral conditioning or the dependence on the actual field might avoid the obstruction. Nothing here implies TV separation from all estimates using centered states.

