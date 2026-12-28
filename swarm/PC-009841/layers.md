# How much information survives each spectral reduction?

**Proved analytically.** This file identifies three exact rates. In particular the leading direction of the clicked subspace captures the fourth-order onset of the orientation signal, but misses a strictly positive rate with a **fifth-order onset**. All three rates concern true click strings. The lower-order expansions in Section 5 are of limiting rates after taking the large-size limit. The separate simultaneous limits at the first two scales are in [window.md](window.md) and [crossover.md](crossover.md).

## 1. Information kept by the subspace and by one direction

Use $0<f\le1$ and the actual measured prefix. The following results include the entire mask by setting $f=1$. Use $\rho=\alpha\sinh^2 r$, $d=1/(1+\rho)$, $p=1-d$, $\beta$ as in [entropy.md](entropy.md). Write $c=fp,\ e=1-f$. The reference has independent Haar circuit and Haar-mean string. Coarsen the circuit at the reported string by forgetting the basis inside the clicked rows, retaining the subspace and all other rows. For a second experiment also keep the top Takagi direction **in the clicked coordinates**, normalized to unit length there. It is obtained from $W^{1/2}RR^tW^{1/2}$ with $W=P_C+wP_B$, $w=\rho(2+\rho)/(1+\rho)^2$ and the notation of [prediction.md](prediction.md). At $f=1$ use $B=\varnothing$. The sign can be selected before applying the clicked frame, or kept only up to sign. Use an equivariant choice before applying the frame in exceptional cases as in orientation.md. The laws below are relative entropies of the **joint coarsened experiments**. No normalization at each circuit is implied.

Let $K,\phi$ be (1) of entropy.md and $z(q)$ the inverse of $q=1-\exp(-K'(z))$. Define
\[
 \begin{split}
 U(q)&=-\log(1-q),\quad H(q)=K(z(q))-z(q)U(q),\\
 \phi_L(q)&=-d\log(1-q)-p\log(1+q/\rho),\qquad
 \psi(q)=\phi(U(q))-\phi_L(q),\\
 G(q)&=H(q)+f\phi(U(q)),\qquad
 G_L(q)=H(q)+f\phi_L(q).
 \end{split}                                                       \tag{1}
\]
Use $q_*,q_L$ for the maximizers of $G,G_L$ on $[0,p]$. They are the scalar parameters in (2)–(3) of [efficient.md](efficient.md) on the strict side $f\beta>1$, and zero otherwise. Indeed $d\phi_L/dU=q/(\rho+q)$, so the proof of Section 2 of that file and the slope proof of optimal.md apply, including $f=1$.

The following table gives the limit of log likelihood divided by $m$ in $L^1$ under the true experiment, and thus of relative entropy divided by $m$.

| Retained information about the circuit at the string | Rate |
|---|---|
| Clicked subspace with all other rows | $G_L(q_L)$ |
| Also the leading clicked direction | $G(q_L)$ |
| Full circuit | $G(q_*)=\mathcal I(f)$ |

All inequalities between successive rows are strict for $f\beta>1$. The likelihood added by the direction has rate $f\psi(q_L)$. The remaining rate $G(q_*)-G(q_L)$ is exactly the cost of using the linear estimate in place of the nonlinear optimum in the scalar variational formula. The third row is entropy.md. For $f\beta\le1$, data processing and the negative log bound for a density under its own law prove the zero rates in the other rows. Assume $f\beta>1$ below.

## 2. Clicked subspace

First keep total photon number $n=2s$ and the split $n_c,n_b$ between prefix and unread modes. At fixed string and counts the subspace likelihood is $L_0=g^0/G^0$ in [fraction.md](fraction.md), with $L_0=T_s=g_s/G_s$ of containment.md when $f=1$. Work on sequences of counts in the fixed central windows used there. Let
\[
 F(x)=\tfrac12D(\alpha,x)-D(1,x)
   -c\log(1-\zeta)-e\log(1-w\zeta)-x\log\zeta,\qquad
       x=c\frac{\zeta}{1-\zeta}+e\frac{w\zeta}{1-w\zeta},
\]
with $\zeta=\zeta(x)$ and $D$ the entropy function of entropy.md. Let $x_-$ denote the smaller root $F'(x_-)=F'(\rho)$, and put $b_+=\exp(2F'(\rho))$. These are the quantities of forecast.md, reducing to those of spectrum.md at $f=1$. We claim
\[
       m^{-1}\log L_0\ \longrightarrow\
                    F(x_-)-F(\rho)+(\rho-x_-)F'(\rho).            \tag{2}
\]

For $f=1$ this is Section 2 of window.md. For $f<1$ use $T_s=g_s(w)/G_s(w)$ of forecast.md. It suffices to evaluate $\log T_s$ under the true split. Indeed
\[
       L_0/T_s = \frac{w^{n_b}g^0/g_s(w)}{w^{n_b}G^0/G_s(w)}
                  \le e^{o(m)}
\]
on the windows by the split weights in fraction.md, and under $L_0$ the probability that this ratio is below $e^{-\epsilon m}$ is at most $e^{-\epsilon m}$ for any $\epsilon>0$. For typicality statements one can average over the true splits throughout, using Section 3 of prediction.md.

Under this law the top squared singular value $\lambda_1$ tends to $b_+$ and the second is separated below it, by prediction.md. Moreover, writing $\lambda_j$ for the remaining squared singular values,
\[
  \frac1m\sum_{j\ge2}\frac{\lambda_j}{\lambda_1-\lambda_j}\to x_-,
  \qquad
  -\frac1{2m}\sum_{j\ge2}\log(1-\lambda_j/\lambda_1)
                             \to F(x_-)-x_-F'(\rho).              \tag{3}
\]
The first is the capped trace formula of forecast.md. For the second integrate the capped trace in $v$ from $b_+$ to infinity, with integrand the trace per mode times $1/(2v)$. Use a fixed cap strictly between the limiting second edge and $b_+$, dominated convergence by the $O(v^{-2})$ tail for the integrand, then remove the cap and replace $b_+$ by $\lambda_1$ by the gap. The limit is $\int_{b_+}^\infty x_-(v)\,dv/(2v)$, equal to the expression in (3) by differentiating $F(x_-(v))-\tfrac12 x_-(v)\log v$ with $2F'(x_-(v))=\log v$. This function tends to zero at infinity by the formula for $F$ at zero.

Use independent bulk pair counts with generating functions proportional to $(1-t\lambda_j/\lambda_1)^{-1/2}$, $j\ge2$. Their sum $J$ has conditional mean $m(x_-+o_P(1))/2$ and variance $O(m)$ by the gap. Consequently
\[
      g_s(w)=\lambda_1^s \prod_{j\ge2}(1-\lambda_j/\lambda_1)^{-1/2}
                 \mathbb E\big[\mathbf1_{J\le s} c_{s-J}\big],
       \quad c_i=4^{-i}\binom{2i}i .
\]
The final expectation is at most one and at least $(1-o(1))/(2s+1)$ on the typical events since $x_-<\rho$. Now $\log G_s(w)/m\to F(\rho)$, proving (2) in probability.

For the scalar identification put $q=q_L$, $z=f q/(\rho+q)$, $r'=\rho-(1+\rho)q$. Then
\[
       x_-=(1-z)r',\quad
       \zeta(x_-)=\frac{r'}{w(1+r')},\quad
       d_B=r',\qquad d_C=\frac{(1+\rho)r'}{\rho+q}.               \tag{4}
\]
Indeed the last two occupations solve the displayed split equation with $x=(1-z)r'$. Equation (2) of entropy.md gives $F'(x)=F'(\rho)$ at this value, and $x<\rho$ selects the smaller root. In particular $q=(\rho-d_B)/(1+\rho)$ is exactly the predictive strength in prediction.md. Substitution of (4) into (2) gives $G_L(q)$. To check constants, $F'(\rho)=\log w+\tfrac12\log(1+\alpha/\rho)$ and
\[
  D(1-z,x)=(1-z)\log(1+r')-x\log[r'/(1+r')].
\]
Also $1+d_C=(\rho+2)(1-q)/(1+q/\rho)$. Subtracting the value at $q=0$ leaves precisely the terms in (1).


## 3. A positive representation for the leading clicked direction

Write $h$ for the number of clicked sites, $N=n_c$ and $\ell$ for the photon number along the normalized clicked component of the top direction before rotating the clicked basis. By the sector results of prediction.md ($f<1$) or spectrum.md ($f=1$),
\[
             \frac Nh\to 1+\rho,\qquad
             \frac{\ell}h\to 1+\rho-d_C
\]
in probability, under the true law with the extra number sampled as a latent label. By the one-column twirl in spectrum.md the direction $y$ on the clicked complex unit sphere has density
\[
      L_{N,\ell}(y)=\frac{D_N(h)}{D_{N-\ell}(h-1)}
                         \operatorname{tr}(M_N\Pi_\ell(y))        \tag{5}
\]
against uniform sphere measure conditional on the coarse data and $\ell$. Here $M_N$ is the normalized positive-composition projector, and $\Pi_\ell(y)$ the projector on $\ell$ photons in mode $y$ within the $N$ sector. The mixing law of $\ell$ is exactly its occupation law before rotating the clicked basis. This formula holds also for mixed reduced states because the twirl fixing $y$ kills coherences between different $\ell$ and makes the rest flat. We can discard exceptional $h<2$ in limiting probability arguments.

We will dominate (5) by an explicit canonical law up to a subexponential factor. Keep $q=q_L$ and $r'$ in (4), so $0<r'<\rho$. On $h$ modes use independent thermal inputs of mean $r'$ and displace them by independent circular normal amplitudes of variance $\rho-r'$. The displacements are auxiliary classical variables for this calculation. Call their direction $y$, initially uniform, and condition on **every mode clicking**. Write $L_{\rm can}$ for the new density of $y$ against uniform. We claim, for every sequence of typical $N,\ell$ as above,
\[
                      L_{N,\ell}\le \exp(o(h))\,L_{\rm can}
                            \quad\text{pointwise}.                \tag{6}
\]

Here are details. A thermal state of mean $r'$ is the mixture of coherent states with circular normal amplitudes of variance $r'$, by Gaussian integration in the number basis. Hence before conditioning, averaging the displacements makes the output independent thermal of mean $\rho$. At fixed displacement direction up to phase, rotate the common phase uniformly and integrate its radius squared, which is gamma with shape $h$ and scale $\rho-r'$. In this direction the state is diagonal by phase averaging, with a photon count $L$ of generating function
\[
              \mathbb E t^L
                 =\frac{(1+r'(1-t))^{h-1}}{(1+\rho(1-t))^h}.
\]
Indeed the coherent count is Poisson of mean the squared modulus of the sum of the displacement and thermal amplitude. Integrate first the thermal normal and then the gamma radius. The complement is independent thermal with total $J$ of generating function $(1+r'(1-t))^{-(h-1)}$ and flat state at each total.

After drawing the totals, averaging the direction gives the flat state on $L+J$ photons by Haar invariance. Thus the all-click probability depends on the two totals only through $N=L+J$, and conditional on that total it equals $\binom{N-1}{h-1}/D_N(h)$ for $N\ge h$. After conditioning on all clicks the resulting direction density is a positive mixture of (5) with weights $\Pr(L=\ell,J=N-\ell\mid\text{all click})$. The common phase remains uniform since the measurement commutes with total number. Under all clicks $N$ is a sum of $h$ independent positive geometric counts with mean $1+\rho$, so every $N/h\to1+\rho$ has mass $\exp(-o(h))$ by Stirling.

Given $N$, the split law is unchanged by all clicks after integrating the direction. Tilt $L,J$ simultaneously by $t_0^{L+J}$ with $t_0=1/w$, which leaves the split given $N$ unchanged. This tilt is inside both convergence radii. The tilted mean of $(L+J)/h$ is $1+\rho$ and that of $J/(h-1)$ is $r'/[w-(1-w)r']=d_C$. Every pair of integers with these limiting ratios has probability $\exp(-o(h))$ under the tilted product. For $J$ use the geometric sum formula. For $L$ the displayed generating function before tilt is one geometric factor of mean $\rho$ and $h-1$ factors
\[
        \frac{r'}{\rho}+\frac{1-r'/\rho}{1+\rho(1-t)} .
\]
The tilted factors are still mixtures of zero and a geometric with mixing probability strictly between zero and one. Prescribe the number of geometric draws rounded to its mean and use Stirling for the binomial mass and the sum of the geometricals at density tending to their tilted mean. This proves the subexponential lower bound also conditional on $N$, by dividing by a probability at most one. It gives (6).

## 4. Entropy in the direction

In the canonical experiment let $A$ be a single displacement multiplied by $\sqrt d$. Before conditioning it is circular normal of variance $q$, and its conditional vacuum probability is
\[
                   R_q(A)=\frac d{1-q} e^{-|A|^2/(1-q)} .
\]
Its conditional law given vacuum is circular normal of variance $q(1-q)$, and given click it has density proportional to $(1-R_q)$ times its original density, with variance $v=q(1+q/\rho)$. Write $\nu$ for this last law rescaled by $1/\sqrt v$ to unit variance and $\Gamma$ for the standard circular normal. Then
\[
                           p D(\nu\|\Gamma)=\psi(q).              \tag{7}
\]
Indeed the information of the label about $A$ is $\phi(U(q))$. Split each of the two conditional divergences from the prior normal at the normal with the same variance as that conditional law. The log density ratio between the two normals is affine in squared modulus, so the identity is exact. The weighted sum of the Gaussian terms is $-d\log(1-q)-p\log(1+q/\rho)$ since their weighted variance is $q$. This proves (7).

Under $L_{\rm can}$ the direction has the law of the normalization of $h$ independent samples from $\nu$. We show
\[
              h^{-1}\log L_{\rm can}(y)\to D(\nu\|\Gamma)         \tag{8}
\]
with exponentially small probabilities of fixed deviations. For clarity write $\log(d\nu/d\Gamma)(x)=b_0+b_1|x|^2+b_2(|x|^2)$. Here $b_1=1-v/q<0$ and $b_2(u)=\log(1-d(1-q)^{-1}\exp(-vu/(1-q)))$ is bounded with bounded derivative. The sum of log density ratios on independent samples from $\nu$ concentrates exponentially at its mean per site by a neighborhood exponential moment. The same holds for their mean squared radius at one by the Gaussian tail. On the event of a typical radius the sum per site changes by at most a constant times the relative squared-radius error on replacing the vector by $\sqrt h\, y$. Thus the sum per site at $\sqrt h\,y$ has the same exponential concentration. The directional likelihood is the average of the product density ratio at $R y$ where $R^2$ is gamma of shape $h$ and scale one under the reference. Restricting this integral to $|R^2/h-1|\le\delta$ gives a lower bound with normalized log differing from the sum per site at $\sqrt h\,y$ by at most $O(\delta)+o(1)$. For the upper tail, under the product law $\nu^{\otimes h}$ the ratio of the direction likelihood to the product density ratio has mean one. Markov gives the upper bound with exponentially small exceptions. This proves (8).

By (6), (8) holds also under $L_{N,\ell}$ in probability for typical counts. The upper comparison in (6) and
\[
           \Pr_{L_{N,\ell}}(L_{N,\ell}<e^{-\epsilon h}L_{\rm can})
                               \le e^{-\epsilon h}
\]
give the same limiting log likelihood per clicked mode for (5). When retaining $\ell$ in the reference use the same conditional mixing weights given the subspace data as in the true law. Thus the added rate per ambient mode is $c D(\nu\|\Gamma)=f\psi(q_L)$.

For completeness all these log likelihood limits hold in $L^1$. For typical windows use the preceding probability estimates and bounded positive log per mode. In general the positive log of each likelihood with counts kept is bounded by $\log D_n(m)$ for the original sector likelihood at fixed split and by the same bound for its averages, since the Haar-mean event has at least one composition. The positive log in (5) is bounded by $\log D_N(h)\le\log D_n(m)$. These bounds divided by $m$ have uniformly bounded second moments by $D_n(m)\le 2^{m+n}$ and the photon total law. Negative parts of log densities under their own law have mean at most $1/e$. Forgetting $\ell$ costs at most the average $\log(n+1)$ in log likelihood by the chain rule (the reference mixture uses the true conditional weights before observing the direction). Forgetting the original totals costs at most their entropy, $O(\log m)$ by their means and the geometric entropy bound. Indeed their conditional reference law given the reported string is unchanged by any of the coarsened circuit observations, which are constructed without them. For both operations the conditional log-density negative part again has bounded mean. Hence all normalized changes vanish in $L^1$.

For $q>0$, the density $\nu$ is non-Gaussian, so the gain in (7) is positive. The scalar nonlinear update strictly improves the linear one at $q_L$ since $A/(1-R_q(A))$ is not a constant multiple of $A$ on a click of positive probability. Equivalently $J_q>q/(\rho+q)$ by strictness in the squared-error projection used in efficient.md. Thus $G'(q_L)>0$ and the remaining rate is strictly positive. This proves the table including strictness.


## 5. Successive powers at the critical point

Take $f=1$ and first consider the limiting rates, varying the physical parameters so $\Delta=\beta-1\downarrow0$ and $\rho$ tends to a fixed positive value. The following coefficients can use the current density or its limit. Put
\[
                  a=\frac{2\rho(1+\rho)^2}{(\rho+2)(2\rho+1)} .
\]
The three successive amounts of information per mode have leading terms
\[
 \begin{split}
       G_L(q_L)&\sim \frac{a^2}{6\rho}\Delta^3,\\
       G(q_L)-G_L(q_L)&\sim\frac{(1+\rho)a^4}{2\rho^3}\Delta^4,\\
       G(q_*)-G(q_L)&\sim\frac{2(1+\rho)^2a^6}{\rho^5}\Delta^5 .
 \end{split}                                                       \tag{9}
\]
Thus the first two coefficients agree with (1) of window.md and with $\theta^2/2$ of crossover.md for $a_0=1$. The fifth power here is an iterated-limit result and does not by itself prove a simultaneous finite-size scaling window at $m^{-1/5}$.

Here are expansions to verify (9). For $X$ unit exponential and $R=d(1-q)^{-1}e^{-qX/(1-q)}$ we have
\[
 J_q=\frac{q}{1-q}\mathbb E\frac{X R}{1-R}
       =\frac q\rho-\frac{q^2}{\rho^2}
                          +\frac{2\rho+3}{\rho^3}q^3+O(q^4).
\]
Expand $R/d=1+(1-X)q+(1-2X+X^2/2)q^2+O_X(q^3)$ and use $\mathbb E X^j=j!$. Fixed derivatives are dominated by polynomials in $X$ near zero on the right since $R$ stays bounded below one. Hence
\[
             J_q-\frac q{\rho+q}=C q^3+O(q^4),\qquad
                        C=\frac{2(1+\rho)}{\rho^3}.
\]
As $dU/dq=1/(1-q)$ this gives $\psi(q)=C q^4/4+O(q^5)$.

At the positive linear root we have $z=q/(\rho+q)$, so in (6) of optimal.md substitute $w=q/\rho$, $h=q/(\rho-(1+\rho)q)$. After cancelling powers of $q$ the equation gives
\[
             \frac1\alpha=\frac{3+\rho}{2}
                     +\frac{(\rho+2)(2\rho+1)}{4\rho^2}q+O(q^2).
\]
The left side equals $(3+\rho)/2+(1+\rho)^2\Delta/(2\rho)$. The positive roots tend to zero by uniqueness at equality, so $q_L=a\Delta+O(\Delta^2)$. For the curvature use $G_L'(q)=(q/(\rho+q)-z(q))/(1-q)$. The inverse $z(q)$ is smooth at zero uniformly here by (2) of entropy.md and $K''(0)=\rho\beta>0$. Its linear coefficient is $1/(\rho\beta)$. Consequently $G_L'(q)=\Delta q/(\rho\beta)+B q^2+O(q^3)$ with $B=-1/(\rho a)+O(\Delta)$ by the root just found. Taylor remainders and their differentiated forms are uniform on compact density intervals by smoothness. Integration through $q_L$ gives the first line of (9), and the expansion of $\psi$ gives the second. The nonlinear derivative differs by $C q^3+O(q^4)$, so its positive zero is also $a\Delta+O(\Delta^2)$ by dividing the equation by $q$. Between the two roots $G''=-(1+o(1))\Delta/\rho$. Therefore $q_*-q_L\sim C\rho a^3\Delta^2$ and the height gain is asymptotic to $\rho C^2a^6\Delta^5/2$. This proves the last line.

