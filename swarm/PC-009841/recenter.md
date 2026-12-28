# Recentring the full lossless likelihood

**Proved analytically.** At every fixed $\beta>1$ we can represent the exact mask probability as a squeezed overlap against a product of positive, centered one-mode states. The input has a linear source. Given a true complete mask and network, a polynomial algorithm makes this source arbitrarily small on the scale $\sqrt m$. For the resulting data the strict central spin inequality is precisely the scalar stability inequality of [optimal.md](optimal.md). [The large-spin result](opposite.md) explains a limit of using this on its own.

## 1. An exact change of variables

Use $s=\sinh^2 r$, $\rho=\alpha s$, $d=1/(1+\rho)$, $p=1-d$, $\lambda=\tanh r$. Put
\[
                    K=\lambda RR^t,\qquad \mathcal K v=K\bar v
\]
on all $m$ modes, $R$ the active columns. Let $\Xi(G,h)$ denote the formal ket
\[
            \exp(\tfrac12 a^\dagger G(a^\dagger)^t+a^\dagger h)|0\rangle .
\]
In $a^\dagger$ we refer to creation operators. Elsewhere take $0<t<1$, $a=1-t$, and $A$ any complex vector. All may depend on the data. Put
\[
 R_i=t e^{-t|A_i|^2},\quad
 P_i=\begin{cases}R_i&i\text{ vacuum},\\ 1-R_i&i\text{ click},\end{cases}
 \qquad M_i=\begin{cases}0&i\text{ vacuum},\\ A_i/(1-R_i)&i\text{ click}.\end{cases}
\]
For each site integrate the normalized coherent projector at $w=\sqrt a(z-M_i)$ against
\[
       \frac{t}{P_i}e^{-t|z-A_i|^2}
       \begin{cases}
            \delta_0(dz)&i\text{ vacuum},\\
            d^2z/\pi-\delta_0(dz)&i\text{ click}.
       \end{cases}                                                \tag{1}
\]
The result $\nu_i$ has trace one and zero annihilator mean. At vacuum it gives vacuum. At a click, with $u=a/t$, $\theta_u$ the thermal state of mean $u$, $D_\mu$ coherent displacement, $\mu_i=\sqrt a(A_i-M_i)$ and $\mu_{0i}=-\sqrt a M_i$, it equals
\[
        \nu_i=\frac{D_{\mu_i}\theta_u D_{\mu_i}^\dagger
                         -R_i|\mu_{0i}\rangle_N\langle\mu_{0i}|}{1-R_i},
                                                                    \tag{2}
\]
using the subscript $N$ for normalized coherent vectors. This is positive. Indeed the inverse quadratic form of the displaced thermal state at $|\mu_{0i}\rangle_N$ is $t^{-1}\exp[(a^{-1}-1)|\mu_i-\mu_{0i}|^2]=1/R_i$ by the geometric weights $t a^j$. Cauchy–Schwarz proves positivity, with equality at the rank-one subtraction threshold. All fixed number moments are bounded uniformly in the field at fixed $t$ by domination by the displaced thermal term with bounded $\mu_i$.

Write $\nu=\bigotimes_i\nu_i$ and $b=\mathcal K M-a M-tA$. Then the exact probability is
\[
 \begin{split}
   P_U(S)&=(1+s)^{-k/2}\prod_i(P_i/t)\,e^{G_0}
       \langle\Xi(K/a,b/\sqrt a)|\nu|\Xi(K/a,b/\sqrt a)\rangle,\\
     G_0&=\operatorname{Re}(M^\dagger K\bar M)-a\|M\|^2
                -2t\operatorname{Re} A^\dagger M+t\|A\|^2 .
 \end{split}                                                       \tag{3}
\]
For the proof use the coherent resolution of identity minus the vacuum projector at a click, and the vacuum projector at a vacuum. The original integrand is $\exp[-\|z\|^2+\operatorname{Re} z^\dagger K\bar z]$. Factor out $e^{-t\|z-A\|^2}$ and substitute $w=\sqrt a(z-M)$. The remaining quadratic is $-\|w\|^2+\operatorname{Re} w^\dagger(K/a)\bar w$ and the linear coefficient is $2b/\sqrt a$ in the real scalar product. The overlap in (3) has the number-cutoff interpretation even when the ket is only formal. After removal of $e^{-\|w\|^2/2}$ the coherent matrix element of any total-degree cutoff has modulus bounded by $\exp[\|K\|\|w\|^2/(2a)+\|b\|\|w\|/\sqrt a]$ by the exponential series. On squaring and restoring all Gaussian factors there is integrable domination even for the absolute measures in (1), since $\|K\|<1$. This proves (3) by dominated convergence, also with different cutoffs on the two sides.

## 2. The full-mask field

Use the optimal positive solution for the complete mask,
\[
       z=\phi'(-\log(1-q)),\quad q=Q(z)=1-e^{-K_{\rm ent}'(z)}
\]
with $K_{\rm ent}$ the scalar function called $K$ in [entropy.md](entropy.md). Put
\[
      \ell=\frac q{1-q},\qquad t=\frac d{1-q},\qquad
                  a=1-t,\quad u=a/t,\qquad x=(1-z)u.              \tag{4}
\]
All of $q,z,x,u$ are positive and $q<p$ by optimal.md. The equation for $K_{\rm ent}'$ gives
\[
     \left(1+\frac\alpha x\right)
                 \left(\frac{1-z+x}{1+x}\right)^2=1+\frac\alpha\rho. \tag{5}
\]

The target empirical law of amplitude and bit draws $A_i$ circular normal of variance $q/d$ and then uses the probabilities $P_i$ of Section 1. Thus $T=t|A_i|^2$ is exponential of mean $\ell$, and the vacuum probability given $T$ is $R=t e^{-T}$ with $\mathbb E R=d$. We measure empirical convergence by bounded Lipschitz distance, with convergence of the empirical second moment as well. Global sign is immaterial by symmetry.

**Field theorem.** At every fixed $\beta>1$ there are polynomial algorithms on the full string and network, indexed by a fixed requested accuracy, whose output $A$ has empirical law tending in mean to this target and
\[
                               m^{-1}\mathbb E\|b\|^2\to0        \tag{6}
\]
in the iterated limit of size first and requested error then. Thus any fixed positive upper bound on the limiting errors is attainable with polynomial cost. Section 4 also gives a single asymptotic algorithm.

Here is a proof including the extension to all sites. First ignore a final fraction $1-f>0$ of the string, $f\beta>1$. Apply [efficient.md](efficient.md) to this prefix through $j$ refinements and divide the field by $\sqrt d$ to get $A$. Let $q_f,z_f$ be that prefix's scalar optimum. Before the division, at fixed $j$ the field has limiting variance $q_j(f)$ of (4) there. On the prefix its joint empirical limit with the bit is the circular Gaussian with that variance and vacuum probability $d(1-q_j(f))^{-1}\exp[-|A_{\rm scaled}|^2/(1-q_j(f))]$, where $A_{\rm scaled}$ denotes the field before division. The remaining empirical field without its bits has the same Gaussian law.

To justify the empirical assertion, for the mixed-observation iteration in Sections 2–4 of efficient.md the polynomial continuation of [iteration.md](iteration.md) applies to each empirical polynomial and its square modulus. On the initial positive interval the conditional Haar regression there gives deterministic empirical limits with the scalar law of (6) of iteration.md, also on predetermined subgroups of a type by exchangeability. Continuing products gives concentration for each polynomial moment. At the physical threshold the one-site scalar law of the field and label is positive near each ideal scalar state, as proved after (11) of efficient.md. Gaussian moment determinacy, tightness and convergence of empirical moments give convergence for bounded continuous tests by the method of moments on subsequences. The passage to Lipschitz nonlinearities at fixed depth uses the mean-square approximation by polynomials and uniform Lipschitz propagation there. Empirical second moments also converge by Cauchy–Schwarz and the norm bounds. Finally take warm-up depth to infinity and pilot fraction to zero at fixed $j$, using (10) of efficient.md and propagation up to a common sign. The data-only field has no dependence on the auxiliary choices. This proves the assertion. Truncating to compact sets and using finite nets gives bounded Lipschitz convergence, and the normalized squared norms are uniformly integrable by the fixed-depth bounds.

We also need vanishing normalized norm of the difference of consecutive fields with the **same** initial sign, after $j\to\infty$ at each such $f$. On the truly unread sites in the mixed experiment this follows from (11) of efficient.md by comparing both fields to the same conditional mean and taking successively the warm-up, pilot and $j$ limits. The same per-site squared difference holds on all sites together in the mixed calculation. Indeed for polynomial trajectories the two-time second moments without the bit as a test on the positive interval are independent of site type. The two fields are scalar multiples of the base circular normal plus jointly circular normal innovations independent of the base and observation at the test site. This is the regression argument of Section 3 of iteration.md used for (7) of efficient.md. Continue the difference of the two group averages, whose limit is the zero polynomial. Each group has a fixed positive fraction before the auxiliary limits. This comparison extends to the Lipschitz updates at fixed depth by simultaneous mean-square polynomial approximation. The pilot and warm-up limits give the claim for data-only iterates by (10) of efficient.md with the same sign at both steps. These passages hold in mean square since at each fixed $j$ the data-only normalized norms are deterministically bounded and the mixed normalized norms have bounded fourth moments in the iterated limits as in Section 3 of [score.md](score.md).

Write $\mathcal C=d(I-\mathcal K)^{-1}$, the scaled real Husimi covariance, by diagonalizing at the input. At the limiting scalar solution the filter (4) of efficient.md is
\[
                (\mathcal C-\gamma I)[z_f\mathcal C+(1-z_f)\gamma I]^{-1},
                         \qquad\gamma=1-q_f .
\]
The coefficient changes to the limiting values tend to zero in norm after $j\to\infty$ by scalar convergence, and the fields have bounded limiting normalized norms. Define $M$ using $t_f=d/\gamma$ with $M_i=A_i$ on the ignored sites for now. Subtract the next field from the old one and multiply by the bounded filter denominator. After division by $\sqrt d$ the result gives
\[
                          \mathcal C(A-M)+\gamma M=o(1)
\]
in root mean square norm divided by $\sqrt m$, by the algebra of (8)–(9) of efficient.md with nonlinear $M$. Multiplying by $(I-\mathcal K)/\gamma$ gives $b=o(1)$ in the same norm with $t_f$. Take $f\uparrow1$ after the $j$ limits. The actual labels on the ignored fraction may now be used in $M$ at additional squared cost $O(1-f)$ by the empirical second moments and uniform linear bound. Parameter replacement by (4) costs $o(1)$ since $q_f\to q<p$ by uniqueness, with $t$ derivatives of $M$ bounded locally by a constant times $|A_i|$. The empirical law on the measured group tends to the claimed one and the ignored fraction vanishes. This proves (6). The finite specifications have the cost and precision of efficient.md. To drive the unnormalized source to zero, [field.md](field.md) uses this estimate for initialization.


## 3. Exact residual density and central stability

For a state (2), write $n_i=\operatorname{tr}\nu_i a_i^\dagger a_i$ and $b_i=\operatorname{tr}\nu_i a_i^2$ (this local subscript $b_i$ denotes a moment, not the linear source). At vacuum both vanish. At a click (1) gives
\[
          n_i=u\left(\frac1{1-R}-\frac{T R}{(1-R)^2}\right),
                    \qquad |b_i|=\frac{u T R}{(1-R)^2}.          \tag{7}
\]
These are bounded continuous functions of $T$ at fixed parameters. In the target empirical distribution, $\mathbb E n_i=x$ since $z=\mathbb E[TR/(1-R)]$ by (12) of entropy.md. Thus the centering leaves mean $x$ photons per site. This is also the sector saddle: the log derivative in the density variable of the squared input sector norm divided by its dimension is
\[
           \tfrac12\log(1+\alpha/x)-\log(1+1/x)+\log(\lambda/a)=0
\]
by (5) and $a=x/(1-z+x)$. This derivative is that of its Stirling exponential rate. It does not include the probability of a sector in the product measurement.

Define
\[
          A_0=x(1+x/\alpha),\quad B_0=x(1+x),\qquad
                C_+=x+\mathbb E[n_i^2+|b_i|^2].
\]
The expectation is again in the target empirical distribution. Then at every $\beta>1$,
\[
                         1/B_0-1/C_+<1/(2A_0).                  \tag{8}
\]
These constants have a spin interpretation in the independent rotation calculation in opposite.md. For the measurement on two copies, the color generator $(e^{i\theta}a_1^\dagger a_2+e^{-i\theta}a_2^\dagger a_1)/2$ has mean zero at each site and variance $(n_i+n_i^2+|b_i|^2\cos(2\theta))/2$ by the commutation rule. Thus $C_+/2$ is the maximum per-site variance averaged over sites of such a transverse component. In particular (8) is the central quadratic spin inequality of twocopy.md with the maximal transverse variance.

To prove it regard $z=J(\ell)=\phi'(\log(1+\ell))$ as a function of $\ell$ at fixed $d$, so $t=d(1+\ell)$. Let $C_1=\mathbb E[TR/(1-R)^2]$, $C_2=\mathbb E[T^2 R/(1-R)^2]$, with $T$ exponential of mean $\ell$. Differentiation using $T=\ell Y$ gives $\ell J'=z+q C_1-C_2$. Integration by parts in $T$ gives
\[
  \mathbb E\frac1{1-R}=1+C_1+z/\ell,\qquad
            2\mathbb E\frac{T^2R^2}{(1-R)^3}=2 C_1-C_2/q .
\]
For the first apply the derivative to $TR/(1-R)$, for the second to $T^2R/(1-R)^2$. Consequently
\[
                  C_+=x(1+u)+u^2(1+\ell)J'(\ell),               \tag{9}
\]
by squaring (7) and including the click probability $1-R$. All differentiations have integrable bounds locally since $t<1$.

Now put $D_0=1/B_0-1/(2A_0)>0$. Regard $x,z,\ell$ temporarily as varying on the **input** equation (5), with $1+u=1/[d(1+\ell)]$ and $x=(1-z)u$. The $x$ derivative at fixed $z$ of half the log of the left side of (5) is
\[
                  D_0-1/[x(1+u)]<0
\]
by the negative derivative at the optimizing root in Section 4 of entropy.md. The $z$ derivative is $-1/(1-z+x)$. Implicit differentiation gives
\[
       \frac{d\ell}{dz}=
            \frac{(1+\ell)u^2 D_0}{1-x(1+u)D_0}.
\]
The strict slope inequality in Section 1 of optimal.md at $z=J(\ell)$ is $J'(\ell)\,d\ell/dz<1$. Using (9) this is exactly $D_0 C_+<1$, proving (8).

## 4. What the change of variables achieves

Equation (3) is exact even if $b\ne0$. Section 2 identifies a computable family of centers at which the source has vanishing squared norm **per mode** and all bounded continuous averages of the new one-site states can be computed by the limiting law. For an explicit single sequence if needed, one can use a deterministic list over $f,j$ and minimize the sum of empirical errors and the normalized squared source, with the empirical target distance measured for instance in quadratic Wasserstein distance on the two-dimensional amplitude and bit. The following gives the details to avoid any uniform rate assumption.

Use $O(\log m)$ fixed specifications in increasing description length, with the uniform zero field as a fallback, $m^{30}$ bit operation cap per specification as in [coding.md](coding.md), and test both possible signs. Each fixed valid algorithm is eventually retained and finite truncation can always use the lowest objective so far. A bounded Lipschitz test metric plus the second moment error suffices as the objective in place of the Wasserstein distance. For example use the sum of absolute discrepancies on the first $\lfloor\log_2 m\rfloor$ rational-frequency real and imaginary Fourier tests of the amplitude times each bit indicator from a fixed length-ordered list, weighted by $2^{-i}$ on test $i\ge1$. Their target values are just differences of Gaussian integrals. Include the absolute second moment error and $m^{-1}\|b\|^2$. Evaluate with $o(1)$ objective error on bounded candidate norms, discarding candidates with empirical squared norm greater than a sufficiently large fixed constant above the target value. The objective is bounded for the fallback. A discarded candidate from a fixed specification with limiting norm below the bound costs vanishing mean by concentration. The Fourier tests at the indicated indices have polynomial-size coefficients, and the exponentials, filters and scalar parameters at any needed fixed precision or inverse polynomial error use the computations in efficient.md. Keep a rational approximation to the target scalar values improving to the limit, using the isolated strict root. For bounded mean squares, changing these parameters by $o(1)$ changes the objective by $o(1)$ uniformly, by the linear growth bounds. Each fixed specification's limiting errors can be made arbitrarily small by the proof of (6). Thus the minimum tends to zero in mean. Tightness by the second moment bound and uniqueness of the Fourier transform give the claimed empirical convergence, also in mean by boundedness. The construction uses the full proposed string in evaluating the objective.

Two substantial distinctions matter for using (3) as a likelihood algorithm. First, (6) does not justify dropping the linear term for a relative probability estimate. Second, even at zero source, a fixed total and the correct empirical law, the Haar second moment for the centered measurement can be exponentially large by [opposite.md](opposite.md). The latter calculation uses an independent rotation after fixing the centered factors. The dependence between the centering field and the actual network remains to be exploited.

