# A second fluctuation scale for an individual launch

**Status: proof.** A Gaussian fluctuation of size \(\sqrt L\) in the integrated measurement can be predicted from the initial sample. After subtracting this linear prediction a smaller fluctuation remains. Its scale is \(L^{1/4}\) and its distribution is generally **non-Gaussian**. The first fluctuation moves the surface separating the labels contributing to a cut from the others. The second counts the sampling error in the newly crossed layer. Its conditional variance depends on the first displacement through an absolute value.

This result concerns the sampling protocol of [proof.md](proof.md) with a strictly subcritical smooth spatial profile and compact spectrum in the open half-plane. It does not posit a second source of transmitter noise. The measurement still uses only the field. To *predict fluctuations of a specified draw*, the random sample that went into the launch must of course be available.

## 1. Statement

Use the notation in [fluctuations.md](fluctuations.md), including its shared \(z_i,r_i\), with \(d\nu=m(z)dA\,dr,\ L=N/M\). Consider finitely many fixed macroscopic cells of positive widths, times and targets sharing \(m\). Take a common compact spectral set \(S\Subset\mathbb H\) containing the support on which the strict inequalities and bounds hold. One can take the support of \(m\), since the main proof extends the inequalities to all interior probes. Tests can be smooth compact spectral weights or the two-circle tests, or intensity with \(\psi=4\eta\). The hard version on isolated components also follows by §2 of [edges.md](edges.md). For intensity one may include a cumulative cut with the far-left endpoint at minus infinity.

For each endpoint \(a\), including its profile and time in the index, put
\[
 y_a=h_a-vT_a,\qquad b_a=F_a/m,\quad
 I_a(z,r)=1_{\{r<b_a(z)\}},\qquad p_a=H_y(y_a,\cdot),\qquad
 D_a\psi=\eta (I+Kp_a)^{-1}(\psi/\eta).
\]
Use zero ratio off the marginal support. Here \(H\) is in **density** units as in (3) of the main proof, so \(H(y_a,z)=F_a(z)\). Let \(\mathbb B\) be a centered real Gaussian linear process with covariance
\[
 \mathbb E[\mathbb B(g)\mathbb B(j)]
   =\int gj\,d\nu-\frac1M\int g\,d\nu\int j\,d\nu ,
\]
on \(L^2(\nu)\). Define the continuous Gaussian fields
\[
 \mathcal H_a=-(I+Kp_a)^{-1}\big[z\longmapsto
        \mathbb B(K(z,\cdot)(I_a-\tfrac12))\big].                        \tag{Q1}
\]
We prove the continuous version below. Write
\[
 A_{a,\psi}=\tfrac12\psi + (D_a\psi)(I_a-\tfrac12),\qquad
 Z_N(g)=\sum_i g(z_i,r_i)-L\int g\,d\nu.
\]
Use \(\delta\) on any endpoint-indexed quantity for the right value minus the left one.

**Theorem.** Let \(Y_\psi\) be the actual spectral sum on the cell, or the intensity integral as appropriate. Jointly on the prescribed list,
\[
 \boxed{\quad
 \left(\frac{Z_N(\delta A_\psi)}{\sqrt L},\
 \frac{ Y_\psi-L\int\psi\,\delta F\,dA-Z_N(\delta A_\psi)}{L^{1/4}}\right)
 \ \Longrightarrow\
          \big(\mathbb B(\delta A_\psi),\ \delta J_\psi\big).
       \quad}                                                          \tag{Q2}
\]
One can add bounded empirical tests \(Z_N(g)/\sqrt L\) in this limit. Conditional on \(\mathbb B\), the \(J_{a,\psi}\) are jointly centered normal with
\[
 \mathbb E[J_{a,\psi}J_{c,\chi}\mid\mathbb B]
 =\int_{\{b_a=b_c\}}(D_a\psi)(D_c\chi)
       \,k(p_a\mathcal H_a,p_c\mathcal H_c)\,dA,
 \qquad k(u,v)=\frac{|u|+|v|-|u-v|}{2}.                               \tag{Q3}
\]
The function \(k\) is the length of the overlap of the two directed segments starting at zero when their signs agree, and zero otherwise. In particular distinct endpoints in the same profile at fixed time have zero conditional covariance. Where their CDFs agree the density derivative at both is zero, by strict growth of \(h\) and continuity and nonnegativity of \(H_y\). The tie set in (Q3) matters when comparing *different* launches with the same random numbers.

For a single cumulative intensity cut with \(p_a\) positive on a set of positive area, the second limit has positive nonconstant conditional variance. Thus this exponent is sharp in distribution, and the limit after subtracting the linear predictor is not a centered Gaussian. The same holds for a finite cell of that profile with such an endpoint. There is no assertion of uniform relative errors at a vanishing signal.

## 2. The first displacement

For brevity set \(n=L,\ \lambda=\log(2+n)\). We write \(O_{\Pr}^*(n^\alpha)\) for \(O_{\Pr}(n^\alpha\lambda^C)\) for some fixed \(C\). All bounds below are on a finite list of endpoints, so suppress their index. Truncate the denominator distance in the log kernel at \(n^{-d}\) for a sufficiently large fixed \(d\), for instance \(d=20\), and write \(K_n\) for the result after division by \(\eta\). For bounded densities the induced sup error is \(O(n^{-2d})\) times the density bound. Let
\[
 \begin{split}
 \sigma&=\sum_i(I_i-\tfrac12)\delta_{z_i}-n(F-m/2)\,dA,\\
 U&=-(I+Kp)^{-1}K_n\sigma,\qquad I_i=I(z_i,r_i).
 \end{split}                                                           \tag{Q4}
\]
Here \(I_i\) denotes the endpoint indicator and \(I\) in an operator formula denotes identity. With \(n\) denoting \(L\), \(U\) is the *physical* displacement, \(n\) times (5) in [fluctuations.md](fluctuations.md).

Jointly with the first empirical CLT, \(U/\sqrt n\) converges in \(C(S)\) to \(\mathcal H\). Also with probability tending to one, for a fixed large \(C\),
\[
     \|U\|_\infty\le\sqrt n\,\lambda^C,\qquad
     |U(z)-U(w)|\le \lambda^C(\sqrt n\,|z-w|+1).                        \tag{Q5}
\]
To prove this, work first with \(K_n\sigma\) on a rectangle containing the support and inside the upper half-plane. Each centered summand is \(O(\lambda)\). The kernel increment at two probe points distance \(r\le1/2\) has \(L^2(m\,dA)\) norm at most \(C r(1+|\log r|)\), uniformly in truncation. Within distance \(3r\) of either probe integrate the two squared logs using the untruncated bound. Outside integrate the squared inverse-distance gradient estimate times \(r^2\), also including the smooth image term and the derivative of the height divisor. Bernstein and a union bound on dyadic grids through level \(\lceil(d+5)\log_2 n\rceil\) show that, with failure at most \(C e^{-t}\), every pair of neighboring points at level \(j\) (or neighboring parent and child) has normalized increment at most
\[
        C 2^{-j}(1+j)\sqrt{j+t+1}
               + C\lambda(j+t+1)/\sqrt n .
\]
Indeed there are \(O(4^j)\) such pairs per level. Finer interpolation costs \(o(n^{-1/2})\) by the deterministic Lipschitz bound \(O(n^{1+d})\) before normalization. Summing fine levels from any fixed level proves tightness as the sum of the second terms tends to zero. The pointwise CLT and joint finite-dimensional CLT follow since the truncated kernels converge in \(L^2(\nu)\), and the summands before normalization are \(O(\lambda)\). Taking \(t=\lambda\) and summing from the scale of any two points also gives (Q5) for the raw potential. Apply the bounded inverse of §2 of the main proof. The additional potential of \(pU\) has Lipschitz norm \(O(\|U\|_\infty)\) by integrability of the log gradient, proving both claims.

## 3. Sampling in a random layer

For any physical shift \(V(z)\), put
\[
 I_i(V)=1_{\{r_i<H(y(z_i)+V(z_i)/n,z_i)/m(z_i)\}},\qquad
 B_i(V)=I_i(V)-I_i .
\]
Condition first on all \(z_i,I_i\) at **one** endpoint, so \(U\) is given. The remaining \(r_i\) are conditionally independent uniforms in the indicated subintervals. For \(V\) given this conditioning, write \(\bar B_i(V)\) for the conditional mean. The two signs correspond to
\[
     q_+=m-F,\quad q_-=F,\qquad M_{i,+}=1-I_i,\quad M_{i,-}=I_i.
\]
On a positive shift multiply the CDF density increment by \(M_{i,+}/q_+\), on a negative shift by \(M_{i,-}/q_-\). Use zero if the denominator is zero. The triangle bound from [mesoscopic.md](mesoscopic.md) gives \(p^2\le C q_\pm\) on either side, since a nonnegative Lipschitz \(H_y\) forces at least that much area to each side up to a constant factor.

We need this precise conditional-mean estimate. For any deterministic family of at most polynomially many weights \(w(z)\) bounded by a fixed power of \(\lambda\), uniformly over such weights and constant shifts \(|s|\le n^{1/4}\lambda^{C_0}\) for any fixed \(C_0\),
\[
   \sum_i w(z_i)\bar B_i(U+s)
           =\int w p(U+s)\,dA+O_{\Pr}^*(1).                            \tag{Q6}
\]
For \(\mathbb E[|B_i(U+s)|\mid z_j,I_j,\ 1\le j\le N]\) use \(|U+s|\) on the right. Both estimates also hold with weights restricted to any listed deterministic subsets.

**Proof.** Taylor's error in replacing the density increment by \(pV/n\) costs \(O_{\Pr}^*(1)\), since \(\|V\|_\infty^2/n^2=O_{\Pr}^*(1/n)\) and \(\sum_i M_{i,\pm}/q_\pm(z_i)=O_{\Pr}(n)\) by its expectation. This avoids a uniform lower bound on either denominator. It remains to compare the empirical signed measure
\[
      R_\pm=\sum_i \frac{M_{i,\pm}p(z_i)}{q_\pm(z_i)}\delta_{z_i}
                         -n p\,dA
\]
against \(w (U+s)_\pm/n\) with its zero mean for deterministic tests. We use the convention \(v_-=\max(0,-v)\). On a dyadic square \(Q\) of side proportional to \(2^{-j}\) in a fixed bounding rectangle, one has
\[
        \mathbb E\,\max_w |R_\pm(1_Q w)|
                       \le C\lambda^{C'}\sqrt n\,2^{-j}.                \tag{Q7}
\]
To check this even for small \(q\), symmetrize with an independent copy by Jensen, then interchange the copies independently for each index using fair signs. The expected maximum is at most twice the expected maximum for the sum of the original uncentered terms with independent fair signs. Conditional on the terms, the latter is bounded by \(C\sqrt{\log(2+\#w)}\) times the square root of the sum of the squared envelopes, by the exponential moment inequality for signs and a union bound. The expected squared sum of envelopes is bounded by
\(C\lambda^{C'}n\int_Q p^2/q_\pm\,dA\le C\lambda^{C'}n 4^{-j}\),
taking zero ratio at zero. This proves (Q7).

On every square meeting \(S\), approximate the multiplier \((U+s)_\pm/n\) by its value at one deterministic point in \(S\) there. Telescope these approximations up to the first level \(J\) with \(2^{-J}\le n^{-1/2}\). The multiplier at level 0 and the changes at the subsequent levels cost at most \(C\lambda^C 2^{-j}/\sqrt n\) on (Q5). At each level sum (Q7) over \(O(4^j)\) squares, so after multiplication the expected bound costs at most a power of \(\lambda\). These are absolute bounds before using the random multipliers. The last uniform remainder costs \(O_{\Pr}^*(1/n)\) times a total variation \(O_{\Pr}^*(n)\). Markov proves (Q6). This proof is uniform in the indicated constant shifts by the same variation bounds. It also works if the masks select a fixed subinterval immediately adjacent to \(b\) in the conditional quantile coordinate, with \(q_\pm\) replaced by \(m\) times the length of that subinterval, provided \(p^2/q_\pm\) stays bounded on the tested spectra and the increments do not leave the subinterval.


## 4. The next displacement and return to the measured field

Define
\[
 \tau=\sum_i B_i(U)\delta_{z_i}-pU\,dA,\qquad
 V=-(I+Kp)^{-1}K_n\tau .
\]
The letter \(V\) now denotes this particular second displacement. For \(\delta=n^{-1/32}\),
\[
 \begin{split}
 \|V\|_\infty &= O_{\Pr}^*(n^{1/4}),\\
 \sup_{|z-z'|\le 2\delta}|V(z)-V(z')|&=O_{\Pr}^*(n^{7/32}).
 \end{split}                                                            \tag{Q8}
\]
Indeed for \(\tau\) tested with \(K_n(z,\cdot)\) use a mesh of size \(n^{-d-5}\) and (Q6). The conditional variance of the centered Bernoulli sum is bounded by the sum of squared weights times their probabilities of a change of sign, of order \(O_{\Pr}^*(\sqrt n)\) by the absolute version of (Q6). For the difference at two net points at most \(3\delta\) apart this is \(O_{\Pr}^*(\sqrt n\,\delta^2+1)\) by the kernel increment integral of §2, used here against bounded \(p\) with \(\|U\|_\infty\) from (Q5). Conditional Bernstein and the polynomial union bound give (Q8) for \(K_n\tau\). Polynomial Lipschitz bounds extend it from the mesh since total variations are \(O_{\Pr}^*(n)\). Apply the bounded inverse as in §2.

The correction from \(V\) satisfies for \(w=K_n(z,\cdot)\) uniformly in probe positions in \(S\), and for any fixed finite list of bounded deterministic weights,
\[
  \sum_i w(z_i)\big[I_i(U+V)-I_i(U)\big]
       =\int wp V\,dA + O_{\Pr}^*(n^{7/32}).                            \tag{Q9}
\]
For detail, partition the support into \(O(n^{1/16})\) squares of side \(\delta\). For each include its indicator times \(w\) and times \(|w|\) in (Q6), with the same net of probes as above. Test all constant changes \(s\) from zero to \(\pm n^{1/4}\lambda^{C_0}\) on a mesh of spacing \(1/n\), increasing \(C_0\) enough to include (Q8) with probability tending to one. The conditional mean differences equal \(\int_Q w p s\,dA+O_{\Pr}^*(1)\) by (Q6). The conditional variance of each difference is \(O_{\Pr}^*(n^{1/4})\), since by monotonicity the change is supported between the two extreme shifted thresholds, with conditional expected count bounded by (Q6). The centered errors are therefore \(O_{\Pr}^*(n^{1/8})\) simultaneously by conditional Bernstein. Bracket the realized displacement on each square by constant shifts, moving endpoints outward one more mesh step for ties. By (Q8) the total excess deterministic integral, using absolute weights, is \(O_{\Pr}^*(n^{7/32})\). The summed random and conditional mean bounds cost only \(O_{\Pr}^*(n^{1/8+1/16})\). This proves (Q9) on the net, and interpolation as for (Q8) proves the asserted uniformity. No independence of \(V\) and the remaining label positions was used.

Take \(\tilde u_i=I_i(U+V)\), with trial physical coordinates \(\tilde H_i=n h(z_i)+U(z_i)+V(z_i)\) in (S2) of [short-windows.md](short-windows.md). They obey the empirical threshold rule since the conditional quantile positions have their CDF in the \(r_i\) coordinate. More precisely all comparisons away from equality have the correct sign, since almost surely \(H(Y_i,z_i)/m(z_i)=r_i\), with \(Y_i\) the raw scaled dressing coordinate, and none of the sampled \(r_i\) is the value of a flat portion of its continuous CDF. Such values are at most countable at each fixed spectrum. Conditional CDF equality allows either decision. This also covers a trial coordinate depending on the sample.

The residual in (S2) is \(O_{\Pr}^*(n^{7/32})\). Indeed on the high-probability separation event of §1 there one can use the truncated potential \(K_n\) for the sample terms, with only an \(O(\log n)\) change on the diagonal due to the different circle radius. For clarity take mutual separation \(n^{-5}\) and use circles of radius \(n^{-20}\) throughout, so the denominators agree at the centers. Failure probability tends to zero by the area bound. Use (Q9) for the last indicator change. The remaining residual terms are
\[
 \begin{split}
 &U+V +K_n\sigma+K_n(pU)+K_n\tau+K_n(pV)\\
 &\hspace{1cm}=(K_n-K)(pU+pV),
 \end{split}
\]
up to truncating the bounded deterministic density \(n(F-m/2)\), with error \(O(n^{1-2d})\). The right hand side is negligible by (Q5),(Q8) and the integrated truncation bound. Here potentials are evaluated at the spectral points and the two displacements are continuous on \(S\), so no exceptional-probe problem occurs in this comparison.

It follows from (S2) that the fractional optimum \(u_i^x\) has a first-channel potential within \(O_{\Pr}^*(n^{7/32})\) of that of the trial signs, in sup norm. Their test sums against smooth \(\psi\) differ by this order, by integrating with \(-\Delta\psi/(2\pi)\) and allowing an \(O(N n^{-20})\) circle-averaging error. For \(\psi=4\eta\) use a smooth compact extension. For a two-circle test use the angular means of the potential on those circles and Jensen, with the same error since the test is Lipschitz. On a finite cell, (S6),(S8) and §5 there give the corresponding measured value to an additional \(O_{\Pr}^*(1)\) relative to the difference of fractional sums. More explicitly (S6) and the macroscopic gap imply the log equals minus the fractional potential increment up to \(O(\log^4 n)\) off an arbitrarily small inverse-power exceptional probe set. The disk and circle \(L^2\) bounds apply as before. Cumulative intensity uses (S6) directly. This is why microscopic boundary or projection noise does not contribute at this order.

By (Q9) the single-cut sum of \(\psi\) against the trial signs, minus the target value, is
\[
  Z_N(\psi I)+ \int\psi p U\,dA+
         \tau(\psi)+\int\psi p V\,dA+O_{\Pr}^*(n^{7/32}).
\]
The dressing identity of §4 of [fluctuations.md](fluctuations.md) converts the first two terms to \(Z_N(A_\psi)\) and the next two to \(\tau(D\psi)\), up to negligible truncation errors. Directly, for \(W=-(I+Kp)^{-1}K_n\gamma\) and \(\gamma=\sigma,\tau\), let \(d_\psi=D\psi\). Then \(\psi=d_\psi+G(pd_\psi/\eta)\), so by Green symmetry
\[
  \int\psi p W\,dA
    =\int d_\psi p (I+Kp)W\,dA
    =-\gamma(\psi-d_\psi)+O(n^{-2d}\|\gamma\|_{\rm TV}).
\]
The tests and \(p\) are bounded on the support and both total variations are \(O_{\Pr}^*(n)\). This proves the expansion required in (Q2), with a remainder \(O_{\Pr}^*(n^{7/32})=o_{\Pr}(n^{1/4})\).

## 5. Conditional law of the new layer

For a single endpoint, given \(z_i,I_i\), (Q6) gives centering error \(O_{\Pr}^*(1)\). The conditional covariance of \(\tau(w)/n^{1/4}\) with \(\tau(w')/n^{1/4}\) is
\[
                 \int w w' p\, |U|/\sqrt n\,dA +o_{\Pr}(1).           \tag{Q10}
\]
Indeed use the absolute version of (Q6) for the product term. The product of conditional means costs \(o_{\Pr}(\sqrt n)\) before division. For the linear part of the means the sum of their squares is \(O_{\Pr}^*(1)\) by \(p^2/q_\pm\le C\), (Q5) and Markov on \(\sum_i M_{i,\pm} p(z_i)^2/q_\pm(z_i)^2\). The Taylor errors have absolute sum \(O_{\Pr}^*(1)\) as proved in (Q6). On indices where the Taylor approximation exceeds 2 in absolute value, its square already bounds the square of the probability. Elsewhere the squared probability differs from that of the approximation by at most three times the absolute error. This gives (Q10).

To obtain the joint law, condition on the spectra and the full list of indicators at every cut. Given these, each \(r_i\) is independent uniform between the two adjacent ordered thresholds that contain it, including 0 and 1 as outer bounds. Restrict first to the deterministic spectral set \(S_\epsilon\) where \(m\ge\epsilon\) and any two **distinct** thresholds among the whole list and \(0,1\) differ by at least \(\epsilon\). Exact equalities are allowed. This increases to the occupied set as \(\epsilon\downarrow0\). On this set all changes of the thresholds are \(o_{\Pr}(1)\) uniformly by (Q5), so only the intervals immediately adjacent to each threshold matter. Apply the adjacent-subinterval version of (Q6), using the fact that \(U\) is now known for every endpoint after conditioning. The empirical weights in (Q7) still use independent labels. If a threshold is 0 or 1, its \(p\) is zero and the missing side has zero probability. Taylor errors on the possible side still cost \(O_{\Pr}^*(1)\), and the same bound for squared conditional means works.

For distinct thresholds the changes have disjoint interiors, so their product vanishes. At equal thresholds both indicators change precisely on their overlap, with product \(+1\) when moving in the same direction. Conditional expectation of that product uses the adjacent mask divided by the adjacent mass, times
\[
     \frac1n k(p_a U_a,p_c U_c)
\]
up to the already bounded Taylor errors. This is in density units. To apply (Q7) to this expression, separate the two directions, with multipliers \(\min((p_a U_a)_+,(p_c U_c)_+)\) and the analogous negative parts. Here \(p_a,p_c\) may be merely measurable in spectrum. We give the needed extension of the dyadic argument. On the restricted set the adjacent masses are at least \(\epsilon^2\). At a fixed point \(z\), the function of two real displacement arguments
\[
 (u,v)\longmapsto \min(p_a(z)u_+,p_c(z)v_+)
\]
is uniformly Lipschitz. The empirical mask divided by its mass is bounded, with expectation cancelling the continuum term under integration against \(n\,dA\). On each dyadic square replace the two displacements by constants at a representative point as for (Q7), now rounded to a mesh \(1/n\) in \([-\sqrt n\lambda^C,\sqrt n\lambda^C]\). Rounding contributes \(O_{\Pr}(1/n)\) after the normalization by \(n\), uniformly at each level. For the centered changes from one level to the next include all pairs of rounded constants and parent constants separated by at most \(C'\lambda^C\sqrt n\,2^{-j}\). Divide each such change by this latter bound. The family is polynomial in size and uniformly bounded for fixed \(\epsilon\), even with the factors \(p_a,p_c\) *inside* the minimum. Apply the same symmetrization estimate (Q7) to this family with the common adjacent mask and with the tie-set indicator. Its squared envelopes have the same \(O_\epsilon(n4^{-j})\) integral on a square up to log powers. Telescoping as there proves the \(O_{\Pr}^*(1)\) error. This argument also applies to the opposite direction and arbitrary bounded endpoint weights.

It follows that the conditional covariance matrix on \(S_\epsilon\) has (Q3)'s expression with \(U_a/\sqrt n\) in place of \(\mathcal H_a\), integrated on that set, up to \(o_{\Pr}(1)\). For clarity, after this conditioning the centered summands divided by \(n^{1/4}\) are independent and uniformly \(O(n^{-1/4})\). Their conditional variances sum to \(O_{\Pr}(1)\) by the covariance calculation. Expanding their characteristic functions to second order and multiplying gives the conditional Gaussian characteristic function to \(o_{\Pr}(1)\) by the bound on the largest summand times the variance sum. It is bounded in modulus by 1. Multiply by any bounded continuous function of the normalized first-order Gaussian inputs that are determined by the conditioning, then take expectations using §2 and bounded convergence in probability of the error. The conditional covariance functional is continuous in the uniform topology of the displacements. This proves the mixed law with the first inputs on \(S_\epsilon\). Additional bounded empirical tests depending on the unused part of \(r\) can be included by first adding their conditionally centered components to the triangular array at scale \(1/\sqrt n\). Their cross-terms with a layer sum cost at most \(O_{\Pr}^*(\sqrt n/n^{3/4})\) by the layer's mean absolute count. Their mutual conditional covariance tends to its expectation by the law of large numbers on the indicators and spectra. Their conditional expectations are first empirical tests determined by the conditioning. This proves exactly the joint Gaussian first process with the stated mixed law.

To remove the spectral restriction apply the **single** endpoint calculation (Q10) with indicator of \(S\setminus S_\epsilon\). Its right side is bounded by a constant times \(\|U\|_\infty/\sqrt n\) times the area of the excluded occupied set, which tends to zero in the iterated sense by tightness and dominated convergence. Conditional Chebyshev on events bounding that variance and (Q6) justify dropping the remainder in probability. Use this separately for each component, without conditioning on the other endpoints. Formula (Q3) passes to the limit by domination as well. This proves (Q2)–(Q3).

## 6. Nondegeneracy

For completeness the variance of \(\mathcal H(z)\) is positive for almost every \(z\) in the positive-area set \(P=\{p>0\}\) when that set has positive area. The kernel of \((I+Kp)^{-1}K\) equals \(K(z,w)\) plus a uniformly bounded correction. Indeed solve for the correction by applying the bounded inverse in \(C(S)\) to
\(-K[p K(\cdot,w)]\). The input is continuous and uniformly bounded by the uniform \(L^2\) bounds and \(L^2\) continuity of the log kernel, and \(p\) is bounded. This identity applies to the Gaussian integral by mean-square integration, or by substituting the resulting row kernels into (Q1) and using Fubini in \(L^2(\nu)\). The correction is continuous in both parameters as an application of the bounded inverse to the continuous \(C(S)\)-valued inputs. Hence near \(w=z\) the corrected kernel is nonzero. Where \(p(w)>0\) one has \(m(w)>0\) and \(0<b(w)<1\), by continuity of \(H_y\). The conditional variance in the \(r\) coordinate alone of the Gaussian input test, integrated over such \(w\), is positive at every area density point of \(P\). The fixed-number subtraction cannot remove that variance.

For intensity \(D(4\eta)=4\eta h_X>0\). Equation (Q3) for a single endpoint thus gives a positive variance almost surely by Fubini. This conditional variance is itself random with positive variance. Absolute values of two centered jointly normal variables have nonnegative covariance, strictly positive for nonzero covariance and positive variances. Indeed the conditional expectation of the absolute value of the second given the first is an increasing function of the absolute value of the first, strictly increasing if the regression coefficient is nonzero, by symmetry and the positive Gaussian density, or directly in the proportional case. The covariance kernel of (Q1) is continuous, so a neighborhood of a density point with positive variance yields strict positivity in the double integral for the variance of (Q3)'s diagonal entry. For a cell take the sum of the two conditional variances since there is no active tie. The same argument applies to this sum. Fourth moments are finite by bounded Gaussian variances and bounded weights. A centered Gaussian mixture with random variance \(V_*\) has fourth moment \(3\mathbb E V_*^2>3(\mathbb E V_*)^2\) in this case, proving the non-Gaussian claim.

