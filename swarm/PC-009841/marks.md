# Returning the photon total and additional counts

## Results

**Proved with computer assistance.** For every fixed set of physical parameters of [theorem.md](theorem.md), one can jointly sample

* the whole mask,
* the total photon number, and
* the individual photon counts at up to $C\log m$ additional sites, for every fixed $C$.

When $\beta\le1$ the last number may instead be $\lfloor m^{2/3-\xi}\rfloor$ for any fixed $0<\xi<2/3$. For $\beta<1$ even a positive fraction can be taken by [mixed.md](mixed.md). We prove the power guarantee here directly throughout the closed region, including at the transition. All these statements allow arbitrary fixed inverse polynomial TV and Haar tolerances.

The additional sites can be prescribed. More generally a fixed polynomial-time rule independent of $U$ can choose them using the total, mask and previous answers. We simulate the joint transcript of that rule, allowing reruns during rejection. Repeated requests and unclicked sites need no new measurements. Auxiliary coins independent of the circuit for a randomized rule can be drawn first, since the estimates are uniform in deterministic rules. The same probabilities would be obtained by full number detection and discarding the other counts.

In particular, **at every positive photon density and filling**, given a prescribed even $n=\rho m+O(\sqrt{m\log m})$ with fixed $\rho>0$, we can sample the mask conditional on exactly $n$ photons at any squeezing, with the same additional counts and accuracy at the corresponding parameters $\alpha,s=\rho/\alpha$. This holds also with the larger fraction of [mixed.md](mixed.md) under its strict inequality. In this fixed-total statement the input in the active space is the state proportional to
\[
                 \left(\sum_{i=1}^k (a_i^\dagger)^2\right)^{n/2}|0\rangle.
\]
Thus it is a pure-sector sampling theorem. Reporting the total imposes just one aggregate number constraint. The general distribution of all the individual counts is a different problem.

## 1. Typical leaves of the rule

After fixing $n,S$ in the Haar average, the photon counts on the $h=|S|$ clicked sites form a uniform positive composition of $n$. A deterministic rule has leaves specified by distinct clicked sites with counts $l_1,\ldots,l_b\ge1$. Each such leaf is the intersection of the prescribed occupations with $n,S$, since they force all the intermediate answers and choices. As in mixed §5 we may pad a shorter list with arbitrary new clicked sites up to the intended cap, or stop at $h$. Under the Haar average the ordered answers have the law of the positive composition in any prescribed order. In particular the tail estimates below are uniform over the rules.

Use $|n-ks|+|h-mp|\le K\sqrt{m\log m}$ for a fixed sufficiently large $K$ to discard any prescribed inverse polynomial mass by [window §4](window.md). For $\beta>1$ we will also permit the broader total cutoff of theorem §2, with no need to test $h$ in the algorithm. On the indicated typical counts, the composition is obtained from independent positive geometrics of mean $n/h$ at conditioning cost $O(\sqrt m)$ by Stirling. Hence at $b\le C\log m$ the probability of $\sum l_i>D\log m$ can be made smaller than $m^{-B}$ for any prescribed $B$ by choosing $D$ sufficiently large. Use a fixed small positive tilt in the uniform exponential moment interval. At $b\le m^{2/3-\xi}$ we can impose $\max l_i\le D\log m$ with the same accuracy by the union bound. All discarded masses here are Haar means of actual probabilities. In the first case there are at most polynomially many retained answer strings at a fixed $n,S$, by counting compositions through the cap $D\log m$.

## 2. Informative case $\beta>1$

We prove the extension of (A) of theorem.md to nonnegative weight estimates on the leaves, including $n$. The root finding, eligibility and all pilot choices use only $U,S$. Marking the sites amounts to inserting the product $P$ of their number projections **after** the mask projection. The amplitude window replacements of [localize](localize.md) and [curvature](curvature.md) give the same integrated error summed over leaves. Indeed at fixed $n,S$ the leaf projectors are orthogonal with sum identity on this subspace. They are all applied to the same amplitudes. In particular the sum of squared errors is unchanged, and the sum of absolute probability errors is controlled by Cauchy–Schwarz. Failures under the true law can be charged to the original mask. The total cutoff discards the same tail, and the leaf count cutoff costs only the mass estimated in §1.

We keep the **unmarked** pinned lower bound and positive moment in (B) of theorem §3 for the base normalization. Each windowed leaf probability lies below $P_w$ by projection, so it has the same positive moment upper bound. For the conditional evaluation at each retained leaf use [subspace §4](subspace.md) and [packetspin](packetspin.md) with
\[
          X=\Pi_s I_Q^\dagger W_2^\dagger P W_1 I_Q\Pi_r
\]
in (2) of the latter file. Only here $s$ denotes a residual count in the second integrand. The following verifications give the last estimate in (B) to arbitrary inverse polynomial order for **each** retained leaf, with constants uniform in it.

1. The support in $E$ is unchanged as an upper bound on the support, since the input components perpendicular to $E$ are killed already by $W_j I_Q$. The mean-square amplitude upper bounds including all truncation costs hold by contraction under $P$. In (8) of packetspin the two positive diagonal tests use $W_j^\dagger P W_j\preceq W_j^\dagger W_j$ and the tensor product order, so the **old** bound applies. In particular all large and central spin estimates and the positive harmonic expansion are preserved.
2. For (11) of packetspin, in the unprojected transform the additional restriction at a marked site projects the two Hilbert–Schmidt vectors on the output side. Their tilted norms are bounded by the original tilted norms, with no displacement cost since the displacement in that proof is unitary between the two vectors. On the positive fraction used for the angular loss discard all marked sites. This still leaves a positive fraction and proves the first bound in (11). The projected bound uses the same spin estimates as in step 1 and the nonnegative coefficients of (12) there. The harmonic truncation proof is unchanged.
3. For the computation in [packetcost §§2–3](packetcost.md), insert the corresponding number projection between the two maps at each marked site in (3). The degree-zero modulus is still at most one, and the coefficient bound (4) follows as before using contraction on the output in Hilbert–Schmidt Cauchy–Schwarz. The phase and displacement deletions use the same bounds, losing only $O(\log m)$ sites in the strict phase estimate. Keep **all** marked factors exactly through the required degrees. The product of their weighted norms is polynomial. In fact use (4) there at $\tau=m^{-1/10}$ for each site. The sum over its homogeneous degrees in the squared norm is bounded by
\[
      C\exp(C\Delta_i^2+C\tau |b_i|^2)
                   \sum_{p,q\ge0}(\delta/\tau)^{p+q},
        \qquad \delta=\sqrt{\lceil K_3\log m\rceil/m}.
\]
The deviations have squared sum $O(\log m)$, and $\tau\sum_i |b_i|^2=o(1)$ on the integration box. The proof with a fixed number of corrections applies to the unmarked factors, so (2) of packetcost holds by choosing this fixed number and the Monte Carlo budget after including the polynomial loss.
4. For a marked site at number $l$ the kernel of $S_{2,i}^\dagger |l\rangle\langle l| S_{1,i}$ in (7) of packet has, besides the linear exponentials, the factor
\[
       (\bar\zeta_{2,i}+\sqrt a\,\bar z')^l
       (\zeta_{1,i}+\sqrt a\,z)^l/l! .
\]
The one-mode Gaussian trace of packetcost §4 with this polynomial is evaluated by moments or by two additional linear sources. There are only $O(\log m)$ powers required. In the global calculation keep the product on marked variables through the bidegree cutoff, then use the same determinant and source formula as in §4 there. There are $O(\log m)$ such site variables but only $O(\log m)$ **total degree** in them. Their monomial count is at most $\binom{C_1\lceil\log m\rceil}{C_2\lceil\log m\rceil}$ for some fixed integers $C_1>C_2$, by stars and bars. This remains polynomial when keeping the corresponding collection of linear sources in the final Gaussian contraction, by the same total-degree cap. The variables used to track orders of order $m$ still number only a constant. Thus no array with $m^{\log m}$ entries is needed. The expanded term and derivative bounds in §5 there apply with the same form $2^{\operatorname{poly}(m)}$.

These changes prove the conditional error as claimed. Return estimates clipped separately to $[0,\min(1,m^{C_3}W_*)]$. The transfer proof in theorem §5 therefore applies with exactly the unmarked volume, determinant and polynomial base bound. Sum the conditional error over the polynomial number of leaves per mask and the polynomially many grid points. The exceptional returned mass bound also only incurs a polynomial. The unwindowed physical errors on good roots and true mass on the exceptions were addressed above. Increasing all requested accuracy exponents gives
\[
       \mathbb E_{U,\mathrm{coins}}\sum_{S,n,\mathrm{leaf}}
                  |\widehat P_U(S,n,\mathrm{leaf})-P_U(S,n,\mathrm{leaf})|
                                  \le m^{-A}                     \tag{1}
\]
eventually for each fixed $A>0$.

First sample the mask by [excursion](excursion.md) to the desired mean accuracy. At this mask compute the polynomial list of estimates with fresh coins and sample after normalizing, with any fallback at total weight zero. Under the exact mask distribution the extra TV cost is bounded by the left hand side of (1) since conditional normalization costs at most twice the absolute mass errors in $\ell^1$. Formally one can preassign the estimator coins separately at every mask before drawing the mask. The mask sampling error itself is added only once by TV contraction. Dyadic weights and rounded draws with polynomial precision suffice as in excursion §5. This gives the joint sampler at $\beta>1$.

## 3. At and below $\beta=1$

Here $b\le m^{2/3-\xi}$. We need no enumeration of the leaves. We will evaluate an approximate density at a **single proposed leaf**. Write $s=n/2$ for the pair count in this section, and use $k_0$ for a fixed harmonic degree. Keep the typical bounds in §1, including $\max_i l_i\le D\log m$. In the $h$-dimensional clicked space write $M'$ for the diagonal trace-one projector normalization on the specified leaf, with a uniform positive composition of
\[
                    n'=n-\sum_{i=1}^b l_i
\]
on the other $h-b$ sites. This is well defined for all retained leaves of positive reference mass. All relevant ratios stay in compact interiors since $n/h\to1+\rho>1$ and $b\log m=o(m)$. Write $M$ for the unmarked all-positive normalization. Use $T_s=g_s/G_s$, the plane density of [containment §1](containment.md), and $V$ for a Haar rotation within that plane. Its normalized projected input is $\tau$. Relative to the Haar-averaged probability of this leaf at $n$, its density is
\[
 L'=T_s D_n(h)\operatorname{tr}
                  [M' V^{\otimes n}\tau(V^\dagger)^{\otimes n}].
\]
This follows by twirling within the plane and using the containment probability. The two identities (2) of containment apply verbatim with
\[
       B_J=p_{M'}(J)/p_{F_h}(J),\qquad
       R_J=p_I(J)p_{M'}(J)/p_{F_m}(J).
\]
Indeed the spin dimensions and projected spin masses in that calculation do not depend on the detector, and the multiplication by its spin ratio is the final step. This applies separately even to leaves that specify different sites.

Project $M'$ orthogonally onto $\operatorname{ran}\mathcal R_{k_0}^*$ as in [harmonics §1](harmonics.md), putting $P_J=p_{M'^{[k_0]}}(J)/p_{F_h}(J)$ and writing $L'^{[k_0]}$ for the resulting signed estimate. That section is independent of the particular detector. Thus $P_J$ is polynomial of degree at most $k_0$ in $Y_J=J(J+1)$, its transform matches the original through order $2k_0$ and (2) of that file holds. In particular the mean absolute error satisfies (3) of [continuation](continuation.md) with these new $B_J,R_J,P_J$. We bound the terms of that inequality.

### Central spins

Choose $0<\gamma<\min(\xi/8,1/32)$, $\omega=1/3-2\gamma$ and $J_0=\lfloor m^{2/3+\gamma}\rfloor$. Use $f_A(z)=\sum_J p_A(J)\mathsf P_J(\cosh z)$ with $\mathsf P_J$ the Legendre polynomial. The exact factorization is
\[
              f_{M'}(z)= f_{M(h-b,n')}(z)
                                 \prod_{i=1}^b \mathsf P_{l_i}(\cosh z), \tag{2}
\]
where $M(d,t)$ denotes the positive-composition state for $d$ sites and $t$ particles. It follows by applying the color rotation separately in each factor and taking the diagonal trace. A fixed occupation $l$ in both colors is spin $l$ at weight zero.

Set $w=m^\omega z$, $C_m=(n/m)(1+n/h)$. On $|w|\le 3$,
\[
 \frac{f_{M'}(z)}{f_{F_h}(z)}=O(1),\qquad
 \frac{(m^{-(2-2\omega)}\mathcal D)^j f_{F_h}(z)}{f_{F_h}(z)}
                     =(C_m^2 w^2/4)^j+o(1),\qquad
          \mathcal D=\partial_z^2+\coth z\,\partial_z .            \tag{3}
\]
For the first bound use (3) of harmonics. The unmarked quadratic coefficients in the exponents for the smaller positive composition and the full flat state differ by $O(b\log m)$, by differentiating $t(1+t/d)/4$ at these ratios. Their analytic remainders are $O(m|z|^4)=o(1)$. Each Legendre factor is a moment generating function of a centered symmetric variable in $[-l_i,l_i]$, so its modulus is bounded by $\exp(l_i^2|z|^2/2)$ by convexity and $\cosh x\le e^{x^2/2}$. The total exponent cost is $O(b\log^2 m\, m^{-2\omega})=o(1)$. These are bounds on analytic quotients since the flat prefactor has no zeros there. For the second assertion use the conjugation of harmonics §2. The square of the leading log derivative contributes the multiplier $C_m^2 w^2/4$. Before scaling, the mixed term costs $O(m)$ and second derivatives of a bounded analytic quotient cost $O(m^{2\omega})$ by Cauchy on slightly larger disks. The $\coth$ singularity is removable on the even functions, with the same bounds. Both orders are smaller than $m^{2-2\omega}$.

As in (4)–(5) there, matching through $w^{2k_0}$ has a uniformly invertible limiting diagonal system by (3). Hence $P_J$ has uniformly bounded coefficients at fixed $k_0$ in powers of $Y_J/m^{2-2\omega}$, so $P_*=\max_J |P_J|$ is polynomially bounded. On $|w|\le1$ the difference of the two matched transforms has modulus at most
\[
                          C_{k_0}|f_{F_h}(z)|\,|w|^{2k_0+2}.
\]
Invert for $J\le J_0$ on the ellipse with $\lambda=2\max(J,\sqrt m)/(m C_m)$ and $z=\lambda+i\theta$. The small arc uses $|f_{F_h}(z)|\le C e^{m C_m(\lambda^2-\theta^2)/4}$. The complementary arc has $m\theta^2\gtrsim m^{1-2\omega}$ whereas $m\lambda^2=O(m^{1/3+2\gamma})=o(m^{1-2\omega})$. There use (11) of [twocopy](twocopy.md) on the smaller all-positive group and the flat group, and (2) with the Legendre factors bounded by $\exp(\lambda^2\sum l_i^2/2)$. The derivatives on the flat factor cost polynomial losses by the Cauchy disks of harmonics §3.

For detail, the inversion kernel on the ellipse, including all measure factors, is bounded by $m^{C_0}e^{-J\lambda}$ uniformly even at $J=0$, by the series for $Q^*_J$ of twocopy §3 and $\lambda\gtrsim m^{-1/2}$. The flat mass has lower bound $m^{-C_0}e^{-J^2/(m C_m)}$ by Stirling since $J_0^4/m^3=o(1)$. The cost from $-J\lambda+m C_m\lambda^2/4+J^2/(m C_m)$ is bounded. Integrating the extra power of $|w|$ against the Gaussian and absorbing the negligible complementary arc yields
\[
 \max_{J\le J_0}|B_J-P_J|
 \le C_{k_0}m^{C_1}\big[m^\omega(m^{-1/2}+J_0/m)\big]^{2k_0+2}
 \le C'_{k_0}m^{C_1-2\gamma(k_0+1)},                              \tag{4}
\]
where $C_1$ is independent of $k_0$. Thus arbitrary inverse powers are available by fixing a sufficiently large degree.


### Remaining spins

For $J_0<J\le c_0 m$ with sufficiently small $c_0>0$,
\[
 B_J\le m^{C_2}\exp\left(C_2 \frac{J^4}{m^3}
                     +C_2 b\log^2 m\,\frac{J^2}{m^2}\right).      \tag{5}
\]
Indeed at real $\lambda=2J/(m C_m)$ use $\mathsf P_J(\cosh\lambda)\ge e^{J\lambda}/(2J+1)$ in (2), the real version of the bound on the marked factors, and (3) of harmonics for the unmarked factor. Its log is at most $O(1)+m C_m\lambda^2/4+O(b\log m\,\lambda^2+m\lambda^4)$. Use Stirling again with the quartic Taylor remainder for the flat mass.

Take the good plane condition $g_i/g_s\le m^{B} G_i/G_s$ for $0\le i\le 2s$. Its complement has probability at most $(2s+1)m^{-B}$ under $T_s$. On good planes
\[
              p_W(J)\le e^{-cJ^3/m^2}\quad (J>J_0)
\]
by (13)–(15) of [window §3](window.md), since the positive part of the curvature there is at most $O(\sqrt{\log m/m})$ at equality, and $J_0\gg (m^2\log m)^{1/3}$. For $\beta<1$ the proof is identical with strictly negative curvature throughout the interval to the left of the typical density by containment §3. In particular the negative quadratic bound on that bounded interval implies the negative cubic bound used in (14) of window, and the positive-side pieces of length $O((m^2\log m)^{1/3})$ in pair number have nonpositive tangent remainder. This reasoning holds for every fixed $B$. Taking $c_0$ small, (5) is absorbed by this decay, since $b\log^2 m=o(J_0)$. The projection terms bounded by $P_*$ have negligible sum in the whole range $J>J_0$ as well.

Finally $M'\preceq e^{O(b\log m)}M$ since the ratio of the two composition counts
\[
                   \binom{n'-1}{h-b-1}/\binom{n-1}{h-1}
\]
is at least $e^{-O(b\log m)}$. This follows by decreasing $n$ and $h$ one at a time, with each step costing a bounded ratio on the compact interior. The spin test is positive on the tensor square, so this costs a factor $e^{O(b\log m)}=e^{o(m)}$ on $R_J$. By (13) of twocopy and the ensuing strict separation of rates for $J\ge c_0m$, the sum of the new $R_J$ there is exponentially small. This is the step using the integer sign certificate.

Now use (3) of continuation with $J_1=\lfloor c_0m\rfloor$. Given the desired power, first take $k_0$ sufficiently large in (4), then $B$ sufficiently large to absorb $\sqrt{P_*}$ on bad planes. This proves arbitrary inverse polynomial mean absolute error for $L'^{[k_0]}$ uniformly over the retained leaves.

### Polynomial implementation

The same polynomial cap works for all the projected likelihoods. In fact
\[
                      |L'^{[k_0]}|\le m^{O_{k_0}(1)} T_s
\]
by character convolution as in [fixedplane §5](fixedplane.md). Equivalently the internal score is the projection of a nonnegative function of mean one on the rotation group onto the representations of orders at most $k_0$. Their summed squared dimensions are polynomial at fixed $k_0$, bounding the projection kernel. Also $\mathbb E T_s^2$ is at most polynomial, by Jensen applied to the **unmarked** full likelihood. On the strict side this follows from twocopy §5. At equality the summation bound of [rates §3](rates.md) on our wider windows has $K_1=O(\sqrt{\log m})$ since $\theta_m=O(\sqrt{\log m/m})$ there. The supremum of $K_1y^2-\mu y^4/2$ is then $O(\log m)$, which suffices. Thus taking positive parts and clipping at a large polynomial cap gives any desired inverse power error, using the second moment of the projected likelihood divided by the cap for the extra clipping cost.

Use the rational least-squares algorithm of harmonics §4. In the right hand side of its Gram system take the mean under the specified composition, fixing the marked coordinates in the recursion. The unweighted Gram matrix stays the same. Use (6) of that file with the resulting coefficients. Polynomial degree in the occupation variables is fixed, and all bit lengths remain polynomial by the same determinant bounds. For input precision, (in the notation of continuation §3) a uniform upper bound on $C_k'$ with polynomial bit length follows directly by bounding the Gram determinant below by one after clearing its composition-count denominators, and using the binomial bound $(1+n)^{k_0}$ for each right hand side entry. The same tensor telescoping estimate thus gives the requested rounding cost **uniformly**, without enumerating leaves.

For each trial propose the photon total and the uniform weak composition, and apply the given rule to the resulting mask and counts. Reject discarded leaves. Evaluate only that transcript's clipped likelihood and accept with probability equal to it divided by the cap. The proved bounds average with the reference masses, which sum to one. Therefore the normalization, timeout and rounding argument of fixedplane §5 gives polynomial time and the asserted mean accuracy. This construction works with superpolynomially many possible transcripts.

## 4. Prescribing the total

Use a squeezing with mean per active mode $\rho/\alpha$, or a rational mean within $O(1/m)$ giving the same estimates. At even $n=\rho m+O(\sqrt{m\log m})$ the pair-count probability
\[
       \frac{(k/2)_{n/2}}{(n/2)!}
          \frac{s^{n/2}}{(1+s)^{(k+n)/2}},
                    \qquad s=\sinh^2 r,
\]
is at least $m^{-D_0}$ for a fixed $D_0$ by Stirling and the quadratic bound on the log mass about its maximum. It is independent of the circuit by number conservation. The normalized input at this total is also independent of positive squeezing, since the squeezing parameter occurs in a common scalar at fixed pair degree.

For the given circuit run independent trials of the joint sampler of this file or [mixed.md](mixed.md) through $\lceil m^{D_0+2}\rceil$ attempts and keep the first output of total $n$, with arbitrary fallback. The ideal joint sampler times out with probability at most $e^{-m^2}$. For each circuit a coupling of the entire list costs at most the number of trials times the single-trial TV, so the same inequality holds in Haar mean. Increase the requested accuracy exponent accordingly. This proves any fixed inverse polynomial accuracy in mean, and hence the assertion by Markov. Finite exceptions in this proof and §§2–3 can use enumeration as in the main theorem, restricting to total $n$ directly in the fixed-sector case.

