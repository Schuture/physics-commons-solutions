# Tests involving just level spacings on paired intervals

**Proved as implications.** Here are alternative checkable inputs for the conditional theorems in INTERVALS and LONG_TIME. They use just eigenvalue lists of ordinary physical periods, with no branch matching in the test. Two field samples on the same interval are **correlated**. This qualification matters. An unweighted spacing assumption on a single copy is a different hypothesis.

## 1. Tests — **proved as implications**

Use the interval ensemble in INTERVALS §1. Write \(n=|B|\), \(U(h)=U_B\), and \(G(U)\) for the minimum chord spacing, zero at a repeated eigenvalue. Independently of the sample take iid \(v_x\) uniform in \([-1,1]\). For \(0<t\le1\) set
\[
   G_t=G\!\left(U(h+t v)\otimes U(h)^*\right).                    \tag{R1}
\]
Use the same bonds and kicks in the two factors. Equivalently, take spacings among all \(4^n\) quotients of one eigenvalue from the first list by one from the unshifted list. The star means the adjoint. Apply any of the following tests to every required version of the endpoint convention, one version at a time, with uniform constants. As in INTERVALS, for uniform fields modulo \(2\pi\) one can use just unmodified open chains and do the endpoint reduction **after** inferring the one-copy hypothesis.

* Let \(0<\delta\le1\), and let \(T\) be independent with \(\Pr(T\le t)=t^\delta\) on \([0,1]\). The input
  \[
       \Pr\{G_T<u\}\le C_0^n u^\nu,\qquad
       0<u<1,\qquad \delta/2<\nu\le\delta                         \tag{R2}
  \]
  implies S of INTERVALS with exponent \(\nu(2\nu-\delta)/\delta\), allowing a change of \(C_0\). For uniform \(T\) this asks for an exponent strictly above \(1/2\). The perturbation amplitude in that case is macroscopically distributed.
* The input
  \[
        \Pr\{G_t<t u\}\le C_0^n u^\kappa,\qquad
                     0<t\le1,\quad 0<u<1,\quad\kappa>0             \tag{R3}
  \]
  implies S, allowing a change of constants. For uniform fields on the circle, S also implies (R3) and implies (R2) for sufficiently small fixed \(\delta>0\).
* A test at **two prescribed amplitudes** suffices for the polynomial hypothesis of LONG_TIME. For its threshold \(u=\gamma^{pn}\), require
  \[
       \Pr\{G_{\sqrt u}<u\}
        +\Pr\{G_{u^2/(32n)}<u^3\}
                          \le \gamma^{b(1+\log n)}                 \tag{R4}
  \]
  with some fixed \(b>0\). This suffices for (T3)–(T5) at all times, almost sure norm convergence of the spin averages and strict positivity at every site.

These statements also hold when each field law varies with position, provided one uses all endpoint conventions and, for the converse, the shifted law satisfies the same uniform S bound. No conclusion here requires a spacing estimate on an effective operator from the iterative construction.

## 2. A flat pair yields a small product gap — **proved**

For one endpoint version write \(m=m(B)\) from (I1) and \(s_0=G(U(h))\). Deterministically \(G_t\le s_0\) by taking the same shifted eigenvalue twice in two different quotients. Suppose \(s_0\ge s\), with \(0<u\le s\le1\), and \(m<u\). Some pair \(i,j\) has all field derivative differences smaller than \(u\) in modulus. For
\[
                   0<t\le us/(32n)
\]
the period moves by at most \(nt\) in norm. Match the eigenvalues uniquely in disjoint disks around the unshifted levels as in INTERVALS §4.3. Along the path from 0 to \(t\), the norm change of each eigenprojection is at most \(2nt/s\), by expanding a new eigenvector in the original basis. Hence the expectation of any \(Z_x\) in that state changes by at most \(4nt/s\) by the rank-two trace norm bound. The shifted angle difference of the pair has derivative in the \(v\) direction of magnitude at most \(nu+8n^2t/s\le2nu\), by the field derivative formula in (I1). Using the quotients of each of these two levels by its own initial value gives
\[
             G_t\le 2nut< u^2s .                                  \tag{R5}
\]
This argument is deterministic for every direction in the cube.

Under (R2) it follows that
\[
 \Pr\{m<u\}\le C_0^n\big[s^\nu+
                     (32n)^\delta u^{2\nu-\delta}s^{\nu-\delta}\big].
\]
Indeed separate \(s_0<s\) and integrate (R5) over \(T\le us/(32n)\) for the rest. Take \(s=u^{(2\nu-\delta)/\delta}\). Under (R4) just take \(s=u\) in the same reasoning with the two deterministic values of \(t\). Under (R3) use these values and the ratios \(\sqrt u\) and \(32nu\), respectively. When a ratio exceeds one the trivial probability bound suffices. Factors polynomial in \(n\) are absorbed by \(C^n\) for S. For (R4) the union over at most four endpoint choices costs only a fixed factor, absorbed by decreasing \(b\) for all sufficiently small \(\gamma\). This proves the stated sufficient conditions.

## 3. The reverse test — **proved**

Suppose S holds with exponent \(\nu_0>0\) both at the base and shifted marginal laws, uniformly in \(0<t\le1\). Uniform fields modulo \(2\pi\) are an example where the laws agree. Set \(0<\eta<1\) and discard samples with \(m(h)<\eta\) or \(m(h+tv)<\eta\), costing at most \(2C_0^n\eta^{\nu_0}\). We show on the remaining event, with probability measured under the original law,
\[
           \Pr\{G_t<t u,\ \text{remaining event}\}
                           \le C^n u/\eta^3.                        \tag{R6}
\]
For \(u\ge\eta\) this is automatic. Otherwise if a close pair exists, the two shifted levels must be distinct. Fix all base data and any pair of denominators (unshifted levels, possibly identical). For the two shifted levels there is some coordinate \(x\) in which the gap velocity has magnitude at least \(\eta\).

Fix the other components of \(v\). Partition the interval of shifted \(h_x\), of length \(2t\), into at most \(1+64t/\eta^2\) pieces of length at most \(\eta^2/32\). In any piece containing a remaining sample, use one such point as the base for labeling the \(2^n\) simple branches throughout the piece. Disks and the projection comparison of §2 apply on the whole piece. For any pair whose velocity difference in this coordinate has modulus at least \(\eta\) at some remaining sample in the piece, it has modulus at least \(\eta/2\) throughout by that comparison from the witnessing point. Its sign is constant and the total angle variation is at most \(2\eta^2/32\). Thus for this pair the preimage of chord distance \(<tu\) from the prescribed denominator quotient has length at most \(C t u/\eta\). The conditional density in that coordinate is \(1/(2t)\). Sum over the pieces, the at most \(2^{4n}\) pairs of numerator and denominator pairs, and \(n\) coordinate choices. This proves (R6). It needs no fixed labeling of levels across pieces.

Taking \(\eta=u^{1/(\nu_0+3)}\) proves (R3) with \(\kappa=\nu_0/(\nu_0+3)\). Finally, for \(0<\delta<\kappa\), integrate (R3) under the law in (R2), using the bound 1 for \(t\le u\) and \(C_0^n(u/t)^\kappa\) for the rest. This gives (R2) with exponent \(\delta\) and an extra constant at most \(1+\delta/(\kappa-\delta)\). The use of a singular law of the auxiliary amplitude allows an equivalence even for small \(\nu_0\). It changes no drive or physical disorder law.

## 4. Uniform-amplitude check at two solvable limits — **proved**

For \(g_x=0\) everywhere, arbitrary bonds and the bounded field laws, (R2) holds for uniform \(T\), for instance with \(\nu=2/3\). Indeed if shifted spin labels differ then the relative phase involves some \(v_x\) with coefficient \(\pm2t\). The conditional probability per pair is bounded by \(\min(1,C u/t)\). If only unshifted labels differ, use the corresponding \(h_x\) instead for a bound \(C u\). Integration in \(t\) and summation over pairs give the claim.

For \(J_x=0\) everywhere and \(|g_x|\le g_{\max}<\pi/2\) we again obtain (R2) with uniform \(T\), \(\nu=2/3\), uniformly in the individual kicks. The two product spectra have single-site phases \(\pm\omega_x(a)\) where \(\cos\omega_x(a)=\cos g_x\cos a\), \(0\le\omega_x\le\pi\), at \(a=h_x\) or \(h_x+tv_x\). For a pair of quotients the angle difference is therefore a sum of terms \(\pm2\omega_x(a)\) over all differing positions in the two lists. If exactly one position differs, its chord from zero is \(2\sin\omega_x(a)\ge2|\sin a|\). Each marginal \(a\) has bounded density and bounded support at fixed \(t\), giving probability at most \(C u\).

Otherwise choose a site where both positions differ, if one exists, or choose two differing positions on different sites when all differing sites are single. Condition on the remaining sites and \(t\). For the chosen two variables \(a,a'\), the joint density is bounded by \(C/t\) on the fixed supporting square. Indeed at the same site use the change from \(h_x,v_x\) with Jacobian \(t\), and at distinct sites use independence. Thus we need only bound a two-angle sublevel volume with Lebesgue measure, for an arbitrary target on the circle.

On the fixed interval of possible \(a\)'s the pushforward of Lebesgue measure by \(\pm2\omega_x\) modulo \(2\pi\) has bounded \(L^{8/5}\) density, uniformly in \(g_x\). There are a bounded number of monotone branches, and the derivative in modulus is at least \(2\cos(g_{\max})|\sin a|\) almost everywhere. On each branch the integral of the density to power \(p=8/5\) is bounded by \(C\int|\sin a|^{1-p}\,da<\infty\) by substitution. Summing the branch norms gives the bound. The convolution of two such densities has bounded \(L^4\) norm. For completeness, in the convolution integral split \(f(y)g(x-y)\) into the three factors \(f^{p/4}g^{p/4}\), \(f^{1-p/4}\), \(g^{1-p/4}\). Use Hölder with exponents \(4,8/3,8/3\), then integrate the fourth power in \(x\) and use Fubini. This gives \(\|f*g\|_4\le\|f\|_p\|g\|_p\). The mass in a chord neighborhood of radius \(u\) is at most \(C u^{3/4}\). Restoring the density bound and integrating \(\min(1,C u^{3/4}/t)\) over \(0<t<1\) gives \(C' u^{2/3}\), since \(u^{1/12}(1+|\log u|)\) is bounded. Sum over the at most \(2^{4n}\) pairs. The proof applies to the endpoint versions too.

## 5. A single test using velocities alone — **proved as an implication**

There is also a simplification in the other direction. Write \(V_*(B)\) for the statistic of (I1) with the spacing entry removed, i.e. the minimum, over the same endpoint versions and all distinct pairs, of their maximum absolute difference of field derivatives. As in that condition assign zero at degeneracies. Then for \(0<u\le v\le1\),
\[
         \Pr\{m_*(B)<u\}\le\Pr\{V_*(B)<v\}+C^n u/v .              \tag{R7}
\]
Indeed for a pair causing the first event off the first event on the right there is a field with velocity difference at least \(v\), and the chord is below \(u\). Apply the elementary counting and change of variables in (B25) of BOOTSTRAP with this field. The phase velocity formula uses \(Z_x\) for its right generator, so the Laurent degree of the determinant for the ratio is at most \(2\cdot4^n\) in that circle variable. There are at most \(C_H\) turns in the field interval. The spectrum is simple almost surely by (W10)–(W11) even with a frozen endpoint, hence on almost every such line the multiple points are finite by analyticity. Sum over the \(n\) possible coordinates and at most four versions. This argument uses no multiscale estimates.

Consequently S is equivalent, allowing a change of constants and exponent, to (I2) with \(V_*\) alone. For the reverse implication from the velocity test of exponent \(\nu\), take \(v=u^{1/(1+\nu)}\) to get exponent \(\nu/(1+\nu)\). The direct implication follows from \(m_*\le V_*\). At the single threshold of LONG_TIME it suffices to bound the probability of \(V_*<\gamma^{pn/2}\) by \(\gamma^{b(1+\log n)}\) with any fixed \(b>0\). Indeed the second term in (R7) for \(u=\gamma^{pn}\) is at most \(\gamma^{pn/4}\) for small enough \(\gamma\). This is another conditional input, checked in the product limits of INTERVALS and by the same elementary reasoning when the kick vanishes. Equation (R7) does not remove the unknown small-velocity probability in the interacting chain.

**Numerical.** verify_encoder.py tests the degree and coarea estimates in (R7). The script verify_replica.py checks the quotient list, drift estimate (R5), slope comparison of (R6), power balances, amplitude integration, derivative lower bound and discrete convolution estimates. The tests at nonzero bonds and kicks are finite matrix checks only.

**Unresolved.** (R2)–(R4) are hypotheses for the interacting nonzero-kick chain on arbitrarily long intervals. In particular a simulation with two completely independent samples does not test (R1).
