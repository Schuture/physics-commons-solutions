# Maximal spin loss, unavoidable exceptional sites and fluctuations

**Proved.** The time-averaged law in RESONANCE also controls the largest instantaneous loss over a long interval. Its leading coefficient is twice the mean plateau loss. This needs a simultaneous recurrence estimate since up to four different frequencies occur for one spin. I give a uniform argument even for bonds varying with \(g\). I also give an obstruction to polarization uniformly over all sites and a fluctuation law, following up on the Poisson-integral question raised for the static chain by [DelicateNorman in #1929](https://github.com/OpenRSI-Foundation/physics-commons/issues/1929).

## 1. Statements — **proved**

Use the original two-layer kicked chain, uniform positive kick \(g\), iid uniform longitudinal angles and the notation of RESONANCE §A. Use any one of the following averaging horizons \(B\).
* \(B=\lfloor\exp(g^{-1/500})\rfloor\) unconditionally by (A1).
* \(B=N_{\rm long}\) unconditionally by (T4), with the dependencies of LONG_TIME.
* \(B=\infty\) for the bond models of Theorems P and W, and under the hypothesis of the conditional part of LONG_TIME.

Write \(Q\) for any integer in \([\lfloor g^{-4/3}\rfloor,\lfloor g^2 B\rfloor]\) with no upper restriction for \(B=\infty\). Also allow \(Q=\infty\) then. In finite volumes or with the thermodynamic limit taken first, define
\[
     P_{j,Q}=\sup_{0\le n\le Q}(1-C_j(n)),\qquad
     G_{j,n}=2\tau_s w(\theta)\sin^2(n\Omega).
\]
Uniformly for small \(g\),
\[
\begin{split}
 \mathbb E\sup_{0\le n\le g^{-4/3}}
                |1-C_j(n)-G_{j,n}|&\le C g^{1+1/50},             \tag{E1}\\
 \mathbb E|P_{j,Q}-2 A_j|&\le Cg^{1+1/600},\\
              \mathbb E P_{j,Q}&=2\sin g+O(g^{1+1/600}).         \tag{E2}
\end{split}
\]
Equation (E1) has no spectral or weak-link hypothesis. The same is true of the following **infinite-time obstruction**. At each fixed sufficiently small \(g\) on the line, almost surely,
\[
    \liminf_{l\to\infty}
       \frac{\#\{j\in[-l,l]:\mathcal M_j\le 15/16\}}{2l+1}
                        \ \ge\ 2g/\pi-C g^{1+1/50}.              \tag{E3}
\]
At each of these sites the operator-norm distance from \(Z_j\) to **every** invariant observable is at least \(1/4\). Thus an everywhere uniformly close conserved-spin requirement with errors vanishing with \(g\) would be false. This is compatible with retention of strictly positive memory everywhere and a set of near-polarized spins of high density.

## 2. Fixed times and upper bounds on the peak — **proved**

For (E1) repeat RESONANCE §§C–D with the filter \(1-\operatorname{Re} z^n\) in (D2). The only needed changes are as follows.
* In (B9) use the single tracial Hilbert space at time \(n\) and half the squared distance of the two spins. All telescoping and support comparisons there apply at that time with the same constants. The scalar good event and all discard and trigger probabilities are unchanged. The bounds using \(F_N\le2A_j\) now use \(G_{j,n}\le2A_j\).
* In (D1) the eigenvalue error is \(O(g^{1.376})\). Use \(|z^n-(z')^n|\le n|z-z'|\) on the circle. Only in the case of the trigger direction \(\pm e_j\) is there a reference off-diagonal mass, then \(A_j\). The phase term is bounded by \(C g^{1.376-4/3} A_j\) and the loss after changing just phases is still at most \(2A_j\). This phase error has expectation \(O(g^{1+1.376-4/3})=O(g^{1+1/50})\) since \(\mathbb E A_j=\sin g\). In the other case all reference weights see zero change.
* The eigenvector, basis and boundary errors in square root are still \(O(g^{.326})\) on the trigger event, with the same comparison in the scalar case as before. Squaring and averaging over the trigger event gives the two terms following (D4). The identity \(G_{j,n}=2\tau_s w\sin^2(n\Omega)\) follows from (D2) with this filter.

This proves (E1) with the supremum inside the expectation.

Put \(B_N=N^{-1}\sum_{k<N}\alpha^k Z_j\). For finite \(N\le B\),
\[
  1-\|B_N\|_{2,\tau}^2=\frac2{N^2}\sum_{k=1}^N k L_k,\qquad
  \|Z_j-B_N\|_{2,\tau}^2=2L_N-\frac2{N^2}\sum_{k=1}^N k L_k.       \tag{E4}
\]
The first equality counts differences of time indices, and the second expands the square. Each expression differs from \(A_j\) in mean absolute value by at most \(C(g^{1+1/50}+1/(N\sin g))\) by the horizon estimate, \(|F_k-A_j|\le1/(k\sin g)\), and \(0\le A_j\le1\). Also
\[
 \sqrt{2(1-C_j(n))}\le 2\|Z_j-B_N\|_{2,\tau}+2 n/N,
\]
by shifting the average and using the isometry. For finite \(B\) take \(N=B\) to obtain \(\mathbb E (P_{j,Q}-2A_j)_+\le Cg^{1+1/50}\), using \(Q/N\le g^2\) and \(\|Z_j-B_N\|_{2,\tau}\le2\). For \(B=\infty\), decompose into invariant and orthogonal parts as in NOTES §1 to get \(P_{j,\infty}\le 2(1-\mathcal M_j)\). The same upper estimate follows from the all-time horizon bound.

For (E3) use the **first** formula of (E4) at \(N=\lceil g^{-3}\rceil\), available from (A1). Whenever \(1-\|B_N\|_{2,\tau}^2\ge1/16\), projection gives \(\mathcal M_j\le15/16\). Fix any one of the neighbor patterns. With probability \(2g/\pi\) its angle has distance at most \(g\) from \(\pi\mathbb Z\), and then \(w\ge1/2\) so \(A_j\ge1/8\). Markov's inequality for the first approximation in (E4) shows that this local test succeeds with probability at least \(2g/\pi-C g^{1+1/50}\), even conditional on all bonds. At fixed \(g\) the test depends only on fields within distance \(N\) by finite propagation. Conditional on the bonds the variance of its count in \([-l,l]\) is at most \(C N (2l+1)\) by disjointness at larger separations. The probabilities of falling any fixed positive fraction below the mean are summable on square radii. Interpolate by monotonicity and use all positive rational fractions. This proves (E3). The distance conclusion follows from the tracial orthogonal projection, since the distance to its range in that norm is \(\sqrt{1-\mathcal M_j}\) and the operator norm dominates the tracial norm.

## 3. Simultaneous peaks without a frequency separation assumption — **proved**

It remains to prove that the mean shortfall of the maximum of \(G_{j,n}\) from \(2A_j\) up to \(N=\lfloor g^{-4/3}\rfloor\) is at most \(Cg^{1+1/600}\). We can condition on all bonds. List the neighbor patterns with multiplicities, at most four, and denote their shifts in \(\theta=h_j+\xi_i\) by \(\xi_i\). Work modulo \(\pi\) since both \(w\) and the cosine at twice the angle frequency are unchanged. Write
\[
          \sigma=1/500,\quad D=g^{-\sigma},\quad
                 M=\lceil D\rceil,\qquad u=g^{1/4}.
\]
The integral of each \(w\) outside distance \(gD\) from its own resonance is \(O(g/D)\) by \(|\sin\theta|\ge 2\,{\rm dist}(\theta,\pi\mathbb Z)/\pi\). Thus it suffices to bound the shortfall on each of the at most four windows, allowing overlaps.

Fix a window, translate its central shift to zero and use \(h_j+\xi_{\rm center}=g x\bmod\pi\) with \(|x|\le D\). Keep all shifts at distance at most \(2gD\) from this central shift modulo \(\pi\), writing the relative shifts as \(g d_i,\ |d_i|\le 2D\). The others have weight \(O(D^{-2})\) here and cost \(O(g/D)\) in the integral. Write \(m\) for the number kept, \(1\le m\le4\), and \(\Omega_i=\arccos(\cos g\cos(g(x+d_i)))\) with the representation near zero. Uniformly,
\[
       \Omega_i/g=\sqrt{1+(x+d_i)^2}+O(g^2(1+D)^3).                \tag{E5}
\]
Indeed \(1-\cos g\cos y=(g^2+y^2)/2+O((g^2+y^2)^2)\), and use \(1-\cos z=z^2/2+O(z^4)\) with \(z^2=O(g^2+y^2)\).

For each integer vector \(k\), \(|k_i|\le M\), with **odd** \(\sum_i k_i\), discard \(x\)'s for which
\[
                   \left|\sum_i k_i\sqrt{1+(x+d_i)^2}\right|\le u.
\]
The volume discarded in \(x\) for this vector is at most
\[
   2q\,\big[u(CMD)^{q-1}\big]^{1/q},\qquad q=2^m .
\]
Indeed multiply all \(q\) sign choices of the expression. This is a polynomial in the squared radicals by sign invariance, hence a polynomial in \(x\) of degree at most \(q\). The leading coefficient at degree \(q\) is \(\prod_{\epsilon_i=\pm1}(\sum_i\epsilon_i k_i)\), a nonzero integer because every factor is odd. The polynomial on the discarded set has modulus at most \(u(CMD)^{q-1}\). Factor it into linear factors over the complex numbers. A point in this set is within the indicated \(q\)-th root of one of the \(q\) roots. This proves the volume bound even when shifts coincide. Summing over at most \((2M+1)^4\) vectors and taking \(q\le16\) gives \(O(g^\zeta)\), with
\[
      \zeta=(1/4-30\sigma)/16-4\sigma=.003875>\sigma .
\]
Return to the angle measure by multiplying by \(g\). The shortfall is bounded by 2 on the discarded set.

For all retained \(x\) and every such vector,
\[
                       |\sin(k\cdot\Omega)|\ge c g u,               \tag{E6}
\]
since (E5) costs \(O(Mg^2(1+D)^3)=o(u)\) after division by \(g\), and \(|k\cdot\Omega|\le CMgD=o(1)\). Now use
\[
 \sin^{2M} z=\sum_{l=-M}^M(-1)^l c_l e^{2ilz},
 \quad c_l=4^{-M}\binom{2M}{M+l},\quad
       \sum_l c_l=1,\quad c_0\ge 1/(2M+1).
\]
Average \(\prod_{i=1}^m\sin^{2M}((p-q')\Omega_i)\) over independent uniform \(p,q'\in\{0,\dots,N-1\}\). Each Fourier term is its signed coefficient times the squared modulus of the geometric average at \(2 k\cdot\Omega\). Even-sum terms are nonnegative. Retain just the constant among these and bound all negative terms by (E6). The average is at least
\[
            (2M+1)^{-m}-C/(Ngu)^2\ge \tfrac12(2M+1)^{-m},
\]
since the error is \(O(g^{1/6})\) and \(4\sigma<1/6\). For some \(n=|p-q'|<N\) each individual factor is at least this lower bound since all are in \([0,1]\). It follows that
\(\cos^2(n\Omega_i)\le M^{-1}\log(2(2M+1)^m)\) for every kept \(i\), by \(1-z\le e^{-z}\). The shortfall from the kept part is at most \(C A_j(\log M)/M\). Its mean is \(O(g^{1+\sigma}\log(1/g))\), using \(\mathbb E A_j=\sin g\). Adding the other errors and applying (E1) proves the lower side of (E2).

## 4. Sample fluctuations — **proved**

Write \(Y_j=L_N\) for \(g^{-3}\le N\le B\), or \(Y_j=1-\mathcal M_j\) in the all-time cases, or \(Y_j=P_{j,Q}/2\) with \(Q\) as in (E2). Then
\[
                 \mathbb E|Y_j-A_j|\le Cg^{1+1/600}.              \tag{E7}
\]
In particular this is a comparison to a function of just \(h_j\) and the two neighboring bonds. The family of comparators \(A_j\) is independent conditional on the bonds. No such independence of the actual \(Y_j\)'s is presumed.

Here are two consequences for the ordinary weak ray \(J_x=g\) at interior sites. For a single site,
\[
                 \mathbb E Y_j^2=(13/40)g+o(g).                    \tag{E8}
\]
For \(l=l(g)\) distinct interior sites with \(lg\to\lambda<\infty\), the total \(\sum_{j=1}^l Y_j\) converges in law to a Poisson integral with intensity \((\lambda/\pi)dx\) and summand
\[
   a(x)=\tfrac14\left[\frac{1}{1+(x-2)^2}
                 +\frac{2}{1+x^2}+\frac{1}{1+(x+2)^2}\right].
\]
That is, for \(s\ge0\) the limiting Laplace transform is
\[
                  \exp\!\left[-\frac\lambda\pi
                        \int_{\mathbb R}(1-e^{-s a(x)})\,dx\right].\tag{E9}
\]
The same result holds with iid \(J_x=g b_x\) and a fixed bounded law of the \(b_x\)'s, replacing \(a(x)\) in (E9) by
\(\tfrac14\sum_{\epsilon,\eta=\pm1}(1+(x+\epsilon b+\eta b')^2)^{-1}\)
and averaging the integrand over independent \(b,b'\). For iid bonds of a fixed continuous law independent of \(g\), such as the all-time example (P1) with fixed parameters, replace the integrand by
\[
                        4(1-e^{-s/(4(1+x^2))}).
\]
Here continuous means atomless. These results take the indicated simultaneous limit of the number of probes and the kick strength **after** the thermodynamic prescription for each probe when using the infinite system. For the weak ray the true infinite-time conclusions still require the stated hypothesis.

To prove (E8)–(E9), (E7) allows the replacement for a second moment at one site since all quantities are bounded by 2, and for the Laplace transform at cost \(C s l g^{1+1/600}=o(1)\). Put \(a_0=\sin g\). For any bounded continuous \(\Psi\) on \([0,1]\), write \(A_j(h)\) for \(A_j\) as a function of the site field. With four shifts including repetitions, the change of variable of RESONANCE §E gives
\[
 \frac{\mathbb E_{h_j}[ A_j\Psi(A_j)]}{a_0}
    =\frac1{4\pi}\sum_{i=1}^4\int_\mathbb R
       \frac{\Psi(A_j(-\xi_i+\arctan(a_0 x)))}{1+x^2}\,dx .        \tag{E10}
\]
Take \(\Psi(u)=(1-e^{-su})/u\), continuously extended at zero. For the weak ray or \(J_x=g b_x\), each shifted argument of \(w\) divided by \(g\) tends, modulo the period before dividing, to \(x\) plus the corresponding difference of scaled shifts. The weights tend to the Lorentzian \(1/(1+y^2)\) at those arguments \(y\). In the right side of (E10), shift the variable back separately in each limiting integral. The four translated prefactors then sum to the four weights in \(4a(x)\). For fixed atomless bond laws there are almost surely four distinct shifts modulo \(\pi\), since each nonzero linear difference has an independent atomless term. Only the centered weight survives for each \(i\). Dominated convergence in (E10) now yields, after averaging over the bonds, the respective integrals in (E9) divided by \(\pi\) as limits of \(\mathbb E(1-e^{-s A_j})/g\).

Conditional on all bonds write \(q_j=\mathbb E_{h_j}(1-e^{-s A_j})\). Each \(q_j\le s a_0\) by (E10), and the logarithm of the conditional transform of the total comparator differs from \(-\sum_j q_j\) by \(O_s(l g^2)\), by expanding the logarithm. Under the bond laws just specified, \({\rm Var}(\sum_j q_j)\le C_s l g^2\) since nonadjacent sites use disjoint bonds. Use Cauchy–Schwarz and the Lipschitz constant one of \(e^{-x}\) on \([0,\infty)\) to replace the sum by its mean. This proves (E9).

For the interpretation as a limit law, partition the real line into unit intervals and use independent Poisson counts of mean \(\lambda/\pi\), each with independent uniform positions on that interval and independent marks when required. For fixed atomless bonds take four independent such processes, each with summand \(1/(4(1+x^2))\). The nonnegative sum of the summands has finite mean by integrability. Expanding the Poisson exponential series on each interval and multiplying gives (E9) by convergence of the partial sums. The transforms imply convergence in distribution here by the following elementary argument. Map each nonnegative total \(X\) to \(e^{-X}\in[0,1]\). For integer \(s\), (E9) gives convergence of all its moments, hence of expectations of polynomials and then continuous functions by uniform approximation. For example the Bernstein approximation follows by averaging a uniformly continuous function over the binomial sample mean, using variance at most \(1/(4n)\). The limiting variable is positive almost surely since the sum is finite. Continuous upper and lower cutoffs at each continuity point of its distribution now yield convergence of the original distribution functions there.

Finally, for a second-moment check set \(R=((1-a_0)/(1+a_0))^2\) and \(p_R(t)=(1-R^2)/(1-2R\cos t+R^2)\). Then
\[
          \mathbb E_{h_j} A_j^2
              =\frac{a_0^2}{16}\sum_{i,k=1}^4 p_R(2(\xi_i-\xi_k)).
\]
Indeed \(w(\theta)=a_0 p_{\sqrt R}(2\theta)\) by substitution, and \(p_v(t)=\sum_{k\in\mathbb Z}v^{|k|} e^{ikt}\) by two geometric series. Integrate the product. If \(\xi_i-\xi_k=g d\) for fixed \(d\), then \(a_0 p_R(2gd)\to 2/(4+d^2)\) by expansion at zero. For shifts \(g(-2,0,0,2)\) the ordered pairs at distances \(0,2g,4g\) have counts \(6,8,2\), giving \((6/2+8/4+2/10)/16=13/40\). This proves (E8).

**Numerical.** verify_peaks.py checks (E4), the single-frequency loss, the product-polynomial leading coefficient and odd-frequency argument, the nonnegative Fourier averaging identity, the power balances, the change of measure (E10), and the first two moments. The refined mesh for (E10) matters for shifts separated by fixed angles, where the change of measure creates narrow secondary peaks. The calculations are tests of the estimates only.
