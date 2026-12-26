# XVIIa. Direct proof of the upper bound using only unmarked partition functions

**Proved.** This gives (XVII.4) independently of XIII–XVII. In the chain of implications for (XXXI.1) one may simply use this section in place of XVI–XVII. The point is that the observed spins of the **ordinary** model are bounded functions of disjoint blocks, after conditioning on the microscopic configuration. This forces an eigenvalue of the ordinary transfer matrix to be close to its largest eigenvalue. The ordinary traces can detect this even when the microscopic single-site correlations are very small. We transfer only those traces.

## XVIIa.1 A lower estimate for the classical purity defect

Use XI.1 with the square construction A–G. Write \(a=mL^N,\ B=L^N,\ t_0=M\tau a/S\), and \(b_N=\vartheta_N+s\). Take \(m\) even and at least 16 with all the margins there. Write \(p^{\rm cl}(l,w)\) for twice the log of the classical partition function of width \(l\), height \(w\), minus that of width \(l\), height \(2w\), both at this \(b_N\). For \(R=2^k\), \(k\ge1\), put \(l=Ra\). We have
\[
       p^{\rm cl}(Ra,w)\ \ge\ \tfrac12\,8^{-w/B}
                       \qquad(w\ge4\ \text{even}).            \tag{XVIIa.1}
\]
All claims are for sufficiently large fixed \(H\) followed by \(m,N_0\) as in E, and \(N\ge N_0\). There is no growth restriction on \(k\) here.

Indeed the classical defect \(D\) at \((a,a)\) is at most \(2^{-10}\) by E. Both space and time have the power-sum inequalities of XII.1 by the quadrature in E. Hence by (XII.2)–(XII.3),
\[
                   p^{\rm cl}(l,l/2)\le 1/200.
\]
On the square of side \(l\), apply the ordinary \(N\) steps of observation. The resulting law of the observed spins \(V\) has
\[
        {\mathbb E}\,[V^z_{0,0} V^z_{0,2}]\ge 1/4 .           \tag{XVIIa.2}
\]
In fact the expectation of the exponential of the sum of all terminal kinetic rows in D.1 is at most \(\exp(C_L (Rm)^2\log H)\) by (D.2) and the normalization estimates there. Jensen and translation invariance bound the mean cost of each row by \(C_L\log H\). Thus at each edge \(e\),
\(\mathbb E|d_e V|\le t_{\rm end}+C_L\log H/(H t_{\rm end})\)
using the direct linear branch of (IV.2), where \(t_{\rm end}=p_0/\sqrt H\). This tends to zero with \(H\), uniformly in the observed side. Each second moment of \(V^z\) is \(1/3\) by rotations. A two-edge path proves (XVIIa.2).

Given the microscopic spins, the two factors in (XVIIa.2) are conditionally independent. Indeed the observations and tags use independent randomness and each output has all of its ancestors in its own disjoint block, by recursion on the partitions. Conditional means are translates of a measurable function \(f\) of modulus at most one, odd under inversion of every spin by (VI.1), including its fallback convention. A block is contained in \(B\) consecutive microscopic rows, and the starts differ by \(2B\).

Here are details of the transfer estimate, including the case of a merely measurable \(f\). Use the symmetric classical row transfer of E, with positive finite quadrature on each spin. One can take antipodally paired cells of equal measure within each pair, with antipodal representatives and mesh tending to zero. For \(f\) on the row segment take its conditional mean in the product area measure on the corresponding cells. This is an odd function of the row indices of modulus \(\le1\). Its product with the translate gives the conditional mean of the product, since the two row segments are disjoint. Thus the numerator in (XVIIa.2) converges, by uniform convergence of the continuous Boltzmann factor evaluated on the cells, even for this \(f\). All unmarked sums also converge. Quadrature limits are at fixed finite sizes.

Include the square roots of the row weights at both ends of a transfer. Normalize this real symmetric matrix \(T\) to have norm one. The largest eigenvalue is one with a simple eigenvector \(e\) invariant under inversion. Indeed all entries are positive, so replacing a real vector by its absolute values in the quadratic form gives a maximizer of positive sign, and strict positivity and simplicity follow as in XII.2. Put \(\lambda=\|T-ee^T\|\) and let \(s_{l/2}\) be the sum of the \((l/2)\)-th absolute powers with that one eigenvalue deleted. By XII.1, for sufficiently accurate quadrature \(s_{l/2}\le1/32\). In \(T^B\) insert \(f\) in the first \(B\) rows, obtaining \(A\). Entrywise \(|A|\le T^B\), hence \(\|A\|\le1\) by testing against pairs of absolute vectors. Inversion gives \(e^T A e=0\). Consequently
\[
 \left|\frac{\operatorname{tr}(A T^B A T^{l-3B})}
                  {\operatorname{tr}T^l}\right|
                  \le \lambda^B+s_{l/2}.
\]
Indeed replace the last power by \(ee^T\) with trace-norm error at most \(s_{l/2}\), since \(l-3B\ge l/2\). The first power between the two \(A\)'s may then have its leading line deleted, and the denominator is at least one. The left side tends to the modulus in (XVIIa.2), so \(\lambda^B\ge1/8\) for sufficiently accurate quadrature. At any even height \(w\) the purity defect is at least \(\log(1+\lambda^w)\ge\lambda^w/2\) by XII.1. Passing to the limit proves (XVIIa.1). Normalization of \(T\) has canceled throughout.

## XVIIa.2 A forward comparison of quantum spacings

Fix \(G=4(m\log 8+1)\), and a dyadic fraction \(\theta\) with \(2\theta\le1,\ \theta G<(\log2)/8\). Write \(g_R=t_0\gamma_{Ra}\), \(v=\theta R\), \(P_R=p(Ra,v t_0)\), and \(P_{2R}^{\,*}=p(2Ra,v t_0)\) using the **same time**. Let \(u\) be the least power of two at least \(4k\). For sufficiently large \(k\), \(u\le8k\le v/2\). The following estimates use just a quantum seed \(D(a,t_0)\le1/200\),
\[
 \begin{split}
 \tfrac12 e^{-v g_R}&\le P_R\le2 e^{-(v-u)g_R},\\
 \tfrac12 e^{-v g_{2R}}&\le P_{2R}^{\,*}\le2 e^{-(v-u)g_{2R}},\\
                  |P_{2R}^{\,*}-2P_R|&\le(3/2)2^{-R/2}.
 \end{split}                                                  \tag{XVIIa.3}
\]
For the first two apply the interpolation of XII.2 at \(ua,u t_0\). Its upper bound for \(p(b,u t_0)\) is \((b/(ua)+2)D(ua,u t_0)\) for \(b\ge ua\) even, by the same linear-term subtraction and (XII.2). This is \(o(1)\) for \(b=Ra,2Ra\) since the defect is at most \(2^{-u}/64\). Thus the temporal deleted sum is at most one at time \(u t_0\). Damping each remaining term for the additional time and using XII.1 proves the upper estimates. Keeping the first excitation proves the lower ones. For the last bound, (XII.3) at \((va,vt_0)\) bounds the spatial defect \(q\) there by \(2^{-v}/64\). Repeatedly applying \(4q(2b,t)\le(4q(b,t))^2\) at fixed \(t=vt_0\) up to \(Ra\) gives \(q(Ra,vt_0)\le 2^{-R}/4\). The same applies starting at \(2va,2vt_0\). The difference in (XVIIa.3) is a combination of these two defects with coefficients \(-2,1\).

Whenever \(g_R\le G\), the last error in (XVIIa.3) is at most \(P_R/2\) for all large \(k\). Thus \(P_R\le P_{2R}^{\,*}\le 4P_R\), giving
\[
 (v-u)g_{2R}\le v g_R+\log4,\qquad
 v g_{2R}\ge(v-u)g_R-\log16.
\]
In particular \(|g_{2R}-g_R|\le (uG+\log16)/(v-u)\). Choose \(k_0\) so large that all these bounds apply and the sum from \(k_0\) to infinity of this last error bound is less than one.

Finally use **only at the fixed \(k=k_0\)** the comparison of XI.4 at terminal rectangles \(mR,mv\) and \(mR,2mv\). Both sides are sufficiently large integers (increase \(k_0\) if needed). The comparison holds verbatim on these rectangles. The bulk rules and tuning are independent of the period, IVa uses only the shorter period, and the ordinary terminal integral is bounded below by the same small cap argument. The bulk scalars cancel. Thus
\[
 P_R=p^{\rm cl}(Ra,mvB)+o_{S\to\infty}(1)
             \ge \tfrac12 e^{-m v\log 8}+o_{S\to\infty}(1).
\]
This lower bound before the error is a positive **constant**. For all sufficiently large integer \(S\), (XVIIa.3) gives
\(g_R\le(m v\log 8+\log 8)/(v-u)\le G-1\).
The forward comparisons keep \(g_{2^k}\le G\) for every \(k\ge k_0\). Hence \(t_0\Delta\le G\) by the liminf and (XVII.4) follows from XII.3. In this proof the growing sizes after \(k_0\) are handled by the quantum moment inequalities alone.

**Numerical.** `diagnostics/block_transfer.py` tests the block-matrix inequalities with a nonsymmetric two-row test in a finite octahedral spin quadrature and checks the forward bounds on scalar envelopes.

