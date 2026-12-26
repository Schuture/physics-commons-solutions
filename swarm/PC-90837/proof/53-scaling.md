# LIII. All low levels in a ring of fixed scaled circumference

**Proved, using the large-integer-spin argument.** There is a finite-size version of XXXI. It gives a limit for the prefactor even if one takes the infimum over **all** even sizes first. The eigenvalues below count multiplicities, with the ground level indexed by zero. In this section write
\[
 A_S=e^{\pi S}/S,\qquad T_S=A_S/(2S),\qquad
 g_{i,S}(n)=T_S(E_i(n)-E_0(n)).
\]
There exist continuous functions \(g_i:(0,\infty)\to[0,\infty)\), \(i=0,1,\ldots\), such that
\[
 \begin{split}
 &0=g_0(x)<g_1(x)\le g_2(x)\le\ldots,\qquad
            \sum_{i\ge0}e^{-y g_i(x)}<\infty\quad (x,y>0),\\
 &\lim_{\substack{S\to\infty,\ S\in\mathbb Z\\
              n\ \mathrm{even},\ n/A_S\to x}} g_{i,S}(n)=g_i(x)
                \qquad (x\in(0,\infty)).                     \tag{LIII.1}
 \end{split}
\]
For every fixed \(i\ge1\) the same sequential statement holds for \(x=0,\infty\), with \(g_i(0)=+\infty,\ g_i(\infty)=C_{\rm Haldane}/2\) from (XXXI.1). Consequently
\[
 \lim_{\substack{S\to\infty\\S\in\mathbb Z}}
     \frac{e^{\pi S}}{S^2}
     \inf_{\substack{n\ge4\\ n\ \mathrm{even}}}\gamma_n(S)
       = 2\min_{0<x\le\infty} g_1(x)\ \in (0,C_{\rm Haldane}]. \tag{LIII.2}
\]
The argument will also give an axis interchange identity for a normalized limiting heat trace. It leaves open whether the minimum in (LIII.2) is \(g_1(\infty)\).

## LIII.1 Interpolation

Use \(F,p,q,D\) of XII, with \(t\) denoting inverse temperature. The first claim is convergence of both defects \(p(n,t),q(n,t)\) along all \(n/A_S\to x,\ t/T_S\to y\) with \(x,y>0\), to continuous functions \(P(x,y),Q(x,y)\) satisfying
\[
                             P(x,y)=Q(y,x).                  \tag{LIII.3}
\]
First fix the blocking prescription as in XXXI and a sequence of spins with offsets \(s_S\to s\). Let
\[
 \lambda=\lim A_S/L^N=\exp(2\pi(H-\bar A+s))/(2H)
\]
by (XXXI.10). For any fixed \(d\ge0\) consider
\[
      n=i L^{N-d},\qquad t=j M\tau L^{N-d}/S                 \tag{LIII.4}
\]
where \(i,j\) are positive integers at least \(C_L R_d\), with the same sides and their doubles used in the defects. The scaled coordinates converge to \(i/(\lambda L^d),j/(\lambda L^d)\). Then \(p,q\) have limits depending only on \(i,j,d,s\) and the prescription. Indeed compare to the ordinary model on sides \(i L^{N-d},j L^{N-d}\) at \(\vartheta_N+s_S\). Stop at layer \(d\) in (XI.9), as in (XIV.5) with the identity seam. The effective volume \(ij\) for the smaller rectangle is fixed and the lower bound on a product of caps is uniform, so the absolute comparison gives errors tending to zero in the log moduli with volume scalars removed. Each defect cancels these scalars. The ordinary log combinations converge by the proof of XXXI.2 stopping at layer \(d\) instead of zero. In detail, the maxima of \(u_j,|\lambda_j|\) in that argument can be bounded over \(d\le j\le\lfloor K/2\rfloor\), giving \(u_d+|\lambda_d|\le C_L|s-s'|+o_K(1)\) for the two offsets there. The finite-volume constants now depend on \(H_d,i,j\). This works for either doubling direction. The ordinary square grid has exact axis interchange, proving (LIII.3) on these limiting grids.

Here is the control needed to leave these grids. At any corner \(b,u\) with \(b\) even, for \(n\ge b\) even, \(t\ge u\),
\[
           p(n,t)\le 2(n/b+2)D(b,u),\qquad
           q(n,t)\le 2(t/u)D(b,u).
\]
The first follows by XII.2 with no upper restriction on \(n/b\) and by the decreasing normalized temporal weight. The second follows by the estimate for \(q\) in XIIa. Thus on any compact positive rectangle both defects are bounded uniformly along the sequence. Use a corner of (LIII.4) with both coordinates strictly below the rectangle, possible since \(R_d/L^d\to0\). This gives bounds also on fixed enlargements within the positive quadrant.

For any one of our finite power sums the logarithm at exponent \(z\) has form \(c z+r(z)\) with \(r\) convex nonnegative and decreasing. Convexity follows by Hölder. For \(z,z'\ge2z_0\),
\[
                 |r(z)-r(z')|\le r(z_0)|z-z'|/z_0,
\]
by comparison of secant slopes. Here \(r(z_0)\) is bounded by the corresponding defect. For a change in the same direction as the defect the linear part cancels, so the modulus of the defect is bounded by four times this right side. For a transverse change one must **keep** the linear part. For example, in length, with \(n,n'\ge 2b\),
\[
 |p(n,t)-p(n',t)|\le
  \big(p(b,t)+4q(b,t)+2q(b,2t)\big)|n-n'|/b .                 \tag{LIII.5}
\]
Indeed in the finite matrices of XII.1 bound \(b|2c_t-c_{2t}|\) by \(|p_J(b,t)|+2q_J(b,t)+q_J(b,2t)\) by evaluating at \(b\), then use the secant bounds and take the limit. In time the identical estimate for \(q\) uses \(q(n,u)+4p(n,u)+2p(2n,u)\) with factor \(|t-t'|/u\). In particular we have a uniform Lipschitz bound in scaled coordinates on each compact rectangle, taking \(b,u\) at a fixed positive fraction of the smaller coordinates and rounding \(b\) down to an even integer.

The limiting grids of (LIII.4) become dense by increasing the **fixed** \(d\). Approximation by these grids and the Lipschitz estimates give the claimed convergence along every sequence with the prescribed limiting offset. This argument also applies to the interlacing of two such sequences. For every prescribed \(x,y\), choose even \(n\) nearest \(xA_S\) and \(t=yT_S\). The joint density of the offsets of the \(L,3L\) prescriptions proved in XXXI.3 forces the same limits for all interior offsets for both prescriptions. For an endpoint use the same diagonal argument as there, choosing interior offsets tending to it and arbitrarily large spins realizing the limits to vanishing accuracy. Every sequence has a subsequence with converging real offsets. Thus (LIII.3) and the claimed sequential convergence hold without singling out any offsets. The compact-rectangle estimates also give continuity and local uniformity. For example, failure of uniform convergence on a compact rectangle would give a subsequence with convergent scaled coordinates contradicting sequential convergence.

## LIII.2 Recovering individual levels

Let \(r_S(n,y)=F(n,T_S y)+T_S y E_0(n)\). By XII.1 it lies between zero and \(p(n,T_S y)\) and is decreasing in \(y\). Iterating \(2r_S(n,y)=p(n,T_S y)+r_S(n,2y)\) and using the first bound on the undoubled argument gives
\[
              r_S(n,y)\longrightarrow
        r(x,y)=\sum_{j\ge0}2^{-j-1}P(x,2^j y)
             \quad\text{for } n/A_S\to x\in(0,\infty).
\]
In fact the residual after \(k\) terms is bounded by \(2^{-k}p(n,T_S y)\), proving local uniformity. The same conclusion holds along \(y_S\to y>0\).

On any such sequence extract a diagonal subsequence of all \(g_{i,S}(n)\) in \([0,\infty]\), padding by \(+\infty\) beyond the dimension. For every \(y>0\) the sum of their exponential weights tends to \(e^{r(x,y)}\). This holds for the sum of the limiting weights too. Indeed the number of levels \(\le B\) is at most \(e^{y B/2+r_S(n,y/2)}\), and the contribution of levels above \(B\) at \(y\) is at most \(e^{-y B/2+r_S(n,y/2)}\). These bounds prove the passage to the limit by first retaining a sufficiently long finite prefix. The nondecreasing list in the extended interval is unique. Recover the lowest value with a nonzero weight by taking \(-1/y\) times the log of the sum as \(y\to\infty\), remove its one exponential, and repeat. This works at each nonempty stage by bounding the remainder sum above using the residual sum at \(y=1\) times the largest remaining weight at \(y-1\). It recognizes the empty stage by an identically zero sum. This proves uniqueness along all sequences. The same compactness argument for any \(x_j\to x>0\) using continuity and bounds on \(r\) gives continuity in the extended interval. By (XV.1) the first excited value is uniformly separated from zero.

To rule out a finite list at any \(x\), we strengthen the transfer test of XVIIa. Fix \(D\ge1\) and take the real functions
\[
           f_j(V)=\sqrt2\sin(\pi j V^z),\qquad 1\le j\le D .
\]
They are orthonormal for area and odd under spin inversion. Use the independence of the limiting defects from the offset. For every sufficiently large fixed \(d\) choose an **interior** limiting offset such that \(x\lambda L^d=i\) is an integer \(\ge C_L R_d\). Indeed the range of \(\lambda\) contains a fixed open positive interval by (XXXI.10) and every such offset is available by XXXI.3. Use a sequence of spins realizing it. For a fixed such \(d\), at each large \(S\) let \(B=L^{N-d}\), \(n=iB\). In the ordinary model at precision \(\vartheta_N+s_S\) use a height \(w\) an arbitrarily large even multiple of \(B\). The observed spins after \(N-d\) steps satisfy
\[
       \left\| \left({\mathbb E}[f_j(V_{0,0}) f_k(V_{0,2})]\right)_{jk}
                      -1_D\right\|\le 1/4                       \tag{LIII.6}
\]
for all sufficiently large \(d\), depending on \(D\), with \(1_D\) the identity. Indeed the mean one-edge chord is \(O_L(t_d+\log H_d/(H_d t_d))\) as in (XVIIa.2), by Jensen for the observed law on the rectangle. The bound is uniform in the periods above their lower thresholds. Apply the Lipschitz bounds for these finitely many test functions to a two-edge path, and use exact uniformity of the one-spin law. In this argument \(w/B\) is taken large enough for IV.1 and the observations.

For fixed \(S,n,B\), approximate the row transfer by the antipodal quadratures of XVIIa.1. The row kernel before quadrature weights has minimum \(c>0\) and maximum \(C<\infty\) depending on this fixed model. The ratio in modulus of the next to the first eigenvalue is bounded strictly below one **uniformly in the quadrature**. In fact with row weights \(w_j>0\) of sum one the leading eigenvalue \(\ell\) belongs to \([c,C]\), by testing on \((\sqrt{w_j})\) and by the kernel bound. Its positive eigenvector \(e\) has the ratios \(e_j/\sqrt{w_j}\) within a factor \(C/c\) of each other by the eigenvector equation. Thus the stochastic matrix with entries \(T_{ij} e_j/e_i\), \(T\) normalized by \(\ell\), dominates \((c/C)^2 w_j\) in each row. Subtract the common row and use the oscillation of a real eigenfunction to obtain the strict bound. Also \(\operatorname{tr} T^2\le (C/c)^2\), so the sum of absolute \(h\)-th powers off the leading line tends to zero uniformly as \(h\to\infty\).

Insert the conditional observables in \(T^B\) as in XVIIa.1, using a matrix \(U_j\) for \(f_j\). Then \(\|U_j\|\le\sqrt2,\ e^T U_j e=0\). First take \(w\) sufficiently large, then the quadrature sufficiently accurate. By the preceding uniform bound and (LIII.6), the matrix
\[
                     (e^T U_j T^B U_k e)_{jk}
\]
has least singular value at least \(1/2\). Indeed replace \(T^{w-3B}\) in the numerator of the quadrature traces by \(ee^T\) and \(\operatorname{tr}T^w\) by one with arbitrarily small error, and use conditional expectations on the two disjoint blocks as in XVIIa.1. Write \(\lambda_D\) for the \(D\)-th absolute eigenvalue **after** the leading line. Keeping just \(D-1\) lines in the middle power on the orthogonal complement gives a matrix of rank at most \(D-1\) with error norm at most \(2D\lambda_D^B\). Testing a unit vector in its kernel gives \(\lambda_D^B\ge 1/(4D)\). For \(B/2\) even this gives
\[
               p^{\rm cl}(n,B/2)\ge\log(1+\sqrt D/2)
\]
by XII.1, passing to the quadrature limit in these unmarked quantities. The arbitrarily large auxiliary height is gone from this inequality.

Use (LIII.4) at a **later choice of grid**, replacing \(d\) there by a larger fixed \(d'\), to evaluate these short heights by the trace comparison. The terminal periods become \(i L^{d'-d},L^{d'-d}/2\), both admissible for sufficiently large \(d'\). Hence
\[
      P\big(i/(\lambda L^d),1/(2\lambda L^d)\big)
                                  \ge\log(1+\sqrt D/2).
\]
The first coordinate is exactly \(x\). Since \(P(x,y)\le2r(x,y)\) and \(D\) was arbitrary, the limiting heat trace at this width is unbounded over positive \(y\). A list with finitely many finite levels would bound it by their number. This proves finiteness of every \(g_i(x)\) and completes (LIII.1).

## LIII.3 The two ends of the size range

First let \(n/A_S\to0\). If \(n\le L^N/S^2\), (XIII.1) gives \(T_S\gamma_n\ge A_S/(Sn)\to\infty\) since \(A_S/L^N\) is bounded above and away from zero. In the other case repeat XV starting with \(n>L^N/S^2\). Now \(a=n/L^{N-j}>L^j/S^2\), so \(j=\lceil 3\log_L S\rceil\) works eventually in the search for the minimal \(j\). All estimates from (XV.2) onwards require only \(j=O(1+\log S)\) and \(H_j^2\le a\le C_H H_j^2\), both still true. The selected \(j\) tends to infinity along such a sequence since \(n/L^N\to0\). Thus XV gives
\[
            T_S\gamma_n\ge c_H L^j/(1+j)^{C}\longrightarrow\infty .
\]
Every higher level has the same divergence.

For the other end use the seeds \(a=m L^N,t_0=mM\tau L^N/S\). The ratios \(a/A_S,t_0/T_S\) are uniformly bounded above and away from zero and \(t_0\Delta\le C_*\) by XVIIa. In these seed units the even sizes \(b\) satisfy
\[
 |t_0\gamma_b-t_0\Delta|
                    \le C\,(1+\log R)/R,\qquad
                         R=b/a\ \text{sufficiently large},      \tag{LIII.7}
\]
with **uniform** constants. In fact for dyadic \(R\) this was proved en route to (XXXI.2). If \(R'\) is the largest dyadic power not exceeding \(R\), use \(v=\theta R'\), with \(\theta\) as in XXXI.1. Apply (XX.3)–(XX.4) at \(v t_0,2v t_0\) with initial length \(R'a\) to compare \(p(b,v t_0)\) with \((R/R')p(R'a,v t_0)\). The absolute error is at most \(C2^{-R'/2}\), which is less than half the reference value for large \(R'\) by the lower bound in (XXXI.3) and \(\theta(C_*+1)<(\log 2)/8\). Thus the logarithms differ by \(O(1)\). The two bounds in (XXXI.3) also apply at \(b\) with \(u\) as there, using \(b<2R'a\). As in (XXXI.2) these bounds first give \(t_0\gamma_b=O(1)\), then the claimed error. This proves (LIII.7).

In fact for every fixed \(i\ge1\),
\[
                   t_0(E_i(b)-E_0(b))-t_0\Delta=o(1)
                            \quad\text{as }R\to\infty          \tag{LIII.8}
\]
uniformly over the same family, restricting to rings with that level. Put \(h_j=t_0(E_j(b)-E_0(b))\). Choose a dyadic \(D\) with \(\sqrt R\le D<2\sqrt R\), let \(v=R^{1/4}\) and let \(u\) be the smallest dyadic at least \(4\log_2 R\). We have \(s_b(u t_0)\le1\) in the temporal notation of XX.2 by interpolation from \(ua\) as in XXXI.1, since \(u\le R\) and \((R/u+2)2^{-u}/64=o(1)\). For large \(R\), (XX.3)–(XX.4) give
\[
   \big|p(b,v t_0)-(R/D)p(Da,v t_0)\big|
                              \le C(R/D) 2^{-D/2}.
\]
Apply the lower bound of (XX.5) at \(Da\). By (LIII.7),
\(v|h_1-t_0\gamma_{Da}|=o(1)\) uniformly, and \(h_1\le C_*+1\) eventually. It follows that
\[
 \tfrac14(R/D)e^{-v h_1}\le p(b,v t_0)
                 \le 2(i-1)e^{-v h_1}+2e^{-(v-u)h_i}.
\]
The right bound separates the first \(i-1\) excited levels and uses the deleted sum at \(u t_0\) for the rest. Since \(R/D\to\infty\), these inequalities give \((v-u)h_i\le v h_1+O(1)\) for large \(R\). The opposite order \(h_i\ge h_1\) and \(u/v\to0\) prove (LIII.8). Multiplying by \(T_S/t_0\) and using (XXXI.1) proves the stated conclusion for \(x=\infty\).

The conclusions at zero and infinity for the limiting functions themselves follow by a diagonal choice, using (LIII.1) at each positive finite argument. For (LIII.2), take even lengths approaching any fixed positive scaled width for an upper bound, and allow the width to tend to infinity. For a lower bound along a subsequence approaching the lower limit choose lengths approaching the infima within \(o(1)\) in scaled energies. Pass to a further subsequence with converging scaled widths in the extended interval. Width zero is excluded by divergence. The limiting value must be the value at that width by the results just proved. The minimum is attained by continuity and divergence at zero, and is strictly positive by XV.

## LIII.4 Normalization and transposition

Define \(e_\infty(S)=\lim_{n\to\infty,\ {\rm even}}E_0(n)/n\), which exists since \(F(n,t)/n\) is nonincreasing with even length, and one can take \(t\to\infty\) after dividing by \(t\). The energies per site are bounded by the bond norm. Put
\[
      e_S(n)=T_S(n e_\infty(S)-E_0(n)),\qquad
      d_S(n)=T_S(E_0(2n)-2E_0(n)).
\]
Both are nonnegative and
\[
       e_S(n)=\sum_{j\ge0}2^{-j-1}d_S(2^j n),\qquad
       y d_S(n)=q(n,T_S y)-2r_S(n,y)+r_S(2n,y)\le D(n,T_S y).
\]
The first formula telescopes. For the second inequality use (XII.2) and \(r_S(2n,y)\le p(2n,T_S y)\).

If \(n\ge a\), let \(R\) be the largest dyadic power \(\le n/a\). Use \(y=Rt_0/T_S\) for the last inequality. Interpolation from \(Ra\) at \(Rt_0\) as in LIII.1 implies \(D(n,Rt_0)\le C 2^{-R}\) by (XII.3). Thus \(d_S(n),e_S(n)\le C e^{-c n/A_S}\) in this range. For any fixed \(x>0\), when \(n/A_S\to x\), \(d_S(n)\) converges by the preceding formula at \(y=1\). The series for \(e_S\) now has uniformly summable tails for \(x\) in each compact positive interval. Let \(e(x)\) be its continuous limit.

For the log trace with the bulk energy subtracted this proves
\[
 \begin{split}
 F(n,T_S y)+T_S y\,n e_\infty(S)&\longrightarrow
             \mathcal F(x,y)=y e(x)+r(x,y),\\
                       \mathcal F(x,y)&=\mathcal F(y,x).
 \end{split}                                                  \tag{LIII.9}
\]
For the symmetry, (LIII.3) implies that the antisymmetric part doubles on doubling either argument. At fixed aspect, \(\mathcal F(2^j x,2^j y)\) tends to zero since \(e\) has the exponential bound and \(r\le P\) also has an exponential bound there. For the latter use interpolation in LIII.1 from the largest dyadic multiple of the seed with both coordinates no larger than the desired ones, and (XII.3). Its dyadic multiplier is comparable to \(2^j\) since the two seed ratios are bounded on both sides. The antisymmetric part would grow by \(4^j\) unless zero, proving the symmetry. In particular the normalized trace in (LIII.9) is determined without specifying a nonuniversal extensive factor at any intermediate layer.

**Numerical.** `diagnostics/finite_scaling.py` checks the interpolation, the two reconstructions and the spectral count inequalities on finite sums and a small row quadrature. A test dropping the transverse linear term from (LIII.5) failed on the two-state model at \(b=4,u=0.2\). At the first time \(2u\) in the test and widths 8 and 10 the actual change exceeds one while the residual terms alone give a bound below 0.04. The corrected test keeps that term. The octahedral quadrature uses linear observables of norm \(\sqrt3\), with the rank constant adjusted accordingly. The inequalities at the two ends also use the checks for XV, XX and XXXI.

