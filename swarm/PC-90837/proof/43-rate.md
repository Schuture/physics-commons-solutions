# XLIII. A zero-temperature rate in the space direction

**Proved.** At every fixed spin let \(m(T)=-\log\rho(S,T)\) be the inverse length of XLI. Its limit \(\mu(S)\) as \(T\to\infty\) exists and is finite, and
\[
                    \boxed{\ \mu(S)>0\quad\Longleftrightarrow
                                      \quad\Delta(S)>0.\ }    \tag{XLIII.1}
\]
If \(\Delta=0\), the argument gives \(m(T)=O_S((\log T)^2(\log\log T)^2/T)\). If \(\Delta>0\), then \(m(T)=\mu+O_S((1+\log T)/T)\). In this latter case, for **every fixed angle** \(\phi\notin 2\pi\mathbb Z\),
\[
 \begin{split}
  \mu(S)&=-\lim_{n\to\infty,\ n\ {\rm even}} n^{-1}
                       \log(E_0(2n)-2E_0(n))\\
        &=-\lim_{n\to\infty,\ n\ {\rm even}} n^{-1}
                       \log(E_0(n;\phi)-E_0(n;0)),             \tag{XLIII.2}
 \end{split}
\]
where the last energy uses the closing rotation of XXVI. Both log arguments are strictly positive at all sufficiently large even sizes. The rate in (XLIII.2) is defined through traces and energies. Equation (XLI.2) does not by itself prove that any fixed pair of local spin operators realizes this exact exponent.

## XLIII.1 Finiteness by a local insertion

At any fixed \(S\) we first prove \(\sup_{T\ge1}m(T)<\infty\). Put \(c_T(d)=-\langle S^z_0 S^z_d\rangle_T\) on the line. For every \(l\), \((c_T(i+j-1))_{1\le i,j\le l}\) is positive semidefinite. Indeed at even finite volume reflect \(l\) sites of one half across a cut. In XXVIII.2 at zero fields insert the two spins on the two sides of the trace product at the initial time. Reflection with time reversal supplies the sign, so the matrix is a sum and integral of outer products, divided by the positive trace. Take the limit by XLI.4. Also \(|c_T(d)|\le S^2\rho^{d-1}\) by the same section and rotation invariance. It suffices to show
\[
                         c_T(3)\ge c_S>0\quad(T\ge1)           \tag{XLIII.3}
\]
with a possibly very small constant. Indeed the diagonal minors give log convexity of \(c_T(1),c_T(3),c_T(5),\ldots\). Positivity of \(c_T(3)\) forces positivity of all these entries and consecutive ratios at least \(c_S/S^2\), giving \(\rho^2\ge c_S/S^2\).

Take a block of four sites \(0,1,2,3\) in an even ring of length at least six. Delete the two external bonds of that block to obtain \(H'=H_A+H_B\), with \(H_A\) on the four sites. Let \(O=-S^+_0 S^-_3\). It has nonnegative entries in the signed basis. On this block,
\[
     e^{-H_A/2} O e^{-H_A/2}
           \ \ge_{\rm entries}\ \eta_S\, e^{-H_A} P
\]
for some \(\eta_S>0\), where \(P\) excludes the two extreme magnetizations \(\pm4S\). In each other slice the path heat has strictly positive entries by the connectivity of XII.2 and expansion after a scalar shift. Each such slice permits a nonzero move of \(O\), since between one and \(4b-1\) down units can be arranged with a unit at 0 and room at 3. Take the minimum of finitely many positive ratios.

The corresponding half-time heat for the full system is entrywise at least \(e^{-S^2}e^{-H'/2}\) in signed coordinates. This follows since the removed diagonal is bounded by \(2S^2\), the removed terms of \(-H\) off the diagonal are nonnegative, and exponentiation preserves entrywise order here after adding a common scalar for nonnegativity. Thus with \(V=e^{-(T-1)H_n}\),
\[
 \operatorname{Tr}O e^{-T H_n}
   \ge e^{-2S^2}\eta_S\operatorname{Tr}V e^{-H'} P
   \ge e^{-2S^2}\eta_S(1-2/(8S+1))\operatorname{Tr}V e^{-H'} .
\]
For the second inequality the positive matrix \(e^{-H'/2} V e^{-H'/2}\) reduced to the block is rotation invariant, and \(P\) commutes with \(H'\). Only the spin \(4S\) multiplet can contribute to the two excluded weights, and its diagonal weights are equal by rotation invariance and the ladder relations.

Finally \(\operatorname{Tr}V e^{-H'}\ge e^{-2S(S+1)}Z(n,T)\), by taking an eigenbasis of \(H_n\), applying convexity to the exponential of \(-H'\) on each basis vector, and using \(\|H'-H_n\|\le2S(S+1)\). By isotropy the thermal mean of \(O\) is twice the corresponding \(c_T(3)\) before the limit. This proves (XLIII.3).

## XLIII.2 If the chain is gapless

No seed (XX.1) is then possible. For large \(T\) choose \(n\) a multiple of four within four units of \(T/(K\log\log T)\) with a sufficiently large constant \(K\). By (XLII.1), \(p(n,T/2)=o(1)\) at fixed spin. Since
\(D(n,T/2)=2p(n,T/2)+q(n,T)>1/200\),
we have \(q(n,T)\ge1/400\) eventually. With \(s_l=\sum_{i>1}(\lambda_i/\lambda_1)^l\) at time \(T\) as in XLI, this gives
\[
  1/800\le s_n\le e^{-nm(T)/2}s_{n/2}
                  \le\exp[-nm(T)/2+q(n/2,T)] .
\]
The last \(q\) is \(O_S((\log T)^2\log\log T)\) by XLII. This proves the stated rate in the gapless case.

## XLIII.3 Uniform estimates from a seed

If \(\Delta>0\), there is a seed \(D(a,t_0)\le1/200\) by XXVII. Here \(a\ge4\) is even. Write
\[
       U_n=E_0(2n)-2E_0(n),\qquad
       g(T)=a m(T),\quad R=2^k,\quad
       u=2^{\lceil\log_2(8(k+1))\rceil}.
\]
All constants in this subsection, unless parameters are indicated, are independent of the seed and the spin. For large \(k\) we have, uniformly for \(R t_0\le T\le2R t_0,\ u a\le n\le R a\) with \(n\) even,
\[
 \begin{split}
  \tfrac12 e^{-(n/a)g(T)}
            &\le q(n,T)\le 2e^{-(n/a-u)g(T)},\\
                 |q(n,T)-T U_n|&\le 3e^{-c R},                \tag{XLIII.4}\\
    0\le F(n,T;0)-F(n,T;\phi)&\le 4 e^{-(n/a-u)g(T)}
                          \quad(n\ge 2ua),\\
    F(n,T;0)-F(n,T;\phi)&\ge
                         (1-\cos\phi)e^{-(n/a)g(T)},           \tag{XLIII.5}\\
 \left|F(n,T;0)-F(n,T;\phi)
         -T\big(E_0(n;\phi)-E_0(n;0)\big)\right|
                        &\le 2 e^{-c R}.
 \end{split}
\]
One may take \(c=(\log 2)/4\). Here \(F\) with rotation means the log trace.

For the spatial estimates, \(q(ua,T)\le (T/(u t_0))D(ua,u t_0)=o(1)\) by the temporal power argument of XIII.2 and (XII.3). Thus \(s_{ua}=o(1)\), and \(e^{-nm(T)}\le s_n\le e^{-(n-ua)m(T)}s_{ua}\). This proves the first line. For the twisted trace, its Fourier weights divided by the untwisted sum are nonnegative, sum to 1, and agree at opposite integers by XXVI and passage to the limit. The weight at zero is at least \(1/(1+s_n)\) by the central leading eigenvalue. The weight at 1 is at least \(e^{-nm(T)}/(1+s_n)\), by XLI. Consequently one minus the trace ratio is at most \(2s_n\) and at least \(2(1-\cos\phi)e^{-nm(T)}/(1+s_n)\). For large \(k\), \(s_n\le1/4\), giving the log estimates.

For the remaining estimates, the excited sum after division by the leading weight at \(u t_0\) is at most one, at both \(n,2n\) and every rotation, by the bound preceding (XX.5) with \(r=ua,\ m=n,2n\). In detail the purity defect is at most \(38(R/u)D(ua,u t_0)\) there. For the other times use (XX.6) to bound the excited sum by \(2^{-(R-u)/2}\le e^{-c R}\). This proves the error estimates by taking logarithms.

## XLIII.4 Upper control at one time propagates

Suppose \(g(Rt_0)\le G-1\), with \(G>1\) fixed. Take \(\theta\) a dyadic fraction with \(0<\theta<1/2,\ \theta G<c/4\). Use \(n=\theta R a\) in (XLIII.4) for sufficiently large \(k\) depending only on \(G,\theta\), so \(n\) is even and \(n\ge 2ua\). Then \(q(n,Rt_0)\ge\tfrac12 e^{-cR/4}\). The approximation by \(T U_n\) shows \(U_n>0\) and gives
\[
     1/2\le q(n,T)/q(n,Rt_0)\le3\qquad
                              (Rt_0\le T\le 2Rt_0).
\]
Combining with the first line of (XLIII.4) gives
\[
     |g(T)-g(Rt_0)|\le
      \frac{G u+\log 12}{\theta R-u}\le C_{G,\theta}(1+k)/R.  \tag{XLIII.6}
\]
Indeed, writing \(v=\theta R\), we have \((v-u)g(T)\le v g(Rt_0)+\log 8\) and \(v g(T)\ge (v-u)g(Rt_0)-\log12\). The same estimate holds if the starting hypothesis is just \(g(Rt_0)\le G\).

Start with the one-unit margin in \(G\) and choose \(k\) so large that the sum of the upper bounds in (XLIII.6) over all subsequent dyadic scales is \(<1\). Iteration then gives convergence for **all real** \(T\to\infty\), with
\[
        |a\mu-g(Rt_0)|\le C'_{G,\theta}(1+k)/R.               \tag{XLIII.7}
\]
For a single chain such a starting bound is always available by XLIII.1, with \(G\) depending on the chain. Also \(a\mu\ge(\log 2)/2\). Indeed for \(T\) large and any fixed dyadic \(v\) with \(v t_0\ge T\), at \(n=v a\) we have \(q(n,T)\le\frac12 2^{-v/2}\) by (XX.4) if \(T\ge t_0\). Use \(q(n,T)\ge\tfrac12 e^{-n m(T)}\) by the limiting spectrum of XLI. This proves (XLIII.1) and the stated convergence rate.

For arbitrary large even \(n\), choose \(R\) dyadic with
\(\theta R a/2<n\le\theta R a\), using a bound \(G\) for the chain as above, and take \(T=Rt_0\). Both \(q(n,T)\) and the log twist cost for fixed \(\phi\notin2\pi\mathbb Z\) have lower bounds by fixed positive multiples of \(e^{-cR/4}\) by (XLIII.4)–(XLIII.5). Their logarithms divided by \(n\) tend to \(-\mu\) by the upper bounds, since \(u/R\to0\). The exponentially smaller errors permit the replacements by \(T\) times the respective energy differences. This proves (XLIII.2).

**Numerical.** `diagnostics/thermal_mass.py` tests removal of the two bonds in the local trace, the reflection Gram matrix, angular inequalities and the comparison of envelopes. The dyadic test starts far enough out to satisfy \(\theta R>u\), which failed at an initially tried small scale.

