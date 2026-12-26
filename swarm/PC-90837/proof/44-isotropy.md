# XLIV. The two large-spin rates agree after rescaling

**Proved as a consequence of the large-spin proof, XXXI.1 and XLI–XLIII.** With \(\mu(S)\) given by either of the limits of (XLIII.2) for the gapped even rings,
\[
      \lim_{\substack{S\to\infty\\ S\in\mathbb Z}}
                  \frac{\Delta(S)}{2S\,\mu(S)}=1,\qquad
      \lim_{\substack{S\to\infty\\ S\in\mathbb Z}}
                 \frac{e^{\pi S}\mu(S)}S=\frac{C_{\rm Haldane}}2 .
                                                               \tag{XLIV.1}
\]
Only the second assertion uses the incommensurable-period argument of XXXI.3. We compare exact power sums at fixed scaled sizes to avoid interchanging the two long-distance limits with the limit in \(S\).

Use the seeds \(a=mL^N,\ t_0=m M\tau L^N/S\) of XI–XII. For every fixed dyadic \(\theta\) and every sufficiently large fixed \(k\), set \(R=2^k\). Then along the integer spins,
\[
               q(\theta R a,R t_0)-p(R a,\theta R t_0)=o(1).
                                                               \tag{XLIV.2}
\]
Indeed compare in XI.4 on the two choices of rectangles as in XXXI.3. With ordinary sides \(m\theta R L^N,m R L^N\) the ordinary model has *exact* invariance under exchanging the two axes, carrying its space defect to the time defect with transposed lengths. Both uses of XI.4 have the same offset and time-step parameter since the equations on the lift are independent of these sides. All bulk factors cancel. This proves (XLIV.2).

Let \(C_*\) bound \(t_0\Delta\) uniformly as in XXXI.1. Fix \(G=4(C_*+2)\) and choose \(\theta\) sufficiently small for both XXXI.1 and XLIII.4 with this \(G\). For large fixed \(k\), (XXXI.2) gives
\[
 p(R a,\theta R t_0)\ge \exp[-\theta R(C_*+1)] .
\]
Hence for sufficiently large spins \(q(\theta R a,R t_0)\) is at least half that lower bound. By the first line of (XLIII.4),
\[
           g(Rt_0)\le\frac{\theta R(C_*+1)+\log4}
                                    {\theta R-u}\le G-1 .
\]
Here \(g(T)=a m(T)\) and \(u\) is as in XLIII.3. Thus (XLIII.7) applies with constants **uniform in the spins**, despite the nonuniform estimate in XLIII.1. By the same first line of (XLIII.4),
\[
 \left|g(Rt_0)+\frac{\log q(\theta R a,Rt_0)}{\theta R}\right|
       \le \frac{G u+\log2}{\theta R}.
\]
Compare with (XXXI.2). Equation (XLIV.2) and the lower bounds at fixed \(k\) allow the two logarithms to be compared with error tending to zero. This yields
\[
       \limsup_{S\to\infty,\ S\in\mathbb Z}
          |a\mu(S)-t_0\Delta(S)|\le C_{G,\theta}(1+k)2^{-k}.
\]
Send \(k\to\infty\), use \(t_0\Delta\ge\log2\) by XII, and \(S t_0/a=M\tau\to1/2\). The first limit of (XLIV.1) follows, and then the second by (XXXI.1).

**Numerical.** The tests in `diagnostics/prefactor_checks.py` and `diagnostics/thermal_mass.py` cover the two spectral comparisons. The axis interchange in the ordinary model is just a relabelling of vertices and edges.

