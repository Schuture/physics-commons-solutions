# XLVI. Several units of magnetization and the critical field

**Proved.** For the homogeneous ring put \(\delta_n(j)=e_n(j)-E_0(n)\) for the magnetization-sector energy difference, in the notation of XLV. At every spin, for every fixed positive integer \(j\),
\[
 \boxed{\displaystyle
       \delta_n(j)=j\Delta(S)+O_{j,S}((\log n)^2/n)
             \quad (n\text{ even}).}                         \tag{XLVI.1}
\]
For varying \(j\), let \(k\) be the smallest power of two \(\ge j\), \(d=(b+1)n,\ B=(b+1)^2,\ b=2S\). When \(n\ge 1024k^2\log d\),
\[
   0\le \frac{\delta_n(j)}j-\gamma_n
        \le \frac{800 B k(k+2\log n)\log d}{n}.               \tag{XLVI.2}
\]
In particular no gap or uniqueness assumption in the infinite system is required. As a consequence, the minimum energy density \({\cal E}(h)\) with uniform magnetic field \(h\) satisfies
\[
 \boxed{\displaystyle
       {\cal E}(h)={\cal E}(0)\quad\Longleftrightarrow\quad
                          |h|\le\Delta(S).}                   \tag{XLVI.3}
\]
This gives an equivalent critical-field problem for the missing integer spins. The proof of the upper estimate uses the triplet weight, spatial reflections and a contour argument comparing two operator orders. The uniform control as \(j\) increases will matter for (XLVI.3).

## XLVI.1 Placing both charges

Write \(H'=H_n-E_0(n)\), \(X^\pm=S^\pm/(b+1)\) on one site, and
\[
                    C(O)=\|e^{-rH'/2}O\Omega\|^2
\]
with \(r>0\), using a unit ground vector. These one-site operators have norm at most one by the ladder formula and \(C(X^+)\ge d^{-2}e^{-r\gamma_n}\) by (XXVIII.1) and spin reversal.

For a product of such insertions confined to one half, reflecting through two opposite bonds, reversing the signs of the charges on the reflected copy, gives a product \(\widetilde O\) on the two halves with
\[
                        C(\widetilde O)\ge C(O)^2.            \tag{XLVI.4}
\]
In fact use the thermal trace of \(O^* e^{-rH'} O e^{-(T-r)H'}\) divided by that of \(e^{-T H'}\), at \(T>r\). Expand the crossing interactions on both arcs as in XXVIII.2. The two factors in every term are the one-side trace with the insertions and the complex conjugate of a one-side trace without insertions, with common positive weights. Cauchy–Schwarz duplicates the first set of data and the second on the respective right sides. The spatial reflection with spin time reversal sends \(X^\pm\) to \(-X^\mp\), so its two signs at each site cancel. The no-insertion right side is the denominator. Send \(T\to\infty\) by simplicity. In particular the argument maintains the separation in imaginary time \(r\) between the two groups of insertions.

Take \(s=\lfloor n/(2k)\rfloor\). Start with a single \(X^+\) at the site \(\lfloor(s-1)/2\rfloor\) of the first \(s\) sites numbered from zero. When there are \(l<2k\) occupied sites in the first \(ls\) positions, reflect across the bond bounding that interval at the right and its opposite, using \(ls\le n/2\). This produces \(2l\) sites in the first \(2ls\) positions. At the end there are \(k\) sites of each sign with mutual circular distances at least \(s-1\ge D=n/(4k)\), since each point is at a middle site of its \(s\)-interval. Denote by \(A\) the product of all positive insertions, \(P\) the product of all negative ones. Then
\[
              \|e^{-rH'/2} A P\Omega\|\ \ge\
                          d^{-2k}e^{-r k\gamma_n}.            \tag{XLVI.5}
\]
This follows by iterating (XLVI.4) and taking the square root. In particular it was unnecessary to obtain a reflection duplicating just positive charges.

## XLVI.2 Separating the two groups spectrally

Use
\[
              T_*=\frac{D}{20B},\qquad
                   r=\frac{T_*}{k+2\log n}.
\]
For the real-time evolution \(\alpha_x\) with \(H'\), one has
\[
        \|[\alpha_x(A),P]\|
           \le 12k^2 B |x|\exp(-D+6 B |x|).                  \tag{XLVI.6}
\]
This follows by the iteration of XXVII.2 on nearest-neighbor terms. A contributing chain has length \(l\ge D\), at least one. The number of choices is at most \(2k\,3^{l-1}\), with term bound \(2(2|x|B/4)^l/l!\). Multiply by \(e^{l-D}\), sum, and use \(e^v-1\le v e^v\) for \(v\ge0\).

For complex \(z\) define vectors and a scalar
\[
 \begin{split}
 F(z)&=e^{-rH'/2}e^{iz H'/2} A e^{-izH'} P\Omega ,\\
 G(z)&=e^{-rH'/2}e^{-iz H'/2}P e^{izH'} A\Omega ,\\
 h(z)&=\exp(1-\cosh(z/r)).
 \end{split}
\]
Their common vector value at zero for \(F,G\) is the vector in (XLVI.5). The difference on the real line has norm bounded by (XLVI.6), by factoring out \(e^{-rH'/2}e^{-ixH'/2}\) on the left. On the strip \(-r\le\Im z\le0\), \(F\) has norm at most one, and on \(\Im z=-r\) at most \(e^{-r\delta_n(k)}\), since the inner vector \(P\Omega\) is in magnetization \(-k\). The analogous statements hold for \(G\) on the upper strip by the opposite magnetization. On both strips \(|h(x+iy)|\le \exp(1-\cos(1)\cosh(x/r))\).

Cauchy's formula gives
\[
 \begin{split}
  2\pi\|F(0)\| \le &
    \int_{\mathbb R} |h(x)|\|F(x)-G(x)\|\frac{dx}{|x|}\\
   &+\int_{\mathbb R}
    (|h(x-ir)|\|F(x-ir)\|+|h(x+ir)|\|G(x+ir)\|)
                              \frac{dx}{\sqrt{x^2+r^2}} .
 \end{split}                                                   \tag{XLVI.7}
\]
Indeed apply it on the two strips to \(h F/z\) below and \(h G/z\) above, traversing the real axis in opposite directions and excluding small semicircles around zero. Each detour contributes a half residue in the same direction, and the remote vertical sides vanish by the bound on \(h\).

The second integral divided by \(2\pi\) is at most \(20e^{-r\delta_n(k)}\). Substitute \(x/r\) and use \(\cosh v\ge1+v^2/2,\ \cos(1)>1/2\). For the first, up to \(T_*\) use (XLVI.6), costing at most \(24 k^2 B T_* e^{-.7D}\) before division by \(2\pi\). Outside use the bound two and \(\cosh v\ge e^{|v|}/2\), with \(T_*/r\ge2\log n\). This costs at most \(8e\,e^{-n^2/2}\) by substitution \(u=e^{|v|}/2\). These contributions after division are together \(\le e^{-D/2}\), since \(D\ge256k\log d\) and \(D\le n\). By \(\gamma_n\le2\) and the same parameter bounds we have \(2k\log d+r k\gamma_n<D/4\). Thus this error is at most half the lower bound in (XLVI.5). We conclude
\[
                 r\delta_n(k)\le rk\gamma_n+2k\log d+\log40 .
\]
By (XLV.1), \(\delta_n(j)/j\) is nondecreasing in \(j\). This proves (XLVI.2) upon substitution, and (XXIX.1) proves (XLVI.1).

## XLVI.3 Uniform fields

Define \({\cal E}_n(h)=n^{-1}\min_j(e_n(j)-h j)\). The limit \({\cal E}(h)\) along even sizes exists with
\[
              |{\cal E}(h)-{\cal E}_n(h)|\le B/(2n) .
\]
In fact \(l\) rings of length \(n\) can be joined by changing at most \(2l\) bonds of norm \(\le B/4\) and leaving the field unchanged. This bounds the difference between densities at \(n\) and at \(ln\) as asserted, and comparing any two lengths via their common multiple gives convergence.

By XLV, \({\cal E}_n(h)\ge{\cal E}_n(0)-S(|h|-\gamma_n)_+\) and the opposite bound \({\cal E}_n(h)\le{\cal E}_n(0)\) follows from the singlet. This proves equality in the specified interval of (XLVI.3). For \(|h|>\Delta\), let \(k\to\infty\) along powers of two, and \(n\) be an even integer near \(k^4\). Then (XLVI.2) gives \(\delta_n(k)/k\to\Delta\). Choosing the sign of \(k\) by the field gives
\[
 {\cal E}(h)-{\cal E}(0)
               \le (\delta_n(k)-|h|k+B)/n<0
\]
for sufficiently large \(k\), as claimed.

**Numerical.** `diagnostics/many_charges.py` checks the reflection inequalities, strip and contour calculations, placement and scalar estimates, using small quantum systems and separate larger scalar parameters. The strict energy inequalities are tested in `diagnostics/sector_curve.py`.
