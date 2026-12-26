# Smaller constants for the short 3D bound

**Proved.** In the entire range \(0<\delta\le1/2\),
\[
          W_3(\delta)\le64\,\delta^{3/2},\qquad
          W_{\rm M}(\delta)\le23\,\delta^{3/2}.                   \tag{Ra1}
\]
For \(0<\delta\le10^{-8}\) the constants may be replaced by \(26,10\), respectively. These are additional estimates with smaller constants than in [NOTES.md](NOTES.md) §§1–5, sharing that proof's short route. The higher power \(5/3\) in [uniform.md](uniform.md) still gives the stronger result asymptotically.

All statements in §§1–4 are **proved**. I use (1), the argument of (3), the exact shift identity (4), the residual formula (7) and the radial integral (12) of NOTES.md. No regularity hypothesis on the medium is added.

## 1. Rotating the trial space

Use a uniform random axial direction \(n\) on \(\mathbb S^2\). Work in the corresponding orthogonal coordinates \((p,z)\), with \(z=n\cdot\xi\). The frames can for instance be chosen by projecting a fixed unit vector onto \(n^\perp\) and normalizing off two poles. Change the disk in §3 of NOTES.md to \(D=\{|p|^2<1-d_0^2\}\), with
\[
 d_0=.55,\quad B=|D|=\pi(1-d_0^2),\quad
       \eta=1/(2d_0),\qquad G=(2d(p))^{-1/2}\le\sqrt\eta .
\]
Use the same scalar \(L=L_0-eG V G,\ L_0=z-d(p)\), with \(P_t={\bf1}_{(-t,t)}(L)\). Identity (4) applies verbatim.

Take parameters \(b,s,a,l,o>0\) and \(e\le e_0\) from one row of the following table. Here \(a\) is local notation for an axial cutoff.
\[
\begin{array}{c|ccccc}
 e_0&b&s&a&l&o\\ \hline
 .001&2.5&.75&.65&.055&.056\\
 10^{-8}&1.68&1&.56&.005&.0051
\end{array}
\]
In particular \(l+s e_0<o\) and \((1+o)^2-a^2<1-d_0^2\). Use
\[
 m(\xi)={\bf1}_{||\xi|-1|\le o}\,(z-a)_+\,P(\xi),
      \qquad J=mG,\qquad
       P(\xi)=1\ \text{or}\ \Pi(\xi) .
\]
Thus \(m\) is supported in the cylinder and \(0\le m\le A I,\ A=1+o-a\). For Maxwell take all three columns as separate trials, each with scalar input. Use the norm
\[
             [X]_t^2=\mathbb E_n\,\frac{\|X\|_{\mathcal T,2}^2}{2t k},
\]
summing over the columns, where \(k=1\) or 2 is the number of polarizations. In this notation \([P_t]_t\) with the identity on the trial components is at most \(c\sqrt B\), \(c=\sqrt{3/2}\), since there are at most \(3/2\) times \(k\) trial components. For a matrix multiplier of Frobenius norm at most \(\sqrt k\,m_0\) followed by the same scalar operator on each column, one uses \(m_0\) times the scalar normalized norm, with no \(c\). This follows by summing squared entries first over output and trial components.

For nonzero vectors with angle \(\theta\) the squared Frobenius norm of \(\alpha\Pi(\xi)-\beta\Pi(\xi')\), divided by two, is
\[
                     (\alpha-\beta)^2+\alpha\beta\sin^2\theta .   \tag{Ra2}
\]
This follows by taking the trace, using \(\operatorname{tr}\Pi(\xi)\Pi(\xi')=1+\cos^2\theta\). For the scalar case simply drop the angular term. Compare \(m(p,z)\) with its value on \((p,d(p))\). Inside the cutoff, the change in \(z\) controls the scalar difference with constant one. Also \(\sin\theta\le |z-d(p)|\), by the distance of the latter unit direction to the line through \(\xi\). Outside the cutoff \(|z-d(p)|\ge o\). Thus the normalized matrix difference is at most \(J_0 |z-d(p)|\) with \(J_0=\max(2,(1-a)/o)\). By (4), using \(\|L_0 P_t\|\le t+\eta e\),
\[
 \liminf_{t\downarrow0}[JP_t]_t\ge
    c_0=\sqrt{2\pi (1-a)^3/6}-J_0\eta^{3/2}\sqrt B\,e_0 .         \tag{Ra3}
\]
Indeed the integral over \(D\) of \(G^2(d(p)-a)_+^2\) is \(\pi\int_a^1(y-a)^2dy\).

## 2. Preconditioning and the shift

Set \(F=f_{be}(|\xi|^2-1)\) with \(f_c\) as in NOTES.md. In (3) one can use \(B_0=f_{be}(H_0)^{1/2}\) and replace \(\sqrt2\) by
\[
                        P_b=\sqrt{1+(1+g/e)^2/b^2}
\]
by the same inverse calculation. Here and in using that calculation suppose \(g>0\). Formula (7) is unchanged with the new \(m\), column by column. The operator \(K=(mV-Vm)G\) has norm at most \(A\sqrt\eta\), since one can subtract \(A I/2\) from \(m\) in the commutator. Write \(K_0=cA\sqrt\eta\) to allow for the number of columns. Then
\[
 \frac{g}{P_b}c_0\le e\left(
       \limsup_{t\downarrow0}[F^{1/2}K P_t]_t+C_2 e\sqrt B\right),
 \qquad C_2=b K_0+\frac{b A\eta^{3/2}}{a+d_0}.                   \tag{Ra4}
\]
Indeed the longitudinal contribution is bounded using \(be\) and the term for \(R\) in (7) uses \(F^{1/2}|z-d|\le be/(a+d_0)\) on the support, with \(m\) of normalized Frobenius norm at most \(A\). The bounded \(U\) in that formula contributes a term tending to zero with \(t\).

Let \(I={\bf1}_{|L_0|\le l}\) on the input and \(O={\bf1}_{||\xi|-1|\le l}\) on the output. Use the axial superscript \(r\) of NOTES.md §5. For \(|r|\le se\), translation invariance gives
\[
 \begin{split}
 [F^{1/2} K P_t]_t
 &=[(F^r)^{1/2} K^r P_t^r]_t\\
 &\le \exp((1/(be)+1)|r|)\,[F^{1/2} O K I P_t^r]_t
              +\sqrt B\left(C_1 e+K_0 t/l\right),              \tag{Ra5}\\
 C_1&=K_0\left(\frac{b}{(l-se_0)(2-l+se_0)}
                       +\frac{\eta+s}{l}\right)
        +2c\sqrt\eta\,s\left(1+\frac{A}{1-l-se_0}\right).
 \end{split}
\]
For the discarded output, the shifted radius differs from 1 by at least \(l-se_0\), giving the first term of \(C_1\). On the discarded input use \(\|(1-I)P_t^r\|\le(t+(\eta+s)e)/l\). For the change of \(K\) between \(I\) and \(O\) there is no radial cutoff crossing because \(l+se_0<o\) and \(||\xi|-1|\le|z-d|\) on the input disk. Each multiplier changes by at most \((1+A/(1-l-se_0))|r|\), by the derivative of the unit direction projection. Use both multipliers of the commutator in turn. The logarithmic derivative of \(F^{1/2}\) is bounded in absolute value by \(1/(be)+1\) by the computation in §5 of NOTES.md. This proves (Ra5).

Subtract the last error and take the positive part in (Ra5), square, multiply by \(\exp(-2(1/(be)+1)|r|)\) and integrate over \([-se,se]\). The integral of the weight is at least \(e D_s\), where
\[
                     D_s=\frac{1-\exp(-2s(1/b+e_0))}{1/b+e_0}.
\]
Exactly as for (10), use \(\int_{-se}^{se}P_t^r dr\le2t P_{se+t}\) and \(P_{se+t}\le2 f_{\gamma}(L_0)\), now with \(\gamma=t+(\eta+s)e\). It follows that
\[
 [F^{1/2}K P_t]_t
 \le \sqrt B(C_1e+K_0 t/l)
  +\left(\frac{2}{e D_s}
     \mathbb E_n\,\frac{\|F^{1/2}O K I f_\gamma(L_0)^{1/2}\|_{\mathcal T,2}^2}{k}
                \right)^{1/2}.                                 \tag{Ra6}
\]

## 3. Angular gain

For fixed \(\xi,\xi'\) both within \(l\) of the unit sphere in radius define
\[
 Q=|\xi-\xi'|,\quad
 J_l=\frac{(1+l-a)^3}{6(1+l)},\quad
 H_l=\frac{1-(a/(1+l))^3}{6},\qquad
 D_l=\sqrt{2J_l(H_l+J_l/(1-l)^2)} .
\]
We have
\[
        \mathbb E_n\frac{|m(\xi')-m(\xi)|_F^2}{k}
                    \le D_l Q.                                 \tag{Ra7}
\]
Write \(\alpha=(n\cdot\xi-a)_+\) and \(\beta=(n\cdot\xi'-a)_+\). Each has second moment at most \(J_l\), by integrating a uniform cosine on \([-1,1]\). By (Ra2) and positivity the mean square on the left is at most \(2J_l\). Also
\[
          \mathbb E_n|\alpha-\beta|^2\le H_l Q^2 .
\]
Indeed integrate the derivative along the segment and use Cauchy–Schwarz in its parameter. At any point of the segment the active \(n\)'s are contained in a cap with lower cosine \(a/(1+l)\), or the active set is empty. The integral of \((n\cdot u)^2\) for any unit \(u\) on this cap, in probability measure on the sphere, is largest on its axis. In fact the axial value is \(H_l\), and each perpendicular value is \(((1-a/(1+l))/2-H_l)/2\le H_l\), with mixed terms zero. The remaining term of (Ra2) has expectation at most \(J_l Q^2/(1-l)^2\) since \(\sin\theta\le Q/(1-l)\). Take the geometric mean of the two bounds to prove (Ra7).

In (Ra6) unfold the input momentum as in (11), using \(\xi'=\xi+q\). On \(I\) one has \(|z+d|\le2+l\), so \(f_\gamma(L_0)\le f_{(2+l)\gamma}(|\xi|^2-1)\). Bound \(G^2\) by \(\eta\), retain just the two radial restrictions and apply (Ra7) in the original unrotated coordinates. This step permits averaging over \(n\) for fixed \(\xi,q\). Use (12) with radii in squared energy of widths \((2+l)\gamma,be\). The factor \(Q\) in (Ra7) cancels the denominator in (12), with the zero transfer absent. Since the sum of squared Fourier coefficients is at most one, we obtain
\[
       \limsup_{t\downarrow0}[F^{1/2}K P_t]_t
           \le C_1e\sqrt B+C_3\sqrt e,\qquad
       C_3=\sqrt{\pi^3(2+l)(\eta+s)b\eta D_l/D_s}.              \tag{Ra8}
\]

## 4. Constants

By (Ra4), (Ra8) and (1),
\[
  \frac{2g}{(1-e)e^{3/2}}\le
   \frac{2P_b}{(1-e_0)c_0}\left(C_3+\sqrt{e_0 B}(C_1+C_2)\right),
             \qquad w\le2g/(1-e).                              \tag{Ra9}
\]
First use \(g/e\le1\) in the first row. The following bounds are rounded outwards, with the second row using \(g/e\le .0032\).
\[
\begin{array}{c|rrrrrrr}
e_0&c_0\ge&C_1\le&C_2\le&C_3\le&P_b\le&D_s\ge&D_l\le\\ \hline
.001&.203&28.1&2&3.41&1.281&1.12&.0542\\
10^{-8}&.298&290&1.5&3.23&1.165&1.16&.067
\end{array}
\]
These follow by substitution, using \(3.14159<\pi<3.14160\), bounding the exponential of the negative argument by its Taylor polynomial of even degree 12 from above, and squaring positive quantities. For instance in the first row \(D_s>1.127,\ D_l<.05410\), and in the second \(D_s>1.169,\ D_l<.06679\). Use \(\sqrt B<1.481\). The right side of (Ra9) in the first row is less than 61, hence \(g\le32e^{3/2}\). For \(.001\le e\le1/2\) use (1) directly, since \((1-e)\sqrt e\ge1/32\) on that interval by checking the endpoints and the interior maximum. Thus \(w\le64e^{3/2}\) always. In particular the assumed bound on \(g/e\) for the second row follows when \(e\le10^{-8}\) from the first row. Now that row of (Ra9) gives less than 26. In Maxwell use \(e\le\delta/2\), proving all the constants of (Ra1).

## 5. Checks and scope

**Numerical.** See check_rotated.py and its output, as well as check_forward.py for the underlying shift and radial calculation. I tested both parameter sets, including the two angular second moments, the jumps at the outer cutoff, the vector difference and positive multiplier estimates, the weighted shift integral and the constants. The last minimization of a limiting expression in the script and the preliminary searches in explore_cutoff.py were exploratory. They were used for choosing parameters, and the inequalities use the fixed choices in the table. The constants in this argument are not claimed optimal.
