# Removing the TM gap by changing only right-angle transfers

**Proved, computer assisted through the polygon comparisons.** There are also examples in the reverse direction to Theorem R. The TE problem has a gap of optimal order and TM spectrum fills the window on this scale. In fact we start with a common gap and change the dielectric only at Fourier frequencies in a shrinking neighborhood of the radius \(\sqrt2\), in units with free radius one. The change between TE spectra throughout a neighborhood of the gap is of smaller order than the gap. The change between TM spectra has the order of the gap. The three media, including the original TM example of Theorem R, can use the same phases and period. All assertions through §6 are **proved**.

## 1. Results

Use \(N\equiv1\bmod4,\ L=\log N\ge10^{400},\ h=\pi/N,\ \delta_N=10^8N^{-3/2}\), and any
\[
                  \delta_N\le\delta\le 2\delta_N,\qquad
                  \epsilon=\delta/(2+\delta),\quad a=1+\delta/2 .
\]
As in the nearest rounding of [raw.md](raw.md), the reciprocal lattice is \(10^{-6}h^2\mathbb Z^2\), the vertices \(v_j\) are nearest to \(r e_j\) with \(r=\sqrt{1+.259 h^2}\), and the phases \(\eta_j\) are independent uniform unit complex numbers on the first semicircle, with conjugate phases at antipodes. The variable in all spectral statements of §§1–5 is \(a\lambda\). Take an even integer \(b\) with
\[
         L^4\le b\le N^{1/1000},\qquad \tau=b^{-1/3},\qquad
         I=[-.003,.017],\qquad I_0=[-10^{-7},10^{-7}].
\]
In this chapter \(b\) is an integer controlling the number of modified angular modes.

**Theorem S.** With probability tending to one there are three admissible real trigonometric dielectrics \(\varepsilon_j=a(1-h^2 Q_j)\), \(j=0,1,2\), given by the formulas in §2, with the following properties. Here \(\Sigma_{\mathrm E,j}\) is the TE spectrum and \(\Sigma_{\mathrm M,j}\) the TM spectrum in the indicated variable.

* \(1+h^2 I\) misses \(\Sigma_{\mathrm M,0}\). Every point of it is within \(h^2 N^{-10^{-41}}\) of \(\Sigma_{\mathrm E,0}\).
* \(1+h^2 I_0\) misses both spectra of medium 1.
* \(1+h^2 I_0\) misses \(\Sigma_{\mathrm E,2}\). Every point of \(1+h^2 I\) is within
\[
                h^2(10^{80} b^{-1/3}+N^{-10^{-41}})              \tag{S1}
\]
of \(\Sigma_{\mathrm M,2}\).
* The only frequencies \(q\) of \(\varepsilon_2-\varepsilon_1\) satisfy
\[
             \big||q|^2-2\big|\le 3b^{-1/3}.                      \tag{S2}
\]
The norm of this difference in supremum is at most \(10^8 h^2\sqrt{bL}\). For \(i,j\in\{1,2\}\), every spectral point of \(\Sigma_{\mathrm E,i}\) within \(\epsilon\) of 1 lies within
\[
                          10^{14} h^2 L/\sqrt b                    \tag{S3}
\]
of \(\Sigma_{\mathrm E,j}\).

The period side in wavelengths is \(\sqrt{\lambda_{\rm mid}}/(10^{-6}h^2)\) at the relevant gap, hence of order \(\delta^{-4/3}\) as in (2) of NOTES.md. Choosing \(b\) near \(N^{1/1000}\) gives a power saving in (S1)–(S3), with distances in (S1),(S3) compared to \(h^2\). Choosing \(b\) just above \(L^4\) gives a change in supremum of order at most \(\delta^{4/3}(1+\log(1/\delta))^{5/2}\). The frequency restriction (S2) and the small TE change hold simultaneously with removal of **every** common gap of optimal order in the specified window, in the sense that all holes of the new union in that window have relative widths \(o(\delta^{4/3})\).

**Corollary (both directed spectral distances).** For either order \(i,j\) of the two different polarizations put
\[
   D_{i,j}(\delta)=
   \sup_{\varepsilon}\ \sup_{0<\lambda\in\sigma_i}
                          \frac{\operatorname{dist}(\lambda,\sigma_j)}{\lambda}.
\]
Here we have returned to the physical \(\lambda\) and the two spectra in a ratio are for the same medium. Then on \(0<\delta\le1/2\),
\[
            e^{-10^{412}}\delta^{4/3}\le D_{i,j}(\delta)
                                             \le 2^{170}\delta^{4/3}. \tag{S4}
\]
We justify the explicit range below.

## 2. The three Fourier lists

Put \(P=P(t)\) as in raw.md §1, with the original coefficients \(g_l\) of [angles.md](angles.md). For an even real angular list \(w\), \(P(w)\) denotes the same construction with \(G(w)_{j,k+N}\) for \(g_{k-j}\), including the constant and repeated pairs as in [lower.md](lower.md) (2). Use \(P_1=P(t^{\rm M})\) with the four changes in (3) of angles.md. Let \(Q_0\) be the polynomial formed from \(P\) in variant 1 of Theorem R, using the product of [product.md](product.md). Define
\[
                         Q_1=Q_0+P_1-P .
\]
Thus (in the notation of clipping.md) the exact four-site correction is made before any clipping, using continuous phases and the original grid.

We prescribe one further change \(\alpha\) in angular Fourier coordinates. Write \(m_0=2b+1\) and set
\[
       \alpha_{\pm(m_0+2j)}=.3(-1)^j(1-|j|/b),\qquad |j|<b,      \tag{S5}
\]
with zero at all other indices modulo \(2N\). These are disjoint lists, supported at odd sites with \(|m|<4b\) where the original value was \(-.3\). The list
\[
                       v=t^{\rm M}+\alpha
\]
stays in \([-.6,.3]\), lifts the sites \(\pm m_0\) to zero, and is nonnegative at all original positive sites. But
\[
               \max_m |(\alpha_{m-1}+\alpha_{m+1})/2|\le .15/b .
\]
This small change in the TE list, including at the ends of the support, follows from alternation and the steps of the linear taper.

For a lag \(l=k-j\), the additional coefficient in \(P(v)-P_1\) is
\[
   a_l=-\frac{.3}{N}\cos(m_0 l h)\,F_b(\pi-2lh),\qquad
   F_b(x)=\sum_{|j|<b}(1-|j|/b)e^{ijx}
                   =\frac{\sin^2(bx/2)}{b\sin^2(x/2)} .           \tag{S6}
\]
Use the continuous value at multiples of \(2\pi\). This follows by Fourier inversion at \(l+N\), since the modified modes are odd. The last identity follows by squaring the modulus of the geometric sum and dividing by \(b\). In particular \(a_0=a_N=0\) by evenness of \(b\).

Let \(R\) be the part of \(P(v)-P_1\) with \(|\cos(lh)|\le\tau\), and \(R_{\rm out}\) the rest, splitting by the lag before any frequency coincidences. Set
\[
                Q_2=Q_1+R,\qquad Q_2-P(v)=Q_0-P-R_{\rm out}.
\]
For any pair sum \(q=v_j+v_k\) we have \(\big||q|^2-2-2\cos(lh)\big|\le 4h^2\) by the ideal radii and rounding. This proves (S2). In particular a near-unit pair of waves connected by these changes has dot product near zero.

Write \(A_l=.3 F_b(\pi-2lh)/N\). Summing over \(l\bmod 2N\),
\[
 \begin{split}
    |a_l|&\le A_l\le .3 b/N,\qquad
               \sum A_l=.6,\qquad \sum A_l^2\le .18 b/N,\\
    \sum A_l^2(2|\cos(lh)|+4h^2)^2&\le4/(Nb),\qquad
                \sum_{|\cos(lh)|>\tau} A_l\le .6\tau .           \tag{S7}
 \end{split}
\]
The first sum uses \(b<N\) in (S6). For the second line use \(F_b(\pi-2lh)\cos^2(lh)\le1/b\), both for the squares (summed with one more factor \(F_b\)) and for the last bound using \(1/(b\tau^2)=\tau\).


## 3. Amplitude and a TE comparison in physical space

With probability tending to one,
\[
 \begin{split}
  \|P_1-P\|_\infty&\le10^6 L,\qquad
  \|R\|_\infty+\|\nabla R\|_\infty\le10^7\sqrt{bL},\\
                    \|(2+\Delta)R\|_\infty&\le10^6 L/\sqrt b .    \tag{S8}
 \end{split}
\]
Indeed realize the phases on the first semicircle by independent signs times independent circle phases, and condition on the latter. At a point \(X\), use the real symmetric zero-diagonal form in the signs from product.md §2, assigning half of each combined pair coefficient to each symmetric entry. The constant and repeated pairs are absent for \(R\) and derivatives. For \(P_1-P\) they cost at most 3 by the \(.6/N\) coefficient bound.

If the original summands have bounds \(B_l\) by lag, including derivative factors, then the coefficient matrix satisfies
\[
                 \|C\|\le 2\sum_l B_l,\qquad
                 \operatorname{tr} C^2\le 2N\sum_l B_l^2 .
\]
Use the two lifts of a sign index and absolute sums for the first. For the second use that there are at most four terms per sign pair, then sum squares over all unordered vertex pairs. In particular \(R\) and its two first derivatives have bounds \(20,100b\) respectively, using \(3A_l\). For \(\sqrt b(2+\Delta)R\), use \(\sqrt b A_l(2|\cos(lh)|+4h^2)\), (S7) and Cauchy–Schwarz in \(l\), giving \(20,100\). The same last two bounds hold for the sign form of \(P_1-P\).

Use (5) of product.md at absolute exponential parameter \(\sqrt{L/b}/100\) in the first three cases, \(1/100\) in the last two. The log moment is bounded by \(L\) and the two-sided tail above \(10^5\sqrt{bL}\) or \(10^5L\), respectively, is at most \(2e^{-999L}\) for each form. Use the mesh of product.md of step at most \(N^{-3}\) with at most \(N^{12}\) points. The gradients on all five polynomials, with the indicated rescaling of the fourth, have norm at most \(100N\) by absolute sums since frequencies have length at most 3. This proves (S8).

By the quantitative version of (R2) used in [rotation.md](rotation.md) §5, with probability tending to one,
\[
          \|Q_0\|_\infty\le2\cdot10^6\sqrt N,\qquad
            \sup_{k_0}\|W\mathcal T_{Q_0-P}W\|\le N^{-1/10000},
            \qquad W=J^{-1/2}.                                  \tag{S9}
\]
On these events all three \(Q_j\) have norm at most \(3\cdot10^6\sqrt N\), so \(h^2\|Q_j\|_\infty\le .30\delta\le\epsilon\). This proves admissibility and the supremum bound for the change. For medium 0 apply Theorem V′ in rotation.md with \(U=L\). For medium 1, \(Q_1-P_1=Q_0-P\), so the comparison in [clipping.md](clipping.md) §2 and the physical inverse bounds in NOTES.md §3 give exclusion of \(1+h^2[-4\cdot10^{-7},4\cdot10^{-7}]\) for both polarizations. Changing \(\delta_N\) to \(\delta\) in the prefactor \(a\) has no effect in the spectral variable \(a\lambda\).

### 3.1. A TE stability estimate for measurable backgrounds

Let \(1-\epsilon\le\rho_i\le1+\epsilon\) be two normalized masses on the same period cell, \(0<\epsilon\le1/5\), and \(R'=\rho_1-\rho_2\) a real trigonometric polynomial. Set \(B'=\|R'\|_\infty+\|\nabla R'\|_\infty\). For any spectral point \(E\in[1/2,3/2]\) of the first normalized TE operator,
\[
 \operatorname{dist}(E,\sigma_{\rm TE}(\rho_2))
  \le 2^{11}\big(\|(2+\Delta)R'\|_\infty+
                                       (\epsilon+|E-1|)B'\big).   \tag{S10}
\]
Here the TE coefficient is \(1/\rho_i\). This comparison works also in the reverse direction. In particular the leading term vanishes for a perturbation supported exactly on the circle of radius \(\sqrt2\).

Write \(L_i\) for the sesquilinear form of the TE operator minus \(E\), and \(L_0\) for the free form minus \(E\). Use the ordinary \(H^1\) norm with quasiperiodic boundary conditions, denoted by \(\|\cdot\|_{H^1}\). The exact product identity is
\[
 2\int R'\nabla\overline u\cdot\nabla w=
       L_0(R'u,w)+L_0(u,R'w)+\int ((2E+\Delta)R')\,\overline u w .
\]
Integrate the derivative on \(\overline u w\) by parts with the smooth periodic \(R'\), first on Fourier polynomials and then by form density. Also
\[
 \|\rho_2^{-1}-\rho_1^{-1}-R'\|_\infty\le5\epsilon\|R'\|_\infty,
 \qquad
 |(L_i-L_0)(u,w)|\le2\epsilon\|u\|_{H^1}\|w\|_{H^1}.
\]
Use \((\rho_1\rho_2)^{-1}R'\) for the inverse difference.

In a fiber containing \(E\) take \(L^2\)-unit approximate eigenvectors \(u\) of operator residual \(o(1)\). Then \(\|u\|_{H^1}\le2\) eventually by testing their forms. Put \(v=u-R'u/2\). It has norm at least \(.8\) in \(L^2\). The product identity cancels \(L_0(R'u,w)/2\) in \(L_2(v,w)\). In detail,
\[
 \begin{split}
 L_2(v,w)={}&L_1(u,w)+\tfrac12 L_1(u,R'w)
             +\tfrac12\int ((2E+\Delta)R')\overline u w\\
     &+\tfrac12(L_0-L_2)(R'u,w)+\tfrac12(L_0-L_1)(u,R'w)+e(u,w),\\
 |e(u,w)|\le{}&5\epsilon B'\|u\|_{H^1}\|w\|_{H^1}.
 \end{split}
\]
Multiplication by \(R'\) costs at most \(B'\) on \(H^1\) by the product rule. Hence the residual form has modulus at most \(40\|w\|_{H^1}\) times the parentheses of (S10), plus \(o(1)\|w\|_{H^1}\).

If the distance on the left of (S10) is \(d>0\), it is at most \(3/2\) by the zero spectral point at zero quasi-momentum. Test with \(w\) equal to the second operator's resolvent at \(E\) on \(v\) in the same fiber. This gives \(L_2(v,w)=\|v\|^2\), and \(\|w\|\le\|v\|/d\). Testing the resolvent equation on \(w\) gives
\[
       \|w\|_{H^1}^2\le 2(\|v\|\|w\|+(1+E)\|w\|^2)
                                \le16\|v\|^2/d^2 .
\]
Letting the approximate residual go to zero proves (S10).

For the two masses in media 1 and 2 the change is \(R'=h^2R\). By (S8) and \(\epsilon b\le1\), (S10) proves (S3) and hence the asserted TE gap. The proof uses no derivatives of the measurable background.


## 4. TM with the whole angular change

We first analyze \(P(v)\), before dropping \(R_{\rm out}\) and using the product. We adapt the single-offset argument of raw.md §§3–6 to TM, with a growing number of angular Fourier columns.

### 4.1. Comparison on all momenta

All chord magnitudes for \(P(v)\) are bounded by
\[
                 |g_l|+(.6+.3b)/N .
\]
Thus (4)–(6) of lower.md hold with the right sides multiplied by \(10 b\). Use the original \(R_N=N^{1/20},\ Z_N=10^4 R_N\) of raw.md. At low inputs and outputs the changes from \(g_l\) may be ignored on **all nonshared terms**. To see this use (9) of lower.md. At most \((2Z_N+1)^2+4(600R_N+1)^2\) choices in a low row can contribute, so the sum of absolute values of the changes is \(\le 100 b Z_N^2/N\). For the omitted terms with large indices the original coefficient also costs \(O(1/N)\), at most \(2/N\) by (2) of angles.md. In a matrix of physical rows repeated at most twice as in (15) of lower.md the column sum is at most \(2\cdot10^4 b L\sqrt{R_N}\) by the full row count (increase this to \(10^5 b L\sqrt{R_N}\) if bounding the change and the original terms separately). Thus the norm bound on the omitted terms and nonshared changes there is at most
\[
                   10^6 b (Z_N^2 L\sqrt{R_N}/N)^{1/2}.
\]
On the lift keep only the original nonshared terms as in raw.md, now with factor 1 in place of the TE scalar product. The phase characters and displacements are unchanged.

In particular (R5) holds for \(U_{\rm M}(P(v))\) with right side
\[
                       10^9 S^{-1/8}+N^{-1/500}.                 \tag{S11}
\]
Indeed high physical entries beyond \(R_N\) cost at most \(4\cdot10^4 b L/R_N^{1/4}\) together. Use again (14)–(15) of lower.md on the low compression. The shared block is the phase conjugate of \(G(v)\), of norm at most .6. Its part with input \(J\ge S\) costs at most \(.6/\sqrt S\). For the reference nonshared terms (R4) is an absolute bound, still valid without the cosine. The remaining embedding errors are bounded by
\[
  2 R_N^{-1/2}+10^{13} b Z_N^2 h L\sqrt{R_N}
                         +10^6 b (Z_N^2 L\sqrt{R_N}/N)^{1/2}.
\]
The sum of all these errors, including the high physical entries, is \(<N^{-1/500}/100\) by \(b\le N^{.001},\ L\ge10^{400}\). The same estimates work for the portion \(R_{\rm out}\) alone, now with **no** nonshared terms retained. Its shared norm is at most \(.6\tau\) by (S7) and the absolute row and column sums. Thus
\[
                      \|W\mathcal T_{R_{\rm out}}W\|
                                     \le 2\tau+N^{-1/500}.         \tag{S12}
\]
All estimates are uniform in the physical fibers.

### 4.2. A crossing with many changed columns

Put
\[
 M=N^{.01},\qquad Z_M=10^6(M+1),\qquad Y=N^{.005},\qquad
                 \zeta=N^{-10^{-40}} .
\]
Use the offsets \(\xi_\ell=h^2((s,0)+\ell)\) of raw.md §4, \(0\le s\le Y\) and \(\ell\in10^{-6}\mathbb Z^2,\ |\ell|\le M\). In particular \(M>10Y,\ Z_M\le N^{1/80}< Z_N\) and \(x=|\xi_\ell|/h\le N^{-.9}\). All labels are distinct in the corresponding fiber, all momenta are low and in both first regular boxes, and all allowed edges satisfy (5) of angles.md by the checks in raw.md §2. For \(\omega\in I\), let \(A\) be the reference there, now with \(t\) itself in place of \(t^{\rm ref}\) and with the original nonshared matrix \(B\) of (R6) with no scalar product. In the vertex gauge,
\[
            A=W\left(d-\omega+\bigoplus_\ell G(t)+B\right)W .
\]
By the regular certificate with the larger diagonal margin in raw.md §2, \(A\) has \(N-1\) negative eigenvalues per offset in the total count. Also
\[
             \|A^{-1}\|\le 1/b_*,\quad b_*=3\cdot10^{-5},
                    \qquad \|A\|\le D_*=2\cdot10^9 .
\]
The upper bound follows from (R4) at 1.

Let \(C\) be diagonal with all the nonzero changes \(v_m-t_m\), so \(\|C\|\le.3\) and its size \(d_*\le4b+4\). Use \(F_\ell\) as in raw.md §4 with these modes. The maps \(F_\ell\) concatenated are a contraction, by orthogonality of the underlying normalized Fourier columns on each offset followed by \(W\). We modify only the central offset at first:
\[
                         A_0=A+F_0 C F_0^* .
\]
At \(s=0\), \(A_0\) has at least two more strictly positive eigenvalues than \(A\). Here is a direct check using the **regular plus** comparison, to retain the whole interval \(I\). Use the diagonal \(C_+\) of angles.md §6, with the stronger penalty \(.01705+.00205|D|\) as in raw.md §2. This step only uses the ideal energies and \(|B|\) in the entrywise majorant. On the other offsets we retain the \(N+1\) positive dimensions each for the direct sum after subtracting \(C_+\). At the central offset the ideal energy is \(\kappa=.259\) at every site. By (11) of angles.md with the first regular parameters \(u=.22,\ \tau_{\rm ang}=.36,\ A_0^{\rm ang}=.3,\ c=0\),
\[
                  (C_+)_{jj}<1/m(.259)<.18
\]
by substitution. The angular Fourier subspace of the original \(N+1\) positive positions together with \(\pm m_0\) has diagonal values \(\kappa+v_m\ge.259\). Thus it supplies \(N+3\) positive dimensions even after subtracting \(C_+\). The diagonal majorization of \(B\) plus the indicated penalty, the shift by \(\omega\in I\), and the change from ideal to rounded energies as in raw.md §2 preserve strict positivity on the resulting space. In particular the conclusion does not require knowing the signs on the other changed modes.

At \(s=Y\), (R7) gives
\[
        \|F_0 C F_0^*\|\le
         30d_* \big((1+\log(2+Y))/Y+1/N\big)<10^{-5}.
\]
The same calculation applies to this \(Y\) since \(h^2Y^2<10^{-6}\). Hence \(A,A_0\) have the same inertia here. By continuity, for each \(\omega\) there is an \(s\) with \(A_0 f=0\) for some unit \(f\). This includes a possible zero at \(s=0\). As in (R8),
\[
                    f=-A^{-1} F_0 C F_0^* f,\qquad
                               \|F_0^* f\|\ge10^{-4}.             \tag{S13}
\]


### 4.3. Concentration with growing column count

Concatenate the \(F_\ell\) at all nonzero offsets into \(F_*\). With probability tending to one
\[
         \sup_{s,\omega}\|F_*^*A^{-1}F_0\|\le \zeta^{10}.          \tag{S14}
\]
Here it is important to take the operator norm when passing from a polynomial to the inverse.

Use the proof of (V12)–(V14) of rotation.md with \(U=L\). The \([4]\) multiplier bound for \(G(t)\) follows there by the same two interval projections (or by undoing the index shift of \(t^{\rm ref}\) by diagonal phases). The \([4]\) bound for the nonshared part used its absolute estimates and (R4), unchanged here. In particular \(|d_1+d_2|\ge |il|\) on each such edge by \(x\le N^{-.9},\ |i|,|l|\le Z_M\le N^{1/80}\). Only that part depends on the phases after the gauge. Each individual weighted angular column has \([4]\) norm at most \((2N)^{-1/4}\), regardless of the number of columns.

Use the polynomial \(P_*\) of rotation.md §3.4, of degree \(2\lfloor L/10^4\rfloor+1\), and put \(D_P=F_*^* P_*(A) F_0\). Then every entry has mean zero by (R10), since the phase laws are uniform and \(B\) has exactly the same vertex characters. By (V14) and the coefficient sum in rotation.md §5.1 the variance of any entry is at most \(N^{-1+.05}\). This uses \(Z_M\le N^{1/80}\) and \(\|A\|\le D_*\) as there. There are at most \((1+2\cdot10^6 M)^2\le N^{.025}\) offsets and \(d_*^2\le N^{.003}\) column pairs per offset. Use a mesh of spacing at most \(N^{-.01}\) in \(s,\omega\) with at most \(10 N^{.025}\) points, including endpoints. The probability of \(\|D_P\|_{\rm HS}>N^{-.01}\) anywhere on this mesh is at most
\[
                   10N^{-1+.05+.025+.003+.025+.02}<N^{-.8}.
\]
This is Markov on the sum of squared entries and a union bound.

On this event of uniform smallness on the mesh, replace the polynomial by \(A^{-1}\) in operator norm, costing at most \(\zeta^{20}\) by (V3) and the polynomial approximation there, since both outside maps are contractions. In that same norm the exact \(F_*^* A^{-1}F_0\) is Lipschitz with constant \(10^{25}\). In fact the derivative bounds of rotation.md §§2,5 on \(W,A\) apply since \(|v_j+\xi_\ell|\le2\), the edge index list is fixed, and the matrices of unweighted columns are isometries independent of \(s,\omega\). This proves (S14) since \(10^{27}N^{-.01}+\zeta^{20}\le\zeta^{10}\).

At the crossing in (S13) we get \(\|F_*^* f\|\le .3\zeta^{10}\). In particular replacing \(t\) by \(v\) simultaneously on all the offsets gives a matrix \(A_{\rm all}\) satisfying \(\|A_{\rm all} f\|\le\zeta^{10}\), since the remaining change equals \(F_*(\bigoplus C)F_*^*\).

## 5. Returning to TM spectrum

Apply the offset cutoff of raw.md §6 with \(S=N^{.005}\), \(M=N^{.01}\). Its commutator estimate applies verbatim to \(A_{\rm all}\). Indeed all the changed angular entries preserve the offset, and its nonshared entries are the original ones without polarization factors. The restored physical vector \(z\) has norm at most one and \(\|Wz\|\ge10^{-4}\) by (S13). In the comparison to the physical operator with polynomial \(P(v)\), discard parts above \(J\ge S\) by (R4),(S11) and the shared bound \(.6/\sqrt S\). Shared entries now match exactly. At low energies the omitted terms of §4.1, including the nonshared changes, use the same bound from the selected input side since the polynomials are real. The remaining contributions are those of (R6) with factor one. Indeed \(|\xi'|/h\le h(Y+M/2+2Z_N^2)\le10^{-6}\) for a nonshared destination of a retained input, so the energy relation holds there. Then \(|il|\le10S\) and the shift of the offset in units \(h^2\) is at most \(20S\). These terms all occur in the finite cut because \(M>1000S\) and \(Z_M>10S\). Consequently, as in raw.md §6,
\[
 \|W(d-\omega+U_{\rm M}(P(v)))W z\|
       \le \zeta^{10}+10^{10}(S^{-1/8}+S/M)+10N^{-1/500}.
\]
This holds for every \(\omega\in I\), with a fiber and \(z\) that can depend on \(\omega\).

For the actual TM problem in medium 2 set
\[
       T=W(d-\omega+(1+h^2\omega)\mathcal T_{Q_2})W .
\]
Changing from the last operator to \(T\) costs at most \(2\tau+N^{-1/500}+N^{-1/10000}+10^8 N^{-3/2}\) by (S9),(S12) and the supremum bound of §3. Thus \(\|Tz\|\le \zeta+3\tau\). Also (S11) at 1 and at \(S_0=10^{96}\) gives \(\|T\|\le2\cdot10^9\) and norm at most two for the inverse of its high compression \(J\ge S_0\). Indeed \(10^9 S_0^{-1/8}=.001\) and \(|(d-\omega)/J|\ge.99\) there. Correct \(z\) by that inverse on the high part as in raw.md §6. The change in norm is at most \(2(\zeta+3\tau)\). Applying \(W\) gives a vector of norm at least \(10^{-5}\) in the diagonal domain, with unweighted residual at most
\[
             10^{48}(1+4\cdot10^9)(\zeta+3\tau)
\]
for the TM pencil divided by \(h^2\). The mass conjugation costs at most two on the residual ratio. Thus (S1) follows by \(\tau=b^{-1/3}\) and \(10^{70}\zeta\le N^{-10^{-41}}\). This finishes the proof of Theorem S.

## 6. Proof of (S4)

The upper bound follows from (1) of [NOTES.md](NOTES.md), since in a gap the maximum distance to the spectrum divided by the test energy occurs at the midpoint, with value half the relative width. All positive holes in the individual spectra are bounded away from 0 and from infinity by §2 there, in the sense of individual gap endpoints.

For the lower bound, the events used above can be taken simultaneous with positive probability for every \(L\ge10^{400}\). For detail, the two amplitude failures in product.md §2 each have probability below .01 by the given mesh bounds, which hold also for the circle phases by conditioning as in raw.md §2. Conditional on the first event there with the block functions fixed as in (16) of product.md, Markov at \(N^{-1/8000}\) for the weighted error costs at most \(N^{-1/8000}\), and the cutoff and translate bounds give (S9) at \(N^{-1/10000}\). For medium 0, the extra failure probability in (V12) is bounded by \(16\cdot10^{15}N^{-1+.115}\). For medium 2, (S8) and (S14) have total extra cost at most \(10N^{12-999}+N^{-.8}\). All remaining size conditions used in rotation.md for this grid hold at \(U=L\) as stated there.

For \(0<\delta\le\exp(-10^{410})\), take the smallest eligible \(N\ge (10^8/\delta)^{2/3}\) and the largest even \(b\le N^{.001}\). Then \(\delta_N\le\delta\le 2\delta_N\) and \(h^2\ge 10^{-11}\delta^{4/3}\). In medium 0 take a TE spectral point within \(10^{-9}h^2\) of 1, and in medium 2 take a TM spectral point within that distance. The other polarization has distance at least \(9\cdot10^{-8}h^2\) from the chosen point in each case. The ratios are unchanged by scaling the energy back. This gives at least \(10^{-19}\delta^{4/3}\). For larger \(\delta\) use the same designs as at \(\exp(-10^{410})\) since the allowed class only enlarges. This gives (S4).

## 7. Diagnostics and limitations

**Numerical.** [switch.py](scripts/switch.py) tests the taper, angular change, right-angle frequency restriction, estimates on the real sign forms, central diagonal cost, reversal on nonshared edges, single-offset crossings at three energies for each of three sizes and the TE form comparison ([output](output/switch.txt)). The crossing tests include the full angular change and a finite set of offsets and extra edges. The comparison in (S12) is needed for discarding the other angular coefficients. As in [rotation.md](rotation.md), the actual argument does not infer spectral density from the sampled matrices. The propagation of the estimates from a single offset to all of them uses the variance bounds tested there.

**Scope.** This proves selective removal of the gap at the stated order. There can still be smaller holes inside the window. The statements give no assertion about other windows. We use independent uniform circle phases here for the off-center projection estimates. This construction does not decide the behavior of the unmodified fixed fourth-root list.

