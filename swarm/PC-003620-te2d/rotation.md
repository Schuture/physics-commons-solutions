# An obstruction for every phase list on finer grids

**Proved, computer assisted via the regular comparisons.** Here is a deterministic version of the unmodified-polygon obstruction. When the rounding in units of \(h^2\) tends to zero, we can dispense with all randomness and prove a power bound in the rounding and product errors, even if the vertex phases depend on the rounding. The physical product error is assumed small in the same weighted norm as before. The proof replaces the single offset of [raw.md](raw.md) by a disk of offsets and uses a mixed norm in which changing an offset by one nonshared chord is close to a fixed translation followed by a rotation. This version is separate from the fixed-grid phase criterion.

## 1. Statement (proved)

Use \(N,h,r,\kappa,P,\delta_N,a_N,I\) from raw.md, in particular the **original** chord weights \(g_l\). Let \(U\) be real with
\[
                   10^{80}\le U\le\log N ,
               \qquad 0<\sigma_N\le e^{-U}.
\]
Use \(\Gamma=\sigma_N h^2\mathbb Z^2\), \(v_{j+N}=-v_j\in\Gamma\) with \(|v_j-r e_j|\le e^{-U}h^2\), and any unit phases with conjugacy at antipodes. Let \(Q\) be real on the same period cell, satisfying
\[
       \|Q\|_\infty\le2\cdot10^6\sqrt N,\qquad
              \sup_{k_0}\|W\mathcal T_{Q-P}W\|\le e^{-U},          \tag{V1}
\]
where \(W=J^{-1/2}\) as in raw.md §3.

**Theorem V.** For \(\varepsilon=a_N(1-h^2 Q)\) all of \(1+h^2 I\) avoids TM spectrum in the variable \(a_N\lambda\), but
\[
   \sup_{\omega\in I}
       h^{-2}\operatorname{dist}(1+h^2\omega,\sigma_{\rm TE})
           \le \exp(-10^{-41}U)       \tag{V2}
\]
in the same units. The period side in TM midgap wavelengths is \(\sqrt{\lambda_{\rm mid}}/(\sigma_N h^2)\). Admissibility and the TM conclusion follow from (V1) and the comparisons of raw.md §2. The theorem concerns this particular window and makes no claim of a TE gap elsewhere.

Thus whenever the grid scale, the rounding errors in units of \(h^2\), and the second norm in (V1) tend to zero, we may take \(U\to\infty\) arbitrarily slowly as needed. In particular the scale factor by which the cell grows beyond a side of order \(\delta_N^{-4/3}\) can tend to infinity arbitrarily slowly with nearest rounding. The hypotheses are attainable. For example use the unmodified product of raw.md with \(N^{-1/4}\le\sigma_N\le 10^{-6}\), nearest rounding and independent signs or fourth roots. The estimates proving (R2) give (V1) with probability tending to one if \(U\le \min(\log(1/\sigma_N),(\log N)/10^4)\). Indeed the mesh size and rank estimates there still hold since \(1/\sigma_N\le N^{1/4}\). From (16) of [product.md](product.md) use Markov at \(N^{-1/8000}\), then the cutoff and translate errors of its §5, which together with that threshold give error \(\le N^{-1/10000}\). The proof of (V2) itself never averages the phases.

In particular set \(\sigma_N=N^{-1/10000}\) and \(U=(\log N)/10000\). With probability tending to one, every subinterval of the stated TM window avoiding both spectra then has relative width \(O(\delta_N^{4/3+(2/3)10^{-45}})\), since the scaled distance in (V2) is at most \(N^{-10^{-45}}\) and \(\delta_N=10^8 N^{-3/2}\). A constant 100 suffices for this assertion by the window endpoints. This obstruction is specific to the unmodified coefficients and the specified window.

## 2. Many simultaneous crossings (proved)

Let
\[
 \begin{split}
  Y&=10^{12},\quad M=\exp(U/100),\quad Z_M=10^6(M+1),\\
  \eta&=\exp(-10^{-40} U),\qquad a_0=10^{-7}.
 \end{split}
\]
Use the reference \(A\), columns \(F_\ell\), and four-dimensional matrix \(C\) of raw.md §4 with \(s\in[0,Y]\), \(\omega\in I\). The support of the offset space is \(\mathcal D_M=\{\ell\in\sigma_N\mathbb Z^2:|\ell|\le M\}\) and \(\xi_\ell=h^2((s,0)+\ell)\). Let \(\mathcal D\) denote the inner disk of offsets \(|\ell|\le a_0\), with \(K_0\) points. Concatenate the columns on the inner disk as \(F_c\), and all the others as \(F_o\), and let \(C_c,C_o\) be the respective direct sums of \(C\). Define
\[
               A_c=A+F_c C_c F_c^*,\qquad
               A_{\rm all}=A_c+F_o C_o F_o^* .
\]
The concatenated maps have norm at most one by the disjoint supports.

We detail the uniformity in \(M\) here since it now grows. With \(R_N=N^{1/20}\) and \(Z_N=10^4 R_N\) as in raw.md §2,
\[
      Z_M\le e^{U/80}< Z_N,\qquad
        x=|\xi_\ell|/h\le h(Y+M)\le e^{-.9U},\qquad
        J(p_{\ell,j})\le10(M+1)<R_N .
\]
The labels are unique by the vertex separation \(\ge h/2\). All the energy relations used in raw.md §4 thus hold, and all the offsets are in the first regular boxes. By that comparison and (R4),
\[
                \|A\|\le D_*=2\cdot10^9,\qquad
                   \|A^{-1}\|\le1/b_*,\quad b_*=3\cdot10^{-5}.   \tag{V3}
\]
The chord bound (R4) applies also with the polarization factors omitted, by its proof. The dependence of \(A_c\) on \(s\) is Lipschitz in norm with constant \(10^{12}\). Indeed the indices of its edges are independent of \(s\). We have \(|d'|\le4,\ |W'|\le2W\) almost everywhere, \(|(d-\omega)/J|\le2\) with derivative bounded by 12, and the derivative of each unit momentum has norm at most \(2h^2\). Differentiate the two outside weights of the interactions using the bound on \(W'/W\), and use (R4) at 1 for the derivative of the polarization factors. The shared matrices have norm at most .3 before weighting.

At \(s=0\) every block on \(\mathcal D\) can be replaced by the raw one **simultaneously** in the proof of the inertia assertion of raw.md §2. In fact the ideal angular diagonal differs from \(\kappa I\) by at most \(3a_0\). Each raw ideal block therefore has \(N-3\) negative eigenvalues below \(-.0409\) and the other eigenvalues above .22, by its values at zero and the diagonal perturbation. Its angular interaction has norm at most .3. This gives exactly the same inverse comparisons in the first regular boxes for each block, so the two test dimensions for the coupled problem are obtained by adding the corresponding dimensions. The actual weights and rounding still leave the margins of §2 there. Consequently \(A_c\) has \(2K_0\) fewer negative eigenvalues than \(A\) at \(s=0\). At \(s=Y\) the two counts agree. Apply (R7) at each offset of \(\mathcal D\) with length \(|(Y,0)+\ell|\in[Y-a_0,Y+a_0]\) in place of \(Y\) and take the maximum, less than \(10^{-5}\). The harmonic estimate remains valid at these shifted angles since it counts vertices by distance to an arbitrarily rotated cosine zero.

The ordered eigenvalues of \(A_c\) are \(10^{12}\)-Lipschitz in \(s\), by comparing their Rayleigh quotients on every subspace. At least \(2K_0\) ordered branches cross zero by (V3) and the endpoint counts. Use a mesh of step at most \(10^{-12}\eta\) on \([0,Y]\) with at most \(10^{25}/\eta\) points. For each crossing choose a mesh point with that eigenvalue in \([-\eta,\eta]\). Some mesh point then satisfies
\[
           \dim \mathcal X\ge10^{-26}\eta K_0,\qquad
                 \mathcal X=\operatorname{Ran}{\bf1}_{[-\eta,\eta]}(A_c).
                                                                    \tag{V4}
\]
This holds for each fixed \(\omega\in I\).


## 3. A mixed norm for the inverse (proved)

Uniformly at every \(s,\omega\) as above,
\[
              \|F_o^* A^{-1} F_c\|_{\rm HS}\le\eta^{10}\sqrt{K_0}.
                                                                    \tag{V5}
\]
This permits large individual matrix entries between nearby offsets. We prove a power gain at far offsets by rotating each offset through the negative of its vertex angle before measuring the norm.

First set \(d_0=e^{-U/10}\). The fraction of offsets in \(\mathcal D\) within \(d_0\) of its outer boundary is at most \(10(d_0+\sigma_N)/a_0\). Indeed tile by squares of side \(\sigma_N\) about these points, using the annulus of radii \(a_0-d_0-\sigma_N,a_0+\sigma_N\) for the numerator and the disk of radius \(a_0-\sigma_N\) for the denominator. The corresponding columns in (V5), divided in Hilbert–Schmidt norm by \(\sqrt{K_0}\), cost at most
\[
       2 b_*^{-1}\sqrt{10(d_0+\sigma_N)/a_0}\le\eta^{20}.
\]

### 3.1. Rotating the offsets

Fix any remaining \(\ell_0\in\mathcal D\), so all exterior offsets have distance at least \(d_0\) from \(\ell_0\). Write \(R_\theta\) for rotation in the plane. Use the isometry \(T\) from our finite space to functions of \(X\in\mathbb R^2\) with values in that same space defined by
\[
 \begin{split}
        d_* &=e^{-U/2},\qquad v_*=\pi d_*^2,\qquad
              X_{j,\ell}=R_{-jh}(\ell-\ell_0),\\
        (Tf)(X)_{j,\ell}&=v_*^{-1/2}
                   {\bf1}_{\{|X-X_{j,\ell}|\le d_*\}} f_{j,\ell}.
 \end{split}
\]
Use Lebesgue measure on the plane. Thus \(T^*T=I\) for the \(L^2\) norm. For \(1\le p<\infty\), \(\|g\|_p\) below means the \(L^p\) norm in \(X\) of the Euclidean length over all \(j,\ell\). We claim
\[
                     \|TA f\|_{4/3}\le 10^{20}\|Tf\|_{4/3}.       \tag{V6}
\]
The estimate is uniform even if \(\sigma_N\ll e^{-U}\), as the disks used in \(T\) need not be disjoint.

### 3.2. Diagonal and shared matrices

The weighted diagonal costs at most two in (V6). Any diagonal contraction, in particular \(W\), acts as a contraction after \(T\). For the shared term write \(G=G(t^{\rm ref})\) for the circulant acting at every offset. We give details of the cyclic multiplier bound used for it.

On the cycle of length \(n=2N\), projection onto a frequency interval of length \(b\le n/20\) has scalar \(\ell^4\) norm at most 18. Modulate the interval to \(0,\dots,b-1\). First apply the multiplier
\[
                   2(1-|k|/(2b))_+-(1-|k|/b)_+
\]
to the input, using signed frequency representatives, to get \(v\). This keeps the interval and costs at most three by the positive geometric square kernels of normalized sum one on this cycle. Let \(w\) be the nonnegative frequency projection of \(v\). Then \(w^2\) is the nonnegative frequency projection of \(2wv-v^2=w^2-(w-v)^2\), since all frequencies in the latter squares are of magnitude \(\le4b<n/2\) and the second square has only strictly negative frequencies. By the \(\ell^2\) contraction,
\[
          \|w\|_4^2\le2\|w\|_4\|v\|_4+\|v\|_4^2,
          \qquad \|w\|_4\le3\|v\|_4 .
\]
This holds also for the projection of \(v\) onto \(k\ge b\) by modulation by \(-b\), since frequencies after squaring in the same calculation are bounded in modulus by \(6b<n/2\). Subtract these two projections. This proves the interval bound.

The cosine sign in \(t^{\rm ref}\) uses one cyclic interval of length \(N\), a union of at most 20 such pieces. The alternating sign just translates on the cycle, up to a scalar sign. Thus \(G\) and its transpose have \(\ell^4\) norm at most \(10^3\). This gives norm at most \(10^4\) also on \(\ell^4\) of Euclidean vectors. Indeed multiply the components of each input by independent signs, the same signs at all cycle points, and add. The expectation of the fourth power of the resulting modulus lies between the fourth power of the Euclidean norm and three times that power, by expanding and pairing indices. Apply the scalar inequality and sum. Duality gives the same bound \(10^4\) at exponent \(4/3\), since the adjoints obey the same estimates.

Write \(g=Tf\). Then
\[
       (TG f)(X)_{j,\ell}
                  =\sum_k G_{jk}\,g(R_{(j-k)h}X)_{k,\ell}.
\]
At \(R_{th}X\), \(t\bmod n\), the time and vertex indices in each summand on the right add up to \(t+j\bmod n\). Thus with \(a=t+j\), the array
\(g(R_{th}X)_{a-t,\ell}\) in variable \(t\), with vector indices \(a,\ell\), is transformed by the transposed circulant. In fact its row \(t\), column \(t'\) coefficient is \(G_{a-t,a-t'}=G_{t',t}\). Use the vector inequality on this orbit, integrate in \(X\), and divide by \(n\). Planar measure is rotation invariant and the relabeling at each \(t\) preserves the Euclidean norm. This proves \(\|TG f\|_{4/3}\le10^4\|Tf\|_{4/3}\).

### 3.3. Nonshared terms

Split \(W B W\) from (R6) by \(H=2^k\le|il|<2H,\ k\ge1\), denoting a piece by \(B_k\). Reversal keeps it in the same piece. On each such edge the two actual energies satisfy
\[
             |d_1+d_2|\ge |il|,\qquad J_1J_2\ge |il| .
\]
Indeed use (5) of angles.md with \(x\le e^{-.9U}\), \(|i|,|l|\le Z_M\le e^{U/80}\), both indices nonzero, \(|il|\ge2\), and the rounding bound on the diagonal. In particular at least one \(J\) is \(\ge H/2\). The two-sided use of (R4) on the absolute matrix therefore gives
\[
         \|TB_k T^*\|_{2\to2}\le4\cdot10^8\,2^{-k/8}.            \tag{V7}
\]

For an \(L^1\) estimate, first fix the **relative** pair \(i,l\) in (R6). Each row has at most one such edge. Each column has at most one such incoming edge, by reversing with \(-l,-i\). By the previous energy bound the absolute weighted coefficient is \(\le2/(|i-l|\sqrt{|il|})\). For the term of \(TB_k T^*\) associated to this pair, the integral kernel from \(X'\) to \(X\) consequently has Euclidean operator norm at most
\[
   \frac{2}{v_*|i-l|\sqrt{|il|}}\,
      {\bf1}_{\{|X'-R_{-(N+i+l)h}(X+z_{il})|\le3d_*\}},\qquad
       z_{il}=r(1-e^{\mathrm i i h})(1-e^{\mathrm i l h})/h^2.    \tag{V8}
\]
Use complex coordinates for \(z_{il}\) with imaginary unit \(\mathrm i\). Indeed a nonzero entry requires the two corresponding disk indicators in \(T,T^*\). The ideal displacement of \(\ell\) is \(R_{jh}z_{il}\), and rounding changes it by at most \(4e^{-U}\le d_*\). Rotating to the new vertex \(j+N+i+l\) gives the indicated isometry of the plane with total error at most \(3d_*\). Thus in \(X\) the majorant integrates to \(18/(|i-l|\sqrt{|il|})\).

Here \(|i|,|l|\le2H\), so for fixed difference the sum of \(1/\sqrt{|il|}\) is bounded by \(2(1+\log(2H))\) by Cauchy–Schwarz on the two reciprocal sums. Summing also \(1/|i-l|\) gives
\[
                      \|TB_kT^*\|_{1\to1}\le10^4(1+k)^2 .        \tag{V9}
\]
The needed interpolation is elementary. For an operator \(L\) with these types of bounds \(a,b>0\) at \(1,2\), split \(g\) at \(|g|=c t\), with \(c=a/b^2\). The measure where \(|Lg|>t\) is bounded by
\[
         (2a/t)\int_{|g|>ct}|g|+(4b^2/t^2)\int_{|g|\le ct}|g|^2 .
\]
Integrating against \(p t^{p-1}dt\), \(p=4/3\), gives at most
\((8a c^{-1/3}+8b^2 c^{2/3})\|g\|_p^p\). Hence the \(4/3\) norm costs at most \(8\sqrt{ab}\). Apply this to (V7),(V9) and take \(g=Tf\). Using \(T^*T=I\) and \(\sum_{k\ge0}(1+k)2^{-k/16}<1000\) proves (V6) after adding the diagonal and shared terms.

### 3.4. The end projections

For a unit vector \(u\) on the four central Fourier columns at \(\ell_0\),
\(\|T F_{\ell_0}u\|_{4/3}\le v_*^{1/4}\), since all the disk centers in this packet are zero. On the other side, for a unit vector \(v=(v_\ell)\) in the domain of \(F_o\),
\[
            \|T F_o v\|_\infty^2\le
                     \frac{4}{v_*}(d_*/d_0+1/N).
\]
Indeed for every \(\ell\) outside \(\mathcal D\), \(|\ell-\ell_0|\ge d_0\). The fraction of the \(2N\) rotations of this vector within \(d_*\) of \(X\) is at most \(d_*/d_0+1/N\). Any two hits have chord length at most \(2d_*\), so all angles are within \(\pi d_*/d_0\) of that of a fixed hit. Use the row norm \(2/\sqrt{2N}\) of the four unweighted Fourier columns, then sum \(\|v_\ell\|^2\). Since \(\|TF_o v\|_2\le1\), its fourth norm is at most the square root of its infinity norm. It follows from (V6), Hölder and \(T^*T=I\) that for each integer \(j\ge0\),
\[
     \|F_o^* A^j F_{\ell_0}\|
            \le 2(d_*/d_0+1/N)^{1/4}\,10^{20j}.                 \tag{V10}
\]

Use the approximation
\[
     P_*(A)=\frac{A}{D_*^2}\sum_{j=0}^{m}(1-A^2/D_*^2)^j,\qquad
                     m=\lfloor U/10^4\rfloor .
\]
By (V3) the norm error in approximating \(A^{-1}\) is at most \(b_*^{-1} e^{-(m+1)b_*^2/D_*^2}\le\eta^{20}\), since \(b_*^2/D_*^2\ge10^{-29}\). The absolute sum of the polynomial coefficients is at most \(2^{m+1}\), with \(2^{m+1}10^{20(2m+1)}\le e^{.01 U}\). Use (V10) on the polynomial, \(d_*/d_0=e^{-.4U}\), \(1/N\le e^{-U}\), and the four input columns to obtain
\[
                 \|F_o^* A^{-1} F_{\ell_0}\|_{\rm HS}
                                   \le e^{-.08U}+2\eta^{20}.
\]
Sum the squared estimates over the interior \(\ell_0\)'s, then include the boundary estimate at the start of §3. This proves (V5).

## 4. From the crossings to the TE spectrum (proved)

Take the \(s\) and \(\mathcal X\) from (V4). On some unit \(f\) in this subspace, (V5) gives
\[
       \|F_o^*A^{-1}F_c C_c F_c^* f\|
              \le .3\eta^{10}\sqrt{K_0/\dim\mathcal X}\le\eta .
\]
Indeed sum the squares over an orthonormal basis and choose a column no larger than the root mean square. Using \(\|A_c f\|\le\eta\) in
\(f=A^{-1}A_c f-A^{-1}F_c C_c F_c^* f\) shows
\[
 \|F_c^* f\|\ge(b_*-\eta)/.3\ge5\cdot10^{-5},\qquad
 \|F_o^* f\|\le\eta(1+1/b_*),\qquad
 \|A_{\rm all} f\|\le10^5\eta .                                  \tag{V11}
\]

We specify the errors in the final step of raw.md §6 to give the explicit rate. Take \(S=\exp(U/200)\), so \(M\ge1000S\). In the comparison (R5) and the estimates returning to physical momenta one may bound the deterministic \(o(1)\) errors there, excluding product and Schur errors, in total by \(N^{-1/500}\) in each comparison. In detail, (6) of lower.md at \(R_N\) costs \(2000 L N^{-1/80}\) per side. Its embedding comparison (15) for the unmodified interaction has contributions bounded by
\[
      2 R_N^{-1/2},\qquad
      10^{11} Z_N^2 h L\sqrt{R_N},\qquad
      \left(2\cdot10^6 Z_N^2 L\sqrt{R_N}/N\right)^{1/2}.
\]
The last bound also covers the physical omitted terms at an input in the support of the offset cutoff. The ideal shared replacement costs \(4h\). Their sum even multiplied by 100 is \(\le N^{-1/500}\) by \(L\ge U\). For any retained input the assigned offset divided by \(h\) has length at most \(h(Y+M/2+2Z_N^2)\), which is less than \(10^{-6}\) here. Thus the low-to-low assignment, bound \(|il|\le10S\) after discarding \(J\ge S\), and the destination check inside \(\mathcal D_M\) of that proof apply at the growing \(M\).

Apply the cutoff there to \(f\) in (V11), restoring the phases, to obtain a physical vector \(z\) of norm at most one. It has \(\|Wz\|\ge5\cdot10^{-5}\) since the cutoff equals one throughout \(\mathcal D\). The weighted residual for \(W(d-\omega+U_{\rm E}(P))W\) is at most
\[
           10^5\eta+10^{10}(S^{-1/8}+S/M)+10 N^{-1/500}.
\]
For \(T_p\) in raw.md §6 add \(2e^{-U}+10^{16}/N\) by (V1), the factor \(1+h^2\omega\), and the perpendicular Schur correction. Thus the total residual is at most \(10^6\eta\). The same estimates give \(\|T_p\|\le2\cdot10^9\) and the high compression inverse bound two there at the fixed \(S_0=10^{96}\). Correct the high part of the vector as in that section, at norm cost at most \(2\cdot10^6\eta\). After applying \(W\) the resulting norm is \(\ge10^{-5}\), with ordinary scaled residual at most \(\sqrt{S_0}(1+4\cdot10^9)10^6\eta\). Solving the perpendicular equation and changing the mass norm cost a factor at most two in the residual ratio. This proves (V2) since \(10^{71}\eta\le \exp(-10^{-41}U)\) for \(U\ge10^{80}\).

## 5. A power bound with the original nearest grid (proved)

The independence in [raw.md](raw.md) also permits a quantitative result without making rounding more accurate. This will use the angular multiplier bound of §3.2, in a different norm. The sensitivity estimate below applies even when (R9) fails.

**Theorem V′.** Use the nearest grid \(\sigma_N=10^{-6}\) of variant 1 of Theorem R, the unmodified weights and the same product as there. For \(10^{80}\le U\le L=\log N\) assume independent unit phases on the first semicircle. Their laws may differ. Require each law to be invariant under \(z\mapsto-z\) and have zero moments \(\mathbb E z^j\) for \(1\le j\le\lceil U/1000\rceil\). Then with probability tending to one as \(N\to\infty\) the medium is admissible, the TM conclusion of Theorem R holds, and (V2) holds on the whole TM window \(1+h^2 I\).

For example with independent uniform circle phases or independent uniform choices from even orders of roots of unity \(\ge \log N\), take \(U=\log N\). The relative width of every subinterval of this TM window avoiding both spectra is then at most \(100\delta_N^{4/3+(2/3)10^{-41}}\), with probability tending to one. When the orders grow more slowly, one can use \(U\) equal to the minimum of the orders and \(\log N\), once this reaches the stated threshold.

### 5.1. Concentration without the zero-moment assumption

Use \(M,Z_M,\eta,Y,\mathcal D_M\) from §2, with the present fixed mesh. All the deterministic estimates through (V3) for the reference \(A\) hold with this rounding, since raw.md §2 permits \(c h^2\). In particular \(x\le e^{-.9U}\) and \(|d_1+d_2|\ge |il|\) in §3.3 still hold with the indicated errors there. Let \(F_*\) be all the columns except those at offset zero. For the auxiliary random matrix
\[
               D(s,\omega)=F_*^* A^{-1} F_0
\]
we claim that, for any independent laws, with probability tending to one
\[
 \sup_{s,\omega}\|D(s,\omega)-\mathbb E D(s,\omega)\|_{\rm HS}
                             \le \eta^{10}.                       \tag{V12}
\]
Here and below \(0\le s\le Y,\ \omega\in I\). The expectation can depend on \(N\).

For vectors on the reference space set
\[
                  \|f\|_{[4]}=
                \left(\sum_j(\sum_\ell |f_{j,\ell}|^2)^2\right)^{1/4}.
\]
In this norm \(A\) costs at most \(10^{20}\). Indeed §3.2 already applies to the shared matrix with vectors indexed by the offsets. For the nonshared terms use the dyadic splitting of §3.3 without \(T\). In the \([1]\) norm, defined by summing the Euclidean lengths over vertices, each pair costs at most \(2/(|i-l|\sqrt{|il|})\), since the angular index is translated by \(N+i+l\) and the offset change for each vertex is a partial translation. The sum is bounded by the right side of (V9). The Euclidean norm bound in (V7) holds for \(B_k\) directly. Interpolate as in §3.3 to get the \([4/3]\) bound and use duality and Hermitian symmetry for \([4]\).

Replace the phase at label \(r\) by an independent new sample from its own law and denote the reference now by \(A^{(r)}\). Let \(P_r\) project onto the vertices of distance at most \(2Z_M\) from \(r\) modulo \(N\), including all their offsets. In the gauge of raw.md §4, only (R6) depends on phases. Thus
\[
 A-A^{(r)}=P_r(A-A^{(r)})P_r,\qquad
 \sum_{r=0}^{N-1}\|P_r f\|^4\le(10Z_M)^2\|f\|_{[4]}^4.            \tag{V13}
\]
Indeed the two vertex indices of an affected edge are within \(2Z_M\) of any of its four labels modulo \(N\). For the second inequality, each projection uses at most \(10Z_M\) vertices and each vertex occurs in at most that many projections. Apply Cauchy–Schwarz within each projection and sum.

Take any two individual columns \(v,w\) of the \(F\)'s and put \(X_j=v^*A^j w\). The \([4]\) norms of the two columns are at most \((2N)^{-1/4}\). Write \(X_j^{(r)}\) for the resampled value. For the variance we use
\[
 \operatorname{Var}(X_j)\le\sum_r\mathbb E |X_j-X_j^{(r)}|^2.
\]
Indeed the successive differences of the conditional expectations upon revealing the independent labels in order are orthogonal in mean square by averaging the new label. Each difference is the conditional expectation of \(X_j-X_j^{(r)}\) given the labels through \(r\), proving the inequality by Cauchy–Schwarz.

Put \(C=10^{20}\). For \(j\ge1\) we obtain
\[
   \sqrt{\operatorname{Var}(X_j)}
                  \le 2D_* j\,(10Z_M)(2N)^{-1/2}C^{j-1}.          \tag{V14}
\]
To see this, telescope the powers. For \(a+b=j-1\), the corresponding difference term has modulus bounded by
\(2D_*\|P_r(A^{(r)})^a v\|\|P_r A^b w\|\). Take the square sum in \(r\) and expectation, then the square root. By Cauchy–Schwarz this costs at most \(2D_*\) times the product of the fourth roots of the corresponding sums of fourth powers. In the first of these sums, the marginal law of each \(A^{(r)}\) is that of \(A\), so (V13) applies to both sums. Use the \([4]\) bound on \(A\) and sum over the \(j\) terms by the triangle inequality.

For \(P_*(A)\) of §3.4, write \(D_P=F_*^*P_*(A)F_0\). The variance of any entry is at most \(N^{-1} e^{.05U}\) by (V14), since
\[
  2^{m+1} C^{2m+1}\le e^{.01U},\quad
  Z_M\le e^{U/80},\qquad
        20 D_*(2m+1)\le e^{.001U}.
\]
The number of offsets is \(\le (1+2\cdot10^6 M)^2\le e^{U/40}\). On a mesh of spacing at most \(e^{-.01U}\) in each of \(s,\omega\) with at most \(10^{15}e^{.02U}\) points, the probability that the Hilbert–Schmidt error of \(D_P\) from its mean exceeds \(e^{-.01U}\) anywhere is at most
\[
              16\cdot10^{15}N^{-1}\exp((.05+.025+.04)U)=o(1)
\]
by Markov and \(U\le L\).

On that mesh change \(P_*(A)\) to the inverse and change the expectation too. This costs at most \(4\eta^{20}\) by the polynomial error of §3.4, using the four input columns and the contraction norm of \(F_*\). The exact \(D\) is Lipschitz with constant \(10^{25}\) in Hilbert–Schmidt norm by (V3), the derivative estimates in §2, \(\|\partial_\omega A\|\le1\), and the two-inverse identity for a difference of inverses. This also applies to the mean. Thus on the event just proved, the uniform error is at most \(10^{27}e^{-.01U}+4\eta^{20}\le\eta^{10}\). This proves (V12).

### 5.2. Using the moments

With the zero-moment assumption we have \(\mathbb E D_P=0\) exactly. Expand a power of degree at most \(2m+1\). The displacement to a noncentral offset forces a nonzero exponent vector by (R10), and each nonshared step has four distinct labels modulo \(N\) by (F4) of [discrete.md](discrete.md). Thus no phase exponent has magnitude above \(2m+1\le\lceil U/1000\rceil\). Independence kills each monomial in this off-center matrix. Hence \(\|\mathbb E D\|_{\rm HS}\le2\eta^{20}\). With probability tending to one we get \(\|D\|_{\rm HS}\le 2\eta^{10}\) uniformly.

Use the single-offset crossing (R7)–(R8). All the estimates there hold at the growing \(M\) by the size checks of §2. In (R8) the unit null vector now satisfies
\(\|F_*^* f\|\le .6\eta^{10}\), and its residual for (R14) is at most \(\eta^{10}\). This gives (V11) with central offset zero alone. By sign symmetry and independence, raw.md §2 and (16) of product.md give admissibility, the TM conclusion and product error \(\le N^{-1/10000}\) with probability tending to one. In fact the Markov step at \(N^{-1/8000}\) and the final cutoff argument are as in §1 above. In the return to physical momenta of §4 use the allowed \(c h^2\) rounding error of raw.md and add \(2 N^{-1/10000}\) for the product in place of \(2e^{-U}\). This still gives the residual bound \(10^6\eta\) and thus (V2).

The bias bound using the moments is essential to this proof. For fixed-order roots (V12) still controls the fluctuations. It cannot justify discarding the mean. The nonvanishing in (F1) of discrete.md is at a fixed large cutoff and is compatible with (V12).

## 6. Checks and scope

**Numerical.** [rotation.py](scripts/rotation.py) tests the angular cell projections, rotational overlaps, weight and size bounds, simultaneous inertia changes and small residual selection ([output](output/rotation.txt)). For five updated offsets in the finite test the negative count changes by ten. [mixed_rotation.py](scripts/mixed_rotation.py) tests the cyclic multiplier proof and shear, interpolation, disk isometry, displacement estimates, end projections and power parameters ([output](output/mixed_rotation.txt)). [phase_variance.py](scripts/phase_variance.py) tests the projection supports, sensitivity and variance inequalities, including exhaustive resampling on a small sign cube, and the rates in §5 ([output](output/phase_variance.txt)). A first parameter check lost floating-point precision subtracting terms of order \(\log N\) when \(U\ll\log N\). The common terms are now canceled algebraically. All these tests are independent of the proof.

**Earlier bound.** Splitting the angular kernel into sectors of size \(e^{-U/2}\) and summing absolute bounds for angular paths gives a harmonic sum of order \(U\) per shared step. This only permits degree proportional to \(U/\log U\) for (V5). The first script includes tests of that approach. The rotating coordinates in (V6) remove this loss.

**Limitation.** Theorem V treats a disk of offsets because paths whose ideal displacement is zero can still change the offset on the scale of the mesh. To obtain decay in Theorem V requires vanishing rounding in units of \(h^2\). The fixed nearest grid \(\sigma_N=10^{-6}\) of the supplied TM attempt is outside Theorem V. On that grid Theorem V′ uses independent phase choices. It does not cover fixed fourth roots, and neither theorem gives a spectral obstruction for the original lexicographic phase selection.

