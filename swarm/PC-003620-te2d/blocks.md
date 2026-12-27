# Counting smaller gaps by averaging over angular blocks

**Proved.** This chapter gives a second estimate for the global count of gaps in either polarization or the union. It replaces the inverse power \(18/5\) in [energies.md](energies.md) by an inverse cube times logarithms of contrast and reaches smaller widths. It is advantageous when the threshold tends to zero as a power of contrast. The proof uses a different strip comparison, keeping the same-sign interaction only within disjoint intervals of transverse momenta. A spectral integral with a complex shift controls the discarded interaction. Only the near-backscattering pairs of intervals can contribute substantially. We sum their contribution in energy.

## 1. Statement (proved)

Let \(0<\epsilon=\delta/(2+\delta)\le2^{-2000000}\), \(a=1+\delta/2\), \(\ell=\log_2(2/\epsilon)\). Fix the medium and one of the three spectra. Write \(N(w_0)\) for the number of its gaps of relative width at least \(w_0\), over the entire positive axis.

**Theorem B.** For
\[
                 2^{200}\sqrt\ell\,\epsilon^{3/2}\le t\le\epsilon
\]
we have
\[
                     N(2^{14}t)\le 2^{640}\ell^4
                                           \frac{\epsilon^4}{t^3}. \tag{B1}
\]
In particular, at relative width \(\lambda_*\epsilon^{4/3}\) this gives \(2^{682}\ell^4\lambda_*^{-3}\) for \(2^{214}\sqrt\ell\,\epsilon^{1/6}\le\lambda_*\le1\). It can be combined by taking the minimum with (E1) where both apply. For a fixed positive threshold we keep (E1), which has no logarithms. In fact, combining the two estimates gives
\[
      N(\lambda_*\epsilon^{4/3})\le
                \min\{2^{1200}\lambda_*^{-18/5},\
                      2^{682}\ell^4\lambda_*^{-3}\}
                     \qquad (2^{214}\sqrt\ell\,\epsilon^{1/6}
                                             \le\lambda_*\le1).
\]
Indeed for \(\lambda_*\le\epsilon^{1/20}\), \(\ell^4\lambda_*^{3/5}\le\ell^4\epsilon^{3/100}\le1\) by taking logarithms and using \(\ell\ge2000001\).

### 1.1. Spectral averaging on a short interval

We include the averaging argument. Work on a Hilbert space with inner product conjugate linear in the first slot. Let \(\mathcal A(z)\) be a fixed self-adjoint operator plus a bounded perturbation analytic on a neighborhood of \(|z|\le2L\), \(L>0\). Suppose \(\mathcal A(x)\) is self-adjoint for real \(x\), and that
\[
 \operatorname{Im}\mathcal A(x+iy)\ge y\,D
             \quad(y\ge0,\ |x+iy|\le2L)
\]
on the common domain for a bounded positive \(D\) with bounded inverse. For any analytic vector function \(X(z)\) on that disk and \(M>0\), put
\[
           P_M(x)=M\|(\mathcal A(x)+iM)^{-1}X(x)\|^2 .
\]
Then
\[
          \int_{-L}^L P_M(x)\,dx
                  \le16\sup_{|z|\le2L}\|D^{-1/2}X(z)\|^2.         \tag{B2}
\]
Indeed \(\mathcal A(z)+iM\) has inverse of norm at most \(1/M\) on the upper half disk, by the imaginary-part bound also applied to the adjoint with opposite sign. This gives closed and dense range there. The inverse varies analytically by the geometric series. Applying the same bound in the equation with right side \(D^{1/2}v\) yields
\[
       \|D^{1/2}(\mathcal A(z)+iM)^{-1}D^{1/2}\|\le 1/y
                        \quad(y>0).
\]
Integrate
\[
  (1-z^2/(4L^2))
      \langle X(\overline z),(\mathcal A(z)+iM)^{-1} X(z)\rangle
\]
around this half disk. Its integral is zero, for example by taking the primitive of the analytic integrand \(f\) as \(z\int_0^1 f(uz)\,du\), differentiating under the integral. The negative imaginary part on the diameter is the nonnegative weight times \(P_M\). On the arc, the weight has modulus \(y/L\), so the integral in modulus is at most \(2\pi\sup\|D^{-1/2}X\|^2\). On \([-L,L]\) the weight is at least \(3/4\), proving (B2). We use the lemma also with the origin of the disk translated along the real line.

## 2. Strip comparison with smaller angular intervals (proved)

Group the prospective gap midpoints by
\[
 E_0\le\lambda_{\rm mid}<(1+1/32)E_0,\qquad
 E_0=(1+1/32)^l,\quad l\in\mathbb Z,\qquad
 s=\lambda_{\rm mid}/E_0-1.
\]
Use coordinates scaled at \(E_0\) in [NOTES.md](NOTES.md), so the spectral parameter for a midpoint is \(1+s\). Write \(q=(u,v)\) for a reciprocal vector in these coordinates and \((p,z)\) for a momentum, with fixed axes. Define
\[
              m_l=\sum_{.3\le|u|\le.6}|V_q|^2,\qquad
                            \sum_l m_l\le 64.                     \tag{B3}
\]
This uses Parseval and invariance of the Fourier coefficients under dilation. For fixed original transfer the possible values of \(\log E_0\) lie in an interval of length \(2\log 2\), the step being \(\log(1+1/32)>.03\).

Put
\[
 h=2^{400}\epsilon^2\ell^2/t,\quad g=2^{12}\epsilon,\qquad
 n=\lfloor .01/h\rfloor .
\]
Here \(2^{400}\epsilon\le h<2^{-100}\), by substituting the two extreme \(t\)'s. Draw \(c\) uniformly on \([.19,.21]\), and independently draw \(\theta_j\) uniformly on \([-h/8,h/8]\), independently for \(-n\le j\le n\). Use
\[
 b_j=c+jh+\theta_j,\quad I=[b_{-n},b_n],\qquad
                   I_j=[b_j+g,b_{j+1}-g],\quad -n\le j<n .
\]
The sign strips have intervals \(\sigma I\), of length at least .019, in \(.17\le |p|\le .23\). Use as blocks the intervals \(\sigma I_j\), of lengths in \([h/2,3h/2]\). Call the unused part of the two intervals the boundary. Its total length is at most \(2^{15}\epsilon/h\). Endpoints may be assigned either way on null sets.

As in [directional.md](directional.md) §§2–3, work in a pair of strip spaces on each reciprocal translate, with \(P_\sigma\) the interval projections. Use
\[
 d_s(p)=\sqrt{1+s-p^2},\quad G_s(p)=(2d_s(p))^{-1/2},\quad
 B_{\sigma\rho}=(1+s)P_\sigma G_s V G_s P_\rho .
\]
Let \(B^d_\sigma\) keep only entries of \(B_{\sigma\sigma}\) with both momenta in the same block of sign \(\sigma\). It vanishes at the boundary. Take
\[
 \begin{split}
     H_\sigma &= z-\sigma d_s-\sigma\epsilon B^d_\sigma,\qquad
                     L=H_+\oplus(-H_-),\\
     W&=(B_{\sigma\rho})_{\sigma,\rho=\pm}-
                                    (B^d_+\oplus B^d_-),\\
       \widetilde L&=L-\epsilon W,\quad D_t=|L|+t,\quad
                    K=-\epsilon D_t^{-1/2} W D_t^{-1/2}.
 \end{split}
\]
Thus \(\widetilde L\) includes every interaction, with the aggregate perturbation in it unchanged. We have \(\|W\|\le4\), since \((1+s) G_s^2\le1\) on the strips. Denote by \(\mathcal T\) the integrated full trace of [strip.md](strip.md) and by \(\mathbb E\) the average over all interval choices. At a gap counted in (B1),
\[
       n(s)=\mathbb E\mathcal T({\bf1}_{(1/8,\infty)}(|K|))
                                       \ \ge\ 2^{-8}t .          \tag{B4}
\]

Here are details verifying this use of (D5) from directional.md. Pass to midpoint coordinates by dividing the momenta by \(\sqrt{1+s}\) and \(L,\widetilde L,W,t\) by the same factor. This gives the operators there except for the indicated diagonal compression of the same-sign interaction in \(H_\sigma\), with the corresponding off-block part in \(W\). Indeed the squared factor in the potential becomes \(\sqrt{1+s}/(2d_s)\). The matrix \(K\) is unchanged, the full trace is divided by \(1+s\), and the window unit is \(t'=t/\sqrt{1+s}\).

* The one-sign counts (U2) still hold by the common axial translation. The dimension exclusions (U5) and (D7) use only the definitions of the weighted interaction and the sum \(L-\epsilon W\).
* Synthesis from \(\widetilde L\) is unchanged, and \(\epsilon\|Cy\|\ge t'\|y\|\) on the projection \(\mathcal P\) of (D7) by the width threshold, as in directional.md §2.2. For (D8), the comparison \(\|(\sigma z-d)P_a^\sigma\|\le a+\epsilon\) and the axial translations still hold since the retained potential has norm at most one and is independent of the common \(z\). Here \(P_a^\sigma\) is the window for the new one-sign generator in midpoint coordinates. In (D10) the probability of exiting with an oriented transverse change \(u'\) is at most \(2\sqrt{1+s}|u'|/.02\), by integrating in \(c\) conditional on all the other shifts. This is because the oriented intervals are identical. The remaining estimates of directional.md §3 use only that the intervals lie in \([-.3,.3]\) and have length at most one. Thus (D8) holds with right hand side \(2^{50}\epsilon\ell\) in midpoint coordinates.
* If (B4) fails then after both exclusions in the proof of (D5) the mean integrated dimension left is at least \(.05t'\), by (U2) and the two strip lengths. By the residual inequality, (D7) and (D8),
\[
               .05(t')^3\le 36t'\cdot2^{50}\epsilon^3\ell,
\]
contrary to the lower bound on \(t\). This proves (B4) in the fixed group coordinates.

## 3. From a pair of blocks to a spectral integral (proved)

Use the spectral windows on the two sides of \(K\) of widths \(a',c'=t,2t,\ldots\) through the first width at least 1 as in (U4). The part past this list on either side has total norm at most \(8\epsilon/\sqrt t<1/32\). In the boundary discard on either side the subspace \(|L|<\epsilon\), at total integrated rank cost at most \(2^{18}\epsilon^2/h\), by its length and (U2). For the two-sided removal one takes first the rows and then the remaining columns. Write \(M=\max(a',c'),\ m=\min(a',c')\).

Any remaining piece involving the boundary has \(M\ge\epsilon\). For an interaction with at least one endpoint at the boundary the squared transverse 2-norm is at most \(2^{20}\epsilon/h\), by the entry formula, (B3) with full Parseval mass 1 in place of \(m_l\), and the boundary length. By (U2), including both spectral weights and the factor \(\epsilon\), the squared full 2-norm on this pair of windows is then at most
\[
          2^{20}(\epsilon/h)\cdot 2m\cdot4\epsilon^2/(a'c')
                                \le 2^{23}\epsilon^2/h           \tag{B5}
\]
per sign order. The spectral projections respect all the blocks and the boundary.

For any ordered pair of remaining blocks, with output sign \(\sigma\) and input sign \(\rho\), write \(H_1,H_2\) for their respective one-sign generators. The signal \(X\) is the block of \(B_{\sigma\rho}\) restricted to this pair. Same-sign pairs from the very same block have no entry in \(W\) and are omitted. Use the transverse kernel Hilbert space of energies.md §3, on these blocks, with norm squared
\[
           \|Z\|_2^2=\int\sum_q |Z_q(p)|^2\,dp
\]
where \(p\) is in the input block and \(p'=p+u\) in the output block. Let
\[
            \mathcal A Z=\pm(H_1 Z-ZH_2),\qquad
           P_M=M\|(\mathcal A+iM)^{-1}X\|_2^2.
\]
The overall sign can be chosen either way for real parameters. As in (U17) the diagonal is \(\pm (v-\sigma d_s(p')+\rho d_s(p))\), with \(v\) the axial transfer, and the other terms are bounded by (U1). In particular the operator is self-adjoint on the domain of the multiplier \(v\). The same proofs for the unitary group and the kernel norm apply on two different intervals with two different compressed potentials. Neither requires a positive commutator here.

The squared full 2-norm of this block with weights and \(\epsilon\) is at most
\[
                             40\epsilon^2 P_M .                   \tag{B6}
\]
Indeed \(Y=iM(\mathcal A+iM)^{-1}X\) is a bounded matrix with transverse squared norm \(M P_M\), given by integrating the conjugations for \(e^{il\mathcal A} X\) against \(Me^{-Ml}dl\) on \(l\ge0\). In the two eigenbases the conjugation integral multiplies each entry by \(M/(M\mp i(x_1-x_2))\) at the two eigenvalues. On the two windows its modulus is at least \(1/\sqrt5\). Thus by (U2) the squared full norm before weights is at most \(5\cdot2m MP_M\), which proves (B6) with the weight bound \(2\epsilon/\sqrt{a'c'}\). The squared norms add over all blocks, signs and spectral windows since they are orthogonal as matrix rectangles.


## 4. Applying the spectral integral (proved)

For an ordered pair let
\[
          B_0=\int\sum_{q:\ p'\ {\rm in\ output}} |V_q|^2\,dp
\]
where \(p\) is in the input block. This is the squared norm of the kernel with the \(G_s,1+s\) factors dropped. In all the averaging arguments, block endpoints are fixed or both blocks are translated by the same real amount. In the latter case identify the kernel spaces by the translation of \(p\). This leaves \(p'-p\) and the two compressed convolution actions of \(V\) unchanged. Indeed all conditions placing a label in one or the other interval translate with the intervals. It leaves \(B_0\) unchanged as well. Dependence on arbitrary real block parameters is measurable, by extension by zero and the resolvent argument of strip.md §1.

We record bounds used for (B2). Use the branch of \(d_s\) positive at the real arguments. When \(|p|\le.30,\ |s|\le .1\) even at complex arguments, \(|s-p^2|\le.19\). The multipliers \(G_s\), their derivatives in \(p,s\), and the derivatives of \(d_s\) in these variables have modulus at most 3 by differentiation. They are analytic in the variable being changed. For \(p,s\) real the two convolution actions in the kernel operator have real diagonal multipliers on their sides. To extend them use the same formulas, with no conjugation of the varied argument. They remain analytic bounded operators by the uniformly convergent local power series of the multipliers. Including \(\epsilon\), the derivative of their sum in norm is at most \(128\epsilon\) by (U1). Its imaginary part at a complex argument of imaginary part \(y\ge0\) thus has norm at most \(128\epsilon y\), by integrating the derivative vertically from the real axis. We also have
\[
            |X_q(p)|\le 16|V_q|,\qquad
           |\partial_s X_q(p)|\le 32|V_q|
\]
on the indicated blocks. All the continuations below stay strictly within these ranges.

For the transverse variations at real \(0\le s\le1/32\) we use
\[
        f_s(w)=\frac{w}{d_s(w)},\qquad
        \operatorname{Re} f_s'(w)
          =\operatorname{Re}\frac{1+s}{(1+s-w^2)^{3/2}}\ge1/2 .
\]
This follows, for example, by the binomial series since \(|w|\le .30\). For each fixed imaginary part the real part of \(f_s\) is odd and increasing with derivative at least \(1/2\) in the real part of its argument.

### 4.1. Different blocks with the same sign

Fix the jitters \(\theta_j\) and vary \(c\). This translates both intervals by \(\sigma(c-.20)\). Apply (B2) in \(c\) centered at .20 with \(L=.01\). On each ordered pair \(p'-p=u\) has constant sign and \(|u|\ge2g\). The derivative of the free diagonal of \(\mathcal A\) is, up to the overall sign, \(f_s(p')-f_s(p)\) at the translated arguments. Thus its real part has magnitude at least \(|u|/2\). Choose the overall sign to make this real part positive. Integrating in the imaginary direction gives the hypothesis of (B2) with \(D=|u|/4\) as a diagonal multiplier, including the \(128\epsilon\) allowance for the bounded perturbations. Consequently
\[
          \mathop{\rm Avg}_c P_M
              \le 2^{22}\int\sum_q |V_q|^2/|u|\,dp
\]
on this pair, with the same input and output restrictions as for \(B_0\). For any \(u\ne0\) the measure of \(p\)'s going to different blocks of that sign is at most \(2|u|/h\). Indeed at least one interval boundary separates \(p,p'\), and there are at most \(2/h\) boundaries. Summing by Parseval,
\[
           \mathbb E\sum_{\rm same\ sign,\ different\ blocks}P_M
                                    \le 2^{24}/h .                \tag{B7}
\]
Both signs are included.

### 4.2. Opposite signs, separated angular intervals

Consider opposite signs at indices \(j,k\) with \(|j-k|\ge8\), and fix \(c\). The centers of the output and input blocks in the physical transverse coordinate are \(\alpha,\beta\), and their lengths are \(d_1,d_2\), respectively. Put
\[
                z=(\alpha+\beta)/2,\qquad r=(\alpha-\beta)/2 .
\]
Here \(z\) is a new integration variable for the common transverse translation. The block centers are the corresponding signed \(c+(j+1/2)h\) or \(c+(k+1/2)h\) up to \(h/8\). Thus
\[
      3h\le |z|\le.012,\quad |r|\le.23,\quad
                               h/2\le d_1,d_2\le3h/2 .
\]
The four endpoint jitters for each such pair are independent. The joint density in \((\alpha,\beta,d_1,d_2)\) is at most \((4/h)^4\) by linear change of variables. For each sign order, the supports of the densities for different ordered pairs are disjoint since each center identifies its index given \(c\). Thus the sum of expectations over those pairs is bounded by
\[
              2(4/h)^4\int P_M\,dz\,dr\,dd_1\,dd_2
\]
on the enlarged ranges just displayed. The 2 is the Jacobian. This use of a single density bound for the whole integral avoids a loss from adding over separations.

Use dyadic ranges \(R\le |z|\le2R\) starting at \(R=3h\), through the last lower endpoint \(R\le.012\). For fixed lengths and \(r\), use (B2) with center \(3R/2\) or \(-3R/2\) and \(L=R/2\). Throughout the disk the real parts of \(p+p'\) have constant sign, and
\[
             |\operatorname{Re}(p+p')|\ge R-3h/2\ge R/2 .
\]
Also \(|p|,|p'|\le.23+2.5R+3h/4<.30\). The derivative of the free diagonal is, up to sign, \(f_s(p')+f_s(p)\). The arguments have identical imaginary parts. Oddness in the real variable and the derivative bound give real part of magnitude at least \(R/4\) with fixed sign. We may take \(D=R/8\) in (B2) after choosing the overall sign and including the perturbations. Thus the integral in \(z\) on either interval is bounded by \(2^{16} B_0/R\).

For fixed lengths \(\int_{|r|\le.23}B_0\,dr\le4h^2\). For transfer \(q\) the input length is at most \(3h/2\) and we must have \(|u-2r|\le 3h/2\). Integrate this bound and sum by Parseval. Integrating also the lengths costs \(h^2\). With the density factor, summing both signs of \(z\), both sign orders of the blocks and \(\sum_R R^{-1}\le1/h\), this proves
\[
            \mathbb E\sum_{\rm opposite,\ |j-k|\ge8}P_M
                                          \le 2^{32}/h.           \tag{B8}
\]

### 4.3. Opposite signs at nearby indices

For \(|j-k|\le7\) and opposite signs, keep the blocks fixed. The energy derivative of the free diagonal is up to sign
\[
                 \frac1{2d_s(p')}+\frac1{2d_s(p)}.
\]
We may use (B2) in \(s\) centered at \(1/64\) with \(L=1/32\). Here \(|s|<.1\) on the disk, and \(\operatorname{Re}(1/(2d_s))\ge .4\) by the same binomial estimate at .19. Thus \(D=1/2\) is valid after choosing the sign. We obtain
\[
      \int_{-1/64}^{3/64}P_M(s)\,ds\le2^{14} B_0 .
\]

The distinct gap midpoints at issue have \(s\)-separation at least \(t\), by their widths and disjointness. On the real interval of integration, \(\|\partial_s\mathcal A\|\le 8\) for the bounded derivative, and \(\|\partial_s X\|_2\le32\sqrt{B_0}\). For a midpoint \(s_i\), if \(|x-s_i|\le t/2\), use the resolvent identity, \(M\ge t\), and the inverse norm bound \(1/M\). They give
\[
 \begin{split}
  \|(\mathcal A(s_i)+iM)^{-1}X(s_i)\|_2
     &\le5\|(\mathcal A(x)+iM)^{-1} X(x)\|_2+
                                      16t\sqrt{B_0}/M ,\\
               P_M(s_i)&\le 50 P_M(x)+512t B_0 .
 \end{split}
\]
Averaging over the respective disjoint intervals of length \(t\) and summing therefore costs at most \(2^{21}B_0/t\). For this sign order each transfer in the sum of the \(B_0\)'s has \(.3\le |u|\le.6\) and \(|p+p'|\le9h\). The latter gives a total input length at most \(9h\) as \(p'=p+u\) and the block pairs have disjoint supports. Including both sign orders proves
\[
        \sum_{s_i}\mathbb E\sum_{\rm opposite,\ |j-k|\le7}P_M(s_i)
                                      \le 2^{26} h m_l/t .      \tag{B9}
\]
The same random partition is used across the whole energy group.

## 5. Completion and checks

**Proved.** In bounding (B4) discard the boundary dimensions specified in §3. For the remainder within the window list the squared full 2-norm multiplied by \(32^2\) bounds the additional integrated singular count. Indeed on the common kernel of the discarded parts and complement of the indicated large right singular subspace the operator norm is at most \(2/32\), including the high tail. Use (B5)–(B8) with at most \(4\ell\) windows on either side since \(t>\epsilon^2\). The cost other than the near pairs, also including the boundary dimensions, is at most
\[
                  2^{80}\ell^2\epsilon^2/h
                         =2^{-320}t .
\]
This uses orthogonality in the squared norm as in §3. Thus at least \(2^{-9}t\) of the count in (B4) must be accounted for by the estimates for the near pairs. For these sum (B6),(B9) over all window widths and midpoints in the group and use (B3) over the groups. It follows that
\[
              2^{-9}t\,N(2^{14}t)\le2^{80}\ell^2\epsilon^2 h/t .
\]
All estimates work first for arbitrary finite selections of gaps with the same bound. Substitution gives (B1).

**Numerical.** [blocks.py](scripts/blocks.py) checks the spectral integrals in small matrices, contour identity, complex slopes, projection bounds, sampling in energy, covering lengths, rank exclusions and scale margins ([output](output/blocks.txt)). An initial test allowing a transverse shift comparable to the center separation failed the imaginary-slope bound at the edge of the disk. The test now restricts the shift, as required in §4.2 where the sign is kept on the full diameter of the contour.

**Scope.** The comparison here uses no regularity of \(V\) and no lattice restriction. It does not bound the number of arbitrarily small gaps for a single medium. The logarithms come from summing over the spectral widths in §5. The preceding argument in energies.md avoids these losses for a fixed threshold by using evolution on overlapping extensions.

