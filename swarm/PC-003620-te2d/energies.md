# How many gaps can one medium open at the optimal scale?

**Proved.** A fixed medium can have only a bounded number of gaps of order \(\delta^{4/3}\), even when counting over the entire positive energy axis. We give an inverse power \(18/5\) in the relative threshold. Subdividing each time interval when we compare the two evolutions is what improves the power here. The argument compares the opposite-sign interaction for many midpoints at once. Its generator on a space of matrix entries varies, to first order, by a positive diagonal times the change in energy. An elementary spectral summation for that pencil limits the total available interaction.

## 1. Statement and scales (proved)

**Theorem E.** Use \(a=1+\delta/2,\ \epsilon=\delta/(2+\delta)\). For any single admissible medium, choose one of the spectra TE, TM, or their union. For
\[
       0<\epsilon\le2^{-2000000},\qquad
                        \epsilon^{1/20}\le\lambda_*\le1 ,
\]
the number of its gaps of relative width at least \(\lambda_*\epsilon^{4/3}\) satisfies
\[
                      \#\{\text{such gaps}\}\le 2^{1200}\lambda_*^{-18/5}.
                                                                    \tag{E1}
\]
In particular one can pool the three lists and use three times this bound. The dependence on threshold is an upper estimate, with no optimality claim. The result improves the octave bound deduced directly from (D2) of [directional.md](directional.md) for small contrasts at fixed threshold. [Theorem B](blocks.md) extends the count to smaller thresholds and gives a better power when \(\lambda_*\) decreases as a power of contrast.

Write \(\lambda=\lambda_*\) temporarily, so \(\lambda\) in this appendix denotes a **width threshold**. Set
\[
  t=2^{-14}\lambda\epsilon^{4/3},\qquad
  F=2^{1000}\epsilon^{2/3}\lambda^{-8/5},\qquad
  D=2^{4000}\epsilon\lambda^{-2}.
\]
Useful inequalities are
\[
     F,D<2^{-100},\qquad F^2/D\le2^{-2000}\lambda^2,\qquad
        D^2\le 2^{-100}t,\qquad D\le 2^{-2000}\lambda^2 .          \tag{E2}
\]
These follow by substituting \(\lambda\ge\epsilon^{1/20}\) in the ratios.

Group midpoints into intervals \([E_0,(1+D)E_0)\) with \(E_0=(1+D)^l,\ l\in\mathbb Z\). Fix one interval. For a midpoint \(E_0(1+s)\), \(0\le s<D\), use the scaled coordinates of [NOTES.md](NOTES.md) §2 with test energy \(E_0\). In these fixed coordinates write the reciprocal transfers \(q=(u,v)\), with any one choice of axes common to the group, and
\[
         m_l=\sum_{\left||q|-2\right|\le20D}|V_q|^2 .            \tag{E3}
\]
The normalized contrasts \(V\) at different \(E_0\) are related by dilation. Thus \(\sum_l m_l\le128\) by Parseval in original coordinates. In fact the values of \(\log E_0\) that can occur for any one original frequency lie in an interval of length \(2\log((2+20D)/(2-20D))\le60 D\), and their spacing is at least \(.9D\).

Take \(b\) uniform on \([.01,.02]\). Use the two strips \(|p-\sigma .2|\le b\) in these coordinates. In the midpoint-normalized coordinates the momenta are divided by \(\sqrt{1+s}\), hence this is the setup of directional.md §2 with
\[
                   p_i=.2/\sqrt{1+s},\qquad r=.01/\sqrt{1+s}.
\]
Write \(n(s)\) for \(n_i\) there. We need (D5) in the form
\[
                              n(s)\ge2^{-7} t.                    \tag{E4}
\]
Here the threshold may be smaller than in (D1). In the proof of (D5), \(r\in[.009,.01]\), \(\epsilon^2<t<\epsilon\), and the contradiction after (D8) uses \(r^2t^2>6\cdot 2^{40}\epsilon^3\log_2(2/\epsilon)\). This holds since \(r^2t^2/\epsilon^3\ge2^{-42}\epsilon^{-1/6}\). The spectral comparison with the physical gap and (D8) require no further smallness from (D1). This proves (E4).

We derive a necessary estimate for \(n(s)\) using only a very small fraction of the interaction, then sum it in \(s\). We use the spectral blocks of [strip.md](strip.md) §2, as in [area.md](area.md) §2, in midpoint normalization. Let their widths be \(a',c'\), put \(M=\max(a',c')=2^j t\), and use
\[
                     F_j=2^{-j/12}F,\qquad L_j=\max(F_j,\sqrt M).
\]
The remainder past the list again has norm at most \(2\epsilon/\sqrt t\le1/32\). At most \(2(2j+1)\) blocks have this \(M\), including both sign orders. A bound on \(n(s)\) is given by the expected squared full 2-norm and full 1-norm costs of the weighted interaction summed over these blocks, with the factor \(2^{10}\) in (U4). We will have at most four parts measured in squared norm on any block. We allow \(2^{12}\) on all costs so as to take the squared norm of their sum by Cauchy–Schwarz before adding over orthogonal blocks.


## 2. Discarding the larger angular separations (proved)

Split the opposite-sign interaction by \(|p+p'|\) in the **fixed coordinates** for this group, using the cutoff \(\psi\) of strip.md §3 at \(L_j\), followed by differences at \(\phi=2^dL_j,\ d\ge1\), through the first \(\phi\ge .04\). Only the initial cutoff is needed if \(L_j\ge.04\). In midpoint normalization each of these widths is divided by \(\sqrt{1+s}\). Entries obey \(p'=p+u\). Use the full set of transfers, bounding the root squared Fourier mass by 1.

For each noninitial band put
\[
       R=\phi/\sqrt M,\qquad
       T=(4M)^{-1}R^{-2/7},\qquad \bar\phi=\phi/\sqrt{1+s}.
\]
Since \(R\ge2,\ \phi\le.08\), we have \(T\ge1\) and \(T\le1/(4M)\). The inverse of the short conjugation average in strip.md §2 therefore still has norm at most two. We give the time estimates explicitly because **shortening the time on these bands** matters for the power in (E1).

Use the extensions (U6) with translated windows of size \(h=2^{-24}\bar\phi\) on the respective intervals, as in directional.md §4.2, with this \(h\) in place of (D13). For the extended signal integral \(\mathcal Y(S)\) we have
\[
                      \|\mathcal Y(S)\|_2
          \le 2^{16}\min(S\sqrt{\bar\phi},\sqrt{S/h}) .
\]
This is (D14) by the same proof, which uses \(h\le2^{-24}\bar\phi\). For either sign we prove the improved comparison at time \(S>0\)
\[
 \left(\mathbb E\|e^{-iS\mathcal H_\sigma}J_\sigma
                         -J_\sigma e^{-iS H_\sigma}\|_2^2\right)^{1/2}
 \le 2^{46}\epsilon\left(S^{2/3}h^{-1/6}+\sqrt{S/h}+hS\right).
                                                                    \tag{E5a}
\]
Here \(H_\sigma\) is the actual strip generator in midpoint normalization and \(\mathcal H_\sigma\) the direct sum of extensions. On each space approximate propagation for \(S\) by a power of the approximation for duration \(l=S/n\), where
\[
                      n=\left\lceil (h\sqrt S)^{2/3}\right\rceil .
\]
Specifically for a free generator \(H^0\) use the \(n\)-th power of \(e^{-il H^0}\exp(i\sigma\epsilon B_{[0,l]})\) with the corresponding free potential integral of strip.md §4. Relative to the exact propagation for \(l\), this single step has mean trace-norm error at most \(2^{70}\epsilon^2 l^{3/2}\) by the proof of (U12) **before** passing to the squared 2-norm, as in [arcs.md](arcs.md) §3. For the actual strip use directional.md §5.1 with \(r\ge.009\), so \(l\log_2(2+l)/r\le500 l^{3/2}\) at \(l\ge1\). At shorter times the single-step cost uses \(l^2\le l^{3/2}\). On the extensions use the per-period trace of (U8). The errors for the powers telescope in trace norm since the multipliers are unitary. For the per-period bound one can first factor out the free group from each power. Its removal gives a product of periodic operators, the individual steps conjugated by free evolution through multiples of \(l\), preserving per-period norms.

Thus the mean trace-norm error for each whole power is at most \(2^{70}\epsilon^2 S^{3/2}/\sqrt n\). On each space the corresponding error in root mean squared 2-norm is at most \(2^{36}\epsilon S^{3/4}n^{-1/4}\) by (U1). Applying the extended difference to \(J_\sigma\) respects this estimate by its one-period supports, as in (U13). For the intertwining of the two approximating powers telescope in 2-norm, at cost \(n\) times the single-step difference. The free groups intertwine exactly. Thus by (U14) and directional.md §5.2 the cost in root mean squared 2-norm is at most
\[
              2^{15}\epsilon n\left(\sqrt{l/h}+hl\right)
                 = 2^{15}\epsilon\left(\sqrt{nS/h}+hS\right).
\]
These bounds prove (E5a) since \(n\ge(h\sqrt S)^{2/3}\) and \(n\le 1+(h\sqrt S)^{2/3}\).

For the actual integral at \(T\) take the compression of the extended integral for \(Y_2\) and the remainder for \(Y_1\). Thus
\[
 \begin{split}
    \mathbb E\|Y_2\|_2^2 &\le 2^{60} T/\phi,\\
    \mathbb E\|Y_1\|_1 &\le 2^{108}\epsilon T
         \left(T^{1/6}\phi^{-2/3}+\sqrt{T\phi}
                      +\frac{1+\log_2(1+T\phi^2)}{\phi}\right).
 \end{split}                                                       \tag{E5}
\]
For the second inequality use (U19) as in directional.md §5.3 with the preceding estimates. At lengths \(S=T,T/2,\ldots\) sum \(T/S\) times the product of the right sides of (E5a) and the extended integral bound, allowing for both signs. After removing \(2^{64}\epsilon T\) the sum is at most
\[
     16 T^{1/6} h^{-2/3}+4\sqrt{hT}
                        +(5+\log_2(1+T\bar\phi h))/h .
\]
The middle term of (E5a) uses the first integral estimate at \(S\le1/(\bar\phi h)\), giving the 5 and the logarithm by geometric summation below that level and counting the levels above it. The first and third terms use the second integral estimate. There is no terminal error for exactly the reason in (U19). This gives (E5) since \(2^{-25}\phi\le h\le\phi\).

Insert (E5) into the block inverse estimate (U4) with (U2). The squared full 2-norm and the full 1-norm of the two weighted pieces are bounded in expectation by
\[
  \frac{2^{66}\epsilon^2}{M T\phi},\qquad
  2^{112}\epsilon^2\left(
       T^{1/6}\phi^{-2/3}+\sqrt{T\phi}
                        +\frac{1+\log_2(1+T\phi^2)}{\phi}\right).
\]
By the time choice, \(1/(MT\phi)=4 M^{-1/7}\phi^{-5/7}\). Both \(T^{1/6}\phi^{-2/3}\) and the log term with denominator \(\phi\) are at most \(16 M^{-1/7}\phi^{-5/7}\), since \(1+\log_2(1+R^{12/7})\le16 R^{2/7}\) for \(R\ge1\) by differentiation. The remaining term is \(M^{-3/7}\phi^{5/14}/2\).

Sum over \(\phi\) using the triangle inequality in root mean square for the first piece, and in mean 1-norm for the second. If \(F_j\le\sqrt M\), include also the initial piece by (U2) directly. Its squared transverse 2-norm before weighting is at most \(2\sqrt M\) by the length at each transfer, giving expected squared full cost at most \(16\epsilon^2/\sqrt M\). This is bounded by \(16\epsilon^2 M^{-1/7}F_j^{-5/7}\) in this case. Thus the sum of the two resulting bounds on each block before singular cutoffs is at most
\[
            2^{136}\epsilon^2
                   \big(M^{-1/7} F_j^{-5/7}+M^{-3/7}\big).
\]
Indeed each geometric ratio used in the triangle bounds is at most \(2^{-5/14}\). Since \(M^{-1/7} F_j^{-5/7}=2^{-j/12}t^{-1/7} F^{-5/7}\), the total after the \(2^{12}\) factor and summing all blocks is at most
\[
         2^{200}\epsilon^2(t^{-1/7}F^{-5/7}+t^{-3/7})<2^{-20}t . \tag{E6}
\]
Here \(\sum(1+j)2^{-j/12}\le2^{10}\). For the first term divide by \(t\) and use \(\epsilon^2 t^{-8/7}F^{-5/7}=2^{16-5000/7}\), and for the second use \(\epsilon^2t^{-10/7}\le2^{20}\epsilon^{1/42}\). This leaves only the initial cutoffs with \(M<F_j^2\).

## 3. A common space for the remaining cutoffs (proved)

We work in the fixed coordinates of §1. Suppress the dependence on \(b\) in the notation. Put
\[
    d_s(p)=\sqrt{1+s-p^2},\qquad
    G_s(p)=G(p/\sqrt{1+s}),\qquad G(p)=(2\sqrt{1-p^2})^{-1/2}.
\]
The one-sign generators of directional.md multiplied by \(\sqrt{1+s}\) become
\[
     H_\sigma(s)=z-\sigma d_s(p)
             -\sigma\epsilon\sqrt{1+s}P_\sigma G_s V G_s P_\sigma ,
\]
where the strip projections \(P_\sigma\) are now independent of \(s\). The interaction from minus to plus at the initial cutoff is
\[
    X_j(s)_q(p)=(P_+G_s V G_s P_-)_q(p)\psi(|p+p'|/F_j) .
\]
Its transverse squared 2-norm is at most \(2F_j\). When using (U2) in midpoint coordinates, the transverse squared norm from these coordinates is multiplied by \(1/\sqrt{1+s}\le1\). This is just the dilation in the integral over \(p\), with no change of the reciprocal labels in the sum.

Let \(\mathcal D(s)\) be the generator on the Hilbert space of transverse kernels from minus to plus, with squared norm \(\int\sum_q|Z_q(p)|^2dp\), entries restricted to \(p,p'\) in the respective strips. Its diagonal is \(v-d_s(p')-d_s(p)\) and its remaining action is from left and right multiplication in \(H_+(s)Z-ZH_-(s)\). It is self-adjoint on the domain of the multiplier \(v\), with remaining action beyond the diagonal bounded by \(4\epsilon\). Conjugation by the groups as in (U17) is exactly \(e^{il'\mathcal D(s)}\) for time \(l'\). Indeed the proof of (U17) applies with the two strip projections inserted, since the bounded multiplication actions retain the same ideal bounds. In particular the free phases are diagonal, and the bounded-perturbation expansion agrees in the matrix and kernel spaces. Here and below the kernel norms agree with the transverse norms on the bounded matrices under consideration.

Use the nonnegative filter \(\Psi(x)=\int_{\mathbb R}\chi(y)e^{iyx}dy\) of (A7), bounded by one, equal to one on \([-3,3]\) and supported in \([-13,13]\). The spectral block of \(X_j(s)\) agrees with that of
\[
                    \Psi(\mathcal D(s)/M)X_j(s)
\]
by testing on the two one-sign eigenvectors. Their scaled eigenvalues differ by at most \(2\sqrt{1+s}M\le3M\). This is also a bounded matrix by the integral of the conjugations. By (U2), after inserting both weights the squared full norm costs at most \(8\epsilon^2/M\) times the squared transverse norm of this filtered matrix, before the \(2^{12}\) factor.

In this expression we can replace \(X_j(s)\) by the **common** kernel
\[
        X_j^*={\bf1}_{\{||q|-2|\le20D\}}\, X_j(0),
            \qquad \|X_j^*\|_2^2\le2 F_j m_l .                    \tag{E7}
\]
Here the star is a label for the chosen kernel, and the indicator acts on the transfer index. Take the adjoint for reversed blocks. On the indicated transfers the change in the source from varying the two factors \(G_s\) is \(\le 8D\sqrt{2F_j}\) in 2-norm by differentiation.

For the discarded transfers, observe that any nonzero entry has \(|u|\le .5,\ |p+p'|\le2F_j\). We have
\[
          |d_s(p')+d_s(p)-2d_0(u/2)|\le 4 D+2F_j^2
\]
by evenness and Taylor, since \(|d_0''|\le2\) on the range used. Also \(||q|-2|\le|v-2d_0(u/2)|\), so the absolute diagonal of \(\mathcal D(s)\) on the discarded support is at least \(14D\). If \(Y\) lies in its spectral subspace \([-13M,13M]\), the norm of \(Y\) restricted to this support is thus at most
\[
                   \frac{13M+4\epsilon}{14D}\|Y\|_2 .
\]
This follows by bounding the diagonal applied to \(Y\) by \(\|\mathcal D(s)Y\|_2+4\epsilon\|Y\|_2\). By duality, applying the spectral filter to that part of the source costs at most this same factor times \(\sqrt{2F_j}\). These two changes therefore have combined 2-norm cost at most \(2^{-1900}\lambda^2\sqrt{F_j}\) by (E2) and \(\epsilon/D=2^{-4000}\lambda^2\).

After multiplying the squared cost by \(2^{12}\cdot 8\epsilon^2/M\) per block and summing in \(j\), the changes cost \(<2^{-20}t\) in \(n(s)\). Use \(\epsilon^2 F/t^2=2^{1028}\lambda^{-18/5}\le 2^{1028}\lambda^{-4}\) and \(\sum(1+j)2^{-j}\le4\). Thus (E4), (E6) imply for every midpoint in this group
\[
    t \ \le\ 2^{50}\epsilon^2
       \sum_{j:\ M<F_j^2}\frac{1+j}{M}
                          \mathbb E_b\|Y_j(s)\|_2^2,\qquad
                 Y_j(s)=\Psi(\mathcal D(s)/M)X_j^*.              \tag{E8}
\]


## 4. Summation in energy (proved)

Fix \(j,b\). The domains of the generators are identical, and on them
\[
      \mathcal D(s)=\mathcal D(0)-s C+\mathcal E(s),\qquad
       C_q(p)=\frac1{2d_0(p')}+\frac1{2d_0(p)},\qquad I\le C\le2I ,
\]
with \(\|\mathcal E(s)\|\le10(D^2+\epsilon D)\le t\). The diagonal bound follows from the second derivative of \(\sqrt{1+s-p^2}\) on \(|p|\le.22\). For the two bounded terms each factor \(G_s\) and its \(s\)-derivative have modulus at most one there, and \(\sqrt{1+s}\le1.01\). Use (U1) on the kernel space and (E2). The diagonal \(C\) is independent of \(s\) and commutes with \(v\), so
\[
                    \mathcal L=C^{-1/2}\mathcal D(0)C^{-1/2}
\]
is again a real diagonal plus bounded self-adjoint operator on the same domain.

Write \(Y=Y_j(s)\). Since \(\Psi\) is a nonnegative contraction we have \(\|Y\|_2^2\le\langle X_j^*,Y\rangle\) in this Hilbert space. The support of the filter gives
\[
        \|(\mathcal L-s) C^{1/2}Y\|_2
          \le (13M+t)\|Y\|_2 .
\]
With \(W_s(x)=(1+(x-s)^2/M^2)^{-1/2}\), this implies
\(\| W_s(\mathcal L)^{-1} C^{1/2}Y\|_2\le20\|Y\|_2\) by the spectral representation. Pairing with \(W_s(\mathcal L) C^{-1/2}X_j^*\) therefore gives
\[
                 \|Y_j(s)\|_2\le20\|W_s(\mathcal L)C^{-1/2}X_j^*\|_2 .
\]
For midpoints of disjoint gaps in the group the \(s\)'s are separated by at least \(\lambda\epsilon^{4/3}\ge t\), by their half-widths. At each real \(x\),
\[
           \sum_s W_s(x)^2\le2+8M/t
\]
by summing on the two sides of \(x\) with the first term and the integral of the decreasing profile. By the spectral theorem for this **one operator** and (E7),
\[
                   \sum_s \|Y_j(s)\|_2^2\le 2^{14}(M/t) F_j m_l .
\]
Integrate in \(b\) and sum (E8) to obtain
\[
           \#\{\text{midpoints in group }l\}
                  \le 2^{80}\frac{\epsilon^2 F}{t^2}\,m_l ,
\]
since \(\sum_{j\ge0}(1+j)2^{-j/12}<2^9\). Summing in \(l\) using (E3) proves (E1). Equivalently all the estimates can first be applied to any finite selection of the gaps, with the same bound.

## 5. Diagnostics and scope

**Numerical.** [energies.py](scripts/energies.py) checks the time and scale bounds, powers of the approximate propagators on both spaces and their intertwining, the common coordinates and block calculations in small matrices, filter positivity and support, the far-transfer estimate, the weighted comparison for the spectral pencil, and the energy sums. See [output](output/energies.txt). This argument only requires the analytic upper-bound machinery, independently of the polygon certificates.

**Open.** The estimate does not bound the total number of arbitrarily small gaps. We have not determined the best power of \(\lambda_*\) in a uniform estimate for the number of gaps.

