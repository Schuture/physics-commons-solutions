# A sparsity bound for 2D gaps, with a stronger index estimate

**Proved.** Every scalar gap in dimension two has band index
\[
             b\ge 2^{-2800}\delta^{-9/5}\log_2^{-64}(2/\delta)
                           \qquad (0<\delta\le 2^{-12000}).       \tag{Ls1}
\]
Here the index is for any chosen lattice of periods. This improves the planar power \(16/9\) in [index.md](index.md). I also give a width estimate using sums of absolute Fourier coefficients and another using the squared mass near radius two, with the latter giving a square bound up to logs for a missing annulus. Both are in the scalar plane.

All assertions in §§1–5 are **proved**. Use the normalization of (1) in [NOTES.md](NOTES.md) or that of §1 in index.md, as specified below. The angular sectors in the plane are those in [uniform.md](uniform.md). The proof uses that file and [transport.md](transport.md).

## 1. Two width estimates

For the first bound take \(V_0=0\), as in the normalization of index.md, with \(\ell=\log_2(2/e)\). For \(2^{40}e\le F\le2^{-10}\), define
\[
 \begin{split}
   A(F)&=\sum_{||q|-2|\le 2^{10} F^2}|V_q|,\qquad
   Z=1+\sum_{0<|q|\le4} |V_q|/|q|,\\
   G&=e^2/F+ e F A(F)+e^{3/2}\sqrt{F Z} .
 \end{split}
\]
Then
\[
             w\le2^{1210}\ell^{36}G .                          \tag{Ls2}
\]
Also (I2) holds with \(t=2^{1200}\ell^{36}G\) if \(t<e\).

For the second bound the mean need **not** vanish. In particular the frequencies can be used as in (1) without changing the normalization. Set
\[
            D(q)=\min(1,\max(e,||q|-2|)),\quad
     k(D)=D^{-1/2}+e^{1/3}/D,\qquad
     N=\left(1+\sum_q |V_q|^2 k(D(q))^2\right)^{1/2}.
\]
Then
\[
             w\le2^{1210}\ell^{36}e^2 N .                      \tag{Ls3}
\]
Thus if the normalized Fourier support avoids a fixed annulus about radius two, we have the square bound up to logarithms, with **no condition at small frequencies**. This is the planar counterpart of (T0).

For (Ls3) put \(G=e^2 N\). We use \(t=2^{1200}\ell^{36}G\) in both proofs and can assume \(t<e\), since otherwise (1) suffices. In particular \(e<2^{-1200}\).

## 2. Estimates common to the two proofs

For sectors \(i,j\) we estimate the weighted cross terms (R2) with this \(t\). Use (R4) with spectral window widths \(a,b'\) and \(\lambda_0=\max(a,b')\) through the first width at least one. Thus \(T=1/(4\lambda_0)\le 1/(4t)\) is available for the comparison by time integrals. The tail still has norm at most \(4e/\sqrt t\).

For equal signs (T9) applies. That argument used (T1) with a coarse target satisfying the edge bounds of §1 of the transport proof. The arc definitions in the plane give those bounds for the sectors on a common sign and the complementary part on the disk. Thus the conclusion of (T9) and the weighted squared and first costs \(2^{455}\ell^{16}e^2\) each hold in this case too. The disk center and independent interval grid of (T1) can be used unchanged.

For opposite signs use angular bands as in (R3) with variable bottom \(\phi_0\), at scales \(\phi=2^j\phi_0\) through the first \(\phi\ge2\). For a nonbottom band use the sharp-grid comparison of §6.1 of transport.md with **intervals** of length \(a'=2^{-24}\phi\) in place of squares. Allow the signal to have a transfer mask and let \(\nu\) be the root squared Fourier mass of the transfers included, using \(\nu\le1\) throughout. For \(\phi\ge2^{40}e\) the estimates corresponding to (T10) and (T11) for the fine-grid integral are
\[
 \begin{split}
  \left(\mathbb E\|Q_iY^{a'}(s)[X]Q_j\|_2^2\right)^{1/2}
    &\le 2^{65}\nu\min(\sqrt{s/\phi},s\sqrt\phi),\\
    &\le 2^{90}\nu\,(\sqrt\phi+e\sqrt{s/\phi})/D
       \quad\text{if }D>e,\quad \phi\le2^{-8}\sqrt D,          \tag{Ls4}
 \end{split}
\]
in the second line assuming \(||q|-2|\ge D/2\) on the mask, \(D\le1\). Here \(Q_i,Q_j\) are the projections onto unions of fine intervals meeting the sectors. For the first estimate use (S12) there. The derivative on the single translated coordinate is bounded below after choosing its sign by the same center estimate, since the velocity difference has modulus at least \(\phi/3\) and \(2^{13}e\le\phi/64\). Each integral over translations of a single interval pair is bounded in expected square by \(2^{50}s M/(a'\phi)\) with the mass \(M\) defined there. In the sum one now has \(\sum M\le4\phi\nu^2\) since \(|2p+u|\le4\phi\). The direct time bound uses this same length. For the second estimate the chord argument in that proof gives \(|\Delta|\ge D/4\) in every eligible translated pair. In (T12) the endpoint norm is at most \(2^8\nu\sqrt\phi/D\), and the second term uses \(2^{80}s M/(a'\phi D^2)\) for the expected square before multiplication by \(e^2\). Indeed the source and derivative bounds \(2^8\sqrt M/D,\ 2^{22}\sqrt M/(\phi D)\) are unchanged, since there is just the one translated coordinate. Summing with the new length gives (Ls4).

As in (T13), the endpoint difference of unitaries costs at most \(2^{265}\ell^8 e\sqrt{s/\phi}\) in root mean square at half-length \(s\), by (T1) with coarse and fine targets. Using the first line of (Ls4), the additional first cost at the split in (S15) is at most \(2^{340}\ell^8 e s\nu/\phi\). On lengths below one use the direct first estimate \(2^{10}e s^2\nu\). Thus for a nonbottom band, the weighted squared and first costs per window pair are at most
\[
               2^{150} e^2\nu^2/\phi,\qquad
               2^{356}\ell^9 e^2\nu/\phi,                      \tag{Ls5}
\]
respectively. These use (R4) and the root mean square at \(T\) for the squared cost, and at most \(4\ell\) split levels for the first cost.

## 3. Absolute mass and a short-time test

For (Ls2) take \(\phi_0=F\). Then (Ls5) with the entire signal on each higher band works because \(G\ge e^2/F\). We handle the bottom, with \(|2p+u|\le2F\), separately. Denote this signal by \(X\), including its sector restrictions. Its second norm is at most \(4\sqrt F\), by the length bound. The part with \(||q|-2|\le2^{10}F^2\) costs at most \(4 F A(F)\) in first norm. Indeed for each such transfer use its partial translation and the multiplier of modulus at most \(|V_q|\) on a transverse interval of length at most \(2F\). Equivalently factor off the projection onto that interval and apply (P4). By (P6) its weighted first cost is at most \(2^5 e F A(F)\).

On the remaining signal \(X_f\), \(|\Delta|\ge 8 F^2\). In fact the chord length for the graph directions differs from 2 by at most \(2|2p+u|^2\), and the change to \(|q|\) is bounded by \(|\Delta|\). When \(\lambda_0\ge F^2\), just (P6) gives weighted squared cost at most \(2^8 e^2 F/\lambda_0\le2^8 G\). We now prove the estimate for smaller windows.

**Comparison to free propagation.** For \(s\in\mathbb R\) on either actual one-sign sector we have
\[
    \left(\mathbb E\|U(s)-1\|_2^2\right)^{1/2}
                  \le 2^{55}\left(e|s|^{3/4}+\sqrt{e Z}\right).   \tag{Ls6}
\]
The first term comes from (R7) by (P4), with \(U\) approximated by \(\exp(i\sigma e B_I^d)\) at nonnegative \(s\), \(I=[0,s]\). Negative times follow by the adjoint and free conjugation. The proof of (R7) for this single sector works for all \(s\ge0\), since the first estimate in (R5) has no upper time cutoff and the number of dyadic time levels is absorbed by a geometric sum. We show that the single exponential differs from the identity in squared norm at most \(2^{16} e Z\).

For each nonzero transfer in \(0<|q|\le4,\ |u|\ge |q|/16,\ V_q\ne0\), exclude the input points with both momenta in the sector and \(|\Delta|\le e|V_q|\), with equal signs in this calculation. The union has length at most \(32 e Z\), by the slope of at least \(|u|\). These input columns cost at most \(128 e Z\) by unitarity. On the complement with projection \(P_*\) use
\[
          \|(\exp(i\sigma e B_I^d)-1)P_*\|_2
                           \le e\|B_I^d P_*\|_2
\]
by spectral calculus, even though \(P_*\) may not reduce the generator. In the squared norm use the entry bound \(2/|\Delta|\) on the time integral. For the above transfers its square integrated over the remaining inputs is at most \(8/(|u| e|V_q|)\), by monotonicity and slope. Multiplication by \(e^2|V_q|^2\) and summation give at most \(128 e Z\). For \(|u|<|q|/16\) the gradient bound on \(d\) gives \(|\Delta|\ge|q|/2\), and the same holds for \(|q|>4\) since \(|u|\le1.52\) and \(|d(p')-d(p)|\le1\). For the former with \(0<|q|\le4\) this costs at most \(32(e Z)^2\), which suffices when \(e Z\le1\). For the latter Parseval gives at most \(32 e^2\). We used \(V_0=0\). If \(e Z>1\), use unitarity throughout. This proves (Ls6).

**Spectral filter.** Let \(\psi\) be the convolution on the real line of \({\bf1}_{[-4,4]}\) with two copies of \({\bf1}_{[-1,1]}/2\). It equals one on \([-2,2]\), vanishes for \(|x|\ge6\), and
\[
   \psi(x)=\int_{\mathbb R}K(s)e^{isx}\,ds,\qquad
   K(s)=\frac{\sin(4s)}{\pi s}\left(\frac{\sin s}{s}\right)^2,
          \quad |K(s)|\le 2\min(1,|s|^{-3})
\]
by Fourier inversion. Put \(S=F^{-2}\). Between the two spectral windows of the signed generators with maximum width \(\lambda_0<F^2\), the matrix \(X_f\) agrees with
\[
     \int_{\mathbb R} K(s)\exp(is S H_i) X_f\exp(-is S H_j)\,ds .
\]
This follows directly on eigenvectors of the two fibres, since the difference of the two signed eigenvalues has modulus at most \(2F^2\). The same integral using the **free** groups is identically zero, by the entry detuning \(|\Delta|\ge 8 F^2\). Both integrals give transverse matrices independent of common axial momentum. The signal is bounded by the smooth band cutoff argument in (R3) and subtraction of the finite near-ring sum. These identities also follow by integration in the kernel space of (P7).

After subtracting the free integral, change the two unitaries one at a time in the integrand. Before integration in \(s\), (P4) bounds the expected first norm of the difference without the scalar weight by
\[
             2^{60}\sqrt F \left(e|s S|^{3/4}+\sqrt{e Z}\right)
\]
by (Ls6) and the second norm of the signal. Integrate against \(|K|\) and use (P6) and the spectral weights as in (R4) to get weighted first cost at most
\[
                   2^{70}\big(e^2/F+e^{3/2}\sqrt{F Z}\big).
\]
Here \(\sqrt F S^{3/4}=1/F\). This proves the bottom estimates for (Ls2).

## 4. Squared mass near radius two and the physical comparison

To prove (Ls3), use the dyadic transfer groups of §6 of transport.md in \(D(q)\), with \(D=e\) at the bottom and \(D=1\) at the top. In particular for \(D>e\) all transfers satisfy \(||q|-2|\ge D/2\). Write \(\nu\) for a group mass as in §2, so \(k(D)\nu\le N\). Take \(\phi_0=r=e^{2/3}\).

For the higher angular bands with \(D=e\), use (Ls5) with \(1/\phi\le1/r\le k(e)\). For \(D>e\) the same applies with \(1/\phi\le2^8/\sqrt D\) unless \(\phi\le2^{-8}\sqrt D\). In this latter case use both lines of (Ls4). For the squared cost at time \(T=1/(4\lambda_0)\), dividing the root mean square by \(\sqrt T\) gives, apart from \(2^{90}\nu\),
\[
 \min\!\left(\sqrt{T\phi},\,\frac{\sqrt{\phi/T}+e/\sqrt\phi}{D}\right)
          \le \sqrt{\phi/D}+\frac{e}{D\sqrt\phi}.
\]
The square is at most \(2\phi/D+2e^2/(D^2\phi)\le4 k(D)\), since \(\phi\le\sqrt D,\ \phi\ge r,\ D\ge e\). The weighted square by (R4) is at most \(2^{192}e^2 N\). For the first cost per split, multiply the second norm at half-length \(s\) by the estimate for the endpoint change in §2. This uses
\[
       \min\!\left(\sqrt s,\,\frac{1/\sqrt s+e/\phi}{D}\right)
                \le 1/\sqrt D+e/(\phi D)\le k(D).
\]
This bounds the additional cost by \(2^{360}\ell^8 e s\nu\, k(D)\). Sum as for (Ls5). Hence all nonbottom angular costs per group and window pair are at most \(2^{375}\ell^9 e^2 N\).

On the bottom angular band the instantaneous second norm is at most \(4\sqrt r\,\nu\). For \(D=e\) the direct weighted squared cost by (P6) is at most \(2^8 e^2 r\nu^2/t\le2^8e^2 N\), since \(N\ge e^{-2/3}\nu\). For \(D>e\), we have \(r\le2^{-8}\sqrt D\) and the chord argument gives \(|\Delta|\ge D/4\). For \(\lambda_0\ge D\) use the direct bound \(2^8 e^2 r\nu^2/D\le 2^8 e^2 N\). Here \(r\le\sqrt D\). Otherwise split as in (T12) on the actual sectors. The endpoint term has second norm at most \(32\sqrt r\,\nu/D\), giving weighted square at most \(2^{20}e^2 r\nu^2\lambda_0/D^2\le2^{20}e^2 N\) by (R4). The integrated term has first norm at most \(2^8 e T\sqrt r\,\nu/D\), by the finite transverse trace and unitary invariance. Its weighted first cost is at most \(2^{11}e^2 N\) using \(\sqrt r=e^{1/3}\).

For either (Ls2) or (Ls3), sum at most \((4\ell)^4\) terms per pair of sectors, with the root mean square triangle inequality for the squared costs. Thus (R2) holds with both expected costs bounded by \(2^{500}\ell^{24}G\). The tail \(4e/\sqrt t\) only occurs once, before transfer and angular splitting. Apply (S18) and §11 of uniform.md as in §4 of [sparse.md](sparse.md). Here \(G\ge e^2,\ e/\sqrt t\le2^{-600}\ell^{-18}\), so the same rank estimates \(2^{264}\ell^{14}e^2\) for the diagonal and \(2^{720}\ell^{24}G\) for the cross term, before the graph map change, hold by the thresholds there. The angular edge and volume bounds in the physical comparison cover the arcs. The graph maps cost at most \(2^{265}\ell^{15}e^2\) each in integrated rank, the final small norm is at most \(2^{-26}\), and the total expected rank is at most \(t/8\). This gives (I2), and the rest of the count as in (S21) proves (Ls2) and (Ls3).

## 5. Application to any planar gap

Use index.md, including the zero-mean normalization and the notation \(v'\) for the direct cell area in those coordinates divided by \((2\pi)^2\). Now \(0<\delta\le 2^{-12000}\) and \(\delta/2\le e\le4\delta\). Write \(L_0\) for the shortest direct lattice length in normalized coordinates and \(\rho\) for the shortest reciprocal length. We have
\[
         L_0\ge 2^{-502} e^{-8/9},\qquad
                     \rho=L_0/(2\pi v').                       \tag{Ls7}
\]
For the identity note that the inverse transpose of a planar basis matrix is its double rotation by opposite right angles divided by its determinant, and the rotation on the right preserves the integer lattice.

For a planar lattice of area \(a\) and shortest length \(m\), the number of nonzero vectors of length \(\le R\) is at most \(16(R^2/a+R/m)\). Indeed a shortest vector is primitive and can be completed to a basis by the integer Euclidean algorithm on its two coordinates in a lattice basis. Parallel rows are spaced by \(a/m\). The count for \(R\ge m\) is at most \((1+2Rm/a)(1+2R/m)\), as claimed. For \(R<m\) it is zero.

Suppose \(v'\le e^{-9/5}\), since otherwise (Ls1) follows at once by the final count comparison of index.md. With \(\rho\ge 2^{-506} e^{41/45}\), dyadic summation using the reciprocal lattice count gives
\[
      \sum_{0<|q|\le4}|q|^{-2}
         \le 2^{10}(\ell v'+1/\rho^2),\qquad
                     Z\le2^{520}\ell\, e^{-41/45}.              \tag{Ls8}
\]
For the sum start at \(\rho\) through the first dyadic endpoint at least 4, using at most \(2\ell\) groups. Apply Cauchy–Schwarz with Parseval for the second claim.

We give the annulus count needed in (Ls2). For \(0<D\le1/32\) it is
\[
 \#\{q\in\Gamma: ||q|-2|\le D\}
         \le 2^{30}\left(v'D+D^{-1/2}+v'\sqrt D/L_0\right).      \tag{Ls9}
\]
To see this, convolve the indicator of the annulus of width \(2D\) to either side of radius two with four copies of normalized measure on the disk of radius \(D/8\). The result \(f\) is continuous and at least one on the desired set. Use the Fourier integral without a normalizing factor. For \(|X|=L\ge1\) the indicator has Fourier integral in modulus at most \(2^{12}D L^{-1/2}\). Indeed integrate first over a circle by polar angle. At radius \(u\in[1,3]\) the integral of \(e^{iLu\cos\theta}\) has modulus at most \(32 L^{-1/2}\). The region \(|\sin\theta|\le L^{-1/2}\) has length at most \(2\pi L^{-1/2}\), and on each of at most four remaining monotone pieces of \(\sin\theta\), integrate once by parts, bounding the reciprocal derivative by \(L^{-1/2}\) and its total variation by the same bound. The disk factor costs at most \(\min(1,32/(DL))\), by integrating on segments along \(X\), using \(2/L\) per segment and dividing by disk area. Hence
\[
   |\widehat f(X)|\le
             2^{12}D L^{-1/2}\min(1,32/(DL))^4 .
\]
The zero coefficient is \(16\pi D\). Periodize \(f\) over \(\Gamma\). The coefficient of the periodization at a direct vector \(X\) is \(v'\widehat f(X)\) by unfolding. The Fourier series converges absolutely and agrees at zero with the periodization, by the lattice bound and Fejér averaging. For the estimate, group direct lengths by dyadic upper endpoints \(R=2^j(32/D)\), \(j\in\mathbb Z\), with the direct count bound above and \(L_0\ge1\). For \(j\le0\) the terms after removing \(2^{12}v'D\) cost at most
\[
                 32(R^{3/2}/v'+R^{1/2}/L_0)
\]
per group, since the direct area is \((2\pi)^2v'\). For \(j>0\) multiply this by \(2^{4(1-j)}\). Both geometric sums give (Ls9), with the stated constant also covering the zero term.

Use \(F=e^{13/20}\), \(D=e^{6/5}\) in (Ls8)–(Ls9). Then \(2^{10}F^2\le D\). The three terms in parentheses in (Ls9) are bounded respectively by \(e^{-3/5}\), \(e^{-3/5}\) and \(2^{502} e^{-14/45}\le e^{-3/5}\). Thus \(A(F)\le2^{16}e^{-3/10}\) by Cauchy–Schwarz. We obtain
\[
          t=2^{1200}\ell^{36}G
                   \le 2^{1700}\ell^{48} e^{27/20}<e ,
\]
since \(e^2/F=e^{27/20}\), \(e F A(F)\le2^{16}e^{27/20}\), and \(3/2+13/40-41/90>27/20\).

By (I2) and (I9) this forces \(L_0\ge2^{-1301}\ell^{-32} e^{-9/10}\). Indeed a shorter length, multiplied up to at least \(2^{10}\) if needed, gives lengths \(R,2R\le2^{-1300}\ell^{-32} e^{-9/10}\) in the range of (I9). After multiplication by \(L^{3/2}\) at either length its right side is at most
\[
               2^{60+1700-1950}+2^{320-2600}e^{1/5}\ell^{-60}<2^{-8},
\]
contradicting the two-length lower bound in index.md. Packing disks of radius \(L_0/2\) gives \(v'\ge2^{-2620}\ell^{-64} e^{-9/5}\). Now \(b\ge v'\) by the count comparison of index.md. Since \(\ell\le2\log_2(2/\delta)\) and \(e\le4\delta\), this proves (Ls1).

## 6. Checks and limitations

**Numerical.** See scripts/check_index_2d.py and its output for the partial columns of the exponential, the exceptional arcs and remaining denominators, time filter, chord geometry, planar transport costs, disk smoothing and lattice counts, and the exponents. The oscillatory filter test uses composite quadrature after a roundoff warning in the initial adaptive integration. The earlier checks of (T1), (S12), (T11), (R7), (P6) and the occupied count also apply.

**Heuristic / limitations.** A direct estimate of the time integral by length would have no gain from the radial exclusion. The filter allows comparison with the free evolution only over effectively short lengths, while still removing that entire free contribution. The annulus count (Ls9) leaves a term of order \(D^{-1/2}\) from the absolute Fourier series estimate. Large volumes and dense support near radius two are still allowed in the original question. Neither of these conditional bounds improves the uniform power \(4/3\).

**Sources.** The proof uses the same prerequisites as the linked arguments, without an external estimate for lattice points.
