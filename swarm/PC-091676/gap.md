# Exact integer readout with only logarithmically many angles squared

**Status. Proved in §§1–5. Numerical test in §6.** A receiver can read the integer population inside a band of a long cell without tracking every phase turn of a rapidly winding complex number. Two closely spaced circles in a gap suffice. The main issue is that even a gap in the *input* spectrum need not be empty in the *cut* spectrum.

## 1. Statement

Use the ensemble of [proof.md](proof.md), with the independent annular factors, and a fixed circle \(\mathcal C=\{c+r e^{i\theta}\}\Subset\mathbb H\) of positive radius and at positive distance from the compact spectral support \(S\). The interior can contain part of \(S\). Consider a deterministic single cell with bounded slow endpoints and time and length \(\ell\to\infty\), possibly arbitrarily slowly. Let \(a\) denote its ordinary transmission, and \(n(r)\) the integer number of its zeros inside the circle. Write \(m_\theta=\lceil\log^2(2+\ell)\rceil\), \(h=1/\log(2+\ell)\). For any fixed angular shift \(\alpha\), form
\[
 U=\frac{1}{2h m_\theta}\sum_{k=0}^{m_\theta-1}
     \log\left|\frac{a(c+r e^{h+i\theta_k})}{a(c+r e^{-h+i\theta_k})}\right|,
 \qquad \theta_k=2\pi(k+\alpha)/m_\theta .                                \tag{G1}
\]
Then, for every fixed \(d>0\),
\[
                       U-n(r)=o_{\Pr}(\ell^{-d}).                         \tag{G2}
\]
In particular nearest-integer rounding succeeds with probability tending to one. The same count survives *every* complex field error of \(L^1\) norm at most \(\ell^{-D}\) on the cell, for some finite \(D\), with the same probability qualification. For prescribed \(d\), (G2) also survives if \(D\) is taken sufficiently large. The continuum and both fluctuation predictions apply to this integer count as specified below.

A field-only algorithm implementing the test uses \(O(\ell\log^2 N)\) uniform samples in the cell (including both ends) and \(O(\ell\log^5 N)\) operations on numbers of \(O(\log N)\) bits. The accuracy is relative to the original continuous waveform. Polynomially small sample errors suffice. As in [synthesis.md](synthesis.md) we count elementary functions at the stated precision and include exponent bits. Constants and sufficient powers can be large. The algorithm needs the field samples, probe specifications, and scale and accuracy parameters. It uses neither the focusing scattering data nor the positions. All results here apply simultaneously to a fixed finite list of cells and circles. They concern circles in gaps, such as the three with radius \(0.245\) in the primary test.

Contour algorithms are standard in direct nonlinear Fourier transformation, see e.g. [the comparison in *Communications in Nonlinear Science and Numerical Simulation*](https://doi.org/10.1016/j.cnsns.2018.09.005). Here we prove probabilistic exclusion of boundary zeros, resolution and precision bounds in the growing dense ensemble. We first show why scalar projection on the *entire* specified circle is possible.

## 2. A nonvanishing tube for each boundary matrix

At either cut take the maximizing signs and the normalized \(E\) of §1 of [readout.md](readout.md). On a closed tube of fixed small radius around \(\mathcal C\) disjoint from \(S\) and the lower half-plane,
\[
            \sup \|E\|=O_{\Pr}(1),\qquad
            \left(\min_{z\in\mathcal C}|E_{aa}(z)|\right)^{-1}
                    =O_{\Pr}(1),\qquad a=1,2 .                            \tag{G3}
\]
The assertion about the inverse is for the whole circle at once. For the upper bound use the proof of (P1), with cutoff \(R\). On this tube the denominators in evaluations are bounded away from zero and the Green function of any pole in \(S\) is bounded. Thus only the \(O(R)\) active count and the inactive tail norm estimates are required for the supremum. These hold outside a set of probability \(C e^{-c_0 R}\), for constants \(C,c_0>0\). If no label is active, the inactive estimate makes \(E\) uniformly close to identity.

For an active label \(j\), use the deleted matrix of the proof of (P1), keeping the remaining signs and raw data. Write it as \(D_-=E_-\operatorname{diag}(B_+^-,B_-^-)\). By the same estimates there for deleted margins and probes, simultaneous in all active \(j\), outside a set of probability \(C e^{-c_0 R}\) the following bounds hold. On the tube \(\|E_-\|\) and \(\|E_-^{-1}\|\) are bounded by \(e^{C R}\). The condition number of
\[
     A=D_-(z_j)\operatorname{diag}\left(\exp\Big(\sum_{i\ne j}s_iG_{ij}\Big),1\right)
\]
has the same type of bound. Indeed on the tube use the active count after deletion, and at the active probe use the deleted-matrix bound at \(z_j\) of (P1). Normalize \(A\) by a scalar so it has norm one. In particular all such \(A\) lie in a compact set of invertible matrices for fixed \(R\).

Fix the remaining raw data, proposed spectral point \(w=z_j\) and proposed sign \(s_j\). Maximizing the reduced problem fixes the remaining signs for this proposal, independent of the other coordinates of label \(j\), as in (L9) of [local-law.md](local-law.md). Put
\[
 \chi=\exp\left[-\lambda_j+\sum_{i\ne j}s_iG_{ij}-i\theta_j\right],
 \quad y=A(1,\chi)^t,\quad p(z)=E_-(z)e_a,\quad
 \beta(z)=(z-w)/(z-\bar w).
\]
The active condition implies \(e^{-R}\le|\chi|\le e^R\). By (10) the entry \(E_{aa}\) equals
\[
       e_a^*(I+(\beta-1)P_y)p
\]
times either 1 or \(1/\beta\). These factors have modulus at least 1 on the tube. The restrictions on \(p,A\) above can be imposed for this *proposal* since they depend only on the remaining data, the spectral point and the proposed sign. They do not require conditioning on the event that this sign wins.

**Zero set.** Fix \(w,A,p\) with these bounds. The set of \(\chi\) for which the last displayed entry vanishes anywhere on \(\mathcal C\) has planar area zero. To see it, work in the direction coordinate \(u=y_{3-a}/y_a\), omitting a single point at infinity. This is a nonsingular fractional linear change on the sphere. The equation is
\[
           (|u|^2+\beta)p_a+(\beta-1)\bar u\,p_{3-a}=0 .                  \tag{G4}
\]
The analytic column \(p\) does not vanish as a vector. If \(p_a=0\), the only finite solution is \(u=0\). If \(p_{3-a}=0\), then \(\beta\) must be negative real, possible only where \(\Re z=\Re w\), at most twice on the circle. This gives at most two circles of possible \(u\). Else, setting \(v=|u|^2\),
\[
       |v+\beta|^2=v\left|(\beta-1)p_{3-a}/p_a\right|^2 .
\]
This is a real monic quadratic in \(v\). Each admissible root determines \(\bar u\) by (G4). On arcs avoiding zeros of \(p_a p_{3-a}\), its coefficients are real analytic. Off isolated discriminant zeros there are at most two real analytic branches, with one analytic branch if the discriminant vanishes identically. These are countable unions of images of compact smooth arcs and isolated values, all of area zero. The exceptional cases already treat any identically zero component. This proves the claim, also after undoing the fractional linear change.

Consequently the area of \(\chi\) in the bounded annulus giving minimum modulus less than \(\epsilon\) on the circle tends to zero **uniformly** for the indicated data at fixed \(R\). Otherwise take a convergent subsequence of \(w,A\) and of the analytic columns on a smaller tube by normal families. The limit obeys the same invertibility and nonzero-column bounds. The displayed expression converges uniformly on the product of the circle and the closed \(\chi\)-annulus since \(y\) remains bounded away from zero. Dominated convergence off the limiting zero set gives a contradiction.

By (L6) the raw joint density in \(w,\lambda_j,\theta_j\) for a fixed label is bounded by \(C/N\). The area Jacobian for recovering \(\lambda_j,\theta_j\) costs at most \(e^{2R}\). Summing over the \(2N\) proposals and integrating \(w\) in the fixed compact now bounds the bad probability by a quantity tending to zero with \(\epsilon\) at fixed \(R\), plus \(C e^{-c_0 R}\). Let \(R\) increase. This proves (G3). Cauchy estimates give the same tight upper bounds on derivatives in a smaller tube. In particular, for any fixed small failure allowance, **some fixed positive tube width** works for upper and positive lower modulus bounds of these entries, uniformly for large \(N\). This last assertion does not require that one fixed tube be empty of zeros with probability tending to one.

## 3. Zero-free annulus and count

Write \(B_\delta=\prod\beta_i^{\delta_i}\) with \(\delta_i\) the change of channel-one membership from the left to right cut. On the tube (12) becomes
\[
 a=B_\delta b,\qquad
 b=E_{R,11}E_{L,22}-e^{2iz\ell} B_\delta^{-2} E_{R,12}E_{L,21}.
\]
Here \(L,R\) on matrices refer to endpoints. By (P3) only \(O_{\Pr}(\ell)\) labels change. The gap (P5) holds uniformly on a slightly smaller tube with probability tending to one, with a possibly reduced constant. Indeed the gap divided by \(\ell\) has bounded Lipschitz constant on the original tube on the (P3) event since \(S\) is separated. A failed lower bound by half the asserted constant in an interior tube would give failure on a disk of fixed positive area, contradicting (P5). The hypotheses for (P5) on all growing scales follow from [mesoscopic.md](mesoscopic.md), §5, and [readout.md](readout.md), §3. Thus the second term in \(b\) tends to zero exponentially there in probability, by (G3).

For any fixed failure allowance choose a fixed smaller tube with (G3)'s upper and lower bounds. On this event for large \(N\), \(b\) is bounded above and away from zero there. Shrinking the tube once more, \(|b'/b|\) is bounded by Cauchy estimates. Also \(|B_\delta'/B_\delta|=O(\ell)\) by separation and the changed count. It follows that \(a\) has no zeros there and \(|a'/a|\le C\ell\) even though \(|a|\) can be exponentially small. In particular there is no zero on the annulus of (G1) with probability tending to one.

For \(|s|\le h\), \(z=c+r e^{s+i\theta}\), the angular mean of
\[
                        (z-c)a'(z)/a(z)
\]
is exactly \(n(r)\) by the argument principle on this event. As a periodic function of \(\theta\) it extends analytically to some fixed strip in complex angle and is bounded by \(C\ell\) there. Its Fourier coefficients of index \(j\) are bounded by \(C\ell e^{-\delta |j|}\) for some \(\delta>0\), by shifting the integration line. Hence replacing the mean by the equal-angle rule costs at most \(2C\ell/(e^{\delta m_\theta}-1)\), since only nonzero multiples of \(m_\theta\) alias into the constant. Average its real part over \(-h\le s\le h\). This gives exactly (G1) by the radial derivative identity. In particular there is **no** finite-difference bias on the zero-free annulus. The error bound beats each inverse power of \(\ell\). Taking the failure allowance arbitrarily small proves (G2).

The hard count differs by \(O_{\Pr}(1)\) from the signed sum \(\sum_{|z_i-c|<r}\delta_i\), by integrating \(b'/b\) on \(\mathcal C\). It also differs by \(O_{\Pr}(1)\) from a smooth cut-field zero test equal to the indicator away from a sufficiently small fixed annulus about the circle. To see the latter without requiring the annulus to be empty, the family \(b\) is tight in analytic functions on that annulus by (G3) and the gap. Its limiting functions are almost surely not identically zero by the lower bound at a single fixed point of the circle. Equivalently, restrict to a common bound in a larger open annulus and a prescribed positive lower bound at that one point, with arbitrarily small failure probability. Every sequence has a locally uniformly convergent subsequence there with nonzero analytic limit, so on the smaller closed annulus its number of zeros stays bounded by the argument principle on a finite covering by disks with zero-free boundaries for the limit. The factor \(B_\delta\) has no poles or zeros there. Thus the smooth test has the same continuum, \(\sqrt L\), \(L^{1/4}\), and mesoscopic distributional predictions as the hard count. The smooth test agrees with the indicator on \(S\). This compares [fluctuations.md](fluctuations.md), [second-order.md](second-order.md) and [mesoscopic.md](mesoscopic.md) at the level of convergence in distribution. A tight difference alone would not prove convergence of unbounded moments.


## 4. Perturbations at the receiver

On a physical mesh with gaps at most one, use the upper bound for \(E\) in the proof of (G3) with \(R=C\log\ell\). A union bound gives polynomial upper bounds on the entire original tube for all mesh points with probability tending to one. The estimate (P4) also holds there uniformly for every pair of points on the mesh. Its circle argument needs only the changed labels to be separated since every probe here is already a positive distance away. Apply (P3) simultaneously to these pairs as in [readout.md](readout.md). On the smaller tube supplied by (G3) the lower bound on the measured scalar from §3 is
\[
                  |a|\ge c\,\exp[-(g_{\rm right}-g_{\rm left})],
\]
where \(g\) is the Green sum over channel one. For an arbitrarily small fixed failure allowance, \(c>0\) can be fixed. The exponent in the mesh polynomial bounds is chosen independently of this allowance.

Use the ordered Duhamel estimate of §4 of [readout.md](readout.md) over this entire smaller tube. For an integrable field perturbation of norm \(\epsilon\) the relative scalar error is bounded by \(c^{-1}\ell^{C'}(\exp(\ell^{C'}\epsilon)-1)\). Thus it is less than \(1/2\) on the exact circle for \(\epsilon\le\ell^{-D}\) with a sufficiently large fixed \(D\). Rouché gives the same count. For any \(d\) one can make the relative error and hence log error \(o(\ell^{-d}h)\) on the two displaced circles also. Taking the failure allowance arbitrarily small proves the stability statements. These conclusions are about receiver errors. For a polynomially accurate launch and propagation relative to the same realization, use [propagation.md](propagation.md) before this estimate.

## 5. Work and precision of the continuous scattering calculation

We specify one algorithm to achieve the claimed complexity. Use (T2) with \(H=C_5\log N\), including its proof's pointwise estimate
\[
                  \|\partial_x^j q\|_\infty
                       \le 2 H(4H)^j j!,\quad j\ge0.
\]
For each probe in (G1), solve the normalized two-component equation of §5 of [synthesis.md](synthesis.md). Split the cell into equal blocks of width \(b\le c_1/H\) for a sufficiently small absolute \(c_1\), with \(O(\ell\log N)\) blocks. On each use uniform nodes \(u=i/m\), \(0\le i\le m\), in the coordinate \(u\in[0,1]\) rescaled to the block, with \(m=\lceil C_2\log N\rceil\). Neighboring blocks can share the end sample. Interpolate \(q,\bar q\) separately in \(u\). We verify that each exact one-block transfer can be approximated to arbitrary inverse-power accuracy with \(O(m^2)\) operations once common interpolation weights are known.

The sum of absolute coefficients of the \(i\)-th Lagrange basis polynomial is at most
\[
               2^m m^m/(i!(m-i)!) .
\]
This follows by multiplying the linear factors in the numerator and taking the exact spacing product. Their sum over \(i\) is at most \((4e)^m\). The degree-\(m\) Taylor polynomial at \(u=0\) of a field component has size \(O(H)\) on \(|u|\le 2\) by the displayed derivative bound for small \(c_1\), and real-interval remainder at most \(2H(4Hb)^{m+1}\). The interpolant reproduces that polynomial, with the residual on \(|u|\le 2\) bounded by \(2H(8e)^m(4Hb)^{m+1}\). Thus \(c_1\) fixed sufficiently small and then \(C_2\) sufficiently large give any required inverse power on the real interval, with complex-disk bound \(O(H)\). Inverse-polynomial sample errors of sufficiently high order have the same property. Precompute the monomial coefficient table once. To see the bit size without storing any factorial exactly, one can generate each Lagrange polynomial by multiplying successively by \((u-j/m)/((i-j)/m)\) for \(j\ne i\). Every subproduct has coefficient sum at most the displayed bound since all denominators have modulus at most 1 and the numerator factors have coefficient sum at most 2. Hence all partial products and all propagation of absolute rounding errors in this computation are polynomially bounded. The table takes \(O(m^3)\) operations once, then each interpolation takes \(O(m^2)\).

For the transfer in scaled coordinates write \(Y'=\mathcal A(u)Y\), \(Y(0)=I\), with
\[
              \mathcal A=b\left[iz(I-\sigma_3)+R_{\rm interp}\right].
\]
The two off-diagonal entries in \(R_{\rm interp}\) are the two polynomials with the appropriate sign. The coefficient matrix is bounded by a constant on \(|u|\le2\), and the solution is bounded by a constant there by integration on radial segments. Its Taylor coefficients therefore have a geometric tail at \(u=1\). Use
\[
               (k+1)Y_{k+1}=\sum_{j=0}^k \mathcal A_j Y_{k-j}
\]
up to \(C_3\log N\) coefficients, with zero coefficients beyond the degree of \(\mathcal A\). The work is \(O(\log^2 N)\) per block. The interpolant error in the underlying transfer is inverse polynomial by ordinary variation of constants on the unit interval, since both generators are bounded. For rounding, the coefficient sums of the scaled generator are bounded by a constant by the disk estimate. Thus the recursion for the maximum error through step \(k+1\) costs at worst a fixed factor times the previous maximum plus a polynomial times the absolute operation error. Over \(O(\log N)\) steps this still costs only a polynomial. Absolute roundoff at a sufficiently high inverse power, including in probes and coordinates, achieves the prescribed local accuracy. For logarithmic factors in the count of nodes, harmless upward rounding of the orders is allowed.

Finally, in multiplying successive blocks apply each computed matrix to a scaled two-vector, carrying a common binary exponent. Block transfers and their inverses are bounded by constants on the block since the scaled generator is bounded. Choosing sufficient precision makes the additional rounding per step equivalent to an inverse-polynomial norm insertion, by the rank-one extension argument in §5 of the synthesis proof. The same retained-mesh-interval expansion there bounds the full **relative scalar** error on these probes by an arbitrarily high inverse power of \(N\). In detail, \(j\) insertions leave at most \(j+1\) exact subintervals. The uncovered gaps, including replaced blocks of length at most one, have total length \(O(j+1)\). By (P4) their missing Green increments sum to at most \(C(j+1)\log\ell\). Thus the relative bound for each term is at most \(c^{-1}\ell^{C(j+1)}\) times the product of the insertion norms. The sum of all norms can be made \(N^{-B}\) for arbitrary \(B\) since the number of blocks is polynomial. Summing by the exponential series suffices. At the final step the vector norm over the desired scalar is polynomial as well, by the mesh bound and the scalar lower bound. The common exponent has at most polynomial magnitude. The two log moduli can therefore be evaluated and subtracted with \(O(\log N)\) bits at any required inverse-power absolute accuracy. A detected failure can be assigned any fixed output.

The operation count is \(O(\ell\log N)\) blocks times \(O(\log^2 N)\) work per block times \(O(\log^2(2+\ell))\) probes. These costs include the one-time table and evaluations of the logs. This proves the theorem. The use of the pointwise derivative bound here is for the exact reference field, so sampling a field with arbitrary sufficiently small pointwise errors also works. There is no claim of inferring the spectrum of an arbitrary interpolant of coarse data.

## 6. Comparison of two field-only measurements

**Numerical.** [gapread.py](code/gapread.py) uses the stored signals from [large-pairs.md](large-pairs.md) and the fourth-order spatial transfer of the experiments, with \(24N\) or \(12N\) spatial steps per cell. Each row has 24 exact integer references from the independent all-pole certificate. The radii are \(0.245 e^{\pm h}\). We used fixed \(h=1/256\) and \(1/4096\) to check sensitivity. The comparator sums principal phase increments at radius \(0.245\). It uses one probe per angle and the logarithmic method two. The number of errors after rounding at 24 steps per \(N\) is as follows. Both values of \(h\) gave the same error counts.

| \(N\) | method | 8 angles | 16 | 32 | 64 | 128 | 256 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 512 | phase | 24 | 24 | 24 | 24 | 17 | 0 |
| 512 | (G1) | 4 | 0 | 0 | 0 | 0 | 0 |
| 2,048 | phase | 24 | 24 | 24 | 24 | 24 | 24 |
| 2,048 | (G1) | 19 | 0 | 0 | 0 | 0 | 0 |
| 4,096 | phase | 24 | 24 | 24 | 24 | 24 | 24 |
| 4,096 | (G1) | 23 | 0 | 0 | 0 | 0 | 0 |

Even at equal probe count, phase winding failed on every one of the 72 circles with 32 angles, where (G1) got them all with \(2\times16\). A sum of \(m\) principal increments has absolute winding at most \(m/2\), so aliasing of large counts is expected. Adequately refined phase winding worked as well in [large-pairs.md](large-pairs.md). At 16 angles the largest absolute pre-rounding error of (G1) among the 72 readings was below 0.370 for both \(h\) at \(24N\). At 256 angles these errors were below \(2.28\cdot10^{-5}\). Halving spatial density to \(12N\) also gave all integers for 16–256 angles and both \(h\). The two radii at finite \(N\) are **not** guaranteed to enclose an empty annulus. A field-dependent zero inside it can cause a fractional reading. The fixed 16-angle success is a comparison on these trials, not a prescription to use 16 angles at all sizes. See [512](results/gap_512_0.json), [2,048](results/gap_2048_0.json), [4,096](results/gap_4096_0.json).

