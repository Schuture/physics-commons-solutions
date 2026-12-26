# Controlling many gaps of a single medium

**Proved.** For the three problems in the question, in any octave of energies the **sum of squares of the relative gap widths** is at most \(2^{1200}\delta^2\log_2^{24}(2/\delta)\). A related bound controls the fraction of energies farther than a given distance from the spectrum. This result varies the energy of the original medium, including its mass factor. The elementary pencil proof in [the separable case](separable.md) gave a different estimate for a fixed *additive* potential.

A [second proof](quadratic.md) improves the logarithmic exponents in (E1) and (E2) to 1 and 2, respectively, by a finite-dimensional complex-parameter argument.

## 1. Statement [proved]

Write \(\Sigma\) for the spectrum in \(\lambda\) for any one medium and \(L=\log_2(2/\delta)\). For \(\lambda_*>0\), put \(Z=\Sigma/\lambda_*\). Then for \(\rho>0\),
\[
   |\{E\in[1/2,4]:\operatorname{dist}(E,Z)>\rho\}|
                    \le 2^{1100} L^{22}\delta^2/\rho .            \tag{E1}
\]
Here and below vertical bars on sets of energies denote Lebesgue measure. Consequently for all gaps with \(\lambda_c\in[\lambda_*,2\lambda_*]\),
\[
                      \sum w^2\le2^{1200} L^{24}\delta^2 .       \tag{E2}
\]
Indeed \(0\) is in the spectrum in each case. One may test on functions of Fourier support tending to zero frequency, divergence free in the magnetic Maxwell form, to make the Rayleigh quotient tend to zero. In the scalar form the mass is bounded below. Thus (E1) is trivial for \(\rho>4\), and for \(\delta\ge 2^{-500}\) it follows from the interval length. For this latter contrast range (E2) also follows by disjointness of the gaps, which in scaled units have total length at most 4 and \(w\) at most the scaled length.

For smaller \(\delta\), by (1) the gaps in (E2) lie in \([1/2,4]\) in scaled units. The integral of \(\operatorname{dist}(E,Z)\) over any one gap is the square of its length divided by 4. Integrate the exceptional lengths in (E1) in \(\rho\) from \(\delta^2\) to 4 and use the interval length below \(\delta^2\). This proves (E2) given (E1).

## 2. Rescaling and the energy contour [proved]

Take \(\delta<2^{-500}\) and use \(e\) of (1), \(\ell=\log_2(2/e)\le 3L\). Work first in an interval \(E=E_0 s\), \(|s-1|\le c=2^{-12}\), \(E_0\in[1/2,4]\). At each \(s\) normalize the operator at \(E_0s\lambda_*\), in place of the gap center in (1). Use the same angular sectors for all \(s\). As in the main proof we consider only the compressed annulus around the normalized energy 1. The 3D sectors are those of the main proof. For dimension two take 1024 successive equal arcs on the circle, with independent-of-energy common rotation uniform in one arc length about zero. Their fixed midpoint references have the same accuracy as in the main proof, so the same bounds on axial cosines and transverse radii apply. The probability of a transverse point being within \(b\) of an edge of either of two sectors is at most \(2^{18}b\) by the rotation and the Lipschitz graph bound. The transverse measure of the fixed mismatch set in (S18) is at most \(2^{14}m'\), since a chord displacement at most \(2m'\) can change sector membership only within arc distance at most \(4m'\) of an endpoint. These observations give all the sector geometry used in (S17)–(S21) in dimension two as well, with \(\sum_i |I_i|\ge .66\cdot 2\pi\). We use (T1) which was proved for both transverse dimensions.

The key improvement after integrating in \(s\) concerns the two opposite-sign models. For any fixed pair, use the **full** disks for both signs and hold them fixed in the coordinates normalized at \(E_0\lambda_*\). In those coordinates use radius .81 with center uniform in \([-.004,.004]^n\), \(n=d-1\). In the coordinates normalized at \(E_0s\lambda_*\) these disks just have all dimensions divided by \(\sqrt s\), so (T1) applies with the same constants. To see this directly, the radius is between .809 and .811, the half-width of the center box between .0039 and .0041. The probability bound \(2^{16}Q\) by slicing at the outer boundary still holds, the enlargement in the proof of (T5) can use \([-.005,.005]^n\) with factor at most two, and the disk lies within radius .82 and contains all the sectors in use.

For the contour only, express the kernel Hilbert space (P7) in the fixed coordinates at \(E_0\lambda_*\). Let \(p,p'=p+u,q=(u,v)\) now be in those fixed coordinates. Put
\[
     d_s(p)=\sqrt{s-|p|^2},\qquad M_{\sigma,s}(p)=M_\sigma(p/\sqrt s),
\]
and use the medium \(V\) in the fixed coordinates. In (P7) the kernel generator for output \(\sigma\), input \(-\sigma\) in the moving normalization equals \(\mathcal D_s/\sqrt s\) in fixed coordinates, where
\[
 \begin{split}
      \Delta_s&=v-\sigma d_s(p')-\sigma d_s(p),\\
      \mathcal D_s X&=\Delta_s X-\sigma e\sqrt s(B_{\sigma,s}X+X B_{-\sigma,s}),\\
      B_{\sigma,s}&=M_{\sigma,s}^* V M_{\sigma,s}
 \end{split}
\]
on the full disk. The instantaneous signal has entries
\[
             X_{s,q}(p)=M_{\sigma,s}(p')^* V_q M_{-\sigma,s}(p).
\]
These formulas follow by labeling the reciprocal vectors in the moving coordinates by \(q/\sqrt s\). The Fourier coefficients are unchanged. The transverse trace in those coordinates has an extra factor \(s^{-n/2}\).

On the complex disk \(|s-1|\le2c\) the family \(-\sigma\mathcal D_s\) has real part of the derivative at least \(1/2\). Indeed the free derivative is the sum of \(1/(2d_s)\) at the two points, with real part at least .9 in total. The derivative of the bounded perturbation has norm at most \(2^{15}e\) by (S8), the chain rule and the reality of the frames before continuation. In particular for the adjoint in the frame formula on real \(s\) one uses the transpose for complex \(s\). The unbounded diagonal in \(v\) is fixed. For real \(s\) in the diameter the source and its derivative have second norm at most \(2^{14}\) by the same formulas and the area or length bound on the disk. Consequently
\[
 \int_{1-c}^{1+c}\left\|\int_0^S
            \exp(iu'\mathcal D_s/\sqrt s)X_s\,du'\right\|_2^2
                 s^{-n/2}\,ds\le2^{70} S .                     \tag{E3}
\]
This is the fixed-vector contour calculation of §7.1 of the main proof on the half disk of radius \(2c\), followed by the moving-vector estimate there. For precision, the real-axis scalar time integral has square bounded by \(16S^2/(1+S^2 y^2)\) at frequency \(y/\sqrt s\), by the direct and integrated exponential bounds. Thus the fixed-vector integral costs at most \(2^{12} S\) times its squared norm, comparing with the resolvent at imaginary part \(1/S\). The sign of \(y\) has no effect on the square. The varying source costs at most \(2\cdot2^{28}+4c^2\cdot2^{28}\) in the squared-vector bound and \(s^{-n/2}\le2\). This proves (E3).

## 3. Time comparison and counts [proved]

Work again at each moving normalization and use
\[
       2^{480}\ell^{20} e^2\le t< e,\qquad
       0<S\le 1/(4t)\le T_0\text{ of (T1)} .
\]
For every pair of distinct sectors the actual integral in (R4) with the full cross signal admits a splitting with
\[
  \int_{1-c}^{1+c}\mathbb E\|Y_2\|_2^2\,ds\le2^{175}\ell^6 S,
 \qquad
  \int_{1-c}^{1+c}\mathbb E\|Y_1\|_1\,ds\le2^{456}\ell^{16} e S.  \tag{E4}
\]
For equal signs use (T9) at each \(s\), with no energy averaging needed. For opposite signs use the full-disk integral compressed to the sector endpoints for the second-norm piece, and compare the full evolution to the coarse one at both endpoints as in (S14)–(S15). The latter with endpoint compression gives precisely the actual integral. There is no angular cutoff inside the full-disk evolution here. By Cauchy–Schwarz over the joint measure including \(ds\), (T1) times (E3) in root square gives a cost for both endpoints at a split of half-length \(S'\) of at most \(2^{288}\ell^8 e S'\). The bounds apply to increments at later times by free conjugation. Use the direct \(2^{10}e(S')^2\) bound at lengths at most one, and sum at most \(4\ell\) levels. This proves (E4). All the integrals can use common measurable labels \(k\) by scaling, as in (E3). Measurability of the spectral functions follows by the resolvent construction of Part I.

Apply (R4) with \(T=1/(4\lambda_0)\) on every pair of windows, \(\lambda_0\) the larger width. The cylinder cross operator has the same norm tail \(4e/\sqrt t\). Both remaining costs after integration in \(s\) are at most \(2^{470}\ell^{18} e^2\), by (E4) and summing over at most \(4\ell^2\) pairs with the squared norms orthogonal. The diagonal comparison (S18) has unchanged deterministic bounds, including in 2D as explained above. By §11 of the main proof we thus have the following estimates.

* At each \(s\) the diagonal physical sectors have expected integrated count at least \(2t\) in \((-16t,16t)\). The loss from the cylindrical count is at most \(2^{27}(2^{22}t^2+2^{264}\ell^{14}e^2)\), using \(e/\sqrt t\le2^{-240}\ell^{-10}\), and the projection area or length bound of §2.
* With physical weights \(|C_i|+16t\) the total weighted cross operator has norm at most \(2^{-26}\) apart from an error with expected integrated rank bounded **after integration in \(s\)** by \(2^{752}\ell^{20} e^2\). Indeed the singular truncation at \(2^{-100}\) in the cylinder costs at most \(2^{682}\ell^{18}e^2\) per pair by (S18) and the indicated squared and first costs. Add \(2^{265}\ell^{15}e^2\) for each graph map at the two sides and sum over \(2^{54}\) ordered pairs.

For a given \(s\), if \(\operatorname{dist}(s,Z/E_0)>2^{10}t\), then the count of the actual compressed annular problem in \((-64t,64t)\) is zero. In fact (1) with the distance replacing \(w/2\) gives \(g\ge(1-e)2^{10}t/s\), so (S3) excludes the indicated window. For Maxwell any extra zero in the electric spectrum does not affect this implication since \(s>1/2\) and \(2^{10}t<1/2\). By (P17) and the preceding two estimates the measure of such \(s\) is bounded by \(2^{752}\ell^{20} e^2/t\).

Finally cover \([1/2,4]\) by at most \(2^{17}\) intervals as above, for instance taking successive centers with spacing \(2^{-14}\) including the endpoints. Use \(t=\rho/2^{12}\) and \(dE=E_0 ds\). If \(t<2^{480}\ell^{20}e^2\), (E1) follows just by the interval length. If \(t\ge e\), the exceptional set is empty by the distance form of (1) and \(g\le e\), with the following detail for Maxwell. At any normalized probe the bound \(g\le e\) and the inverse formula in (1) give distance at most \(e/(1-e)\) to the normalized electric spectrum. This is less than one, so the extra zero can be ignored. Thus \(\operatorname{dist}(E,Z)\le 4e/(1-e)<2^{12}e\) in either case. Otherwise the bounds on the intervals give (E1), using \(e\le\delta,\ \ell\le 3L\).

## 4. Checks and scope

**Numerical.** The tests in check_average.py include the energy derivative in the kernel space with both Maxwell polarizations, the rescaling, a time-integral estimate for a moving source, and the integration of gap lengths. See also the checks for (T1), (S12) and the sector arguments.

**Heuristic / limitation.** The energy derivative of the opposite-sign detuning stays bounded away from zero even at exact backscattering. This is why the energy average avoids the angular loss. By itself it gives no comparable estimate at a single prescribed energy.

**Sources.** The cited operator preliminaries of Part I and the other proofs linked there suffice.
