# A random boundary spectrum and a failure of unweighted counting

**Status: proof.** The open upper half-plane in the preparation theorem is important. Cutting a wave can add a number of shallow eigenvalues proportional to the length of the cell, with positive probability even in the large-field limit. The number per length is random. Their imaginary parts are on the inverse-length scale. They carry only a tight amount of integrated intensity. This supplement gives the limiting counting law and a simple protection against this error.

## 1. Result

Use the notation of [proof.md](proof.md), with fixed \(A<B,T\), \(\ell=L(B-A)\), and define
\[
 \bar f(z)=\frac{F(B,T,z)-F(A,T,z)}{B-A},\qquad
 \Gamma(u)=1-\int\frac{2\eta}{(u-\xi)^2+\eta^2}\bar f(\xi+i\eta)dA,\quad u\in\mathbb R.
\]
Form **two independent copies** of the construction in [local-law.md](local-law.md), using their own local states at \((A,T),(B,T)\). Denote the matrices from (L8) at zero offset by \(E_A,E_B\), as functions of the spectral probe. They are analytic in a strip around the real line. Define on that line
\[
 R(u)=\frac{(E_B)_{12}(u)(E_A)_{21}(u)}
             {(E_B)_{11}(u)(E_A)_{22}(u)} .                            \tag{E1}
\]
Isolated exceptional points in integrals can be ignored. Then \(\Gamma>0\), and the counting measure of **all** upper-half-plane zeros of the cut transmission divided by \(\ell\), viewed as a measure on the *closed* half-plane, converges in distribution to
\[
 \boxed{\displaystyle \bar f(z)\,dA(z)+
       1_{|R(u)|>1}\frac{\Gamma(u)}{\pi}\,du\bigg|_{\Im z=0}.}          \tag{E2}
\]
For any \(0<\delta<\min_S\eta\), the part with \(0<\Im z<\delta\), in coordinates \((u,y)=(\Re z,\ell\Im z)\), converges as a finite measure in law to
\[
 1_{|R(u)|>1}\frac{\Gamma(u)}{\pi}\,du\,
                \delta_{\log|R(u)|/(2\Gamma(u))}(dy).                   \tag{E3}
\]
Both statements use weak convergence including total mass. For example, with either of the three-stream profiles at launch and endpoints \(-1/2,1/2\), the extra measure has positive probability of positive mass and positive probability of zero mass. Hence an unrestricted count per length need not even converge in probability to the prescribed total density.

**Protection.** Counting above any fixed imaginary-part threshold below the support, or using compact spectral tests around each occupied band, avoids the additional term. More strongly, for *any* growing cell length in [readout.md](readout.md), the difference between the total cell intensity and the sum of \(4\Im z\) in any fixed open neighborhood of the global support is nonnegative and \(O_{\Pr}(1)\). For each component of the support isolated by a fixed gap, hard counts within a compact neighborhood whose boundary avoids the entire support agree with smooth counts adapted to that component to \(O_{\Pr}(1)\). Here a hard count uses the actual zeros with no taper in spectrum. These results concern the exact cut. Detector noise and a real-axis classification threshold of zero are a particularly delicate combination.

## 2. Tight errors and lost intensity

Strengthen (P6) of [readout.md](readout.md) to integrated absolute error \(O_{\Pr}(1)\), on fixed compact probe areas or the specified circles. Off its exceptional set, (12) and (P5) give
\[
 \log|a|+G_{\rm inc}
          =\log|(E_{B,N})_{11}|+\log|(E_{A,N})_{22}|+o(1).
\]
Here \(E_{C,N}\) is the unit-determinant normalized dressing at cut \(C\) defined using its global maximizing signs. The two log moduli have uniformly bounded expected absolute value at each deterministic probe by the exponential tails (P1). Fubini and Markov give tight integrated absolute values. The exceptional contribution is negligible by the same \(L^2\) estimates as in §3 of [readout.md](readout.md). Consequently every fixed smooth or two-circle measurement equals the corresponding signed change of the first-channel test sum up to \(O_{\Pr}(1)\).

For an integrable, square-integrable cut waveform denote the upper-half-plane zeros by \(w\), counting multiplicity. We need only the inequality
\[
 \int|q|^2\,dx\ \ge\ 4\sum_w\Im w+\frac2\pi\int_{\mathbb R}-\log|a(u)|\,du .
                                                                          \tag{E4}
\]
For a proof, divide \(a\) by the Blaschke product of any finite sublist of its zeros. The quotient is still bounded by 1 in the upper half-plane, by the Schwarz lemma in disk coordinates applied successively. Center a conformal disk at \(iY\). The superharmonic mean inequality for the negative log modulus, followed by Fatou at the boundary using nonnegativity, gives
\[
 -\log|a(iY)|\ge\sum_{w\text{ in sublist}}G(iY,w)
           +\frac1\pi\int\frac{Y}{u^2+Y^2}(-\log|a(u)|)du.
\]
The harmonic measure density follows from the disk map \((z-iY)/(z+iY)\). At large \(Y\), \(-2Y\log|a(iY)|\to\int |q|^2\). Indeed in the ordered-pair expansion in §4 of [fluctuations.md](fluctuations.md), all terms beyond the first pair are \(O(Y^{-2})\). The first pair is
\(-\int_0^\infty e^{-2Yh}\int\bar q(x)q(x+h)dx\,dh\), giving the leading coefficient by continuity of translation in \(L^2\). Multiply the inequality by \(2Y\) and take the limit, then exhaust the sublists. This proves (E4).

Now use a smooth compactly supported test \(0\le\psi\le4\eta\) equal to \(4\eta\) near \(S\) and supported within the prescribed neighborhood. The signed-change formula and (P2) give \(\int|q|^2-\sum_w\psi(w)=O_{\Pr}(1)\). By (E4) this bounds both the omitted imaginary-part weight and the entire real-axis log integral up to fixed factors. Also any compact set disjoint from \(S\) thus contains only \(O_{\Pr}(1)\) zeros since the height is bounded below there. This proves the hard-count statement by choosing a smooth approximation differing only on such a set. In particular the joint CLT also applies to these hard counts, using the corresponding weights on the support. To use a smooth approximation with compact support the count region itself must stay in a compact of the open half-plane. The threshold version for the fixed macroscopic cells in (E2) follows from the exterior bound in §4 below.

## 3. Independence of the two limiting edge matrices

We give the joint argument since the two ends of a cell use the **same field**. First omit the phases. At the two cuts the raw log ratios differ by \(2\eta\ell\). In terms of \(\lambda\) at the left cut, the deterministic comparison thresholds for the two maximizations are
\[
 b_A(w)=2 L G(F_A-m/2)(w),\qquad
 b_B(w)=2 L G(F_B-m/2)(w)-2\Im(w)\ell .
\]
They obey \(b_A-b_B\ge c L\) on the support by (21). For each optimizer the raw single-label threshold, namely the sum of the other signs times \(G\) with the same subtraction for B, differs from the corresponding \(b\) by \(O_{\Pr}(\sqrt N\log^2 N)\) uniformly on the labels. This follows from (15), reference concentration and separation. In particular, labels of bounded margin at one edge have diverging margin at the other. Their signs there are plus at B for labels near A, and minus at A for labels near B. The same threshold comparison holds at one additional fixed spectral point by (L12).

Here is a joint translation observation used in insertion and deletion. Fix a distinguished spectral point \(z\) and two proposed signs \(s_A,s_B\) for it. On the remaining independent raw data consider the pair of reduced maximizations with inputs translated by \(-s_A G(w,z)\) at A and \(-s_B G(w,z)\) at B. Their two bounded-margin configurations have asymptotically the same joint law as the two unshifted ones, in total variation on every fixed margin restriction.

To prove this, replace these two translations by one common transformation of the input \(\lambda\) at A,
\[
 \lambda\mapsto\lambda-\min(G(w,z),L^{1/3})\,S_w(\lambda/L).
\]
Take \(|S_w|\le1\), equal to the respective signs on fixed-radius neighborhoods of the two scaled thresholds and with uniformly bounded first derivative, by smooth interpolation across the fixed gap. The truncation has probability tending to zero of affecting any point by the exponential tail. The common transformed product law is within vanishing total variation of the original one. For detail, the argument for (L11) of the local-law proof works also for this variable translation. In the scaled variable the displacement is at most \(G/L\) and the Jacobian differs from 1 by at most \(CG/L\), uniformly less than \(1/2\) for large \(L\) by truncation. The squared Hellinger contribution from the square-root Jacobian is \(O(L^{-2}\int_S G(w,z)^2dA(w))\). Conditional on the bounded radial mark and in the pushed-forward position variable, the remaining term is an integrated squared increment of \(\sqrt{H_y}\) at displacement at most \(C G/L\), after change of variables. As there, multiplication by \(L\) gives pointwise convergence to zero at differentiability points of \(H_y\), including its zeros, and an integrable majorant \(C G\) on a common compact spatial interval by uniform Lipschitz continuity. Thus the one-sample squared distance is \(o(1/N)\). Marginalizing the radial mark cannot increase it. This proves the product assertion.

The same product closeness holds for either constant-sign translation individually. Therefore simultaneously for all three transformed samples the optimizing thresholds have the uniform \(o_{\Pr}(L)\) accuracy just stated. At each cut, outside its own scaled neighborhood the signs are forced and equal for the common transformation and the corresponding individual translation, since both differ from the original inputs by \(o_{\Pr}(L)\) uniformly. Inside that neighborhood the transformed data are identical. With the outside signs fixed, the two objectives thus differ by only a constant as functions of the inside signs. Uniqueness gives identical signs, and identical margins inside. Outside there are no bounded margins. This proves the observation.

The joint laws are tight by (L9). Deleting a particular label from both configurations has vanishing effect on bounded-margin restrictions by symmetry. The law of the two resulting configurations has the same subsequential limit as the two unshifted reduced maximizations. Indeed the two signs of the deleted label can first be replaced with high probability by the two comparisons with \(b_A,b_B\) using the original input. These signs depend only on the deleted pair of spectrum and raw ratio. For each proposed sign pair the actual remaining optimizers when it occurs are the reduced maximizations with the corresponding translations. Apply the joint translation observation and integrate over the deleted data. This is the two-cut version of the deletion argument following (L12).

Next insert a distinguished label at A as in (L11) with bounded margin. For each fixed inserted spectrum and sign the raw coordinate is \(b_A+o_{\Pr}(L)\) by (L12) for the reduced A data. At B its sign is necessarily plus with probability tending to one, and its margin diverges. Indeed for either proposed B sign the reduced threshold is \(b_B+o_{\Pr}(L)\), so the minus choice fails the single-flip test. The maximizer must take one of the two choices. In the bounded test at B one may consequently use the B optimizer with a plus translation and omit the inserted label. The integrated error is negligible since \(N\rho_N\) is bounded on the bounded insertion region. The density factor converges to (L1) as before. Truncate the A feasibility test at a large fixed margin with the exponential tail error proved in §3 of the local-law proof. The joint translation observation and deletion argument now pass (L11) to the limit with *any additional bounded continuous local test of the B configuration*. Taking the truncation to infinity proves (L10) for A conditionally on B. More explicitly the identity holds as an equality of measures with B as an extra argument, hence for conditional laws by disintegration. In the uniqueness argument after (L11), condition on B as well as the A exterior. The final expected exterior-violation bound still holds by the unconditional (L9) for A. Thus the conditional inside law in the limit is the fixed A law independently of B. This proves independence.

The phases on bounded-margin restrictions can now be restored. With probability tending to one the two lists there are disjoint, so conditional on the log ratios and spectra all their adjusted phases are independent uniform. By the truncation and continuity argument for (L3),(L8), including the summability in (L13), the two matrices converge jointly to the stated independent edge matrices. This holds in locally uniform analytic topology off \(S\cup\bar S\), including at infinity, since the denominators there stay uniformly separated on compact subsets. In particular the limit matrices tend to the identity at infinity.

## 4. Quantization in a shallow strip

Let \(\delta_i\) be the signed change of the first-channel indicator across the cell. Write
\[
 B_{\Delta,N}=\prod_i\beta_i^{\delta_i},\quad
 U_N=(E_{B,N})_{11}(E_{A,N})_{22},\quad V_N=(E_{B,N})_{12}(E_{A,N})_{21}.
\]
Substitution in (12) gives the exact formula in a strip about the real axis
\[
 a=B_{\Delta,N}\,[U_N-e^{2i\ell P_N} V_N],\qquad
 P_N(z)=z+i\ell^{-1}\log B_{\Delta,N}(z).                               \tag{E5}
\]
The branch is immaterial, and \(P_N\) is real on the axis. In particular
\[
 P_N'(z)=1-\ell^{-1}\sum_i
                 \delta_i\frac{2\eta_i}{(z-\xi_i)^2+\eta_i^2}
       \longrightarrow \Gamma(z)                                        \tag{E6}
\]
locally uniformly in probability on a strip of width less than the support height, using the analytic extension of the defining integral. Indeed the signed empirical measure divided by \(\ell\) converges weakly in probability to \(\bar f\,dA\) by (15) and the law of large numbers on each reference sign set, with uniformly bounded total variation \(N/\ell\). The rational kernels are a compact family on any compact probe set in the strip.

On the real axis \(\Gamma(u)\) is the average over the cell of the boundary value of \(h_X\). This follows by taking the limit of \(G/\eta\) in (3) of the main proof. It is strictly positive. Indeed \(\eta h_X\) is positive harmonic below half the minimal height with zero real boundary values, and on the upper side of this strip it has a lower bound \(c\eta\) by continuity on compacts and the uniform limit of \(h_X\) at infinity. The same lower bound extends to the strip by the maximum principle, using large rectangles. This works uniformly over the spatial segment.

Use a subsequence and a common probability representation on which the analytic convergences of §3 and (E6) and the interior vague convergence hold almost surely (the spaces of locally uniform functions and locally finite measures here are metrizable Polish spaces, so one can use the Skorokhod representation). Equivalently include the normalized zero measures, the empirical signed measures and the edge matrices, with the analytic derivatives determined by the signed measures. All finite identities used below hold in that representation, since the zero measures in the strip are determined by those data. Work samplewise on this event.

All upper zeros lie in a fixed, possibly sample-dependent, large disk eventually. Off a sufficiently large disk the two normalized matrices are uniformly close to the identity by analytic convergence at infinity. Further, \(\sum_i G(z,z_i)\le C N \Im z/|z|^2\) there, so \(|e^{2iz\ell} B_{\Delta,N}^{-2}|\le1\) outside a larger fixed disk, as \(N/\ell\) is fixed. In this exterior (E5) holds with the exponential written as that product. Thus there are no exterior zeros. For each finite field the same conclusion holds with its own radius since the rational matrices tend to the identity. In particular the upper counts are finite.

Write \(U,V\) for the limits of \(U_N,V_N\). On any fixed bounded real interval \(U\) has only finitely many zeros, since it tends to 1 at infinity. Either \(V\) vanishes identically on the strip or it also has only finitely many zeros there on the interval. The points where \(|U|^2=|V|^2\) are isolated, by real analyticity and the unequal limiting moduli at infinity. For now excise small neighborhoods of all these exceptional points, excluding the identically zero case from the list for \(V\).

Take a remaining closed interval and a slightly larger complex rectangle free of the excluded zeros, as thin as needed. On the rectangle \(\Re P_N'\ge c>0\), uniformly in large \(N\). At positive heights \(y_0=\Im z\) this gives \(\Im P_N(z)\ge c y_0\). If \(V\equiv0\), or \(|V/U|<1\) on the real interval, a sufficiently thin rectangle therefore has no upper zeros there for large \(N\). Where \(|R|>1\) the upper zeros in the thin rectangle must have \(y_0=O(1/\ell)\) by boundedness of \(V_N/U_N\). Choose analytic branches of \(\log(V_N/U_N)\) converging locally uniformly by the absence of zeros. The root equation is
\[
           P_N(z)+\frac{\log(V_N(z)/U_N(z))}{2i\ell}=\pi k/\ell,
                            \qquad k\in\mathbb Z .                       \tag{E7}
\]
The left side has derivative with strictly positive real part on a smaller rectangle and is one-to-one there by integration along line segments. Let \(u_k\) be where its real part on the real axis equals \(\pi k/\ell\). This real part has derivative converging uniformly to \(\Gamma\). Apart from \(O(1)\) points at the interval endpoints, each such \(u_k\) has exactly one corresponding root, with
\[
 z_k=u_k+\frac{i\log|V_N(u_k)/U_N(u_k)|}{2\ell P_N'(u_k)}
                                      +O(\ell^{-2}).                      \tag{E8}
\]
Indeed the first-order expansion about \(u_k\) has the indicated zero up to \(O(\ell^{-2})\), with uniformly bounded second derivative and derivative bounded away from zero. Rouché on a circle of radius \(C/\ell^2\) about the displayed approximation gives existence for sufficiently large \(C\). Conversely a root in the thin upper strip has real part within \(O(1/\ell)\) of such a real-axis point by the derivative bounds, so only \(O(1)\) indices at the interval ends can be ambiguous. The positive leading heights are separated from zero on the retained interval on the scaled axis. Taking Riemann sums proves (E3) there. The remainder at fixed positive heights below \(\delta\) contributes \(o(\ell)\) zeros by interior vague convergence because that compact strip misses \(S\).

To justify the excisions, take a real exceptional point \(u\). For arbitrarily small fixed \(r>0\), at \(u+ir\) the limiting \(U\) is nonzero and \(\Im P_N\ge c r\). Since \(B_{\Delta,N}\) has log modulus bounded below by \(-C r\ell\) there using the height gap and \(N/\ell=O(1)\), (E5) gives
\[
               \log |a(u+ir)|\ge-C r\ell-O_r(1).
\]
On a disk of radius \(4r\) about that point (13) bounds the log above by \(C r\ell\). By Jensen there are at most \(C' r\ell+O_r(1)\) zeros in the concentric disk of radius \(3r\). It covers the excised portion of horizontal radius \(r\) and height up to \(r\). The part above \(r\) again uses interior convergence. Letting \(r\downarrow0\) after the large-field limit proves the assertions across the exceptional set. This also gives tightness of the rescaled heights because they are bounded away from the excisions, meaning they have a finite upper bound on each retained interval. This proves (E3) and, together with interior convergence above a fixed small height, (E2). The limit law is the same from every initial subsequence.

## 5. Nonzero random contamination

For the stated pair of cuts, both local state densities are strictly positive in a neighborhood of \(i\). For a single label at \(i\) with sign plus and \(d=0.3\), each diagonal modulus of \(E(0)\) is \(\tanh d\) and each off-diagonal modulus is \(\operatorname{sech}d\), by (10) of the main proof with \(\beta(0)=-1\). The ratio at each edge is \(1/\sinh d>1\), regardless of phase. There are consequently open boxes of single marks at both ends and a fixed interval about the origin where the ratio product is bounded away from 1 on the high side, and all denominators are bounded below.

The limiting matrices have positive probability of being arbitrarily close on this interval to such one-label matrices. For one endpoint prescribe exactly one Poisson point in a small box and no other points below a large cutoff in \(d\). Conditional on that event, the high points are independent Poisson. The probability of any violation involving them tends to zero as the cutoff increases, by the distinguished-point estimate at the end of §3 in [local-law.md](local-law.md), since the conditional low point has bounded density on its fixed box. Likewise the tails in (L13), including their interactions with the low point, tend to zero in probability. Invertibility of the one-point system and continuity of (L8) give the assertion. The prescribing event has positive probability at each fixed cutoff, and conditioning on feasibility thus retains a positive probability of the stated approximation. The two edge matrices are independent by §3. This proves positive probability of a strictly positive added density on an interval. Conversely, prescribing no low points at both ends gives positive probability that both matrices are uniformly close to identity on the entire real line, by the same argument and the uniform distance to poles. The extra measure then vanishes.

The numerous shallow roots in (E3) arise from an interference condition between the two boundaries. The phase derivative contains the available-space factor in (E6), including the effect of the entire gas between the cuts. Ordinary real-frequency oscillations of a transmission coefficient alone would not locate the roots in the upper half-plane. The threshold in (E1) decides which side they occupy.

## 6. A way to see this effect from the field alone

**Proved asymptotic diagnostic.** Neither edge marks nor the global spectrum are required to detect the quantization mechanism. Obtain the entire coefficient on a real-frequency interval from the measured field. Choose a smooth compact cutoff \(\chi\) inside the interval equal to 1 on a smaller interval of interest. Demodulate
\[
 W(u)=\chi(u)e^{-iu\ell} a(u)
       =\chi U_N e^{-i\ell P_N}-\chi V_N e^{i\ell P_N}.
\]
Extend periodically from the measurement interval and split its Fourier series into negative and positive spatial frequencies in \(u\), with either convention for the constant. Denote these parts by \(W_-, W_+\). On the smaller interval they recover the two displayed terms, with the indicated minus sign on the second, up to \(O_{\Pr}(\ell^{-m})\) in any fixed derivative norm for any fixed \(m\). Indeed the Fourier coefficient of the wrong sign has phase derivative bounded below in modulus by \(c(\ell+|k|)\) at mode \(k\), by (E6). The higher phase derivatives are \(O(\ell)\) on events with probability tending to one, and all fixed derivatives of the amplitudes are tight by §3. Repeated integration by parts, with no boundary terms, gives \(O_{\Pr}((\ell+|k|)^{-J})\) with a common tight multiplier for all wrong-sign modes and arbitrarily large fixed \(J\). Summing with the derivative weights proves the assertion. The same holds with uniform real samples and Fourier interpolation if the angular Nyquist frequency in the variable \(u\) exceeds \((1+\epsilon)\ell\) for a fixed \(\epsilon>0\). In fact \(\Gamma\le1\), so coefficients beyond that frequency have the same nonstationary-phase bound and the aliases obey the stated estimates.

Set \(Z=-W_+/W_-\). On the regular intervals of §4 this recovers \(e^{2i\ell P_N} V_N/U_N\) with the same accuracy. The real points where \(Z\) is positive and greater than one give the real-axis construction of \(u_k\) in (E7). The local slope \(\partial_u\arg Z/(2\ell)\) differs from \(P_N'\) by \(O(1/\ell)\) there. Hence
\[
 \widehat z_k=u_k+i\frac{\log|Z(u_k)|}{\partial_u\arg Z(u_k)}
\]
has error of order \(\ell^{-2}\) on each such interval in the converging representation of §4, up to endpoint ambiguities. The argument does not give a uniform approximation at zeros of the edge factors. It assumes the exact real-frequency readout in the asymptotic statement. [The numerical implementation](code/edges.py) tests finite sampling, and the ball check in [edgecheck.py](code/edgecheck.py) tests selected zeros directly.

For that check put \(g(w)=a(z+w/\ell)\) with a proposed root center \(z\in\mathbb H\). In \(\Im w\ge-\ell\Im z\), \(|g^{(k)}(w)|\le2^k\). Indeed differentiating the normalized propagator as in the ordered insertion proof in [readout.md](readout.md) inserts \(i(I-\sigma_3)/\ell\), with contraction on the other segments. The simplex volume and the differentiation factorial cancel. Thus for positive \(h,r\) with \(r<\ell\Im z\), the test
\[
 |g(0)|+2r^2<r\left(\left|\frac{g(h)-g(-h)}{2h}\right|-4h^2/3\right)
                                                                          \tag{E9}
\]
certifies one root in \(|w|<r\) by the third derivative bound for centered differences and Rouché's theorem applied to \(g'(0)w\). Disjoint disks certify distinct roots.

## 7. Finite checks

**Computer-assisted.** Two exact test instances are stored as [128 poles](results/edge_instance_128.npz) and [512 poles](results/edge_instance_512.npz). All floating point *inputs* in each file denote exact dyadic rationals, with \(b_j=\zeta_j\exp(2\eta_j y_j)\) for the stored physical dressing positions \(y_j\), at zero propagation time. Use the centered cut \([-\ell/2,\ell/2]\) with the stored length. In the open rectangle
\[
          |\Re z|<1,\qquad 1/10<\ell\Im z<7/2 ,
\]
there are respectively **29 and 118** simple roots. No pole of either global list is in the rectangle. For each stored center there is one root within \(10^{-6}/\ell\) in the spectral plane.

Run the following from the run root, after building the numerical library as in [the guide](README.md).

~~~sh
python3 submission/code/edgecheck.py
~~~

The default check reads the two instances and uses python-flint balls for all analytic evaluations and rational arithmetic for geometry. No ODE discretization, conditioning test or predicted count enters its decisions. The imported field library is only used in the numerical modules and optional creation path. The certificate checks pairwise separation and height, performs (10) of the main proof in the original order, and retains all projectors at both endpoints. If \(M_C(z)\) is the product at cut \(C\) of the matrices
\[
           (z-\bar z_j) I-2i\eta_j P_j
\]
with later matrices on the left, (12) becomes the difference of products of entries of \(M_B,M_A\) with common denominator \(\prod_j(z-z_j)(z-\bar z_j)\). The second product has multiplier \(e^{2iz\ell}\). This gives all evaluations by polynomial arithmetic with balls. The projectors use \(8N+512\) bits and the polynomial stage \(3N+256\) bits. Equation (E9) with \(r=10^{-6},h=10^{-5}\) proves the assertions on the stored centers after checking containment and disjointness.

There is an independent exhaustiveness test. In coordinates \(w=\ell z\), the second derivative of \(a(w/\ell)\) has modulus at most 4 in the upper half-plane. Subdivide each rectangle edge into segments. Round both components of each mapped vertex to multiples of \(2^{-48}\), verifying an absolute complex error below \(2^{-43}\) at every vertex. On a segment of length \(d\) the true image differs from the rounded chord by at most
\(2^{-43}+d^2/2\), by the linear interpolation error bound (integrate the second derivative against the Dirichlet Green function of the segment). If the distance from the chord to zero is strictly greater than this number, the straight homotopy cannot meet zero. Otherwise bisect. This terminates with 1,302 and 5,738 certified chords. Distances use exact segment projections and winding uses oriented ray crossings with a half-open endpoint convention. The argument principle proves the counts in [edge_proof.json](results/edge_proof.json). The script requires equality with the number of disks.

**Numerical.** The selection rule takes the largest real-axis predicted count among the first 32 draws of primary profile A at each of \(N=128,512\), giving zero-based indices 3 and 15. No estimate of prevalence should be made from these two stress cases. The unselected test uses the same centered width-one cell at launch. [edges.py](code/edges.py) starts with sampled complex fields. Its real-frequency calculation evaluates \(a\) with the fourth-order solver, on \([-2.5,2.5)\) with a smooth taper equal to 1 for \(|u|\le1.5\). The frequency sample count is the smallest power of two at least \(8\ell\). The split modes are interpolated by padding by 16 and four-point cubic interpolation at the crossings. Only roots above the specified lower threshold and below the upper one enter the count. Additional candidate seeds just outside the test rectangle are retained for Newton refinement. The complex-plane calculation uses six centered-difference Newton steps on the direct scattering coefficient times \(e^{-i\ell z}\), and removes duplicates to scaled tolerance \(10^{-4}\). The residual threshold is \(10^{-7}\). A separate winding from the field uses \(m\lceil 6\ell\rceil\) horizontal and \(32m\) vertical intervals on each side.

| Poles | Paired-sequence A draws | Draws with predictions | Real-axis count | After Newton | Winding \(m=1\) | Winding \(m=2\) |
|---:|---:|---:|---:|---:|---:|---:|
|128|64|10|143|143|138|142|
|512|32|2|233|233|228|231|
|2048|8|1|91|91|88|91|

These are totals from [edges.json](results/edges.json), using field spacing \(1/(40M)\). Newton is seeded by the predictor, so its agreement is not an independent completeness test. The coarse winding changes on refinement in 4, 2 and 1 draws respectively. For the two certified examples [edgerefine.py](code/edgerefine.py) compares both methods with the exact-instance centers. The maximum matching errors in \(\ell z\) for direct Newton at spacings \(1/(40M),1/(80M),1/(160M)\) are respectively \(2.98\cdot10^{-4},1.87\cdot10^{-5},1.17\cdot10^{-6}\) at 128, and \(2.59\cdot10^{-3},1.63\cdot10^{-4},1.02\cdot10^{-5}\) at 512. Center uncertainty in this coordinate is at most \(10^{-6}\). The real-axis prediction has maximum discrepancies about 0.0107 and 0.0103 at the finest spatial and real-frequency settings tested. For these examples winding with \(m=4,8\) at \(1/(40M)\) recovers the certified totals. See [the data](results/edgerefine.json) for additional grids and vertical errors. Numerical samples are rounded and can have discretization error. Only the stated exact instances and root disks have ball verification.
