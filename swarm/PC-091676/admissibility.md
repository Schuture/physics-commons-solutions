# A sharp constraint from the instrument

**Status: proof.** The Green-kernel inequality is a necessary condition on any stable result of ordinary local scattering. It is also sufficient in the following weak preparation sense including equality, for which we allow a sequence of strict approximations. Necessity does not require solitons, kinetic theory, stationarity, a particular data law, or a relation between finite-gap and vanishing-boundary spectra.

Use the normalization of [the main proof](proof.md). For an arbitrary complex waveform on an interval of length \(\ell\to\infty\), measure
\[
        \nu_\ell=\frac{1}{\ell}\sum_{\Im w>0,\ a(w)=0}\delta_w
\]
with multiplicity and the ordinary rectangular cut. Suppose its \(L^2\) field norm is bounded by a polynomial in \(\ell\), with probability tending to one in a random ensemble. Suppose the vague limit is a deterministic measure \(\nu\) in the open half-plane and persists under arbitrary smooth additive field errors supported inside the interval with \(H^1\) norm at most \(\epsilon_\ell\), where
\[
         0<\epsilon_\ell\le1,\qquad \log(1/\epsilon_\ell)=o(\ell).
\]
For a random ensemble, convergence in probability suffices, even separately for every deterministic sequence of allowed errors. Then necessarily
\[
                     \boxed{\quad G\nu(z)\le \Im z\quad(z\in\mathbb H).\quad}  \tag{A1}
\]
In particular even an arbitrarily high inverse-power tolerance implies this constraint. For the proof one may replace the stability hypothesis by convergence for a specific randomized two-parameter measurement described below. No stability hypothesis is needed concerning removal or addition of poles at height tending to zero.

## 1. Proof of necessity

At any fixed probe \(z\in\mathbb H\), the normalized propagator has norm at most one, by (13), and determinant \(e^{2iz\ell}\) by the trace of its generator. The norm is therefore at least \(e^{-\ell\Im z}\). The instrument measures its 11 entry. Two very small errors, supported in thin layers, suffice to expose this norm to subexponential accuracy.

For clarity, take an exponent \(p\) such that \(\|q\|_2\le\ell^p\) on the event under consideration. Let \(d=\ell^{-2p-4}\), increasing \(p\) to be nonnegative if needed. Choose a nonnegative real \(C^\infty\) function \(\varphi\) supported in \((0,1)\) with integral one. Put one copy \(\varphi_A\) rescaled to width \(d\) in the leftmost segment of that length, and another \(\varphi_B\) in the rightmost segment. Rescaling here preserves the height. Use the additive perturbation
\[
             a_0(v\varphi_A+w\varphi_B),\qquad
 a_0=c\epsilon_\ell\sqrt d,\qquad v,w\ \text{independent uniform on }[-1,1].
\]
Its \(H^1\) norm is at most \(\epsilon_\ell\) for \(c>0\) sufficiently small. Put \(\delta=a_0 d\), so \(-\log\delta=o(\ell)\).

Factor the perturbed normalized propagator as \(B(w)T A(v)\), with \(T\) the central propagator. The unperturbed transfer on every piece of either end segment is \(I+o(1)\) uniformly, since the integral of the generator norm there is at most \(2|z|d+\sqrt d\,\ell^p\). By the Duhamel expansion
\[
 A(v)e_1=r_0+\delta v r_1+O(\delta^2),\quad
 e_1^t B(w)=l_0+\delta w l_1+O(\delta^2),
\quad
 (r_0,r_1)=(e_1,-e_2)+o(1),\quad
 (l_0,l_1)=(e_1^t,e_2^t)+o(1).
\]
Indeed the inserted real-field generator is the matrix with entries \(+1,-1\) in positions 12,21, respectively, and zero diagonal. At order \(j\) the norm is bounded by \(\delta^j/j!\) by contraction and the normalized bump integral. Both two-vector bases are uniformly well conditioned.

Retain the terms through total degree two in \(e_1^t B(w)T A(v)e_1\), including the pure quadratic terms. The remainder is \(O(\delta^3\|T\|)\). The four coefficients of \(1,v,w,vw\) are exactly \(\delta^{j+k} l_j T r_k\), \(j,k\in\{0,1\}\). At least one has modulus \(\ge c'\delta^2\|T\|\). Apply the real polynomial sublevel bound following (20) in the main proof to the real or imaginary component with a large coefficient. Except with probability \(O(\delta^{1/8})\),
\[
 |a_{\rm pert}(z)|\ge\delta^{5/2}\|T\|\ge \delta^{5/2}e^{-\ell\Im z}.
\]
Here the sublevel test is at \(2\delta^{5/2}\|T\|\) before the remainder, and \(\delta\to0\). The constants are independent of the field on the given energy event.

For any finite sublist of zeros of the perturbed coefficient, divide by the corresponding Blaschke factors. The quotient is still bounded by 1 upstairs by the Schwarz lemma after a disk mapping at each zero. Thus
\[
       G\nu_{\ell,\rm pert}(z)
             \le-\ell^{-1}\log|a_{\rm pert}(z)|\le\Im z+o(1)
\]
with probability tending to one, by exhaustion of the sublists. The assumed convergence also holds with the two random amplitudes. For example keep \(v,w\) fixed along the sequence and integrate the convergence probabilities by dominated convergence. Now pass to the limit against continuous compactly supported nonnegative minorants of \(G(z,\cdot)\), allowing truncation of its singularity. Monotone convergence yields (A1). This proof can be run separately at each \(z\) since the limit is deterministic.

## 2. Spatial form and sufficiency at the boundary

Here is an explicit equivalence, with the topology specified to keep the boundary statement precise. Let \(f_X(dz)\) be a measurable nonnegative family of measures supported in a fixed compact \(S\Subset\mathbb H\), vanishing outside a bounded interval in \(X\), with finite nonzero integral mass \(M\). It may be singular in spectrum. Set \(L=N/M\).

* Require the measured number per unit length on each fixed **rational** macroscopic interval \([A,B]\) at launch to converge vaguely in probability to \((B-A)^{-1}\int_A^B f_X\,dX\), also under errors of \(H^1\) norm at most \(e^{-\sqrt N}\). The formulation uses one growing train for all tests and convergence on every finite list of these cells. Require at most polynomial energy on them as above. Integrated intensity per length should converge to the corresponding \(4\eta\) moment.
* This is attainable by reflectionless fields **if and only if** for almost every \(X\), simultaneously for all \(z\in\mathbb H\),
\[
                            G f_X(z)\le\Im z .                           \tag{A2}
\]

Indeed necessity follows from §1 on the prescribed cells. Take for each probe from a countable dense list a countable increasing sequence of bounded continuous compactly supported minorants converging to its Green kernel. Lebesgue differentiation in \(X\), using rational intervals, gives the bound almost everywhere for each minorant and then for all probes in this list. Lower semicontinuity of \(G f_X\) by Fatou extends it to every probe, proving the simultaneous assertion.

For sufficiency first note that the masses \(f_X(S)\) are uniformly bounded outside a null set by (A2) at one fixed probe off \(S\), since \(G\) has a positive minimum on \(S\) there. Use smooth probability mollifiers of radius tending to zero in \(X\) and in the spectral plane, radial in the latter, with spectral radius less than half the height gap. The resulting smooth area densities \(g_j(X,z)\) still satisfy (A2). In fact the average of \(G(z,\cdot)\) over any such circle about a spectral point is at most its center value, by harmonicity of the reflected term and the logarithmic circle mean for the other term. Average also in \(X\). For \(0<\lambda_j<1,\ \lambda_j\uparrow1\), put
\[
                   f_0^{(j)}(X,z)=\lambda_j g_j(\lambda_j X,z).
\]
This preserves total mass \(M\) and gives \(K f_0^{(j)}\le\lambda_j\) at every probe. The targets converge in the prescribed interval integrals against continuous spectral tests, including \(4\eta\), by weak convergence of the joint measures and absence of spatial endpoint atoms. They have common compact supports after enlarging the original bounds. When coupling different targets with equal integrated spectrum, using identical smoothing and dilation preserves that equality at every step.

For each fixed \(j\) use the launch rule in [proof.md](proof.md) for \(f_0^{(j)}\). Its exact energy is \(O(N)\) by (11). The [readout theorem](readout.md) gives stability for the stated perturbations on each fixed cell since the \(L^1\) error is bounded by \(\sqrt\ell e^{-\sqrt N}\). For intensity use Cauchy–Schwarz. Thus for each \(j\) and all sufficiently large \(N\), on the first \(j\) intervals and first \(j\) smooth tests from countable determining lists, all the absolute errors per unit length relative to that target are at most \(1/j\) with probability at least \(1-1/j\), uniformly over the allowed errors. Include smooth cutoffs majorizing one on increasing compact sets so the list determines vague convergence. Choose strictly increasing thresholds \(N_j\) with this property and use the \(j\)-th rule for \(N_j\le N<N_{j+1}\). This proves sufficiency. The same construction couples any fixed finite number of equal-spectrum targets with identical pole lists. It is an existence argument on the boundary with no uniform rate there.

The test on rational intervals specifies the joint macroscopic measure by its local cell predictions. For smooth strictly subcritical profiles one can dispense with this diagonal approximation. The original rule works directly, gives the local shrinking-cell and propagation results, and tolerates errors inverse-polynomial in size or length as proved separately. For a general limiting profile in this section the equivalence concerns **launch only**. We do not infer a regular kinetic solution for singular time-dependent data from the equivalence.
