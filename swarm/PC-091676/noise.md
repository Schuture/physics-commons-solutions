# Vanishing receiver errors with no rate relative to length

**Status. Proof.** For measuring a *density*, precision can be far lower than for reproducing a given realization's counts. The result here concerns the field **at the receiver**, including errors of acquisition or demodulation there. It does not propagate such an error through a fiber.

There are two instruments. For a norm-based sum over blocks we allow **arbitrary**, even adaptive, field errors. For ordinary scalar scattering in one unbroken window we allow the same errors plus independent complex noise in short sampling bins. The random term may be real instrument noise or added digitally. It prevents extremely small projections in a product of transfer matrices. We prove the result for the *actual* scalar scattering coefficient of this perturbed field. Only the analysis uses internal blocks in this second result.

## 1. Statements

Use a growing cell of length \(\ell\), with the original ensemble of [proof.md](proof.md) and bounded slow coordinates. Denote the exact complex field on it by \(q\), and write \(a(v)\) for the ordinary transmission of any integrable field \(v\) there. Define
\[
 W(v;J,z)=-\log\|T(v;J,z)\|,\qquad V(v;z)=-\log|a(v;z)| ,
\]
where \(T\) is the normalized transfer on subinterval \(J\), and the norm is the operator norm. The second quantity always uses the full interval. Use probe measure \(\lambda\) equal to area on a compact in \(\mathbb H\) plus normalized angle on any fixed finite list of circles compactly in \(\mathbb H\). Denote its \(L^1\) norm by \(\|\cdot\|_\lambda\). We can include extra area or circles when needed.

Let \(\epsilon\to0\) at **any** rate. There is \(\gamma>0\) such that, writing
\[
              b=\min\{\ell,\epsilon^{-\gamma}\},\qquad
              \rho=\log(2+b)/b ,
\]
the following hold. Neither \(\gamma\) nor the constants are optimized.

1. Divide into \(\lfloor\ell/b\rfloor\) equal blocks \(J_j\), hence of length in \([b,2b]\). For every error \(e\) with \(\|e\|_1\le\epsilon\ell\), simultaneously,
\[
       \ell^{-1}\left\|\sum_j W(q+e;J_j,\cdot)-V(q;\cdot)\right\|_\lambda
                           = O_{\Pr}(\rho).                              \tag{N1}
\]
This is implementable without knowledge of \(q\) separately from \(q+e\). For square-integrable inputs, summing (D1) of [delay.md](delay.md) on the blocks gives a positive spectral measure. In particular this is a field-based DOS estimator with no angular phase matching across blocks. The integrals defining smooth spectral tests also make sense directly for integrable inputs.

2. Instead, let the receiver have
\[
 \widehat q(x)=q(x)+e(x)+\delta\sum_k
          Z_k\,g((x-x_k)/h)\,1_{[x_k,x_k+h)}(x),                       \tag{N2}
\]
restricted to the cell. The \(x_k\) form a regular mesh of spacing \(h\), with arbitrary fixed origin. Here \(0\le g\le1\) is a fixed real pulse of positive integral on \([0,1]\), for instance a constant hold. For some fixed finite \(p\ge1\) take
\[
             \epsilon^p\le\delta\le\epsilon,\qquad
             \epsilon^p\le h\le h_0 ,
\]
where \(h_0>0\) is a sufficiently small fixed physical spacing depending on the gas and probe compact. The \(Z_k\) are independent of each other and of the gas and \(e\), with common finite first absolute moment and distribution having a component of some positive weight uniform on the unit complex disk. This includes complex Gaussian noise with positive density there. As in (N1), \(e\) can be chosen after seeing the entire ideal realization and satisfies the same \(L^1\) bound. Then
\[
             \ell^{-1}\|V(\widehat q)-V(q)\|_\lambda
                           = O_{\Pr}(\rho).                              \tag{N3}
\]
The probability bound is uniform over the choice of such errors before the independent noise. It is not simultaneous over choices made after seeing that noise.

Both results give the same density error estimate for every fixed smooth compact test or two-circle Jensen test by the Laplacian or Jensen formulas. They also suffice for a hard count per length on a disk in a gap as in [gap.md](gap.md). Sandwich its indicator between two fixed smooth functions differing only on a compact annulus disjoint from the support. The ideal count in that annulus is \(O_{\Pr}(1)\) by (E4) and §2 of [edges.md](edges.md). Positivity of the measured spectral measure then gives the estimate. The count in (N1) is a measure, in (N3) an actual number of zeros. Neither assertion says the integer remains exactly the same. If \(\|e\|_2\le\epsilon\sqrt\ell\) and the independent noise has a finite second moment, the mean intensity error is also \(O_{\Pr}(\epsilon)\) by Cauchy–Schwarz, since the ideal intensity integral is \(O_{\Pr}(\ell)\).

Thus the local DOS is recovered, also in mesoscopic cells with arbitrary diverging length, without requiring a specified increase of signal-to-noise ratio with length. The stochastic conclusion has no bandwidth assumption on the background error \(e\). The independent component in (N2) has a specific structure. We make no assertion of (N3) for every deterministic perturbation alone, or for an arbitrary stationary noise model. Choosing \(h\) fixed and \(\delta=\epsilon\) is allowed. One need not know \(\gamma\) to use ordinary scalar scattering in (N3).

## 2. Estimates for unbroken blocks

At each boundary use the exact optimizing signs of the ideal field at that point. Set
\[
        g_x(z)=\sum_{i:s_i(x)=+1}G(z,z_i),\qquad
        D_J(z)=g_{\rm end}(z)-g_{\rm start}(z).
\]
These are for analysis only. Throughout, \(C,c>0\) can change at each occurrence. We give the estimates needed to sum errors without any independence among the blocks.

For a deterministic interval \(J\) of length \(u\ge2\), let \(K_J\) be the number of labels with different signs at its endpoints. Uniformly for large \(u\),
\[
  \Pr(K_J>t)\le C e^{-ct}\quad(t\ge C u),\qquad
  \Pr\left(\int_J|q|^2>C u\right)\le C e^{-c u}.                          \tag{N4}
\]
Indeed the subset proof of (P3) of [readout.md](readout.md) gives a bound \((Cu)^k k^{2k/u}/k!\le 2^{-k}\) for a possible such set of size \(k\ge C'u\), using \(k^{1-2/u}\ge(C'u)^{1-2/u}\). At each endpoint (P2)'s error is bounded by \(C(1+R)\) outside probability \(C e^{-cR}\) by §6 of [local-law.md](local-law.md), applied to the first Laurent coefficient. Subtraction and the bounded heights give the second estimate with \(R=u\). In particular \(\mathbb E K_J^2\le C u^2\). We have \(\|D_J\|_{L^2(\lambda)}\le C K_J\) since every log kernel has uniformly bounded \(L^2\) on the given compact areas and circles.

There is an exponent \(D>0\) such that for \(b\le|J|\le2b\),
\[
 \mathbb E\left[\sup_{\|r\|_{L^1(J)}\le b^{-D}}
                   \|W(q+r;J)-D_J\|_\lambda\right]\le C\log(2+b).          \tag{N5}
\]
One can take a countable dense set in the supremum, since for fixed length the transfer depends continuously on the integrable field and \(\|T\|\ge e^{-\eta|J|}\) on the probe compact. For a proof use (P1),(P4) on a deterministic mesh of \(O(b)\) points of \(J\), gaps at most one, including the endpoints. For each fixed probe outside a random exceptional set \(E_J\) with \(\mathbb E\lambda(E_J)\le C b^{-8}\), we have simultaneously on mesh intervals \([x,y]\)
\[
 b^{-A}e^{-(g_y-g_x)}
       \le\|T(q;[x,y])\|
       \le b^A e^{-(g_y-g_x)}
\]
with a fixed \(A\), and (P4) with \(C\log b\). To see the lower bound, factor \(T\) as \(E_y\operatorname{diag}(B_\Delta,e^{2iz(y-x)}/B_\Delta)E_x^{-1}\), with \(E\) the normalized matrices in (P1) and \(|B_\Delta|=e^{-(g_y-g_x)}\). Their norms and inverse norms are polynomial by (P1). Use the first diagonal element for a lower bound, both and (P4) for the upper. The fixed-probe probabilities are uniform so Fubini gives the stated exceptional measure. No scalar projection estimate or propagation gap on a short block is needed here.

In the ordered perturbation series on \(J\) retain mesh intervals and use contraction on their short uncovered pieces as in §4 of [readout.md](readout.md). With \(j\) insertions the missing Green increments are bounded above by \(C(j+1)\log b\) by (P4), because the gaps have total length \(O(j+1)\). On dividing by the lower bound the relative norm error is at most \(b^{C'}(\exp(b^{C'}\|r\|_1)-1)\) for some fixed \(C'\). Fix \(D\) large enough to make this smaller than \(1/2\). Thus the log error relative to \(D_J\) is \(O(\log b)\) simultaneously for all these \(r\). On \(E_J\) the absolute integral is bounded by
\[
        C b\,\lambda(E_J)+C K_J\lambda(E_J)^{1/2}
\]
by the deterministic \(0\le W\le\eta |J|\) and the \(L^2\) log estimate. Expectation costs \(O(b^{-3})\) by (N4) and Cauchy–Schwarz. This proves (N5).

For any integrable errors totaling \(\eta_0\ell\) or less in \(L^1\), at most \(\eta_0\ell b^D\) blocks fail the small-error condition. On each such block the change of \(W\) from the exact \(W\) is bounded by \(C b\) deterministically on the probe compact. Sum (N5) on the blocks, using it at zero error also, and telescope \(D_J\). Dividing by \(\ell\) gives
\[
 \ell^{-1}\left\|\sum W(q+r;J_j)-D_{\rm cell}\right\|_\lambda
 \le O_{\Pr}(\log(2+b)/b)+C\eta_0 b^{D+1}.                               \tag{N6}
\]
The random bound is common to all perturbations. With \(\gamma\le1/(D+2)\) and \(\eta_0=O_{\Pr}(\epsilon)\) the last term is \(O_{\Pr}(1/b)\). By §2 of [edges.md](edges.md) the ideal full \(V(q)\) differs from \(D_{\rm cell}\) by \(O_{\Pr}(1)\) in the same norm. This proves (N1) and prepares the comparison for (N3).


## 3. An independent bin prevents arbitrary projection loss

Let \(U_\zeta\) be the normalized transfer on a full bin of width \(h\) with field \(Q(x)+\delta\zeta g((x-x_k)/h)\), where \(\zeta\) is uniform on the unit complex disk. Suppose
\[
          \int_{\rm bin}|Q| + (2\sup_{\rm probes}|z|+\delta) h \le c_*     \tag{N7}
\]
for a sufficiently small fixed constant \(c_*>0\). For any deterministic complex unit columns \(v,w\), uniformly on the probe compact,
\[
 \mathbb E_\zeta[-\log |v^\dagger U_\zeta w|]
                    \le C+\log(1/(\delta h)).                           \tag{N8}
\]
Here and in this part take \(h_0\le1\). This estimate does not require the two vectors to have a typical orientation.

Indeed the \(L^1\) norm of the generator \(iz(I-\sigma_3)+R\) is bounded by \(c_*\). On each subinterval the transfer is within \(C c_*\) of identity in norm by the ordered series. Its derivatives on the full bin in the real and imaginary coordinates of \(\zeta\) are
\[
           \delta h\left(\int_0^1g(u)du\right)(R_1+O(c_*)),
           \qquad
           \delta h\left(\int_0^1g(u)du\right)(R_i+O(c_*)),
\]
respectively, where \(R_a=\left(\begin{smallmatrix}0&a\\-\bar a&0\end{smallmatrix}\right)\). This follows by one differentiated insertion, bounding the subinterval matrices by their proximity to identity. If \(v^\dagger w\) has modulus bounded below by a small fixed constant, the scalar itself stays bounded away from zero for sufficiently small \(c_*\). Otherwise at least one of \(v^\dagger R_1 w,v^\dagger R_i w\) has modulus bounded below by an absolute constant. In fact the sum of their squared moduli is \(2(|v_1|^2|w_2|^2+|v_2|^2|w_1|^2)\), at least 1 when the vectors are orthogonal. Use compactness and continuity. In that coordinate a fixed real projection of the complex scalar has derivative at least \(c\delta h\) throughout the disk. Slicing the disk in this direction gives
\[
            \Pr_\zeta(|v^\dagger U_\zeta w|<t)\le C t/(\delta h).
\]
Integrating the minimum of this estimate and 1 at \(t=e^{-u}\), \(u>0\), proves (N8). The loss is nonnegative by contraction.

## 4. Enough such bins without any assumption of independent blocks

Let \(K=\lfloor\ell/b\rfloor\). First suppose \(b=\epsilon^{-\gamma}\le\ell\). Thus \(\log(1/(\delta h))\le (2p/\gamma)\log b\). At the beginning of each block and at the end of the final block take disjoint search intervals of length \(H=C_0\log b\), looking right except at the last end, where we look left. For large \(b\) they fit without overlap. Regard the law of each \(Z_k\) as a mixture and expose the independent Bernoulli tags indicating its uniform-disk component. These are used only in the proof.

On a search interval with \(\int |q|^2\le C_4 H\) and \(\int |e|\le H\) one has \(\int |q+e|\le(\sqrt{C_4}+1)H\). Choose \(h_0\) so small that for every such interval at least \(H/(3h)\) of its full bins satisfy (N7) with \(Q=q+e\). Indeed there are at least \(H/h-2\) full bins, at most \(2(\sqrt{C_4}+1)H/c_*\) fail the integral limit \(c_*/2\), and \(h_0\) can bound the other term by \(c_*/2\). Here use \(C_4\) from (N4). A search succeeds if it has at least one eligible bin with the uniform tag. In each successful search select the first such bin. Conditional on the field, background error and tags, the selected variables are still independent uniform on the disk. This also holds after revealing **all** nonselected noise values.

Let \(F\) denote the number of failed searches. The number of errors \(\int |e|>H\) is at most \(\epsilon\ell/H\). For all other searches the mean bound for failures by (N4) and the independent tags is \(C e^{-cH}\) per interval, without assuming any independence of fields in the intervals. Thus
\[
              \mathbb E F\le \epsilon\ell/H+C(K+1)b^{-4}                \tag{N9}
\]
for sufficiently large \(C_0\). In particular \(F/(K+1)=O_{\Pr}(1/b)\) for \(\gamma\le 1/2\). The event of no successes has probability tending to zero. This construction permits a nonzero probability of large fields or large noise samples on individual bins, even for a very long cell.

Condition as above. Put \(U_1,\ldots,U_m\) for the selected bin transfers in spatial order. The remaining transfers are deterministic under this conditioning. Denote the prefix before the first bin by \(A_0\), the suffix after the last by \(A_m\), and the intervals between the bins by \(A_1,\ldots,A_{m-1}\). These symbols denote matrices and we write \(|J(A_i)|\) for the lengths. Empty transfers are identities. When \(m\ge1\) the ordinary scalar is exactly
\[
              a(\widehat q)
                 =e_1^\dagger A_m U_m A_{m-1}\cdots A_1 U_1 A_0 e_1 .
\]
For \(1\le i<m\), condition successively on the preceding bins. Let \(w\) be the current unit column just before \(U_i\) and \(v\) a unit right singular vector of \(A_i\) for its largest singular value. Then
\[
        \|A_i\|\,|v^\dagger U_i w|
                 \le\|A_i U_i w\|\le\|A_i\|.
\]
At \(i=m\) use the unit row proportional to \(e_1^\dagger A_m\). The prefix and suffix vector or row norms lie between \(e^{-2\eta|J(A_i)|}\) and 1 by the determinant and contraction. Thus
\[
 \begin{split}
 0\le V(\widehat q)-\sum_{i=1}^{m-1}(-\log\|A_i\|)
    &\le 2\eta(|J(A_0)|+|J(A_m)|)+Z(z),\\
 \mathbb E\left[\int Z(z)\,d\lambda(z)\,\bigg|\,\text{revealed data}\right]
    &\le C m\log(2+b).
 \end{split}
\]
Here \(Z\) is a nonnegative sum of projection losses bounded in conditional mean by (N8). For instance take the actual log losses relative to the displayed operator norms and the final row norm. Apply the bound at each fixed probe then use Tonelli. This avoids any choice of singular vectors simultaneous in the probe. A zero at a fixed probe has conditional probability zero. Isolated zeros as a function of the probe cause no problem for the integrated estimate.

The prefix and suffix have total length \(O(H+b F)\). Deterministically at each probe
\[
 \left|\sum_{i=1}^{m-1}(-\log\|A_i\|)-\sum_{j=1}^K W(\widehat q;J_j)\right|
                           \le C\big((K+1)H+b F\big).
\]
Indeed between consecutive successful **neighboring** searches the interval differs from the corresponding full block only by \(O(H)\) at its ends. Apply (D3), or sandwich both intervals against their common part by the least singular value bound. Non-neighboring successes span at most twice as many blocks as the number of intervening failures. Use \(0\le W\le \eta |J|\) there and for any leftover blocks at the two ends. This proves the inequality, including the possibility \(m=1\).

Integrate, use (N9) and Markov, and divide by \(\ell\). The difference between \(V(\widehat q)\) and the summed block \(W\)'s per length is \(O_{\Pr}(\log(2+b)/b)\). The total \(L^1\) error in (N2) is \(O_{\Pr}(\epsilon\ell)\) by the first absolute moment. Equation (N6) and comparison with the ideal full measurement complete this case of (N3).

Finally, for \(b=\ell<\epsilon^{-\gamma}\), make \(\gamma\) small enough that \(\epsilon\ell\le \ell^{-D_0-1}\), where \(D_0\) is the exponent of the theorem of [readout.md](readout.md) for absolute integrated log error at most \(\ell^{-1}\). Thus its threshold holds with probability tending to one for the entire perturbation of (N2), by the same first moment bound. This gives (N3) also in this case.

## Interpretation

Ordinary transmission multiplies two-component propagators, but measures a single component of the product. In a long record that component can be small because of attenuation on many segments, or because two long segments nearly cancel at one interface. The latter loss, when conditional on independent complex samples at sufficiently many interfaces, costs only a logarithm per interface in the estimate above. In contrast, the positive norm measure on short blocks avoids having to control that loss at all. The same noisy receiver record can be used for both estimates. Both are macroscopic tolerance statements. For a fixed device, the particular filter response, bin width, synchronization, noise model and sample count still matter.

