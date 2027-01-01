# One common setting can protect an entire launch

**Status. Proof.** The RMS error before this last control can tend to zero at an arbitrarily slow rate. It may be coherent, concentrated or chosen by someone who has seen the entire ideal field. Use just **one independent real number** after that error is fixed. The same number works for both arms. It can be as small in order as the specified RMS error, and the control preserves the instantaneous intensity identically.

## 1. Rule

Take the independent annular launch in [proof.md](proof.md), with any target of its strictly subcritical class, on the record \([a,a+l]=[-CL,CL]\) strictly enclosing the desired train in slow units. Before the last control let the actual waveform there be
\[
                p=q_N+e,\qquad \|e\|_2\le\epsilon\sqrt L,
                \qquad 0<\epsilon=\epsilon_L\to0 .
\]
Either deterministic or high-probability bounds suffice. The record is zero outside. Use
\[
       b_0=(1+\log(1/\epsilon))^2,\quad
       m=\max(1,\lfloor l/b_0\rfloor),\qquad b=l/m .
\]
After fixing the waveform, draw \(\theta\) uniformly in \([-\epsilon,\epsilon]\) and send
\[
 \boxed{\quad p_\theta(x)=p(x)\exp\left[-i\theta\left\{\frac{x-a}{b}\right\}\right] .\quad}       \tag{Z1}
\]
Braces mean fractional part. These are physical blocks of length \(b\), unrelated to the downstream observation windows. This is a gentle linear phase variation with identical small resets. The RMS change divided by \(\sqrt L\) is at most \(\epsilon\|p\|_2/\sqrt L=O_{\Pr}(\epsilon)\). The sign of the common slope matters only for the frequency-shift convention below.

**Theorem.** The actual solutions of focusing NLS with input (Z1) satisfy (R3)–(R4) of [transfer.md](transfer.md) in probability. In particular their ordinary window spectra and mean cell intensities converge to the target at launch and to its kinetic evolution at bounded Euler times, uniformly over compact ranges with macroscopic lengths bounded below. This holds jointly for any fixed finite list of arms with a common \(\theta\). The probability estimates are uniform over choices of the initial errors before the extra draw. They do not guarantee success against an error chosen in response to that draw. The perturbed inputs need not share exact poles. For the latter requirement there is the independent [analog command construction](exact-drive.md).

The same theorem holds if the phase is uniform on a real interval of length \(2\delta\) with \(\epsilon^k\le\delta\le1\), any fixed \(k\), with bounded center. To retain the stated \(O_{\Pr}(\epsilon)\) field change take the whole interval within \(O(\epsilon)\) of zero. More generally only \((m-1)(1+\log(1/\delta))=o(L)\) is needed here. With \(\{(x-a)/b\}\) replaced in the exponent by \(-\lfloor(x-a)/b\rfloor\) the same output conclusions hold, without the small field change. This latter form needs only a constant phase per block and permits direct use of piecewise constant commands.

## 2. A finite inequality for arbitrary received or transmitted records

Let \(T_j(z)\) denote the normalized transfer on block \(j=0,\ldots,m-1\) of an arbitrary \(p\), with \(z\) in the upper half-plane. Define
\[
   W_j=-\log\|T_j\|,\qquad V_j=-\log|(T_j)_{11}|.
\]
Thus \(0\le W_j\le V_j\) by dissipativity of the normalized spatial equation. First multiply block \(j\) by the constant phase \(\exp(ij\theta)\). Conjugation of its transfer by \(\operatorname{diag}(1,e^{-ij\theta})\) gives the new transfer. The ordinary scalar transmission on the entire record is consequently
\[
    P_z(e^{i\theta}),\qquad
    P_z(u)= e_1^t T_{m-1} B(u) T_{m-2}\cdots B(u)T_0 e_1,
                         \qquad B(u)=\operatorname{diag}(1,u).
\]
Its degree is at most \(m-1\) and \(P_z(0)=\prod_j(T_j)_{11}\). No independence of the transfers is required. For \(\widetilde V_\theta=-\log|P_z(e^{i\theta})|\), almost everywhere in \(z\),
\[
 \boxed{\quad
 0\le {\mathbb E}_\theta\!\left[\widetilde V_\theta-\sum_j W_j\right]
       \le \sum_j(V_j-W_j)+(m-1)\log(C_0/\delta).
 \quad}                                                               \tag{Z2}
\]
The lower bound holds even before averaging. For the upper bound take \(z\) where the constant coefficient is nonzero, which excludes only a discrete set for these finite records. Factor \(P_z(u)=P_z(0)\prod_\alpha(1-u/\alpha)\). For \(0<t\le1/2\) the subset with \(|1-e^{i\theta}/\alpha|<t\) is empty unless \(2/3<|\alpha|<2\). If nonempty, it lies within chordal distance \(4t\) of \(\alpha/|\alpha|\). Its relative length in the chosen interval is at most \(\min(1,Ct/\delta)\), with a larger constant valid through \(t=1\). Integrate this estimate at \(t=e^{-s}\) for \(s\ge0\). Each root costs at most \(\log(C_0/\delta)\) in expected positive log loss. This gives (Z2). For the whole circle the last term can be omitted by Jensen's formula.

Finally multiplication by the linear carrier \(\exp[-i\theta(x-a)/b]\) gives (Z1) from the constant phases. Factoring out the diagonal matrix with entries \(\exp[\mp i\theta(x-a)/(2b)]\) from a ZS solution moves the spectral parameter to \(z-\theta/(2b)\). The free normalization cancels the first diagonal factor at the right end. Thus the actual negative log is exactly
\[
             V(p_\theta;z)=\widetilde V_\theta(z-\theta/(2b)).         \tag{Z3}
\]
In particular the reset law can be implemented as block phases and a common carrier offset. No approximation of a spatial transfer by a discrete nonlinear Fourier transform is needed.

**A deterministic version of the input test.** For any sequence of square-integrable finite records with the right total intensity in (R2), suppose that, after division by \(L\), the sum of the \(W_j\)'s tends to \(Gm_{\rm spec}\) and the sum of \(V_j-W_j\) tends to zero in local \(L^1\) in the upper half-plane. Here \(m_{\rm spec}\) denotes the prescribed spectral marginal, distinguished from the number \(m\) of blocks. Suppose also that the sum of the \(W_j\)'s on blocks entirely left of each rational slow \(U\) tends after this normalization to \(G F_0(U)\), with the analogous complementary condition on the right. If \(b\to\infty\) and the angle cost in §1 holds, then (R3)–(R4) follow in probability. Indeed, integrate (Z2) on a slightly enlarged compact, use nonnegativity and Markov, then (Z3) and continuity of translations in local \(L^1\) for the limiting potential. Each partial sum of norm losses is a lower bound on the negative log of the column entering at its outer edge, by contractivity on the remaining piece. The operator norm for the reverse normalized transfer is identical, since it is the adjugate of a two by two matrix. The phase conjugations are unitary and the carrier again translates the parameter. Thus both column lower bounds hold, giving (R2) and the claim. This is a single-scale input criterion, using both a norm and an ordinary scalar measurement. For the deterministic criterion take \(b=o(L)\) to cover partial intervals as stated. In §3 we handle large blocks directly as well.


## 3. Why it applies under only the RMS bound

Here is the verification for the launch in §1. It also explains why a dither interval tending to zero is sufficient even when there are many more physical blocks than inverse phase resolution.

Fix a compact region \(D\) of the upper half-plane. Use local area integration there. All estimates hold on a slightly larger compact if needed. The chosen \(b\to\infty\) satisfies \(b\le 2b_0\), so \(\epsilon b^p\to0\) for every fixed \(p\). If \(m\ge2\), \(b\ge b_0\) and the angle cost divided by \(L\) is \(O((1+\log(1/\delta))/b)\), tending to zero when \(\delta\ge\epsilon^k\). For \(m=1\) the angle cost is zero.

**Norm losses.** For blocks of equal length \(b\) in any prefix or suffix of whole blocks, use (N5)–(N6) of [noise.md](noise.md). Their proofs sum uniform estimates per block. With \(D_j^{\rm sign}\) the signed change of the ideal Green sum, one has simultaneously for the permitted errors
\[
 L^{-1}\sum_j\| W_j(p)-D_j^{\rm sign}\|_{L^1(D)}
       \le O_{\Pr}(\log(2+b)/b)+C\epsilon b^{D_0+1}=o_{\Pr}(1) .        \tag{Z4}
\]
Indeed sum the individual good-block bounds in (N5). On the blocks with error \(L^1\) greater than \(b^{-D_0}\), also use (N5) at zero error and bound the change in \(W_j\) by \(C b\). Their number is at most \(C L\epsilon b^{D_0}\) by Cauchy–Schwarz. The power \(D_0\) is fixed and may be increased. This proves (Z4). The signed Green sums telescope. On intervals with positive limiting macroscopic lengths their normalized limits are precisely the corresponding target potentials by [the main proof](proof.md) or (P6) and (R4) on the ideal wave. For intervals of vanishing macroscopic length, (N4) and its endpoint proof give vanishing normalized signed sums, also by comparison with the nonnegative norm losses bounded by \(\eta\) times length in (Z4).

**Scalar versus norm.** We claim
\[
               L^{-1}\sum_j\int_D (V_j(p)-W_j(p))\,dA=o_{\Pr}(1).      \tag{Z5}
\]
For an ideal block the integral divided by \(b\) tends to zero in probability, uniformly for deterministic locations in the record. This follows from (P6) and (N5) with the gap established for all growing lengths in [mesoscopic.md](mesoscopic.md). The same is true simultaneously over errors of \(L^1\) norm at most \(b^{-D_0}\) on that block, increasing \(D_0\) by the theorem of [readout.md](readout.md) with, for example, \(k=1\). Only convergence in probability per block is used. The uniformity follows by applying the result to any candidate sequence of locations and passing to converging slow coordinates.

To sum, the nonnegative log losses of a scalar satisfy the deterministic budget (R5)
\[
                 \int_D V_j(p)\,dA\le C_D\int_{J_j}|p|^2 .
\]
By (N4), \(\int_{J_j}|q_N|^2\le C b\) on a set of blocks with expected exceptional fraction tending to zero. One also needs **total** ideal energy on exceptional blocks to be negligible. For this use the tail proof in (N4). For \(s\ge C b\) the probability of energy greater than \(s\) is \(O(e^{-c s})\), by the changed-count tail and the endpoint estimate there at parameter proportional to \(s\). Thus the expected sum in excess of this cutoff is \(o(L)\). The actual energy on *any* \(o_{\Pr}(m)\) blocks is consequently \(o_{\Pr}(L)\), uniformly, since the errors together have energy at most \(\epsilon^2 L\). For fixed \(\alpha>0\), mark each block on which the ideal or allowed small-error bounds leave an integrated gap above \(\alpha b\). The expected fraction tends to zero by the preceding per-block result, using its common high-probability events. The additional fraction violating the block \(L^1\) threshold is \(O(\epsilon b^{D_0+1})\). Apply the energy observation to the union and then let \(\alpha\downarrow0\). This proves (Z5).

**Completing the column test.** Equation (Z4) and (Z5) give the full-record spectral condition by (Z2)–(Z3), using conditional expectation after \(p\) is fixed. The mass budget is unaffected by the phase and follows by Cauchy–Schwarz and the ideal theorem. For any rational slow cut take the prefix of whole blocks in (Z4) and the remaining subinterval up to the cut, and likewise from the right. If the subinterval has length \(o(L)\), no additional bound beyond contraction is needed. Otherwise, along a subsequence where its length divided by \(L\) has a strictly positive limit, \(b\gtrsim L\), and \(\epsilon\) tends to zero faster than every inverse power of \(L\). Apply (N5) also to this single subinterval. Across each of these pieces the staircase phases leave the norm unchanged exactly, and (Z1) merely shifts its spectral argument by \(-\theta/(2b)\). This proves both lower column bounds in (R2) for all cuts within the record. Outside, one column is free while the other only contracts. By the subsequence argument of [transfer.md](transfer.md) the input conditions imply the theorem. One common angle for several fields follows by adding the nonnegative quantities in (Z2). No independent redraw between arms is required.

## 4. Implementation and limits

* The sign and phase law acts on the **whole** erroneous complex wave. Arbitrary additive errors *after* this operation are outside the theorem. It is also possible to apply the operation digitally to sampled receiver records and use (Z2) as a diagnostic for combining block spectra.
* A uniform mesh with complex constant hold on each bin tending to zero width at **any** rate provides an example of the preceding approximation. Indeed the mean-square sampling error is bounded using \(\int |q_{Nx}|^2=O_{\Pr}(L)\) on the record as in [transfer.md §7](transfer.md#7-errors-at-launch-without-a-prescribed-power-of-length), and the error from bounded-amplitude quadrature rounding is budgeted directly in RMS. Use an integer number of bins in each block, e.g. choose \(\lceil b/h\rceil\) equal bins for mesh target \(h\). Add the same phase increment to the successive groups of commands. For (Z1) also apply a frequency offset \(-\theta/b\) in angular units. This gives an explicit constant-hold design with a continuous final oscillator control.
* The intensity is exactly unchanged, but the reset has a phase jump and no strict finite bandwidth is claimed. Small amplitude or a small integrated high-frequency tail alone would not justify changing a control **after** the randomization. The setting is a common analog random number. A fixed number of discrete possible angles is not covered by the arc estimate. A deterministic setting is possible when the record is known well enough to test the polynomial, as discussed below.


## 5. Finite phase alphabet and a deterministic choice

**Proved.** Replace the continuous common angle by one of \(Q\) equally probable values in the arc of §1 with spacings at least \(c\delta/Q\), for fixed \(c>0\). The theorem still holds whenever \((m-1)/Q\to0\). In particular take \(Q\) of order \(L\), since \(b\to\infty\). This requires \(O(\log(2+L))\) random bits for one phase index. The angle can vary arbitrarily within the middle half of each of \(Q\) equal slots in the arc, including a common setting error chosen after seeing the index. All phases on a given record must still be generated by that one actual angle. Separate errors at the different resets do not obey this condition.

To see this, work first without the carrier, with fixed \(p\). For every \(z\) and each root of \(P_z\), except the null set of invalid constant coefficients, discard a nearest sampled angle. On the rest of the grid the same layer integration applies. Indeed the relative count at distance less than \(t\) in the factor \(|1-e^{i\theta}/\alpha|\), *after* removal of a nearest angle, is at most \(\min(1,Ct/\delta)\) by spacing and the chord bound. More explicitly count points on the short subarc in question, whose number when nonzero is at most \(1+CtQ/\delta\), and remove one in it. Removing additional indices for other roots only decreases the positive losses. Thus on the remaining index-probe pairs the integral of the normalized gap obeys the upper bound of (Z2), integrated and divided by \(L\). To make the choices measurable one may order roots lexicographically with repetitions and break index ties by the smallest index.

The discarded subset in a compact \(D\) times the grid has area times probability at most \(|D|(m-1)/Q\). Uniformly for every sampled angle,
\[
                     \|\widetilde V_\theta\|_{L^2(D)}
                                  \le C_D \|p\|_2^2.                  \tag{Z6}
\]
In fact on an enlarged compact (R5) gives this bound in \(L^1\). For the nonnegative superharmonic log loss a smooth cutoff bounds its Riesz mass on an intermediate compact by the same quantity. On a disk strictly inside, subtract the potential of the mass on the intermediate disk. The log kernel there has uniformly bounded \(L^2\), so the potential has the required bound. The harmonic remainder is bounded on the smaller disk by its \(L^1\) on the intermediate one using the mean-value property. A finite cover proves (Z6). Hence Cauchy–Schwarz on the product bounds the extra integrated cost after division by \(L\) by
\[
                C_D\,\frac{\|p\|_2^2}{L}\sqrt{\frac{m-1}{Q}} .
\]
This estimate and (Z3) prove the theorem. It is uniform over arbitrary choices of one actual angle per index within the allowed subarcs, since they retain the spacing. In particular one can choose a worst-case value for each index up to an arbitrarily small margin in the integrated test. This proves robustness to the common setting error. One can also average over such errors.

For a dyadic implementation take \(\delta=2\pi\,2^{-s}\) with \(\epsilon/2<\delta\le\epsilon\), and \(Q\) the next power of two at or above \(2+L\). Choose the midpoints of \(Q\) equal slots on \([-\delta,\delta]\). With the staircase version the extra phases modulo \(2\pi\) are dyadic in **turns** with denominator at most \(2^s Q\). With polar commands one may round the base amplitude and phase in advance, charging their field errors to \(e\), then add \(j\theta\) to the phase by integer addition modulo a power of two. This specifies a finite alphabet of ideal phase settings of \(O(1+\log L+\log(1/\epsilon))\) bits, not an assertion about the errors in a laboratory phase shifter.

**Deterministic option when \(p\) is known.** Take a fixed compact rectangle \(D\Subset\mathbb H\) surrounding \(S\) with an interior margin. Choose the grid index minimizing
\[
                   \sum_{\rm arms}\int_D\widetilde V_\theta\,dA .
\]
An additive \(o(L)\) error in minimizing is allowed. The sum of \(W_j\)'s is independent of the angle. Thus the selected nonnegative gap on \(D\), summed over the arms and divided by \(L\), tends to zero by the grid-average bound. On a slightly smaller open neighborhood of \(S\), (Z3) gives the desired full-line log. Its Laplacian supplies the full-record zero condition of [transfer.md §7](transfer.md#7-errors-at-launch-without-a-prescribed-power-of-length). The intensity-budget proof there gives the global spectral condition everywhere, and the column proof in §3 here applies unaltered. This option tests only known launch waveforms. The random index method avoids this extra search. Neither construction uses a special output plane.


## 6. A file of commands

**Numerical example.** Use the 24,576-bin trace for each arm in [launch_pair.npz](results/launch_pair.npz). This example treats the fine samples as constant holds, independently of the Fourier reconstruction of [optics.md](optics.md). Use 32 equal groups of 768 bins. The [codes](results/reset.npz) program amplitude `amplitude` times \(2^{-14}\), and phase `phase` divided by \(2^{20}\) in turns, with bin width `dx`. Use the common `angular_carrier` in radians per physical \(x\) for (Z1), or omit for the staircase version. The group increment is \(609/2^{20}\) turns. The chosen index 816 is just for a reproducible example from the 1,024 choices. It is not designated a best or a typical angle.

~~~sh
python3 submission/code/reset.py submission/results/launch_pair.npz .tmp/reset.npz --index 816 --check
~~~

Omitting `--index` draws a fresh uniform index. The [program](code/reset.py) also accepts an archive with just `q` and `dx`, one row of samples per arm. The amplitude-bit argument specifies the binary fractional resolution. For the example the RMS errors from rounding complex values before the phase changes are below .000013 per sample. The optional check compares two evaluations at four spectral points per arm. One uses the analytic constant-bin exponential on the entire staircase trace. The other multiplies the transfer of each unrotated block and builds the coefficient array of \(P_z\). The largest relative difference is below \(1.5\,10^{-13}\) on this numerical stack. These are algebra and convention checks. No finite-\(N\) performance guarantee follows from them.

