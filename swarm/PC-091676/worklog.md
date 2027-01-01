# Mechanism, checkpoints and changes during the run

These entries retain provisional claims, initial sample sizes and plans as recorded. For final statements and results see [NOTES.md](NOTES.md).

## Result and mechanism

**Proved in the accompanying derivation, pending an audit.** A centered, spectrum-dependent compression of the requested positions, followed by independent phase and bounded microscopic position randomization, prepares smooth subcritical areal densities of states. The zeros of the Zakharov–Shabat transmission coefficient of the *cut field* recover the prescribed density. On Euler propagation scales the same measurement converges to the kinetic evolution, as does the corresponding mean intensity. The proof uses a two-channel Cauchy Gram determinant, a random-phase lower bound and a one-pole test for cancellation at the window edges. See [proof.md](proof.md).

**Bet recorded at the start (23:42 EST), updated 23:46.** Derive the shift law by the dominant channel assignments in the Gram determinant. Recover the DOS by a Laplacian of the transmission log. The first plan used a transfer norm. The current plan controls the ordinary scalar coefficient, hence actual window eigenvalues.

**Checkable endpoint.** In addition to the theorem, test finite waveforms for dense, varying, overlapping velocity populations. Use two independent gradients sharing exactly the same eigenvalues and a single rule. Compare launch spectra and propagated spectral redistribution and intensity to target-only predictions, isolated positions and free transport. Check window, precision, sample and ensemble errors and quantify finite waveform and noise requirements. Finite tests in preparation.

### Precommitted contrast (23:52 EST, before field simulations)

**Proved algebraic control.** Use three equal-shape spectral disks, centered at real parts −1/2, 0, 1/2 and imaginary part 1. At T=1/2 their central free displacements are 1, 0, −1. The code in [targets.py](code/targets.py) exchanges three compact spatial bumps on centers −1, 0, 1 in opposite cycles A and B. Both locally at launch and after free streaming the signed bumps cancel in mean intensity, including the dispersion *within* each disk. Each disk has the same integrated population across A and B.

**Numerical target-only prediction.** Define D as the mean intensity on [−1,0] less that on [0,1], and use D(A)−D(B). At T=1/2 the 12 by 40 radial-angular quadrature per patch predicts about **+0.4433**, against exactly zero under free streaming. At launch the same contrast is zero. Use the three disk counts in spatial cells as separate tests and the identical eigenvalue lists pairwise. The law and targets are fixed before testing NLS fields.

### Result update, 00:11 EST

**Proved.** The cut-spectrum and intensity proof is complete, including the scalar projection under annular norming randomness and mesoscopic windows of length much greater than √N log²N. [Fluctuations](fluctuations.md) gives an additional measured-field central limit law for this joint sampling protocol. The main conclusion concerns Euler-scale fNLS fields and weak local spectra in the open upper half-plane.

**Computer-assisted.** The continuum intensity contrast is between 0.436 and 0.450 by the fixed-point arithmetic [residual certificate](certificate/README.md), whose only inputs are integer trial coefficients. The free contrast vanishes identically.

**Numerical, in progress.** Paired samples at 128 and 512 poles yield contrasts 0.425 ± 0.010 and 0.432 ± 0.005 (one standard error). Local readout uses only the sampled field and spectral probe circles, computing tapered-in-spectrum counts via Jensen's identity. A naive local double-precision dressing attempt failed on pointwise comparisons. Production uses a residue solve with a local choice of pole orientation. Larger paired tests, direct time stepping of band-limited and noisy inputs, and checks against untruncated complex ball dressing are in progress.

### Result update, 00:37 EST

**Proved.** [Shorter windows](short-windows.md) uses an empirical convex problem and conditioning at one cut. This improves the sufficient readout scale to length much greater than log⁴N. [The local law](local-law.md) now identifies the whole random complex waveform in a fixed physical window, in distribution. The mechanism is to orient the poles at a global maximum of their channel weight. Removing a prescribed set leaves another maximization with translated inputs. The limiting marks are Poisson, conditioned on all subset flip costs being nonnegative. Reconstruction uses a square-summable residue equation. The rare-peak bound gives moment convergence and the familiar second and fourth moments.

**Proved.** [The flux identity](hidden.md) gives a further null pair. The launches can agree in all local harmonic DOS moments and their free intensity can agree for all space and time, yet nonlinear transport separates them. I will test a finite two-height example and compare short-window statistics from the conditioned law with those of direct waveforms.

**Numerical.** The primary pair now has 128 paired trials at 2,048 poles. The intensity contrast is 0.4459 ± 0.0030. The spectral contrast, the left-going population on [−1,0] less the right-going one on [0,1], differenced between A and B, is 0.08361 ± 0.00049. The residual certificate encloses the latter in [0.0817,0.0850] and the free control is zero. This spectral check was added to the certificate after the first field runs. Error bars denote paired standard errors of the mean.

### Additional numerical prediction, 00:38 EST

For the two-height test I chose T=1.5 from a target-only scan of times 0.1 to 1.5, before simulating those fields. The A minus B intensity on [−.5,.5] is predicted to be about +0.258, exactly zero initially and for all free times. The inner-disk population at height 1, B minus A on the same interval, should be about +0.1733 at launch and +0.0726 at T=1.5. This example is outside the small-radius sign limit used for the existence proof in hidden.md. I will distinguish numerical and certified evidence for finite parameters.

### Result update, 00:52 EST

**Proved.** [All growing windows](mesoscopic.md) derives the ballistic Gaussian law for every diverging mesoscopic length under this launch protocol. [Readout stability](readout.md) shows that an inverse power of the cell length in field L1 at the receiver suffices for polynomially accurate spectral tests with probability approaching one. The exponent is not optimized. [The normalization identity](normalization.md) gives the exact acceptance probability of the local Poisson constraints by a regularized determinant.

**Numerical.** The first 64 pairs at 4,096 poles give a downstream intensity contrast 0.44151 ± 0.00317 and a population contrast 0.08363 ± 0.00041. The launch intensity contrast is −0.00803 ± 0.00373. For a further test of fluctuations and the controls I plan to extend each main size to 256 pairs, keeping all original draws and reporting fresh draws separately. No prediction, statistic or seed sequence is being changed.

### Certified second signal, 00:56 EST

**Computer-assisted.** The [polar residual certificate](shell-cert/README.md) proves an A-minus-B central intensity difference between 0.2396 and 0.2759 at T=1.5 and a B-minus-A inner population difference between 0.0661 and 0.0791. The free intensity contrast vanishes for every time. Every harmonic moment of the local DOS agrees at launch. The certificate also proves a uniform upper bound of 0.859 on launch Kf. The finite example no longer depends on the unknown radius threshold of the small-radius asymptotic sign proof.

### Edge and stability update, 01:18 EST

**Proved.** [The edge law](edges.md) identifies a random extra spectral population concentrating on the real axis in a long rectangular cut. Its count can be extensive, even though the total omitted intensity weight is tight. The law predicts spacings and scaled heights, and gives a diagnostic using only the real-frequency scattering coefficient.

**Computer-assisted.** A separate [ball verification](code/edgecheck.py) certifies 29 and 118 zeros in shallow rectangles for two selected 128- and 512-pole cuts. The real-frequency diagnostic and seeded complex scattering both found these counts. The coarse phase winding missed some roots. The cases were selected for a large predicted effect.

**New checkable aim.** Control errors inserted at the transmitter through Euler times. I will test the idea of a real spectral integral plus finite-pole residues for the linearized problem, with a normalized basis for each residue. The previous polynomial precision result applies only at the receiver.

### Transmitter and computation update, 01:24 EST

**Proved.** The [propagation bound](propagation.md) controls the full linearized operator on the line and arbitrary sufficiently small nonlinear launch errors through bounded Euler times, relative to the very same realization. Polynomially small input errors suffice. The argument uses the two Lax solutions at each pole, one obtained by differentiating in the spectral parameter, and a real-frequency integral. The cancellation at the pole occurs both in the output mode and in its input projection. It gives a sufficient list of order (Nlog^2N) complex samples with logarithmic bit depth and interpolation bandwidth of order (log^2 N). These bounds have unspecified constants. Finite-percent instrument tolerances are being tested numerically.

**Proved.** The [computation bound](synthesis.md) gives a quadratic-work launch algorithm with logarithmic precision at that sample size, given the norming logs and phase data. Its mechanism is that even approximate single-label optimality gives polynomial control of the normalized matrix by a Green potential comparison. Rewriting a forced residue equation as a quotient of two meromorphic matrices then bounds its inverse. Polynomial-work direct measurement is included. Faster practical choices are separate numerical tests.

### Admissibility update, 01:39 EST

**Proved.** The [two-end perturbation test](admissibility.md) shows that \(Gf\le\eta\) is forced by stable local measurement even for general waveforms. It gives an if-and-only-if condition for weak macroscopic preparation with the stated subexponential error tolerance, including the boundary by approximation. The [wide-soliton proof](wide.md) gives direct preparation for bounded smooth strictly subcritical areal spectra reaching the real axis, verifies the uniform \(\eta/2\) profile of Congy and El, and handles the saturated Weyl vertical spectrum with constant dressing positions. A convex phase average and a one-angle projection test suffice. The stronger local fluctuation and polynomial complexity claims retain their separate hypotheses.

**Computer-assisted.** A [finite-pair verifier](code/paircheck.py) checks the actual local cut-spectrum contrasts on the first 128-pole isospectral pair, using the full dressing data for independent verification. A polynomial root-squaring calculation certifies both hard and Jensen disk populations without angular sampling. The first 512-pole pair is being checked too.

### Boundary plan, 01:48 EST

**Planned extension.** For targets that touch saturation, allow a fractional decision for tied dressing positions. I will test a variational definition of transport and a vanishing random displacement to reopen a measurable gap at finite N. The check is recovery on every fixed macroscopic interval, even for singular spectral measures that can trap a region of equal Green potential. The smooth strictly subcritical rule, its predicted contrasts and the ongoing experiments are unchanged.

**Computer-assisted.** The first 512-pole pair passed the independent ball verification of both spectra and intensities.

### Admissible boundary result, 01:51 EST

**Proved.** [Boundary transport](boundary.md) gives an explicit launch and unique cumulative prediction for arbitrary bounded-support joint targets satisfying the Green inequality, allowing singularities and saturation, and proves actual field readout in fixed macroscopic cells. The graph of conditional quantiles treats ties by a strictly convex energy. A vanishing displacement gives a quantitative lower barrier for propagation. For bounded measurable areal data, the original law already works, even with equality. The mass of increments on the contact set then vanishes, and a subharmonic maximum argument recovers the spectrum across any open contact regions. Shorter-scale claims in the other proofs keep their own assumptions.

### Two new tests, 02:00 EST

**Planned.** A linear per-draw prediction is already implicit in the joint CLT. I will test the additional prediction that the random signed difference remaining after this correction has scale \(L^{1/4}\) in integrated intensity or counts. The mechanism is the sampling noise of the \(O(\sqrt L)\) labels exposed by a random shift of the crossing threshold. Conditioning on the leading shift suggests a Gaussian with a random variance. The contrast predictions and target-only test are unchanged.

**Numerical plan.** Use field-only two-dimensional spectral maps, with just complex samples and their spacing in the input. Project away the span of the three original smoothed band shapes, with arbitrary amplitudes in each cell. Compare the remaining pattern with the nonlinear and free predictions. The scripts and windows are fixed before these map tests.

### Real-frequency result, 02:21 EST

**Proved.** [The second fluctuation theorem](second-order.md) gives the \(L^{1/4}\) law for macroscopic measurements with a generally random variance and specifies cross-correlations for the isospectral launch protocol. The numerical comparison of the first correction and its predicted residual using the independent field measurement is underway.

**Proved.** [Real-axis counting](delay.md) gives a local spectral measure with exact finite intensity and Green constraints, and a total population equal to an integral of the smaller eigenvalue of a delay matrix. It avoids the extensive false count of shallow cut eigenvalues, without spectral support input.

**Computer-assisted.** The same two cuts with 29 and 118 certified shallow zeros have real-axis counts in [34.41927,34.42998] and [135.26917,135.27072], against 33 and 134 in the occupied disks. Direct frequency integration on refined field grids lands in both certified intervals.

**Plan.** Test whether the ordinary scalar spectrum remains accurate after arbitrary replacements at the ends of each window with sublinear total length and energy. The proposed mechanism is to approximate each projected endpoint matrix by a meromorphic function with controlled local pole density. A small-value estimate on overlapping disks at geometrically increasing thresholds might then rule out anomalous suppression even for an adaptive end filter.


### Phase and taper result, 02:27 EST

**Proved.** [End robustness](taper.md) gives an \(O_{\Pr}(1+H)\) error in integrated ordinary scalar spectral tests for arbitrary end additions of energy at most \(H=o(\ell)\) and length \(O(\ell)\). [Arbitrary phases](phases.md) extends the measurement theorem to every choice of the norming phases, even after seeing the random positions and spectra. In fact all log moduli may be rounded to integers without losing either fluctuation law. For errors \(D_N=o(\ell)\) in log moduli the integrated error bound is \(O_{\Pr}(1+D_N+H)\). This is a statement about prescribed discrete data and long-window observables. It does not identify all the short-window ensembles.

**Numerical.** In both the 512- and 2,048-pole 2D map tests the within-band shape change, after projection off all three unperturbed band shapes, was closer to the kinetic than to the free prediction in each of 64 paired draws. The 2,048-pole projection onto kinetic minus free had mean 0.977 and paired SE 0.013 on a scale where kinetic is 1 and free is 0.


### Peak law, 02:34 EST

**Proved.** [Peak control](peaks.md) gives the sharp maximum under a displacement budget \(\pm r\) on each dressing position. For \(1\ll r\ll L\), with the list of eigenvalues fixed after sampling, the maximum amplitude at a chosen event divided by \(r\) converges to \(4\int\eta f/(1-K f)\,dA\). A partial synchronized collision can make the fourth moment diverge on a prescribed time slice while leaving the hydrodynamic limits and leading fluctuations of measured spectra and integrated intensity intact.

**Planned optical test.** Use the phase and bounded log freedom to minimize the fraction of launch power outside the 15 GHz passband of the 32-pole pilot, with a common budget of 3 in log magnitudes and unrestricted phases. Compare to phase-only optimization and to the original launch. The optimization has no downstream, paired-contrast or local-spectrum objective. Assess 9-bit IQ commands, 1% band noise, ideal propagation and illustrative 2% and 8% transient losses, and a sampled real heterodyne receiver. The existing pilot and all of its controls are unchanged. The smaller device example concerns tolerances and signal visibility. The main growing-window transport experiments use the full larger sizes.


### Finite checks and uncertainty, 02:49 EST

**Computer-assisted.** [Large-pair check](large-pairs.md) encloses the exact finite counts, Jensen densities, intensities and field endpoints in the first 512-, 2,048- and 4,096-pole central tests. The first 4,096-pole downstream contrast is 0.40921314 within \(10^{-8}\), with a spectral difference 334 in unnormalized hard counts. The [peak check](peaks.md) on the 512-pole field has all six hard launch counts unchanged. A single downstream count changed by one.

**Numerical.** An independent direct instrument reading only the 12 saved complex waveforms and their step sizes reproduces all 72 main integer readings, including at half angular resolution. The largest discrepancy from any of these certified Jensen densities at production settings was \(1.71\cdot10^{-5}\) rounded up.

**Planned extension.** Try to certify all central cells in the complete 256-pair ensembles at all four sizes. The first three pairs of each have passed an integer acceleration of the large-pair check. Report any failures. This isolates the combined error of synthesis and measurement from the ensemble uncertainties.


### Computation update, 02:53 EST

**Proved.** [Near-linear synthesis](fast.md) now gives \(O((N+n_{\rm samp})\log^3 N)\) operations at logarithmic precision. The estimate (F1) uses sign inequalities only on the changed labels to control the untested ones. This allows recursively grouped updates of both phases and magnitudes by logarithmic multipoles. The finite experiments continue to use a simpler algorithm.


### Hard counts in gaps, 02:58 EST

**Proved.** [Two nearby circles](gap.md) read the integer hard count inside a contour at positive distance from the input support, for every growing length with probability tending to one. It takes \(O(\log^2(2+\ell))\) angular samples. The projection proof excludes a zero anywhere on a shrinking annulus in the gap. A block Taylor solver gives \(O(\ell\log^5N)\) operations at logarithmic precision for the continuous measurement. Inverse-power perturbations in receiver \(L^1\) preserve even the exact integer count.

**Numerical.** At 16 angles per circle, two-circle rounding at both tested spacings reproduced all 72 first-pair certified counts from the fields. Phase winding with 32 angles missed them all. Both methods work at sufficiently high resolution.


### Receiver noise, 03:03 EST

**Proved.** [Noise tolerance for density measurements](noise.md) allows receiver errors tending to zero at **any rate** relative to growing cell length. For arbitrary errors with vanishing average absolute size, use the positive transfer-norm measure summed over blocks. For ordinary full-cell scalar scattering allow these errors plus independent complex noise in short sampling bins. This includes complex Gaussian noise, with a lower bound on noise scale relative to the background error parameter. The proof controls projection loss between blocks by exposing only one noise variable per successful interface search. The conclusions apply to hard disk counts per length in gaps as well as to smooth and two-circle densities. They do not extend a specified device tolerance to launch errors.


### A stronger hidden pair, 03:09 EST

**Proved.** [Harmonic densities and currents](invisible.md) constructs two different spatial DOS with the same integrated spectrum, all harmonic moments and all harmonic kinetic currents equal at every initial position, and exactly the same entire free intensity movie. Their local fourth moments also agree initially. The interacting intensity difference first appears at order \(T^4\) and is nonzero on an open interval. The mechanism is the freedom to change the conductivity \(u^2\) in \(\nabla\cdot(u^2\nabla s)=0\) with fixed exterior data and a constraint fixing the vertical first moment. The dense regime is reached by analytic continuation of a nondegeneracy test. This is an additional existence result, separate from the two certified experimental designs.


### What a tracer can distinguish, 03:15 EST

**Proved.** [Velocity and the hierarchy](velocity.md) derives the whole polynomial trace hierarchy and its physical currents as local means in this ensemble. The hidden pair of [invisible.md](invisible.md) agrees even on every tracer speed outside its deformed region. On the whole upper half-plane the speed has no critical point and determines the areal DOS uniquely by a differential inversion. This is an exact identifiability statement.


### Positions and fluctuations, 03:25 EST

**Proved.** [Tracer positions](tracers.md) derived from the decaying eigenfunctions of the complete field follow the target characteristics, simultaneously for all poles on compact Euler times. A prescribed extra pole can be localized at a physical point including at an interior spectral location by balancing the norms of the two background columns. Its position has a diffusive limit in finite-dimensional distributions for every diverging sub-Euler time, with the squared dressed shift and relative-speed variance of quasiparticle diffusion in this ensemble. The position convention can use a mean, a quantile or a maximum of the bound-state density. This last result needs a full-line field observable. It does not identify separate solitons in a noisy intensity recording.


### Finite tracer test, 03:29 EST

**Numerical prediction before the ensemble summary.** I fixed an extra pole at \(i\) in a symmetric three-disk plateau, with zero predicted drift. Equation (Tg3) predicts a displacement variance per unit time about 1.028, compared to about 0.781 using uncorrected velocities, shifts and free space, or 4.28 omitting dressing of the Green function only. Use 512 independent background draws at each of \(N=512,1024\), observing the mean position of the normalized bound-state density. The main statistic is the average of the two squared positions at \(\pm N/8\) relative to the nominal origin, divided by \(N/8\). Also report half-times and increment statistics. The sizes and grids were chosen after testing field readout on example 0 of each size, which will be included. At coarse resolution the fourth-order receiver sometimes selected a distant false match. The new receiver uses local polynomial interpolation and a Taylor integration. Keep all comparisons to the dressing formula, including failures, without selecting trials.


### A second launch protocol, 03:36 EST

**Proposed.** Select a common list of labels across a finite number of observation times and profiles. Balance projected masses in products of spectral rectangles and characteristic-position intervals. Use the original compression and the resulting discrepancy estimate as a deterministic margin bound in the projection proof. The goal is an integrated DOS and intensity error growing only as powers of logarithms, simultaneously at every cut on the chosen planes. This changes microscopic sampling, so I will keep its conclusions separate from the stationary law of the independent protocol.

### Balanced launch and tracer results, 03:39 EST

**Proved.** [Balanced launch](balanced.md) uses common-label rounding in projections of the joint distribution onto \((\Re z,\Im z,X(T))\) at a fixed list of times. The integrated intensity and scalar log transmission errors are \(O(\log^7(2+N))\) for every cut on these planes, uniform in all phases, including across distinct profiles sharing a pole list. No claim that the logarithmic power is necessary. This result does not require a synthesis iteration using measured outputs.

**Numerical.** [Tracer measurements](tracers.md) give rates \(1.026\pm0.050\) and \(1.092\pm0.053\) against the predicted 1.028 and uncorrected 0.781. Over the 5,120 production measurements the highest-order position readout agreed with the comparison formula to within \(6.81\,10^{-7}\). The initial fourth-order readout missed by more than one unit on 12 observations.


### Finite balancing test, 03:41 EST

**Plan before any fields of this test.** Compare a scrambled Sobol sample on joint pole and position quantiles with a local adjustment of the conditional position ranks. Balance all three bands and their first spectral moments at quarter-unit steps on \([-1,1]\), for both A and B at \(T=0,1/2\). Keep \(T=1/4\) in reserve. Use the same poles and microscopic factors on both sides of the comparison. Restrict rank changes to the same one of about \(\sqrt{N}\) equal intervals. Report RMS cell errors and the original downstream contrasts, compared also to the independent draws already being computed. This is a practical test of the balancing principle. Its finite adjustment algorithm has no a priori guarantee of (B2).


### A possible route to tolerance at launch, 04:04 EST

**Plan.** The Lax propagator from an initial location to a downstream location is an analytic matrix. Its limiting log norm as a function of the spectral parameter must be subharmonic. I will try to recover the two downstream half-line spectral potentials just from this condition at every launch cut. On the sets where one channel dominates it should give a one-sided bound on a local spectral measure. The desired endpoint of this extension is transport from measured input transmissions even if there is radiation, allowing launch errors that vanish arbitrarily slowly after adding small independent transmitter noise. This would concern leading densities even when the perturbed complex field itself is far from the original field.


### Transport from local spectra, 04:12 EST

**Proved.** [An input theorem](transfer.md) makes the prediction independent of the synthesis method. It suffices for any family of square-integrable fNLS fields to match the smooth admissible launch DOS in ordinary cut spectra on rational macroscopic intervals, and to match the total intensity budget. The measured spectra and intensity then match kinetic transport at bounded Euler times, even allowing radiation and deterministic data. An analytic Lax transfer provides complementary lower bounds on the two column populations. The determinant and the total intensity force equality. A positive supersolution argument rules out scalar projection loss.

**Proved.** A finite record of the prescribed random launch can have arbitrary preparation errors vanishing in relative RMS at **any rate**, followed by independent noise in short bins as in §7. The actual scalar cut spectra and mean intensity after NLS evolution converge on fixed macroscopic intervals. No stochastic assumption on the propagation is used. The independent component can be dropped if the measured full-record spectrum has the stated limit. This controls leading observables without requiring the actual output to resemble the pristine field.


### Unconditioned transmitter test, 04:17 EST

**Plan.** Try to dispense with the independent noise and full-record calibration when the worst error on each unit of the train is small. A log-norm estimate on short blocks may multiply up to the full train if the set of spectral probes with possible cancellations has small enough area at each doubling. My target is to allow any inverse power of length in the local error, with no minimum power depending on the target. This would apply to deliberate coherent errors as well.


### Coherent source errors, 04:21 EST

**Proved.** [Coherent errors](coherent.md) supplies the unconditioned transmitter result, including all adversarial errors with vanishing relative field energy norm and local \(L^1\) on each physical unit at most \(\exp[-\log L/\sqrt{\log\log L}]\). Thus any fixed positive inverse power in local RMS suffices. The doubling proof uses an additive positive reference from changes of maximizing signs, an energy bound for the overshoot on all subintervals of a short block, and the avalanche principle with exceptional probes controlled by subharmonicity. It verifies the full-record spectrum in the analytic transfer proof. The slow asymptotic bound gives no particular finite hardware constant.


### Concentrated coherent errors, 04:41 EST

**Proof in preparation.** I found a route to an RMS-only error condition, even for errors concentrated on a sparse set. I am testing the explicit sufficient rate \(\exp[-(\log\log L)^3]\). A nonnegative deficit measures lost growth relative to an additive reference. Its mean over a disk is controlled by its center value plus a smooth variation term. In a small square the severe tail costs an exponentially small multiple of the integrated deficit, if one point in a neighbor is good. Connecting the squares to a high-frequency starting region should make the join estimates work even when some small blocks are completely corrupted.


### Concentrated errors resolved, 04:44 EST

**Proved.** [RMS errors](rms.md) gives the launch theorem under a global RMS perturbation \(O(\exp[-(\log\log L)^3])\), even adaptive and concentrated, followed by the unperturbed NLS evolution. A chain of spectral squares lets the integrated growth error of one join comparison enter the next with a very small coefficient, while errors inherited from the central shorter join retain the factor \(1/2\). All summations are over spatial starts, with padding at the end. This is an asymptotic guarantee on spectra and intensity, without a device constant.


### Fewer measurements, 04:46 EST

**Plan.** Replace all rational macroscopic input windows in the deterministic theorem by two overlapping lengths at a single mesoscopic scale, with polynomially accurate data. The scalar determinant identity gives a recurrence in the two spatial endpoints. The challenge is to bound the spectral area where division by a near-zero invalidates the logarithmic form.


### Two lengths resolved, 04:49 EST

**Proved.** [Two window lengths](two-lengths.md) proves that a finite arbitrary transmitted record can be tested at stride \(b=L^\alpha,\ 0<\alpha<1\), using just \(kb,(k+1)b\) with \(k\ge8/c\) for gap \(1-Kf_0\ge c\). Average error in bounded-Lipschitz distance around the occupied spectrum must be \(O(L^{-p})\) for **any** \(p>0\) and the intensity budget must hold from above at such a rate. Then all the macroscopic spectra and intensities evolve as predicted. A two by two minor identity and a uniform mean oscillation estimate suffice. A first difference in log transmission prevents amplification at each scale. This test differs from checking a finite set of coarse bins.


### Finite isospectral commands, 05:06 EST

**Plan.** Improve the practical preparation theorem by imposing the individual eigenvalues and proportionality constants *exactly* on a finite analog command. Prove polynomial stability of the true discrete data in the field by measuring the root and the ratio consistently on each sample. Optimize neither a downstream objective nor any target statistics. Apply a small correction to the spectral parameters before sampling the waveform and show the resulting fixed-point iteration converges. The original uncorrected numerical tests and bandwidth limitations remain in force.


### Exact-drive proof and excess-energy route, 05:16 EST

**Proved.** [Exact analog commands](exact-drive.md) obtains the discrete list and log normings with polynomial conditioning for the physical perturbation problem and a small contraction before finite interpolation. Real controls impose both exactly. There is a different hazard in evaluating the norming coefficient off its eigenvalue. Fixed-point details use the proportionality in (2).

**Check in progress.** For a concrete compact piecewise linear interpolant impose the full discrete data by a ball-verified correction, and check downstream populations using the small excess-energy budget. Include size 32 trial 0 (the first pilot, which has a **negative** finite contrast), then try size 64 trial 0 and size 32 trial 1 as further checks, subject to verification cost. These are checks on individual fields. The ensemble inference continues to use the fixed 256 trials per size. The analytic mechanism is an identity for the real-frequency squared distance of two matrices of decaying columns with matched discrete data. It gives uniform bounds on propagation errors using excess mass alone.


### Finite checks and one phase setting, 05:48 EST

**Computer-assisted.** The trace-only proof now independently certifies all 24 counts for linear interpolation of the sampled 128-pole example and the exact wave. A separate resolvent proof checks coherent receiver errors. The compact transmitter proofs passed on the two 32-pole pairs and the first 64-pole pair. The 128-pole verification is in progress. The final 256 pairs at 4096 have downstream intensity and population contrasts of .44222 ± .00147 and .08354 ± .00022, by direct field readout.

**New mechanism.** For arbitrary vanishing coherent RMS error, apply a small repeating linear phase ramp with a single random reset angle to the entire prepared record. After a common carrier shift the transmission is a polynomial in that phase, with the product of the individual block transmissions as a coefficient. A short-arc log inequality should then reduce the no-rate transport problem to short-block stability. This would require just one post-error control for the pair, even if the error was designed to cause cancellation. I will check the precise tolerance, implementation and distinction from undithered deterministic errors.


### Common control update, 06:01 EST

**Proved.** [One phase](one-phase.md) gives the RMS result, including a finite alphabet of order \(L\) for the **single common phase index**, chosen after the initial error. A polynomial in its exponential has the blockwise transmission product as constant term. Discard the nearest angle per root and use a local squared-log bound for the discarded set. There is also a deterministic option for a fully known waveform. The noise theorem has no assertion for arbitrary errors after this final operation. [Reset codes](results/reset.npz) implement a numerical example.


### Strict bandwidth update, 06:10 EST

**Proved.** The [pulse theorem](pulse.md) permits a strict Fourier cutoff tending to infinity arbitrarily slowly, together with a preexisting RMS error tending to zero arbitrarily slowly, by adding small independent IQ settings at the input to the pulse shaper. Full tails are included. At a cut maximizing the product of two partial transfer norms a dither derivative detects any severe projection loss. The maximum itself bounds the influence of all the pulse tails. Splitting and rejoining at doubling lengths makes the total logarithmic loss subextensive. This is a different implementation from the common phase and from the exact isospectral commands.


## 06:52 EST, fixed anchor and an additional numerical test

**Proved in [prefix.md](prefix.md).** I found that one nested family from a fixed anchor and the total energy upper bound determine the input columns. The key is the analytic consequence of persistent exponential suppression of one component at a dense set of endpoints. My first thought was to measure all prefix energies as well. The compact family of harmonic excesses and the two-column angle remove that requirement.

**Further test proposed now.** Use a streaming scalar launch scan to predict the two downstream contrasts of *individual pairs*. Do not pass pole or target data to the forecast. Use piecewise bilinear spectral tests of the log, monotone projection, disjoint circular self-averages of the Green function and the kinetic implicit coordinate. Test on a consecutive prefix of the 512-pole ensemble, aiming for the first 64 pairs. Compare with separately measured unit-cell charges at the output, a free forecast of the same inputs and the fixed continuum limit. Measure relative RMS forecast error and correlation, including grid sensitivity. This exploratory test follows the target-only experiments and will be reported as such. The proof of (Y1) does not justify any particular finite-mesh estimator.


## 07:08 EST, scan refinement

The 64 launch-only forecasts at 512 poles give correlations .922 and .899. On 12 grid checks the changes are most sensitive to the spectral mesh and the spacing of spatial cuts. I will extend the joint refinement to all 64 to measure this effect and report both grids. The original scan remains the main analysis. This follow-up decision uses the pilot refinements.


### 07:19 EST, inverse characterization

New checkable question after the scan theorem. When selected global poles carry the full leading energy and have controlled logarithmic clustering, does a successful scan *force* the proposed limiting joint law of poles and log magnitudes? I am testing exponential interpolation at a group of marked poles to turn a small component into actual scalar zero mass. For the reverse implication the idea is to divide the two bounded Jost columns by the predicted Blaschke factors and deal with the small number of exceptional poles by multiplying through by their product. This would also allow fully deterministic phases and radiating data.


### 07:22 EST, singular pairs

The interpolation and two-column proof is in inverse.md. I am now testing its sharpness on pole pairs of splitting \(\exp(-2\eta L d)\), equal real log positions, and relative phase \(\exp(-2\eta L k)\). The proposed effective positions separate by \(2(d-k)_+\). The check is convergence of ordinary scalar spectra and intensity, including an example with a central interval containing the entire limiting energy in one case and zero in the other. This concerns ideal exact waves outside the sampling assumptions of the main launch theorem.


### 07:32 EST, removing the clustering assumption

The close-pair test suggests replacing individual log absolute values by log singular values of multiplication by the norming constants on a small spectral box, in the inverse Cauchy Gram norm. My next check is whether this gives a necessary and sufficient prescription even for arbitrarily close distinct simple poles. A Blaschke factor loses only one singular direction. This may bound the number of apparent local crossings by the Riesz mass even when no individual Lagrange bound is available.


### 07:39 EST, final results

The inverse tests are proved in [inverse.md](inverse.md), [pairs.md](pairs.md) and [singular.md](singular.md). The last one allows arbitrary spectral clustering. It uses multiplication on the inverse Cauchy Gram space. A count at the finer scale \(h^2\) suffices to select a single width \(h\). Taylor coefficients allow repeated poles. The 128-pole doublet example passed after replacing subtraction of nearly parallel vectors by propagation of their determinant. Both four-slice resolutions and all six large time-stepping runs finished. The 26-page paper and the guide contain the final figures and checks. The main conclusion applies to scalar focusing NLS, with hardware tolerances a separate numerical study.

