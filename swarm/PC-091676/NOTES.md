# Programming and reading a dense optical soliton gas

## Result

**Proved for the focusing NLS model.** A centered integral of the two-soliton displacement gives a joint law of poles and complex normings for a prescribed spatial density of states (DOS). We prove that **ordinary scattering of the cut complex field** recovers this density and its kinetic evolution. The main class comprises bounded areal spectra compactly inside the upper half-plane with a uniformly positive gap to saturation, smooth in position on the length scale of the gas. Different velocities can overlap everywhere. No fit to a generated field or recalibration by target is required. One draw produces one full reflectionless field.

**Proved, more generally.** For arbitrary square-integrable launches, even **one scan with a fixed left endpoint** and an upper bound on total intensity force the same macroscopic evolution. The precise hypothesis is convergence of ordinary scalar spectra to the prescribed cumulative DOS on a dense family of nested intervals spanning the target, including the whole record. Neither the construction nor reflectionlessness is an assumption of this second theorem. This gives a way to predict transport from actual launch measurements. Both theorems concern the scalar envelope model. We did not conduct a fiber experiment.

**Proved converse and exception.** Under a [logarithmic bound on pole clustering](inverse.md), the prescribed joint distribution of poles and scaled log normings is also **necessary** for the measured launch pattern. This holds with arbitrary phases. For [arbitrarily close simple poles](singular.md) an exact replacement uses log singular values of multiplication by the normings in small spectral boxes. Both criteria assume that the selected poles account for the leading energy. An [explicit exception](pairs.md) explains why controlling clustering matters for the individual coordinates. For pairs with splitting \(e^{-2\eta Ld}\) and relative phase \(e^{-2\eta Lk}\), the effective positions are \(Y\pm(d-k)_+\) even with equal individual log positions \(Y\). A separate 128-pole certificate gives **128 versus zero** in one central spectral count, with identical poles, identical norming magnitudes and a maximum relative change of normings below \(e^{-384}\). This is sensitivity to scattering data. The two physical launches differ macroscopically.

**Computer-assisted prediction and numerical validation.** Two overlapping three-stream patterns share all global eigenvalues pairwise. Their continuum mean intensities agree pointwise at launch and would agree pointwise again at the chosen propagation distance under free motion, including the velocity spread inside the bands. With collisions they separate. The two contrasts below use mean intensity and a left-right spectral population difference. Both are measured on the fields.

| At slow distance \(T=1/2\) | Intensity \(\mathcal C\) | Population \(\mathcal S\) |
|---|---:|---:|
| Free, proved | 0 | 0 |
| Kinetic, certified enclosure | [.442552, .444125] | [.083153, .083562] |
| Kinetic, numerical quadrature | .443345 | .083358 |
| Direct receiver, 4,096 poles, 256 pairs | .44222 ± .00147 | .08354 ± .00022 |
| Split step from complex samples, 256 poles, 12 pairs, cutoff 14 and 1% launch noise | .43521 ± .01312 | .07970 ± .00418 |

The uncertainties here and below are **one standard error across pairs**. Finite-size and device bias are separate. In particular 1% noise can change individual global eigenvalues. The first direct comparison uses the exact isospectral designs. In a second null test the initial harmonic spectral moments and **the entire free intensity movie** agree. At \(T=1.5\) we certify a central interacting intensity difference in [.2396, .2759] and measure .2665 ± .0078 at 2,048 poles.

**Launch-only forecast, numerical.** Can a measured realization improve on the fixed continuum mean? On 64 pairs at 512 poles, a [single scan](forecast.md) of each input predicts deviations across draws with correlations .922 and .899 for intensity and spectral contrast. Its RMS errors are .02609 and .00453, compared with .06205 and .00993 for the fixed target value. Both forecasts have a negative bias, measured against the propagated traces. A joint refinement extended from 12 to 64 pairs reduced the RMS errors to .02277 and .00370. The forecasts on individual pairs are sensitive to the mesh. The [consistency proof](forecast.md) takes the large-system and grid limits in order.

**Strongest prior results found through 25 December 2026.** [Congy et al., §§5–6](https://arxiv.org/abs/2405.05166v1) already prepare dense Riemann problems. [Congy and El, Appendix D](https://arxiv.org/abs/2605.06306v2) use spectrum-dependent compression in a uniform bound state. The uniform limit below also fixes the orientation of their printed sampling endpoints. The collision law and geometric free coordinate are prior theory. [Doyon, Theorem 4.16](https://arxiv.org/abs/2605.18093v3) proves a microscopic projection result for KdV. [Charnay et al.](https://arxiv.org/abs/2601.21085v2) measure complex optical fields and ballistic correlations. The advance claimed here is the link between **physical prescription, focusing-field spectroscopy and downstream transport**, including a proof through the possible phase cancellations, an input sufficiency theorem and quantitative isospectral null experiments. See [sources.md](sources.md) for the precise comparisons, other scalings of the NLS gas and instrument references. This is a literature assessment, with no claim of exhaustive priority.

### Where to start

* [Main paper](paper/main.pdf) and [source](paper/main.tex) present the two central proofs, design, figures and experiments. [Reproduction guide](README.md) and [one script](reproduce.sh) cover the code, file formats and numerical checks. For an immediate audit of the tables using only NumPy, run `python3 submission/code/quick.py` in the enclosing directory. [Prescribe another profile](prescribe.md) gives a table-based implementation and [example](example.json).
* The initial bet recorded here at **23:42–23:46 EST** was to use the two channel assignments in a Cauchy Gram determinant to derive a compression law, then take the spectral Laplacian of a measured transmission log. The check was to recover the populations from the waves and compare two isospectral gradients with isolated positions and free transport. The [chronological record](worklog.md) preserves those entries, the contrast and prediction recorded before simulations at 23:52, changes of method, interim sample sizes and subsequent checks. The population contrast was added later. The paper now uses a shorter residue proof. A separate propagator argument gives the stronger measurement theorem. The prediction and measurement tests have been kept distinct.

## 1. Launch and target-only prediction

**Proved.** Use
\[
   i q_t+q_{xx}+2|q|^2 q=0,\quad (X,T)=(x,t)/L,\qquad
          z=\xi+i\eta,\quad v(z)=-4\xi.
\]
The target \(f_0(X,z)\) gives number per unit physical \(x\) per spectral area \(dA\). Use compact spatial support and spectral support \(S\Subset\{\eta>0\}\), \(f_0\ge0\) bounded and measurable, \(C^1\) in \(X\) with uniformly bounded derivative. Put
\[
 \begin{split}
   Gg(z)&=\int \log\left|\frac{z-\bar w}{z-w}\right|g(w)\,dA(w),\qquad K g=Gg/\eta,\\
   F_0(X,z)&=\int_{-\infty}^X f_0(U,z)\,dU,\qquad
          m=F_0(\infty),\quad M=\int m\,dA>0,\qquad L=N/M .
 \end{split}
\]
Require \(1-Kf_0\ge c>0\) on \(S\) for all \(X\), the positive scaling regime. Draw \(N\) independent \((U_i,z_i)\) with density \(f_0/M\). Use independent complex \(\zeta_i\) uniform in area on \(1/2<|\zeta_i|<2\). The rule is
\[
 \boxed{\ h_0(X,z)=X-K[F_0(X)-m/2](z),\quad Y_i=h_0(U_i,z_i),
                     \quad b_i=\zeta_i\,e^{2\eta_i L Y_i}.\ }
\]
Use Darboux kernel vectors \((e^{-i(z_i x+2z_i^2t)}, b_i e^{i(z_i x+2z_i^2t)})^{\mathsf t}\). The ratio of the decaying left to right Jost solutions at a pole at launch is \(-b_i\) in this convention. A constant state on a centered interval gives slope \(1-K f_0\) and centered endpoints. For varying populations shifts from both sides enter through the cumulative imbalance. Equal marginals \(m\) allow identical poles, common uniform conditional ranks for \(U_i\), and common \(\zeta_i\).

Let \(H(y,z)=F_0(h_0^{-1}(y,z),z)\), inverting in space at fixed \(z\). Solve
\[
            h=X-K[F-m/2],\qquad F=H(h-vT,z),\qquad f=\partial_X F .
\]
These equations use the requested pattern alone. Green energy gives uniqueness, the maximum principle gives \(h_X=1-K f>0\), and differentiation gives
\[
            f_T+(sf)_X=0,\qquad s=v+s K f-K(sf),\qquad
            \langle |q|^2\rangle=4\int\eta f\,dA .
\]
The intensity identity here is a measured cell limit. See [proof.md §§1–2](proof.md) and [paper §2](paper/main.tex).

## 2. Why actual field measurements work

**Proof outline, with full proofs linked.** For an interval \(I=[LA,LB]\) of length \(\ell\), solve
\[
   \Phi_x=\begin{pmatrix}-iz&q\\-\bar q&iz\end{pmatrix}\Phi,\qquad
            \Phi(LA)=I_2\ \text{(identity)},\qquad
            a_I(z)=e^{iz\ell}\Phi_{11}(LB,z).
\]
The measured poles are the upper-half-plane zeros of \(a_I\), with multiplicity. For any fixed compact probe inside that half-plane, writing \(\delta F=F(B,T)-F(A,T)\), the main proof gives
\[
 \|\log|a_I|+L G\delta F\|_{L^1}
       +\left|\int_I |q|^2 dx-4L\int\eta\,\delta F\,dA\right|
                           =O(\sqrt{N\log(2+N)})
\]
for deterministic bounded slow endpoints and times with \(\ell/\sqrt{N\log(2+N)}\to\infty\), with failure probability below any prescribed inverse power by changing the constants. The log bound also holds in angular mean on fixed circles. Apply \(\Delta\log|a_I|=2\pi\sum\delta_w\) and \(-\Delta G=2\pi\,{\rm Id}\). Divide by \(\ell\) for densities. [Mesoscopic.md](mesoscopic.md) proves convergence in probability down to **every** \(\ell\to\infty,\ell/L\to0\), including the spatial resolution needed for gradients.

1. **Compression.** At a cut, orient each pole into a channel according to which side of the predicted cumulative boundary it lies on. The log of an oriented residue has a linear bare-position term and a signed sum of log displacements. The prediction cancels their means at the boundary. Concentration leaves \(O(\sqrt{N\log N})\) relevant labels. The Cauchy reconstruction bounds the rest and the coefficient giving integrated intensity. See [paper §3](paper/measurement.tex) or [the alternative Gram proof](proof.md).
2. **Phase cancellation.** A bound on a matrix norm would leave a possible exponentially small scalar projection. Delete a relevant pole and condition on all the other data. Reinserting it is a rank-one projection depending on one complex annular variable. The resulting scalar numerator cannot be small on much of that annulus. The two terms in the exact cut transmission have different leading logs, separated by \(2\eta L[h(B,T,z)-h(A,T,z)]\). This selects a term outside a small exceptional set. Analytic log estimates bound the contribution from that set.
3. **Transport without assuming the ensemble.** [Transfer.md](transfer.md) proves the second theorem for arbitrary \(L^2\) fields by working with normalized left and right Jost columns. Their determinant is the conserved full-line transmission. The launch scalar spectra exhaust its intensity budget and determine both initial column logs. The analytic Lax transfer from every rational input cut to a specified event gives a subharmonic maximum of two limiting branches. On the regions where each wins, their Riesz densities force complementary lower bounds on the outgoing populations. Together they saturate the determinant bound. A row version and a minimum principle recover the ordinary scalar projections. This derivation of the kinetic evolution uses no local statistical closure. [Prefix.md](prefix.md) reduces the required measurements to one nested scan. If an exponentially suppressed first component persisted at a dense set of ends, the off-diagonal transfer between sufficiently close ones would be exponentially small on arbitrarily large spectral disks. The log budget then forces the target population to be constant cumulatively between those ends. A column angle argument recovers the unmeasured direction. [Forecast.md](forecast.md) proves consistency in ordered limits of a spectral grid algorithm using this scan. [Fixed-length.md](fixed-length.md) gives an alternative. Slide a single window of any fixed positive **macroscopic** width, with the same energy bound. The proof advances across overlapping measured windows, using the prefix result to bound cancellation. [Two-lengths.md](two-lengths.md) gives a different sufficient launch test at two overlapping mesoscopic lengths and an explicit accuracy hypothesis.

**Why the joint law is identifiable.** Given the measured launch, the scalar and vector log limits are known. If \(Y_i<h_0(U,z_i)-\delta\), the exact ratio of the two decaying columns forces exponential suppression of the left scalar at \(z_i\). [Inverse.md](inverse.md) turns that suppression into a lower bound on the zero measure by subtracting a local Lagrange polynomial. The right scalar gives the complementary bound. A condition on logarithmic row sums controls the interpolation.

For arbitrary clustering, take all poles in a spectral square \(Q\), put \(C_{ij}=i/(z_i-\bar z_j)\), and compute the singular values of \(C^{-1/2}\operatorname{diag}(b_i) C^{1/2}\). Replace the individual \(Y_i\) by \(\log\sigma_j/(2L\Im z_Q)\) at the box center \(z_Q\). [Singular.md](singular.md) proves the necessary and sufficient condition that the resulting joint measure divided by \(L\) approach the pushforward of the target by the centered coordinate. Take large \(L\), then small boxes. Equivalently use a single dyadic grid per list. With \(A>\|m\|_\infty\) take the finest dyadic side \(h\) for which every dyadic square of side \(h^2\) has at most \(ALh^4\) selected poles. Repeated roots use Taylor coefficients of the normings and a differentiated Gram matrix as in [§7](singular.md#7-pole-multiplicities). A single Blaschke factor can lose norm in at most one singular direction in this metric. This gives the zero count bound even when the interpolating polynomial would be ill-conditioned. The cluster test is a characterization in exact arithmetic. The direct prescription at the start avoids the close pairs responsible for exponential sensitivity.

These are statements in the **open** upper half-plane. Counting all roots of a rectangular cut can give a different answer. [Edges.md](edges.md) derives an extra random population of order \(\ell\) within spectral height of order \(1/\ell\), with bounded-in-probability total intensity weight. Two selected cuts have 29 and 118 certified shallow roots. [Delay.md](delay.md) gives a positive alternative measure and a real-frequency count with exact finite sum rules. [Gap.md](gap.md) proves accuracy of integer readout on fixed circles separated from the occupied spectrum. [Taper.md](taper.md) treats window ends.


## 3. Test design, observations and error control

**Proved design.** The three spectral disks have centers \(c_j=(j-1)/2+i\), \(j=0,1,2\), radius \(a=1/5\), and normalized shapes \(3(1-|z-c_j|^2/a^2)_+^2/(\pi a^2)\). Both patterns have independent, offset backgrounds. Add in A and subtract in B a set of three overlapping-stream modulations. Their spatial bumps are centered at \(k-1\), \(k=0,1,2\), with coefficients
\[
                    .066\begin{pmatrix}-1&1&0\\1&0&-1\\0&-1&1\end{pmatrix}_{jk}.
\]
All spatial caps and masses are specified in [paper §4](paper/experiment.tex) and [targets.py](code/targets.py). The local collision correction exceeds .60 in an occupied band, with a certified upper bound .720. Every row, column and diagonal of fixed \(k-j\) sums to zero. These three cancellations preserve, respectively, the global spectrum, the entire launch intensity and the entire freely transported intensity at \(T=1/2\). For the last one, each bump center at fixed offset inside its disk translates to \(k-j\) plus a displacement common to the three disks.

Let \(\Delta\) denote A minus B. For the slow cells left \([-1,0]\) and right \([0,1]\), use
\[
  \mathcal C=\Delta(I_{\rm left}-I_{\rm right}),\qquad
  \mathcal S=\Delta(n_{2,\rm left}-n_{0,\rm right}),
\]
with mean intensity \(I\) and band densities \(n_j\). At launch the continuum values are \(0,-.066\). Both vanish under free transport at the readout plane. The **interaction** bounds at the top of these notes use [a residual proof](certificate/README.md). It tests an integer trial solution of the continuum equation. A dual elliptic bound converts the residual to contrast error even without a contraction estimate. The tighter [integer enclosure](certificate/precise_bounds.txt) takes a signed residual before bounding its magnitude, using the same trial parameters. A [second verifier](shell-cert/README.md) resolves the two-height test described in [hidden.md](hidden.md). These computations use no wavefields.

**Numerical measurements.** For each pair and each plane simulate the multisoliton at physical \(t=LT\) using a small oriented residue system. A separate direct differential-equation solver reads the sampled complex traces, with spacing and probe specifications. If \(m_r\) is the angular mean of \(\log|a_I|\) on a circle of radius \(r\) around \(c_j\), use
\[
      \frac{m_{.29}-m_{.20}}{\ell\log(.29/.20)} .
\]
Jensen's identity gives full weight to zeros in the inner disk, zero to those outside the outer disk and a logarithmic interpolation between them. Also test interior circles, hard counts, different cell sizes, an end taper and a two-dimensional spectral image. Repeat the launch with identical random data and \(Y_i=U_i\), the control that treats each soliton as isolated.

| Poles, 256 pairs each | \(\mathcal C\) downstream | \(\mathcal S\) downstream | Launch RMS | Isolated RMS | Downstream RMS | Free RMS |
|---:|---:|---:|---:|---:|---:|---:|
|128|.42491 ± .00951|.08065 ± .00164|.004788|.03556|.004048|.02150|
|512|.43404 ± .00406|.08167 ± .00069|.001685|.03464|.001241|.02148|
|2,048|.44340 ± .00202|.08329 ± .00034|.000614|.03426|.000580|.02169|
|4,096|.44222 ± .00147|.08354 ± .00022|.000504|.03421|.000379|.02167|

RMS is for **mean densities** in 16 quarter cells in \([-2,2]\), both arms and three bands. Launch and isolated RMS use the requested launch target. Downstream and free RMS compare the propagated corrected fields with kinetic and free predictions. At 4,096 poles the launch contrasts are \(-.00429\pm.00191,-.06635\pm.00022\). The launch intensity difference exceeds two standard errors in magnitude. We keep it. Individual realizations have much larger spread than these errors on the mean. Comparing the A-minus-B output pattern to kinetic minus free after subtracting free, the fitted projections onto that **fixed prediction** give \(.99948\pm.00251\) for bands and \(.99600\pm.00293\) for intensity, with the kinetic prediction normalized to one. No such projection is used in the launch rule.

See [numerics.md](numerics.md), [cells.csv](results/cells.csv), [the field-only demo](code/demo.py) and [optics.md](optics.md). The data include finite-size biases, angular and spatial refinements, changes of pulse and receiver models, paired uncertainties, direct time stepping, tests of sampling fluctuations and records of an earlier noise-seed overlap corrected before the final analysis.

**Independent propagation from samples.** For trial 0 at 512 poles a [separate calculation](optics.md#9-a-512-pole-propagation-from-samples-alone) uses only the complex launch, spacing and distance. On the finest time grid it gives \(.36465294,.080318394\) downstream against the full-line values \(.36466997,.080318359\) for that realization. All 24 hard counts match at every tested resolution. This checks the time evolution and direct receiver independently of the target prediction.

**Computer-assisted checks on finite fields.**

* [Finite pairs](finite-pairs.md) and [large pairs](large-pairs.md) enclose the true intensities and ordinary hard and Jensen counts for archived binary scattering data. The verifier accounts for every pole. It uses the exact cut identities independently of the sampled-field receiver. The latter sees **neither** the pole lists **nor** the sign choices. For example, the first 4,096-pole pair gives \(\mathcal C=.40921314\) to \(10^{-8}\) and hard \(\mathcal S=334/L\). The direct receiver agrees on all 24 hard counts. This is one draw.
* **All 1,024 pairs.** The [full check](large-pairs.md) covers 24,576 central band observations at each of three radii, their Jensen populations and 8,192 central intensities. Every one of the 768 pairs with at least 512 poles has \(\mathcal C>.225,\mathcal S>.0425\) downstream. One 128-pole pair has negative \(\mathcal C\). At 4,096 poles the RMS errors of the sampled receiver against the exact finite contrasts are below \(4.24\cdot10^{-7},1.598\cdot10^{-6}\). The [exact list means](results/comparison.json) are within 1.302 and 1.764 paired standard errors of the entire respective kinetic enclosures, compared with distances of at least 301 and 383 from zero. These are statements about the recorded lists, with no inference of tail probabilities.
* [Trace-only certification](field-only.md) starts solely from the [128-pole sample file](results/receiver_windows.npz) with its step size. With linear interpolation, ball integration and a resolvent estimate certify all 24 hard counts on the two unit cells in each arm at launch and readout. They agree with the ideal-wave proof and withstand any additional pointwise complex error bounded in modulus by \(2^{-10}\). This bound applies at the receiver.
* [Compact controls](compact.md) impose the poles and proportionality constants **exactly** on piecewise linear, finite-duration analog commands by a verified contraction. [Radiation.md](radiation.md) gives a separate excess-energy identity and transfer estimates that enclose the measurements after actual full-line propagation, including the continuous spectrum. The first two 32-pole pairs have opposite signs of \(\mathcal C\). Small samples need not resemble the large-gas limit.
* [Explicit digital commands](digital.md) round the analog controls to binary IQ words. A moving frame and a residue bound for the ratio of two rational matrices certify the local counts through propagation even under specified uniform field errors. The full-line poles can move within individual certified disks. The commands use 24 fractional bits for the first two 32-pole pairs, 28 for 64 poles and 34 for [128 poles](results/digital_128_0.npz). For that last pair both the exact analog and rounded versions have downstream intensity contrast in [.60769, .61019] and the hard population numerator changes from −10 to 11. These are sufficient choices, not minimum precision claims.

## 4. Waveform, precision and noise

The [sample launch archive](results/launch_pair.npz) specifies both arms, \(x_0,dx,t\), ideal reference samples and an 8,192-complex-sample IQ version. The [optical tests](optics.md) include controls, sample rates, periods, delay and gain assumptions. A simple reader can start with `bash submission/reproduce.sh demo` from the enclosing directory. For the continuum enclosures use `bash submission/reproduce.sh continuum` and `bash submission/reproduce.sh precise`. See [README.md](README.md) for dependencies and more expensive tests. The format checker grades only the file structure.

**Proved asymptotic alternatives.** The following options have different goals and hypotheses.

| Goal | Sufficient construction |
|---|---|
| Preserve a specific realization to inverse-power accuracy | [Propagation](propagation.md), [synthesis](synthesis.md) and [readout](readout.md) give polynomial precision bounds and \(O(N\log^2 N)\) complex samples. [Fast synthesis](fast.md) gives an almost linear operation bound from log data. |
| Impose the full discrete scattering data exactly | [Exact drive](exact-drive.md) corrects the parameters used to generate the samples. With ideal real controls choose a strict \(O(\log^2 N)\) bandwidth or compact gating. The continuous spectrum can change. |
| Preserve macroscopic measurements with arbitrary coherent launch error | [Coherent.md](coherent.md) and [rms.md](rms.md) give sufficient rates. RMS \(O(\exp[-(\log\log L)^3])\) suffices. [Transfer.md §7](transfer.md) gives another option with an independent component or a spectral check. |
| Allow preexisting RMS error vanishing at any rate | [One phase](one-phase.md) uses a final small repeating ramp with **one common random index** for both arms. [Pulse shaping](pulse.md) instead uses many small IQ settings before a linear shaper with strict Fourier cutoff growing as slowly as desired. The resulting fields can have slightly different pole lists. |
| Estimate populations with acquisition errors vanishing at any rate | [Noise.md](noise.md) gives block-norm measurements for arbitrary errors or ordinary scalar measurements with an independent noise component. |

**Numerical device scale.** One implementation of the 128-pole cutoff-14 test uses a 100 GHz baseband limit, a 22.75 ns record and about 2,880 km in the scaled model. At 128 poles, cutoff 14 and 5% launch noise, propagation of the complex samples gives \(.41124\pm.02508,.07878\pm.00404\) on 32 pairs. The average relative output field error is about 1.42. Macroscopic population agreement can survive substantial waveform error. A shorter 32-pole 15 GHz trial at 1,470 km is a **visibility** test. IQ filtering and a 20 GHz receiver give \(.2117\pm.0237,.03724\pm.00458\), biased relative to \(.3872\pm.0240,.07187\pm.00430\) for the same 128 unfiltered pairs. Amplitude and phase programming helps. A four-slice test spanning about 320 GHz at 128 poles and 1,470 km gives .38748 ± .02891 and .07824 ± .00488 including 10% launch noise, phase and timing errors, and 5% receiver noise. The differences from ideal settings are uncertain even though both signals remain clearly positive. The proofs with unspecified asymptotic constants do not supply these numerical thresholds.


## 5. Further consequences and scope

**Proved in the indicated supplements.** The two preparation and transport theorems and the null experiments above do not require all of these refinements.

* **Admissibility.** [The endpoint perturbation test](admissibility.md) forces \(G f_X\le\eta\) for stable local scattering limits under its stated precision and energy assumptions. [Wide solitons](wide.md) and [the boundary construction](boundary.md) extend the macroscopic prescription, including distributions accumulating at zero height and a monotone, possibly collapsed position coordinate at saturation. In the general finite-mass measure version there is an added vanishing displacement and a variational cumulative evolution. The smooth velocity, precision and fluctuation statements retain their own hypotheses.
* **Information beyond intensity.** [Hidden populations](hidden.md) explains the second null test. [Matched currents](invisible.md) constructs another pair where even all local harmonic DOS moments and their currents agree initially and the interacting intensity separates at fourth order in time. [Velocity inversion](velocity.md) relates these observables to the NLS hierarchy and recovers the areal density given effective speeds throughout the upper half-plane.
* **Fluctuations.** [Macroscopic](fluctuations.md) and [mesoscopic](mesoscopic.md) Gaussian limits are for actual measured sums. [Second order](second-order.md) identifies the next fluctuations after subtracting the linear prediction from the labels. [Short windows](short-windows.md) gives high-probability bounds. [Balanced designs](balanced.md) suppress sampling fluctuations by a different label law. Their finite rank-adjustment algorithm is a numerical heuristic.
* **Microscopic structure.** The independent launch has a stationary local complex-field limit described by [a conditioned marked Poisson process](local-law.md), [its normalization](normalization.md) and [sampling checks](local-tests.md). [Tracers](tracers.md) locates individual eigenfunctions and gives a fluctuation law. [Phase choices](phases.md) and [programmed peaks](peaks.md) distinguish macroscopic preparation from local waveform statistics. One must specify the microscopic sampling law to make the latter predictions.

## 6. What remains open

The endpoint is met here for the specified NLS model, with theoretical, computer-assisted and numerical results distinguished above. **The main practical uncertainty is whether a real transmitter, link and complex receiver preserve the measured launch pattern and its transport.** Exact analog control assumes real numbers. Finite data certificates concern specified pulses and probes, and a sampled-field measurement outside its calibration or interpolation model has no such guarantee. For coherent launch errors vanishing arbitrarily slowly, removing both the final control and the extra spectral check remains open here. The two-length input criterion does not prove that one sparsely sampled window length suffices.

**Most informative next test.** Replay the two launches with the same pole list and a common optical clock. Record both quadratures immediately after synthesis and at the readout plane, and measure intensity independently. Check the launch spectra against the target before interpreting the output. Compare the two signed contrasts with the target-only numbers and with a forward calculation starting from the transmitted records. A matched low-power run would isolate the linear response. This separates failure of preparation from a discrepancy accumulated in the fiber.

