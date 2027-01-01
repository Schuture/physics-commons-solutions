# From a joint scattering law to finite transmitter commands

**Scope.** The optical results here are **numerical predictions** in a specified scalar fiber model. The nominal isospectrality is exact for the two unmodified reflectionless fields, including after changes of the logarithmic norming constants. A truncated, filtered, quantized or noisy waveform is a different initial condition. We measure deviations and give practical signal tests. The [propagation theorem](propagation.md) and [receiver estimates](noise.md) are asymptotic sufficient conditions. They do not give percent tolerances for these devices.

## 1. Scale and sample file

**Proved conversion in the model.** With pulse time \(u\) in ps and distance \(Z\) in km, take
\[
 i A_Z+{|\beta_2|\over2} A_{uu}+\gamma |A|^2 A=0,\qquad
 A=\sqrt{P_*}\,q,\quad u=\tau x,\quad Z=2t/(\gamma P_*),
 \qquad \tau^2={|\beta_2|\over\gamma P_*}.
\]
Substitution gives the paper's equation. Use the scales \(|\beta_2|=22\ {\rm ps}^2/{\rm km},\ \gamma=1.3\ {\rm W}^{-1}{\rm km}^{-1}\) in [Charnay et al.](https://arxiv.org/abs/2601.21085v2), Eq. (2) and supplement. Here the reference power \(P_*\) is a unit. Multiply it by \(|q|^2\) for instantaneous power. Set a baseband limit \(|k|\le K_b\), with \(k\) the Fourier **angular** frequency conjugate to \(x\). At one-sided bandwidth \(B\) in GHz,
\[
 \tau={1000 K_b\over 2\pi B}\ {\rm ps},\quad
 Z_f={L\over\gamma P_*}\ {\rm km},\quad
 P_{\rm rec}=8L\tau\ {\rm ps},\quad L=N/1.003 .
\]
The propagation distance here is to \(T=.5\). \(P_{\rm rec}\) denotes duration of one replay period.

**Explicit 128-pole pair.** [launch_pair.npz](results/launch_pair.npz) gives the common `poles,zet`, profile-dependent `dressing_positions_A,B` in physical \(x\) units, and the actual fields `q0_A,B` and `qT_A,B`. The suffix notation here means e.g. `q0_A` and `q0_B`. The latter observations are outputs for comparison. Program the two complex arrays `IQ_A` and `IQ_B` separately. Each has 8,192 samples \(y_j\) from the \(K_b=14\) Fourier projection, starting at \(x_0=-4L\), spacing `dx_IQ` \(=1/(8\cdot1.003)\). Use real and imaginary parts as the two quadratures. A precise reconstruction between samples is
\[
 A(u,0)=\sqrt{P_*}\sum_{|2\pi r/(8L)|\le14}
          {\operatorname{DFT}(y)_r\over8192}
          \exp\big(2\pi i r (u/\tau-x_0)/(8L)\big).
\]
The DFT is unnormalized with a negative sign. There is no aliasing in this decimation of the projected discrete signal because \(14<\pi/\mathrm{dx}_{IQ}\). An overall time shift to start the record at zero is immaterial if applied to the windows too. This file specifies a finite waveform even without the synthesis software. The `q0` grids are three times finer. Example arithmetic for this record length at different cutoffs follows. Other cutoffs use their own projection from `q0`.

| \(K_b\) | \(B\), GHz | \(\tau\), ps | \(P_*\), mW | period, ns | IQ per channel, GSa/s | \(Z_f\), km |
|---:|---:|---:|---:|---:|---:|---:|
|6|15|63.66|4.176|65.00|126.0|23,510|
|10|15|106.10|1.503|108.32|75.6|65,305|
|14|15|148.54|.767|151.65|54.0|128,000|
|10|100|15.92|66.81|16.25|504.2|1,469|
|14|100|22.28|34.09|22.75|360.1|2,880|

The stated rate is one concrete sample grid. For ideal trigonometric interpolation a rate strictly above \(2B\) per channel suffices with an appropriate integer sample count. The very long lengths at 15 GHz are a serious obstacle. For example, stretching the 128-pole record to fit that bandwidth at cutoff 14 would require maintaining the assumed dynamics over about 128,000 km. We also give a shorter pilot and a higher-bandwidth multi-channel design below. The bandwidth model and the assumed flat calibration must be checked with an actual modulator. [Fache, §4.3.1](https://pepite-depot.univ-lille.fr/LIBRE/EDSMRE/2025/2025ULILR030.pdf#page=186) demonstrates synchronized amplitude and phase drive on a test pulse. This does not guarantee faithful complex-field synthesis for these records.

## 2. Independent evolution and tolerance definitions

**Numerical.** [transmit.py](code/transmit.py) passes just a sampled array, its spacing, final distance, step count and method order to the independent [periodic split-step solver](code/propagate.cpp). It uses no poles or norming data. Each symmetric second-order substep applies the local phase \(e^{2i|q|^2\Delta t/2}\), Fourier dispersion \(e^{-ik^2\Delta t}\), and another half local step, merging adjacent kicks. The standard fourth-order symmetric triple composition uses the same coefficients as in the [receiver](numerics.md). No additional filtering during evolution. All reported signal tests are on reconstructed fields with the ordinary scattering measurement or direct intensities. The separate dressed fields are used to measure errors after propagation. They are evaluated analytically in time up to numerical synthesis error.

* Standard record covers \([-4L,4L)\) with \(8N d\) samples and \(\Delta x=1/(1.003d)\), \(d=16\). Standard propagation uses \(512N\) fourth-order steps, \(\Delta t=1/(1024\cdot1.003)\). The main sweep uses 32 pairs at \(N=128\), plus 12 pairs at \(N=256\) on two settings. An unfiltered simulation, called ideal in the arrays, samples the exact input directly.
* The remaining launches use the discrete projection onto \(|k|\le K_b\) for \(K_b=6,10,14\) and two tests add noise at \(K_b=14\). Draw independent real and imaginary standard Gaussians per retained Fourier mode, scale the vector to a fixed fraction \(\epsilon\) of the projected field's Euclidean norm, and add. By Parseval the noise/signal ratio in field RMS is \(\epsilon\), and \(\epsilon=.01,.05,.10\) give 40, 26.02, 20 dB in power. These are per-period, band-limited errors. Their distribution is uniform on a sphere after conditioning on norm. Errors share directions across noise levels and grids within each trial. They differ across arms and across independent pairs.
* We identified a seed overlap at lag two between the two arms in the preliminary noise runs. We reran noisy B with a separate seed range and used it in every final estimate. The files `tx_legacy_*` and the `legacy` section of the summary retain the comparison to the initial means. The code checks unchanged clean cases and unchanged A inputs. The receiver-only calculation also uses disjoint ranges. The pilot and multi-channel designs have separate schedules.
* Readout uses 64 angles and the same centers and outer Jensen pairs as the main calculation. Read the 16 central quarter cells, four central unit cells, and the full period closed by repeating its left endpoint. Contrast shifts always use the **same pair** as reference. Standard errors use independent pairs. Diagnostics include RMS error in the complex wave itself, conservation, peaks, quarter-cell errors, and changes of the whole-period readings in units of counts. Whole-period Jensen tests cannot establish that two noisy fields have identical eigenvalues.
* The matched tests on six 128-pole pairs double the step count, then also change to \(d=20\). Other tests double the period at fixed local mesh, or use the second-order solver at the original step count. The longer guard changes the noise realization and the periodic spectral grid. Its noisy discrepancy includes both effects. No individual run is excluded for a large mismatch. See [optics.py](code/optics.py).
* [receiver.py](code/receiver.py) separately perturbs **only** the field entering a detector at each measurement plane, with exact-time dressed evolution. The same bandwidth and noise definitions apply. We also decimate the \(K_b=14\), 1% record from \(d=24\) to \(d=8\), quantize each quadrature to signed levels \(-255,\ldots,255\) at one unit per peak envelope divided by 255, and reconstruct by the band-limited DFT. Its readout uses 48 angles. These receiver tests use 48, 32 and 12 paired draws respectively at \(N=128,512,2048\).

## 3. A 15 GHz pilot

**Model choice.** For \(N=32,\ Z_f=1470\) km use \(\tau=31.838\) ps, \(P_*=16.695\) mW and a period of 8.12614 ns. Then \(K_b=3.00066\) at 15 GHz. These parameters shorten the record while reducing the number of poles per cell. We use this case to test visibility at small \(N\). The continuum comparisons at growing \(N\) are in [numerics.md](numerics.md).

[The pilot code](code/pilot.py) uses the first 128 paired fields at this size. In the two [A](results/pilot_A.npz) and [B](results/pilot_B.npz) example files, all command arrays start at the left end of the period. Each real channel has 384 signed 9-bit codes at 47.255 GSa/s. With `analog`, reconstruct one period by multiplying integer codes by the specified scale divided by 255, and keeping Fourier bins within 15 GHz before interpolating to the propagation grid.

* **IQ** uses the two commands `i_code,q_code` and scale `iq_gain`, the largest input projected amplitude on the DAC grid.
* **AP** uses `amplitude_code,phase_code` with scales \(\pi/2,2\pi\) and response \(q=g\sin(u_c)\exp(i p_c)\), where \(g=\) `amplitude_gain` is 1.08 times the fine input peak. This models signed Mach–Zehnder field transmission plus phase modulation. The command bandwidth is imposed **before** the sine and exponential. The output can contain higher frequencies. We choose initial phase branches modulo \(\pi\) by a shortest path with a penalty for jumps in either command, then fit the input field alone by L-BFGS-B on low-pass commands. The objective, regularization and iteration cap are in `ap_design`. One case adds 1% complex noise in band, another additionally delays the phase drive by 2 ps.
* The coherent pilot receiver truncates the complex field at 20 GHz, adds 1% in-band noise, uses 1,024 samples per period at 126.0 GSa/s with the same 9-bit peak convention, and interpolates. These settings are a model of an already demodulated record.
* Refinement uses the first eight pairs, unchanged DAC codes, \(d=24\) and \(1024N\) time steps. The design sees no propagation or readout. The gain setting per waveform uses the known input. Full-scale receiver gains are idealized automatic scaling.

## 4. Programming around the bandwidth and testing real detectors

**Mechanism and scope.** The [phase theorem](phases.md) permits changes in phase and bounded changes of log magnitudes in a long-window limit. At \(N=32\) we test the following finite rule directly, including the change in field observables due to programming. This rule has no optimality guarantee.

For each of the two launch records separately, replace each \(\zeta_j\) by \(\zeta_j\exp(d_j+i p_j)\), \(|d_j|\le3\), with unrestricted phases \(p_j\). [bandgrad.py](code/bandgrad.py) reduces the energy outside 15 GHz on a \(d=6\) design mesh by L-BFGS-B for up to 70 iterations, starting at zero. The objective is the squared Euclidean norm of the rejected waveform divided by \(4\sum\eta_j\) times the grid density in \(x\). [bandgrad.cpp](code/bandgrad.cpp) differentiates the retained linear solve (cutoff 26) using its transpose. For \(A=I+B\bar B\), \(A b=c,\ A^t v=\mathbf1\), the exact differential in fixed orientation is \(\mathrm d\sum b_j=v^t(\mathrm dc-\mathrm dA\,b)\), followed by the field relation of [numerics.md](numerics.md). The helper tests the Jacobian by centered differences. We re-evaluate with cutoff 43 at full propagation resolution, measuring discarded field norm divided by actual total field norm. Compare with setting \(d_j=0\) throughout and with the unmodified launch. No gradient or objective uses the other arm or any measured population or signal.

[device.py](code/device.py) reconstructs the resulting two IQ drives at 15 GHz with the code and gain convention of §3. It adds 1% complex noise and propagates, also testing 2% and 8% early **power** loss distributed over the first .5 units of \(t\), by ten centered equal log attenuation steps. After the transient we assume exact compensation. There is no output rescaling. Readout of the propagated record is independent of the norming data. Use 128 pairs, and repeat the first 8 with double time resolution, \(d=24\), 20 loss segments and unchanged DAC commands. The loss levels are illustrative perturbations of the equation.

A real heterodyne model tests leakage of the direct intensity term into the beat. Take a locked IF of 41.471 GHz on an integer Fourier bin. With oscillator field amplitude \(a=5\sqrt{\langle|q|^2\rangle}\), subtract oscillator DC and divide the single-photodiode signal by \(a\), retaining
\[
            2\Re(e^{2\pi i f_{\rm IF}u} q(u))+ |q(u)|^2/a
\]
with consistent units. Low-pass to 64.975 GHz, add real Gaussian noise restricted to the same passband and normalized to 1% of the filtered trace RMS, and sample at 1,280 points per period, 157.516 GSa/s with signed 9-bit peak scaling. Translate Fourier bins within 19.936 GHz of the positive IF to zero. This returns a complex baseband waveform used for ordinary scattering. A second detector with 31.995 GHz bandwidth measures \(|q|^2\) directly at the same clock with independent real noise and scaling. The software checks a noiseless multitone example with and without balanced subtraction. The main simulations use single-photodiode heterodyne. Sample [A](results/device_A.npz) and [B](results/device_B.npz) include the original and modified norming factors, codes, launch and downstream fields, digitized beats and intensity records, and demodulated complex envelopes.

## 5. Four synchronized spectral slices

**Model choice.** [Drayss et al., §§2–3](https://arxiv.org/abs/2412.09580) motivate this scale. The experiment simulated here makes its own assumptions on synchronization and errors. For the same \(1470\) km at 128 poles we need \(\tau=15.919\) ps, \(P_*=66.780\) mW, and a 16.25229 ns period. The independent [stitch.py](code/stitch.py) splits a launch at Fourier bins \(-1920,-640,640,1920\) times the repetition frequency. Thus carriers relative to the reference have offsets about \(\pm118.137,\pm39.379\) GHz. Each carries \(\pm680\) bins, or \(\pm41.840\) GHz, with a linear 80-bin overlap of 4.922 GHz. The weights sum to one through bin \(\pm2600\) (319.955 GHz total span). Per slice take 1,920 IQ samples, 118.137 GSa/s per quadrature, scaling by the largest absolute envelope on that slice divided by 127 and rounding to signed levels \(-127,\ldots,127\). Replay the baseband bins, translate and sum coherently. See e.g. [stitch A](results/stitch_A_quantized.npz) and [stitch B](results/stitch_B_quantized.npz) for the codes and gains.

We test exact alignment, alternating slice phase errors \((.1,-.1,.1,-.1)\) radians, and independent centered normal carrier phase errors of SD .02 rad and relative group delay errors of SD .25 ps in each slice with additional 10% band field noise. The delay describes a baseband delay after phase correction at the slice center. The errors are static within a given record. Also test measurement by the same total passband with 5% receiver field noise. This gives a high-bandwidth requirement for the complex receiver as well. The propagation resolution and contrast statistics are as in §2. The fine test on the first four noisy pairs uses identical codes and errors at \(d=20\) and twice as many time steps.


## 6. Results at 15 GHz

**Numerical.** All \(\pm\) entries in the optical comparisons are one standard error over paired draws. Use \(\mathcal C\) for the intensity difference of differences and \(\mathcal S\) for that of left-going density on the left and right-going on the right, as in [numerics.md §6](numerics.md#6-main-data-and-controls). A shift is relative to the paired exact-time **numerical** dressing reference for that trial. We make two distinctions here. A nonzero patterned signal does not on its own validate the target-only continuum value. A macroscopic comparison also need not imply accurate reproduction of any particular fine-scale complex waveform.

**Unoptimized normings.** At 32 poles and 128 pairs the pilot gives these downstream measurements. “Received” includes the 20 GHz complex receiver of §3. Band errors pool quarter cells as before and refer to the propagated ensemble mean. See [pilot_summary.json](results/pilot_summary.json) for both planes, the full-period tests and matched refinements.

| Launch and detector | \(\mathcal C\) | \(\mathcal S\) | RMS vs kinetic | RMS vs free |
|---|---:|---:|---:|---:|
|Dressing reference|.3872 ± .0240|.07187 ± .00430|.01511|.02389|
|Unfiltered, time stepped|.3872 ± .0240|.07187 ± .00430|.01511|.02389|
|IQ|.2153 ± .0240|.03986 ± .00466|.02181|.02500|
|IQ, received|.2117 ± .0237|.03724 ± .00458|.02347|.02667|
|AP|.3446 ± .0217|.05444 ± .00419|.02347|.02881|
|AP, received|.3406 ± .0213|.05124 ± .00420|.02474|.02964|
|AP, 1% launch noise, received|.3364 ± .0213|.05173 ± .00437|.02476|.02986|
|AP, 1% launch noise and 2 ps delay, received|.3392 ± .0205|.05130 ± .00425|.02489|.02996|

The unfiltered time-step shifts are \((-5.6\pm4.1)10^{-6}\) and \((1.44\pm.90)10^{-6}\). Over these settings including the other detector variants the largest downstream RMS change on grid refinement for the first eight pairs is below .00052 in \(\mathcal C\) and .00035 in \(\mathcal S\). These are finite convergence checks. Even with the AP commands the contrast changes are large compared with those discretization shifts. For AP including noise, delay and detection, the paired changes from the reference are \(-.0480\pm.0187,\ -.02057\pm.00391\). AP preserves more of the intensity contrast than IQ, while its full cell errors can be worse. Both have mean launch-relative field errors around .21. After propagation their mean relative field errors are about 1.40. In the AP case the RMS A/B full-period band-count difference at launch is 1.24 counts. We would use the basic 15 GHz pilot as a visibility test. Its measured transport does **not** give percent-level continuum validation.


**Programming and direct detection.** With the same 128 pairs, optimizing the launch reduces mean relative out-of-band field norm from .21343 to .13617 changing only phases, and to .11121 allowing both phases and bounded log-position changes. These are full-resolution re-evaluations. The exact-time dressed simulation with these modified data gives \(.39136\pm.02382,.07281\pm.00434\) after phase-only optimization, and \(.40200\pm.02311,.07577\pm.00432\) after the joint optimization. In the latter case the changes in these two contrasts vs unmodified are \(.01481\pm.00877,.00390\pm.00143\). Thus norming design itself can incur a measurable finite-size bias without altering the full-line eigenvalues. The launch quarter-cell population RMS error is .01772 after joint optimization, compared with .01746 before.

The next table uses the joint optimization followed by the actual band rejection, quantization, 1% launch noise and time stepping of §4. “Field” means before any detector error. “Beat” means the digitized real heterodyne trace. “Direct” uses the separate intensity detector. The population measurement requires phase. The final column gives RMS of downstream mean band errors from the beat against kinetic and free propagation, respectively.

| Early loss | Field \(\mathcal C\) | Direct \(\mathcal C\) | Beat \(\mathcal C\) | Field \(\mathcal S\) | Beat \(\mathcal S\) | RMS, kinetic / free |
|---:|---:|---:|---:|---:|---:|---:|
|0|.2690 ± .0224|.2693 ± .0224|.2758 ± .0224|.06084 ± .00429|.05624 ± .00450|.01904 / .02461|
|2%|.2792 ± .0218|.2795 ± .0218|.2728 ± .0224|.06016 ± .00399|.05275 ± .00405|.01952 / .02493|
|8%|.2902 ± .0204|.2905 ± .0204|.2897 ± .0206|.05903 ± .00403|.04968 ± .00442|.02578 / .02996|

At zero loss the RMS A/B full-record band gap at launch is .254 counts before measurement. The mean relative launch error vs the programmed waveform is .11172. The downstream **field** contrast changes by \(-.13299\pm.01694\) in intensity and \(-.01493\pm.00314\) in population relative to the programmed dressed reference. Grid refinement changes the field contrasts by RMS under .00070 and .00048 over the three loss settings, and the beat contrasts by RMS under .00231 and .00146. [device_summary.json](results/device_summary.json) contains the statistics, including paired loss shifts and direct-minus-coherent comparisons. The sign and order of the signal survive this loss model. Agreement near the ideal continuum value would require more than these single-channel settings. None of the tests includes all propagation or instrumentation errors of a real link.


## 7. Stepper, bandwidth and noise at larger sizes

**Numerical.** The [paired transmitter summary](results/tx_summary.json) uses the corrected seed schedule of §2. For \(N=128\) take 32 pairs, then 12 at 256. The two field-error columns are the mean over arms and draws of \(\|q-q_{\rm dressed}\|_2/\|q_{\rm dressed}(0)\|_2\) at the respective plane. Shifts in parentheses are paired changes from the dressed downstream reference, with their own standard errors. These are finite ensemble estimates at specific noise levels. No interpolated threshold or optimum is assumed.

| \(N\), setting | Launch field error | Downstream field error | Downstream \(\mathcal C\) (shift) | Downstream \(\mathcal S\) (shift) |
|---|---:|---:|---:|---:|
|128 dressed|0|0|.40538 ± .02409|.07862 ± .00436|
|128 unfiltered|0|.00341|.40538 ± .02410 (+.0000002 ± .0000278)|.07861 ± .00436 (−.0000029 ± .0000032)|
|128, \(K_b=6\)|.03429|1.04273|.41046 ± .02391 (+.00508 ± .00645)|.07883 ± .00427 (+.00021 ± .00072)|
|128, \(K_b=10\)|.00476|.19483|.40630 ± .02411 (+.00092 ± .00035)|.07859 ± .00436 (−.000025 ± .000046)|
|128, \(K_b=14\)|.00086|.01976|.40539 ± .02410 (+.000007 ± .000047)|.07861 ± .00436 (−.0000033 ± .0000029)|
|128, 14 plus 1%|.01005|.97492|.40850 ± .02452 (+.00312 ± .00381)|.07842 ± .00428 (−.00020 ± .00052)|
|128, 14 plus 5%|.05001|1.41509|.41124 ± .02508 (+.00586 ± .00957)|.07878 ± .00404 (+.00016 ± .00155)|
|256 dressed|0|0|.43430 ± .01207|.07944 ± .00358|
|256 unfiltered|0|.01192|.43429 ± .01206 (−.000004 ± .000016)|.07946 ± .00358 (+.000012 ± .000012)|
|256, 14 plus 1%|.01005|1.31913|.43521 ± .01312 (+.00091 ± .00313)|.07970 ± .00418 (+.00025 ± .00107)|

The target-only kinetic prediction is \((.44335,.08336)\), free \((0,0)\). At 256 and 1% the two estimates are each within one standard error of the kinetic prediction. The downstream quarter-cell band means have RMS discrepancies .00572 with kinetic and .02168 with free. At 128 and 5% those discrepancies are .00629 and .02160. The 5% case has an RMS whole-period A/B band-count gap at launch of .054 counts, against .311 for the cutoff at 6 and .00052 for the unmodified input. We would favor 14 at 1% over a lower cutoff if the higher bandwidth is available. Shifts at 5% remain small compared with the signal, but the uncertainty of that shift is larger and the detailed output waveform has lost fidelity.

**Error checks.** In the six-pair refinements at 128 poles the largest downstream RMS changes, over quantities for which the corresponding comparisons are available, are as follows.

| Change | \(\mathcal C\) | \(\mathcal S\) | Tested settings |
|---|---:|---:|---|
|Double step count|.000062|.0000018|unfiltered, 6, 14 plus 1%|
|Also increase spatial density to 20|.000065|.0000067|same, relative to production|
|Increase spatial density only at fine time step|.000010|.0000063|same|
|Second order at production step|.00226|.000013|unfiltered|
|Double guard|.000000002|.000000000003|unfiltered|
|Double guard|.00064|.000123|6|
|Double guard and redraw noise grid|.01394|.00350|14 plus 1%|

These are rounded-up RMS changes, not rigorous errors. The last line does not isolate wraparound. At 256 poles the separate unfiltered dressing comparison is available but these grid refinements were done at 128. In the corrected 1% and 5% tests at 128, changing from the preliminary noise schedule changes the mean intensity contrasts by .00567 and .00837, respectively. The spectral contrast changes by −.000509 and +.000660. We retain the preliminary data for audit only. Pairwise uncertainty with the old shared draws would be inappropriate.


### Detector alone

These are measured changes of downstream contrasts when perturbing the receiver alone at each plane, with no launch or propagation change. The last column is the RMS change of a single draw in quarter-cell band densities pooled over profiles, times and cells. ADC means the 9-bit data path of §2 including 1% noise and \(K_b=14\). The other rows use 5% in-band noise at the same cutoff with no ADC step, or a clean low cutoff. See [receiver.json](results/receiver.json).

| \(N\), receiver | \(\Delta\mathcal C\) | \(\Delta\mathcal S\) | RMS over cells |
|---|---:|---:|---:|
|128, 6|−.001362 ± .000223|+.000119 ± .000111|.001807|
|128, 14 plus 5%|−.000275 ± .000641|−.000038 ± .000108|.001188|
|128, ADC|−.000021 ± .000154|−.000001 ± .000015|.000265|
|512, 6|−.001036 ± .000118|−.000329 ± .000147|.000843|
|512, 14 plus 5%|+.000473 ± .000367|+.0000005 ± .0000439|.000350|
|512, ADC|+.000142 ± .000086|+.000007 ± .000006|.000063|
|2048, 6|−.001085 ± .000116|−.000308 ± .000179|.000390|
|2048, 14 plus 5%|+.000067 ± .000409|−.000035 ± .000039|.000155|
|2048, ADC|+.000054 ± .000072|−.0000034 ± .0000043|.000014|

The low cutoff leaves a detectable negative bias in intensity. In the ADC calculation the measured mean relative field errors are about .0110 at all three sizes. The tiny changes of the mean contrasts in that last test should be read in light of the sampling uncertainty and angular and grid checks of [numerics.md](numerics.md). For comparison, a different **rigorous** worst-case bound, simultaneous over arbitrary pointwise errors on a specific pair of recorded traces and applying to integer counts inside hard circles, is in [field-only.md](field-only.md).


## 8. Four-slice results at 1,470 km

**Numerical.** Use 32 pairs of 128-pole waves and the commands in §5. Every “received” row includes 5% band-limited receiver noise relative to the in-band field. “Alternating” uses the deterministic phase offsets. “Noisy” includes the 10% launch error and random timing and phase offsets. The reference uses the same trials and the exact-time dressed calculation on the production grid. The last two columns give the RMS discrepancies of the downstream quarter-cell population **means**.

| Setting | Downstream \(\mathcal C\) | Downstream \(\mathcal S\) | Kinetic RMS | Free RMS |
|---|---:|---:|---:|---:|
| Dressed reference | .40538 ± .02409 | .07862 ± .00436 | .00638 | .02155 |
| Aligned, quantized | .40953 ± .02416 | .07909 ± .00440 | .00657 | .02164 |
| Aligned, received | .40948 ± .02413 | .07909 ± .00441 | .00659 | .02165 |
| Alternating | .39869 ± .02329 | .08116 ± .00427 | .00699 | .02174 |
| Alternating, received | .39843 ± .02323 | .08147 ± .00419 | .00701 | .02174 |
| Noisy | .38834 ± .02878 | .07826 ± .00494 | .00687 | .02129 |
| Noisy, received | .38748 ± .02891 | .07824 ± .00488 | .00689 | .02128 |

For aligned received fields the paired changes from the reference are \(+.00410\pm.00380,+.000470\pm.000787\), and the launch population RMS is .00787. With the combined errors these become \(−.01790\pm.01745,−.000377\pm.002733\) and .00803. Both signed contrasts are well resolved against zero. The errors allow sizable changes of these means. Before receiver errors, the mean relative field errors at launch and output are .00746 and 1.169 with alignment, .11072 and 1.412 for noisy transmission. In these two cases the respective RMS gaps between the two full-record band readings at launch are .00329 and .630 counts before the receiver, and .124 and .715 after it. These device calculations concern preservation of aggregate statistics.

On doubling the time resolution and increasing \(d\) from 16 to 20 for the first four noisy pairs, the downstream RMS changes were .0000154 and .000000306 before reception, .0000189 and .00000540 after it. This tests propagation and measurement for the same commands on a small subset. The [summary](results/stitch_summary.json) includes the finite-grid statistics, while the [production](results/stitch_main.npz) and [refined](results/stitch_fine.npz) files include measurements by trial.


## 9. A 512-pole propagation from samples alone

**Numerical comparison with a computer-assisted reference.** [forward.py](code/forward.py) separates generation, propagation and comparison. The [main input](results/forward_input_16.npz) and [coarser input](results/forward_input_12.npz) have just three keys, the complex samples `q`, spacing `dx` and requested evolution time `t`. These represent trial 0 of the 512-pole experiment. The split-step solver on the \(8L\) period starts at these actual samples. There is no compensation from a reference wave at any time. We apply the fourth-order time integrator in 32 equal successive segments, with the indicated total number of steps. The [outputs and error statistics](results/forward.json) compare with the [certified observations](results/big_proof_512_0.json) and, for complex field differences, with a separate [sampled dressing calculation](results/big_fields_512_0.npz) on the central cells at \(d=48\).

| Samples | Total steps | Downstream \(\mathcal C\) | Downstream \(\mathcal S\) | Larger central relative field error |
|---:|---:|---:|---:|---:|
|49,152|262,144|.36462416|.080318365|.06657|
|65,536|262,144|.36458726|.080318397|.03431|
|65,536|393,216|.36465294|.080318394|.00674|
|Full-line reference| |.36466997|.080318359| |

The last column is the larger over the two arms of the relative Euclidean difference on \([-L,L]\), including both ends. The RMS norm over the full period changes by a relative amount under \(2.1\,10^{-10}\) in all runs. The change in intensity contrast is nonmonotone between spatial grids at fixed time step. At the finer time resolution the absolute changes from the reference at the output are below .0000171 and .000000036. The corresponding maximum absolute errors in a single central cell are below .0000168 in intensity and .000000046 in band density. This comparison includes error in the sampled input, periodic rather than full-line evolution, and the detector.

For the two unit cells at each plane we use 192 angles for the Jensen measurements and 1,024 angles for hard counts at radius .245, repeating the winding calculation with every second angle. The maximum absolute principal phase increment at the full angular resolution is below .533 radians. At every resolution all 24 hard counts agree with the independent full-line proof at both angular spacings. These are checks on a single pair. In particular its launch intensity contrast is about −.11396, despite zero in the continuum. The [forecast](forecast.md) uses the same trial as its first example, with a shorter launch record. For regeneration use `bash submission/reproduce.sh forward`. The option `--resume` on `forward.py run` reads a solver checkpoint after checking equality of the input, step count and scales.

