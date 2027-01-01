# Numerical experiments on complex waveforms

**Status.** Numerical except for algebra marked proved and comparisons explicitly marked computer-assisted. The main continuum theorem and [two](certificate/README.md) [certificates](shell-cert/README.md) do not use any simulation result. The separate [finite](finite-pairs.md) and [large-pair](large-pairs.md) checks use the specified binary scattering data. The production readout takes only the sampled field, its spacing and the desired probes or bins. No pole locations, channel assignments, initial ranks or fitted positions enter direct scattering.

## 1. Frozen test and predictions

The [paper](paper/main.pdf), §4, defines the main pair, contrasts \(\mathcal C,\mathcal S\) and the free nulls exactly. [targets.py](code/targets.py) is the corresponding standalone implementation. Stream indices \(0,1,2\) are in increasing order of real spectral part, hence respectively right-going, nominally stationary and left-going. Each has nonzero velocity spread. The three central populations can rise or fall separately. For example, near \(X=-1\) the variations with the pattern sign are opposite in streams 0 and 1 and absent in 2. All three have positive density there. Both macroscopic nulls concern the *mean* intensity. Individual peaks and individual paired measurements at launch need not agree.

**Proved algebra.** In the notation of the paper put \(R_j(U)=\int_{-\infty}^U\rho_j(u)\,du\), \(\bar K_j=K g_j\). For \(a=.2,\ r=|z-c_j|,\ u=\min(1,r^2/a^2)\),
\[
 \bar K_j(z)={1\over\eta}\left[
 \log {|z-\bar c_j|\over\max(a,r)}
 -\frac{3(u-1)-1.5(u^2-1)+(u^3-1)/3}{2}\right].
\]
Indeed the angular mean of a log distance gives the log of the larger radius. The squared normalized radius has CDF \(3u-3u^2+u^3\). Integrating this CDF divided by \(2u\) gives the formula. In the input sampling, pick a patch proportional to its total mass, draw angle and CDF independently, and invert \(R_j(U_i)\) at a uniform rank times the patch mass, by 52 bisections. Use this same rank, patch, pole and microscopic multiplier in A and B. Draw order and seeds are specified by `draw` and `ensemble.get_seed`. The isolated control also shares all these data. It sets the logarithmic position \(LY_i=LU_i\) and hence omits the correction even as the poles overlap.

[predictions.py](code/predictions.py) computes predicted averages using only the functions defining the targets. For a given \(X,T,z_i\) let \(u_i\) solve \(h_0(u_i,z_i)=h(X,T,z_i)-v_iT\). Here \(i\) indexes quadrature nodes, independent of the random spectrum. The iteration solves
\[
 u_i=X-v_iT+\sum_j \bar K_j(z_i)R_j(u_i)
                     -\sum_k K_{ik}R_{j(k)}(u_k),
\]
with \(K_{ik}\) including integration weight in patch \(j(k)\). It corrects the diagonal for constant data on the node's patch using the exact \(\bar K\). Cumulatives are obtained by integrating \(R_{j(i)}(u_i)\) with the desired weights against \(g_{j(i)}\,dA\), evaluated at the *edges* of each cell. Free transport sets \(u_i=X-v_iT\). For isolated positions use raw cumulative \(H=F_0\) in the kinetic integral equation. Equivalently at launch solve \(y_i=X-\sum_k K_{ik}(R_{j(k)}(y_k)-m_{j(k)}/2)\), with \(m_j\) the patch mass. This is a prediction of the erroneous preparation without fitting its output.

**Numerical.** We use Gauss–Legendre nodes on each of three radius ranges split at .073 and .154, uniform angle, with (nodes per range, angles) equal to (4,16), (6,24), (8,36), (10,48). Iteration stops on maximum change of the undamped map below \(10^{-12}\). In [predictions.npz](results/predictions.npz) the axes of `cdf` are refinement, profile, model (launch, kinetic, free, isolated), edge, observable. The observables are the three disk counts, intensity and three inner measurements, all cumulative in units of \(L\). The maximum differences of quarter-cell averages over \([-4,4]\) between the final two grids are below \(6.0\,10^{-8}\) in disk density, \(2.0\,10^{-7}\) in intensity and \(1.5\,10^{-8}\) for the inner measurements. Changes in the downstream contrasts are \(2.81\,10^{-8}\) and \(1.20\,10^{-8}\) rounded up. This is a refinement diagnostic. For rigorous errors on the two contrasts use the residual certificate. Numerical predictions for \((\mathcal C,\mathcal S)\) are \((0,-.066)\) at launch, \((.4433452,.0833583)\) downstream and \((-.0084010,-.0567990)\) with the isolated launch. Both downstream **free** contrasts are exactly zero.

## 2. Generation and direct receiver

[ensemble.py](code/ensemble.py) generates six complex waveforms per pair, A and B at launch and downstream and their isolated-position launch controls. We evaluate the exact NLS solution at both planes by the inverse problem, independently of all kinetic predictions after the launch is set. [Optics](optics.md) also tests forward time stepping without the inverse problem. In the main experiment \(L=N/1.003,\ T=0,.5,\ t=LT\). We store readings on the field grid \(x_j=j/(24\cdot1.003)\), \(-4.5L\le x_j\le4.5L\), and check the full sampled norm against \(4\sum_i\eta_i\). Scattering on a cell uses its two endpoints and every intervening sample. The ideal fields are defined on the line. No periodic continuation or synthesized boundary condition enters these measurements.

### Field calculation

In [field.cpp](code/field.cpp), `Sweep` chooses the algebraic orientation in the paper's residue identity. Start with all signs negative and move along the grid. Flip the sign with the most negative margin \(d_i\) until every \(d_i\ge-10^{-10}\), retaining signs between steps. The margin is updated using the exact pair contributions, with extended precision accumulation. Keep the residues for \(|d_i|\le43\). Thus a discarded residue coefficient has magnitude at most \(2\eta_i e^{-43}\). This estimate by itself is **insufficient** for certifying the output of a linear solve. For an enclosure including the entire omitted set see [large-pairs.md](large-pairs.md).

**Proved algebra.** For retained \(\alpha_i,c_i\) in the paper write the first-column residue as \((a_i,b_i)^t\), \(B_{ij}=c_i/(\alpha_i-\bar\alpha_j)\). Conjugation below is entrywise. The second column follows from focusing symmetry, hence
\[
      a=-B\bar b,\quad b=c+B\bar a,\qquad
      (I+B\bar B)b=c,\qquad q=-2i\overline{\sum b_i}.
\]
The code uses partial pivoting in binary64. The logarithms and phases of the ratios include every pole, including in the calculation with a cutoff. This implementation stores pair tables and scans the labels at every grid point. It implements the direct algebra, with no attempt to realize the asymptotic complexity of [fast.md](fast.md).

### Field-only receiver

`scatter` uses only complex samples and spacing plus requested spectral probes. It solves the \(2\times2\) spatial ZS equation for a unit incident first column. A step over two grid spacings composes three symmetric vacuum–potential–vacuum steps of fractional lengths \(w,1-2w,w\), \(w=1/(2-2^{1/3})\). Each potential kick is the matrix exponential at the fractional midpoint with quadratic interpolation through the three samples. This is a fourth-order composition for smooth fields. In the extended system the vacuum operator also advances the independent variable, and symmetry and \(2w^3+(1-2w)^3=0\) cancel the cubic error. Interpolation's cubic term is odd about the central node and cancels between the two outer kicks through order four. The initial vacuum half-step is commuted to the output since it acts as a scalar on the input and the measured first component. The column is periodically normalized, accumulating its log norm. Vacuum phase and attenuation are removed at the end.

For each center use the difference of angular averages at radii .20 and .29 divided by \(\log(.29/.20)\), and similarly .073 and .154 for an inner test. The exact test is a Jensen weighted zero count, derived in the paper. The 48-angle trapezoidal rule uses fractional shift .318309886. The code returns counts per physical window length. Quarter cells in \([-4,4]\) include both tests. The other grids use the first test. Quarter cells in \([-2,2]\) also have a variant with both ends multiplied over the last 1.5 physical units by \(\sin^2(\pi d/3)\) with edge distance \(d\), still dividing by the entire length. Intensity is the trapezoidal average of \(|q|^2\) on the original rectangle. The taper changes the spectral measurement only. Wide cells are **re-cut and re-scattered**, since zero counts on adjacent cuts do not have to add.

## 3. Accuracy tests

**Computer-assisted.** Two independent all-pole checks use python-flint complex balls and the one-pole Darboux identity in the paper. [ballcheck.py](code/ballcheck.py) uses the input order, all poles, unshifted exponentials, and no linear system. It compares the complex number at a prescribed location with the computed field. The [50 comparisons](results/ballcheck.json) comprise four points in each of the six fields at \(N=128,512\) on trial zero (center, largest sampled peak in the central two units and two off-center points), a 1,024-pole stress point from separate development tests and a 2,048-pole central point. All absolute discrepancies are below \(2.70\,10^{-13}\). The output includes upward bounds in hexadecimal and the bit precisions. We tried ordinary local sequential dressing at low precision in development. It gave unreliable pointwise agreement, leading to the residue implementation. The stress point uses seed 114, pattern A at \(T=.5,\ x=1224.3270189431705\). [windowcheck.py](code/windowcheck.py) uses the elementary matrices from full ball dressing at the ends to evaluate the analytic cut coefficient. For the first 128-pole pair, four half-unit cells in \([-1,1]\), both times and both profiles, we compare 16 angles on each of the two outer circles for each of three patches. Over all 1,536 comparisons the maximum absolute errors of individual \(\log|a|\) samples are bounded above by .04582, .002975 and .0001873 respectively at production spacing, half and quarter spacing ([output](results/windowcheck.json)). The log is particularly sensitive near zeros. These checks enclose comparisons with the exact solution for the specified binary inputs at those points. They are not uniform mesh error theorems.

**Numerical.** [audit.py](code/audit.py) takes the first 6, 4, 2 and 1 pairs respectively at each \(N\), both patterns and times, on quarter cells in \([-2,2]\). It changes the spatial grid to half spacing and the residue cutoff to 52, or instead takes 192 angular samples with a different fractional shift. A third check changes the outer test radii to .21 and .275 with 96 angular samples. A fourth computes the phase winding at radius .245 with \(\max(1024,N)\) angles. RMS differences from production over all these rectangular windows are as follows. The last two tests change the finite observable itself.

| \(N\) | windows | grid, bands | angle, bands | grid, intensity | grid, inner | angle, inner | radii, bands | hard vs Jensen |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|128|384|7.27e-6|7.55e-5|1.59e-5|1.37e-4|1.51e-4|4.19e-4|1.86e-3|
|512|256|1.27e-5|1.79e-5|3.81e-6|6.54e-5|9.60e-5|1.33e-4|4.05e-4|
|2048|128|6.31e-7|5.39e-6|1.35e-6|3.06e-5|4.01e-5|4.31e-5|1.33e-4|
|4096|64|1.29e-6|1.63e-6|4.52e-7|2.98e-5|2.33e-5|1.37e-5|5.70e-5|

All 2,496 fine windings were unchanged when decimated by two. This check alone cannot certify winding, especially in long cells. The largest differences at common field nodes on changing the cutoff from 43 to 52 with grid refinement, or from 43 to 30 alone, were \(8.24\,10^{-12}\) and \(1.36\,10^{-7}\), rounded up. See [audit.json](results/audit.json) for maxima as well as RMS. Neither this subset nor any error estimated from it is used to select ensemble members. The radius-.245 and Jensen bounds for exact finite data in [large-pairs.md](large-pairs.md) use a separate analytic calculation.

## 4. Measuring the two-dimensional density inside a patch

**Proved measurement identity.** For center \(c\) take
\[
 P_c(z)={p+1\over\pi a^2}\left(1-{|z-c|^2\over a^2}\right)_+^p,\qquad
 a=10/32,\quad p=14.
\]
This integrates to 1. For each of the \(53\times21\) centers on the \(1/32\) lattice about \(i\), all support lies in the open upper half-plane. Integration by parts in distributions gives the measured smooth DOS
\[
 \ell^{-1}\sum_{a_{\rm ZS}(w)=0} P_c(w)
    ={1\over2\pi\ell}\int \log|a_{\rm ZS}(z)|\,\Delta P_c(z)\,dA .
\]
A uniform random shift in a lattice tile followed by the full lattice sum with area weights gives an unbiased quadrature of the integral, by partition into tiles and Fubini. A common shift is used for all pixels, cells and patterns within a trial. With the sampled solver this unbiasedness concerns integration of its computed function. Individual quadratures can even be slightly negative. The spectral spacing for measurement is \(1/32\), with a halo covering every kernel. The independent CLI [meter.py](code/meter.py) takes a file containing only `q,dx` and a seed or shift. Predictions in [maps.py](code/maps.py) integrate the test directly against the targets by polar quadrature. No inverse training, peak finding, template fitting or positivity truncation is used to form an image.

**Numerical.** Use cells of width .5 about \(-1,0,1\) and the first 64 paired draws at each of two sizes. Test the shape separately by orthogonally projecting out the span of the three radially smoothed launch patch shapes in **each** image, allowing their amplitudes to vary freely by profile and cell. For each draw concatenate the downstream projected maps into \(Y\), and form \(D\) and \(F\) in the same way for the kinetic and free predictions. Use
\[
       \alpha_F={\langle Y-F,D-F\rangle\over\|D-F\|^2}.
\]
A coefficient greater than \(1/2\) means the map is closer to the kinetic prediction. The unchanged-band null uses \(\alpha_0\) with \(F=0\). The full maps give another test before projection. RMS errors below are of the ensemble mean in DOS per spectral area, pooling both patterns, three cells and all pixels. Uncertainties in coefficients are paired standard errors.

| \(N\) | launch RMS | kinetic RMS | free RMS | full \(\alpha_F\) | projected \(\alpha_0\) | projected \(\alpha_F\) |
|---:|---:|---:|---:|---:|---:|---:|
|512|.01694|.01576|.13445|.9933 ± .0109|1.0037 ± .0249|1.0141 ± .0241|
|2048|.00727|.00774|.13526|1.0046 ± .0055|.9775 ± .0126|.9770 ± .0128|

Each of the three coefficients exceeded \(1/2\) in every draw. For comparison the RMS predicted signal in the last column is .06052 in density units. Halving the spatial step on 4 and 2 pairs respectively changed the individual pixel values by RMS .00088 and .00064. Additionally halving the spectral step changed them by RMS .00398 and .00196. The maximum pixel change on final prediction refinement was below \(1.49\,10^{-6}\). The minimum individual pixel at 2,048 was \(-.000238\) rounded down. All four archived middle cells in trial zero at that size replayed exactly on the original machine using the same offset and just the complex wave samples. See [maps_summary.json](results/maps_summary.json). The RMS scatter of individual downstream maps around kinetic theory was .1215 and .0617. The many pixels of one map are correlated, so they are never counted as independent replicates.

## 5. An independent all-free null

See [shell-cert](shell-cert/README.md) for the two-height targets, the proof of identical launch harmonic moments and entire free intensity movies, and the **computer-assisted** transport prediction. We selected \(T=1.5\) by scanning target predictions before the field runs. [shells.py](code/shells.py) uses the very same launch formula. The four components are a core of radius .12 and an annulus of radii .18 and .30 about each of \(i,2i\). [shellread.py](code/shellread.py) measures total populations via the Jensen radii (.30,.39), core populations via (.12,.18), and mean intensity. Use 64 angles and spacing \(1/(40M)\), \(M=1.5\). The table gives averages over the central **single** unit cut at each plane. The signs are A minus B in intensity and B minus A in the lower core. Each uncertainty is one paired standard error. Values from the two last rows of the table are numerical kinetic quadrature and the exact free-intensity null with numerical free counts.

| \(N\) | pairs | launch intensity | launch core | downstream intensity | downstream core |
|---:|---:|---:|---:|---:|---:|
|256|128|.0029 ± .0198|.16045 ± .00150|.2418 ± .0150|.07060 ± .00131|
|1024|96|.0022 ± .0108|.17072 ± .00077|.2645 ± .0079|.07100 ± .00089|
|2048|64|.0130 ± .0083|.17129 ± .00061|.2665 ± .0078|.07141 ± .00077|
|kinetic| |0|.1733125|.25775|.07260|
|free| |0|.1733125|0|.14584|

**Numerical, finite bias visible.** The launch core contrast is low, by more than eight standard errors at 256 and about three even at 2,048. It is important to distinguish finite-cell biases from failure to resolve a spectral redistribution. In quarter cells across \([-2,2]\) the 2,048-pole RMS errors of the ensemble mean downstream against kinetic theory are .00122 for both core densities pooled and .01260 for mean intensity, with corresponding RMS standard errors .00131 and .01300. Against free streaming these errors are .01827 and .11938. [shell.json](results/shell.json) includes both total and core spectra, intensity and launch fourth-moment diagnostics. On the first 3, 2 and 1 pairs at the respective sizes, doubling the angles produced a maximum absolute change below .000331 among core densities. Halving spacing as well with a cutoff of 54 changed these densities a further .000053 or less and intensities at most .000023, including all quarter and unit cuts. These controls indicate a genuine finite-window effect. We do not use this example's fourth moment as a distinguishing statistic.


## 6. Main data and controls

**Numerical.** The final run has **256 paired trials at each size**. [summary.json](results/summary.json) is generated by [analyze.py](code/analyze.py). [cells.csv](results/cells.csv) gives the individual quarter cells. All error bars here are **one standard error**, across paired trials. A and B use common random numbers within a trial. No two spatial cells or two propagation distances in the same trial count as independent samples. There are no outlier exclusions. The JSON also gives pointwise Student intervals for the mean contrasts and binomial intervals for success frequencies under independent draws. Those statistical intervals make no allowance for readout or continuum extrapolation error. See the grid checks above, [field-only.md](field-only.md) and [large-pairs.md](large-pairs.md) for separate numerical and rigorous comparisons.

Let \(D_I\) denote the intensity on \([-1,0]\) less that on \([0,1]\), and \(D_S\) the density in band 2 on \([-1,0]\) less the density in band 0 on \([0,1]\). Compute \((\mathcal C,\mathcal S)\) by subtracting the results for B from those for A. The final column counts trials positive in both downstream observables.

| \(N\) | Launch \(\mathcal C\) | Launch \(\mathcal S\) | Downstream \(\mathcal C\) | Downstream \(\mathcal S\) | Both positive |
|---:|---:|---:|---:|---:|---:|
|128|.01691 ± .00999|−.06362 ± .00122|.42491 ± .00951|.08065 ± .00164|255|
|512|−.00291 ± .00532|−.06576 ± .00062|.43404 ± .00406|.08167 ± .00069|256|
|2048|.00168 ± .00269|−.06559 ± .00028|.44340 ± .00202|.08329 ± .00034|256|
|4096|−.00429 ± .00191|−.06635 ± .00022|.44222 ± .00147|.08354 ± .00022|256|
|Target|0|−.066|.44335|.08336| |
|Free|0|−.066|0|0| |

Both downstream means at \(N=2048,4096\) differ from the target by less than one standard error each. The zero launch intensity contrast at 4096 is about 2.24 standard errors from the field mean. At 512 the two downstream means are about 2.3 and 2.4 standard errors below the limit. There is no theorem of exact finite-\(N\) unbiasedness. The small launch offset at 4096 has the opposite sign to the transport signal. The paired downstream contrasts at 4096 exceed 300 standard errors in intensity and 380 in population. The independent null in §5 tests a different cancellation mechanism.

**Cell comparison.** The table gives root mean square (RMS) over both profiles, three bands and 16 quarter cells on \([-2,2]\). In the first two columns we compare measured ensemble means to the requested and transported targets, respectively. Parentheses give the RMS of the estimated standard errors across cells. Next, compare the isolated-position fields to the *requested* launch, then to the kinetic prediction specifically for those uncorrected normings. The last two columns use the propagated corrected fields compared with free transport and the RMS change in **mean** densities on tapering both ends, pooling launch and propagated measurements for the taper only.

| \(N\) | Launch | Downstream | Isolated vs requested | Isolated vs own prediction | Downstream vs free | Taper change |
|---:|---:|---:|---:|---:|---:|---:|
|128|.004788 (.002267)|.004048 (.002048)|.03556|.003370|.02150|.004742|
|512|.001685 (.001144)|.001241 (.001022)|.03464|.001297|.02148|.001143|
|2048|.000614 (.000569)|.000580 (.000508)|.03426|.000512|.02169|.000291|
|4096|.000504 (.000402)|.000379 (.000363)|.03421|.000403|.02167|.000146|

At 4096 the corresponding quarter-cell RMS errors of the intensity means are .00280 (launch), .00222 (downstream), .28810 (isolated vs requested) and .11357 (downstream vs free). The A-minus-B downstream cell pattern projected on kinetic minus free, after subtracting free and normalizing the predicted difference to one, has coefficient \(.99948\pm.00251\) for bands and \(.99600\pm.00293\) for intensity. These comparisons distinguish the entire spatial patterns even when the two arms have a common bias. Using all quarter cells in this central region, **every** 4096-pole draw is closer in squared error to its kinetic than its free prediction in both comparisons. This is an empirical frequency, not certainty of success for a new draw.

**Window size.** Each entry shows the RMS error of the downstream mean followed by the RMS for a **single draw**, using the same three bands and central region. These have different meanings. Smaller cells reduce the physical population in one measurement and increase its relative noise. The target is averaged over exactly the cell used by the instrument.

| \(N\) | \(1/8\) | \(1/4\) | \(1/2\) | \(1\) |
|---:|---:|---:|---:|---:|
|128|.006985 / .04637|.004048 / .03296|.002392 / .02376|.001588 / .01673|
|512|.002083 / .02301|.001241 / .01636|.000777 / .01171|.000529 / .00831|
|2048|.000872 / .01153|.000580 / .00814|.000336 / .00582|.000263 / .00414|
|4096|.000521 / .00812|.000379 / .00580|.000283 / .00415|.000153 / .00294|

For the narrower, interior spectral probes, the 4096-pole RMS mean errors are .000388 and .000275 at the two planes, with RMS standard errors .000313 and .000284. At the smallest size the 1.5-unit taper on each side appreciably changes the answer. Its RMS error against the desired profile over both planes is .00856, falling to .000493 at 4096. In the table above and in the code the error of the mean includes the sampling variance contribution.


## 7. Linear prediction and its next error

**Proved asymptotic statements.** For the shared-rank, common-pole random experiment there is a [joint central limit theorem](fluctuations.md). There is also a [second limit law](second-order.md) after accounting for those ranks and poles in a draw. Its additional integrated fluctuation has size \(L^{1/4}\). In density units this is \(L^{-3/4}\). The limiting conditional variance is random. The linear response moves each CDF boundary by a realization-dependent amount. Sampling fluctuations in the narrow layers between the two boundaries generate the remaining error. The law accounts for cancellations when two boundaries coincide in the coupled design.

**Numerical test.** The continuum predictions in §§1 and 6 use no draw data. This further test uses the launch labels **only on the prediction side**. The observations are still direct measurements of \(q\). Run `innovations.py predict` then `innovations.py report`. The [prediction code](code/innovations.py) draws the same spectra and ranks without generating any field, solves the continuum problem on three cuts at the two times per arm, and evaluates (Q1)–(Q3) of the second limit law. It uses empirical centered sums divided by \(\sqrt L\) for the Gaussian input to (Q1). A logarithm at a sample in a continuum integral is evaluated at quadrature points off that sample. The discrete signs and dressed tests at sampled labels are obtained by local interpolation of the continuum CDF thresholds and test coefficients in polar coordinates. The additive term \(\psi/2\) in the influence function cancels on differencing endpoints. The predicted linear variation \(\ell_i\) in each cell density is divided by the physical unit length \(L\). Let \(V_i\) denote the predicted variance of
\[
                 R_i=L^{3/4}(y_i-y_{\rm target}-\ell_i),
\]
with \(y_i\) the measurement. Equations (Q2)–(Q3) give a conditional Gaussian **limit**. Moment comparisons at finite sample size below are diagnostics, with no rate or exact mean-square equality assumed.

Here are the downstream results on 256 pairs, each entry ordered \((\mathcal C,\mathcal S)\), from [innovation_summary.json](results/innovation_summary.json). RMS ratio is the RMS after subtracting the linear prediction divided by the original RMS error against the continuum. Prediction for the last column is \((\operatorname{mean}_i V_i)^{1/2}\).

| \(N\) | Correlation with linear prediction | RMS ratio | RMS of \(R_i\) | Predicted RMS |
|---:|---:|---:|---:|---:|
|128|.833, .860|.569, .538|3.304, .536|3.390, .517|
|512|.867, .884|.518, .493|3.643, .588|3.347, .517|
|2048|.936, .952|.355, .314|3.474, .518|3.336, .515|
|4096|.959, .960|.285, .289|3.420, .514|3.335, .519|

At 4096 the measured standard deviations multiplied by \(\sqrt L\) before correction are \(1.500,.223\), compared with target-only CLT predictions \(1.484,.251\). The population fluctuation is on the low side here. At 2048 it is .246. At 4096 the sample means of \(R_i^2-V_i\) are \(.575\pm.887,-.0046\pm.0232\). The signed residual mean for population is \(-.0868\pm.0317\) on the scaled axis, a discernible offset. The other sizes and both planes are in the JSON. In particular the 512-pole downstream mean-square errors exceed predictions by \(2.065\pm1.113\) and \(.0781\pm.0410\).

**Testing variance variation.** As a further post hoc check, regress \(R_i^2\) on \(V_i\) after column centering, dividing both variables by the column mean of \(V_i\) and pooling columns. The slope diagnostic is one for exact conditional second-moment calibration and zero in a population with a constant conditional second moment. Use all eight separate central measurements (two populations and two intensities per arm) for one comparison and the two contrasts for another. Delete one complete paired draw at a time for jackknife standard errors. The downstream slopes at 4096 are \(1.200\pm.142\) on the eight cells and \(1.119\pm.205\) on the two contrasts. The first and second 128 pairs separately give \(1.475\pm.238,\ .979\pm.154\) for the cells. Thus the launch-specific prediction contains information about remaining errors even after linear correction. See [variance_test.py](code/variance_test.py) and [variance_test.json](results/variance_test.json). The slopes are diagnostics only. They play no part in deciding the launch or predicting the observables.

**Refinement.** Use 14 radial and 48 angular quadrature nodes per disk for this separate calculation, compare 10 by 32 for all trials and 20 by 80 for the first 16. At 4096 the finer grid changes linear predictions on downstream contrasts by at most \(1.7\,10^{-7},8\,10^{-8}\) over the first 16. RMS changes in the predicted variances are .00370 and .000106 or less. Varying the coincidence tolerance in (Q3) from \(10^{-10}\) to \(10^{-6}\) changes these two variances over all 256 standard-grid trials by at most .00325 and .00000128. Interpolation across a sampled rank is discontinuous for the indicators. The coarser quadrature changes some individual linear predictions much more, up to .00116 and .00020 at 4096. Its downstream variance-test slopes there are 1.199 and 1.113. The refinement results do not give a uniform error bound for a prescribed individual rank.

