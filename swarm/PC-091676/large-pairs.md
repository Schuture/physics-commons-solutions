# Certifying the large fields and testing a separate receiver

**Status.** Sections 1–4 describe a computer-assisted proof about finite waveforms with exact binary inputs. Section 5 compares separate **numerical** field-only measurements. This is independent of the continuum residual certificate. The primary field estimates in the experiments never use the verification method as their receiver.

## 1. Scope

For the two unit windows \([-L,0]\) and \([0,L]\) in each of the first pairs at \(N=512,2048,4096\), at launch and \(t=L/2\), certify all three hard disk counts at radii \(0.20,0.245,0.29\), all three corresponding integrated Jensen weights between \(0.20\) and \(0.29\) divided by \(L\), and mean intensity. Also enclose the complex field at all endpoints. We use just the input poles, normings and length to check these exact **window** measurements. The signs are arbitrary proof witnesses. No sign count alone is taken as an eigenvalue count. The resulting readings use *every* pole including ones whose influence is only bounded.

For example, here is the first 4,096-pole pair, from [big_proof_4096_0.json](results/big_proof_4096_0.json). The mean intensities are within \(10^{-9}\) and the counts at \(0.245\) are exact. A positive real part is left-moving.

| profile | time | cell | negative, central, positive real parts | mean intensity |
|---|---|---|---|---:|
| A | launch | left | 344,440,275 | 1.038372786 |
| A | launch | right | 453,290,337 | 1.055882443 |
| B | launch | left | 351,305,411 | 1.047659186 |
| B | launch | right | 300,405,350 | 1.034716723 |
| A | propagated | left | 195,437,397 | 1.012834087 |
| A | propagated | right | 273,322,244 | 0.823223105 |
| B | propagated | left | 246,333,241 | 0.808337722 |
| B | propagated | right | 451,416,183 | 1.027939882 |

This gives downstream \(\mathcal C=0.40921314\pm10^{-8}\) and \(\mathcal S=334/L\) for this finite pair. Only one of these 24 disk counts changes between the inner and outer circles. In the right propagated A cell the positive-real disk gains one eigenvalue between radii \(0.245\) and \(0.29\). Its Jensen density is \(0.05983670830\) within \(10^{-10}\). No assignment just from the global list could establish this property of the cut. At 512 poles the certificate agrees with the independent sequential dressing and polynomial argument in [finite-pairs.md](finite-pairs.md).

## 2. All-pole verification using a small matrix

[bigcheck.py](code/bigcheck.py) takes the correspondingly named input archives in [results](results/), at trial index zero. The stored doubles give exact values of \(z_i,\zeta_i,y_i=LY_i,L\) in
\[
                    b_i=\zeta_i e^{2\eta_i y_i}.
\]
No high-precision evaluation is needed to *propose* signs. The design mode uses a sequence of improving single-label flips. All claims are then checked by real and complex balls in python-flint. For each of the 12 cuts in a pair of fields use the exact finite identities (L3),(L7),(L8) in [local-law.md](local-law.md). Set
\[
       h_i=\exp(-2iz_i(x+2z_it)-2\eta_i y_i)\,\zeta_i^{-1}
                      \prod_{j\ne i}\beta_j(z_i)^{s_j}.
\]
Then \(d_i=s_i\log|h_i|\) and \(c_i=-2i\eta_i/h_i\) for the plus sign, \(-2i\eta_i\bar h_i\) for minus. In this section all marks refer to zero offset at the given cut.

The verifier checks positive heights between \(3/4\) and \(5/4\), mutual separation exceeding \(10^{-9}\), nonzero \(\zeta_i\) and \(d_i>-1\) for every label. It groups columns of identical sign pattern across the twelve cuts to evaluate the real shifts only once per group and row, via products of squared distance ratios followed by a half logarithm. It may ignore only labels **proved** to have \(d_i>t_*\) in the small matrix, with \(t_*=200\) in the individual checks. For the included labels evaluate \(h_i\) as a complex product with balanced multiplication. Inverting a large complex product in one operation is useful here. Sequential multiplication of thousands of rectangular balls can give excessive wrapping. Most operations use 192 bits, with 112 bits for the first pass on real shifts in the individual checks.

Let \(B\) denote the matrix of (L3) on the included labels, with consistent conjugate square roots. Use row-sum norm, and denote \(J=(I+B\bar B)^{-1}\), with bar entrywise. Solve the two systems for the components of the included vectors. In matrix form the equations are
\[
          u+Bv'=\sqrt c\, e_2,\qquad v'-\bar B u=\sqrt{\bar c}\, e_1.
\]
Thus the two components of \(u\) are \(-JB\sqrt{\bar c},J\sqrt c\). Adjoin identity equations with zero right side on excluded labels and zeros for their solution. The inverse norm of this padded system is at most
\[
                  \kappa=1+(1+\|B\|)^2\|J\|.
\]
Indeed for right sides \(a,b\) one has \(u=J(a-Bb)\), \(v'=b+\bar B u\). The inverse is enclosed by ball matrix inversion. All norms used in inequalities are upper bounds.

Let \(U\) bound the largest absolute component of the padded solution. Every \(|\sqrt{c_i}|\le3\) and the excluded ones have modulus at most \(s=2e^{-t_*/2}\). Every denominator in (L3) has modulus at least \(10^{-9}\), by separation or the height bound. Restoring omitted rows and columns changes the operator by at most \(e=3Ns\,10^9\) and each right side by at most \(s\). The verifier checks \(\kappa e<1/2\). By the Neumann bound the change of each solution component is at most
\[
                       \Delta=\kappa(s+Ue)/(1-\kappa e).
\]
Consequently each residue list in the first column of (L8) has total absolute error at most \(b_*=3N\Delta\) in addition to the enclosing balls. This includes the effect of excluded residues on included ones. The second column follows by Schwarz symmetry. Write \((f_i,g_i)^t=\sqrt{c_i}u_i\) for the retained first-column residues. Then
\[
 \begin{split}
       \int_{-\infty}^x |q|^2 &=
              4\sum_{s_i=+1}\eta_i-2\Im\sum_i f_i\quad\text{to error }2b_*,\\
       q(x,t)&=-2i\overline{\sum_i g_i}\quad\text{to error }2b_*,
 \end{split}
\]
by (11) and the first Laurent coefficient. Subtract at the two ends and divide by \(L\) for the mean intensity. All reported real numbers in the proof records for field components, intensities and Jensen densities are checked to absolute error \(10^{-10}\). Floating diagnostics such as inverse-norm displays are not used for proof decisions.

## 3. Hard and Jensen counts

Write \(\delta_i=(s_{i,R}-s_{i,L})/2\) for a given cell. The ordinary transmission is
\[
   a= B_\delta E_{R,11}E_{L,22}
             +e^{2izL} B_\delta^{-1} E_{R,12}(E_L^{-1})_{21},
       \qquad B_\delta=\prod_i\beta_i^{\delta_i}.
\]
Here \(E_L,E_R\) are the normalized matrices, with determinant 1. All closed test annuli stay a verified distance \(\gamma>0\) from all poles and reflected poles. The code takes the smallest radial separation from upper poles. This also works for their reflections because all probes are upstairs. On the annuli individual entries have upper bounds
\[
               M=1+\left(b_*+\sum_i(|f_i|+|g_i|)\right)/\gamma
\]
with the data of the corresponding endpoint. For the diagonal entries, further very small \(f_i\) may be dropped with their absolute upper bounds added to \(b_*\). Hence we have rational approximants
\(1+\sum_i f_i/(z-\alpha_i)\) for \(E_{11}\), and the one with conjugated coefficients and poles for \(E_{22}\), with uniform absolute error \(\epsilon\) equal to the enlarged \(b_*/\gamma\).

On each annulus bound from below \(g=L\Im z-\sum_i\delta_i G(z,z_i)\), keeping only positive charges in the sum. The routine propagation_bound covers the test annulus either with the outer disk or with angular and radial cells. A cell of turns-width \(1/n_s\), radii \(u,v\), is contained in a disk centered at its midangle and midradius of radius \((v-u)/2+\pi v/n_s\), by the chord bound. Use the disk and the radial interval to bound below both \(\Im z\) and each \(|z-z_i|\), taking the larger of the two valid bounds. Bound the distances to image points above by the disk and multiply the upper ratios before taking a logarithm.

For a given test circumference each diagonal winding is proved by recursive bisection of a full turn. About an arc midpoint \(w\), an arc of turns-width \(h\) on a circle of radius \(r\) lies within \(d=\pi r h\). Check \(D_i=|w-\alpha_i|>d\) at the retained poles for that approximant, using conjugates for the second entry. The exact entry on the arc differs from the approximant at \(w\) by at most
\[
                         \epsilon+\sum_i |f_i|d/[D_i(D_i-d)].
\]
If the resulting disk excludes zero the argument change along the arc is the principal argument between its two endpoints, since a disk excluding zero subtends angle less than \(\pi\). The code encloses the endpoint ratio argument separately including \(\epsilon\), requiring its absolute bound to be less than \(\pi\). Otherwise it splits the arc again. Summing and dividing by \(2\pi\) leaves a unique integer. Keep the minimum lower modulus bound over these arcs for each factor, \(m_R,m_L\). The verified inequality
\[
                    2g+\log(m_Rm_L)-\log(M_R M_L)>0
\]
implies strict dominance of the first term on the contour. Its winding equals that of \(a\) by the straight-line homotopy. Thus add the two diagonal windings and the known winding of \(B_\delta\) to count the actual zeros of the entire \(a\). This reasoning on the boundary does not require its two summands separately to be regular inside.

For Jensen counts integrate the monotone hard count \(n(r)\) in \(d\log r\) from \(1/5\) to \(29/100\) and divide by \(\log(29/20)\). Split initially at \(49/200\). Equal endpoint counts give an exact constant on the subinterval, and different endpoints enclose its entire range. Bisect only the latter intervals up to depth 34, using both bounds at termination. The final density passes the same accuracy check. There is no quadrature approximation in angle in this calculation.


## 4. Integer acceleration for checking an ensemble

[batchcheck.py](code/batchcheck.py) uses the same computation with one change to §2. In mode 0 we set \(t_*=170\) and bound the signed Green sums using integer intervals. Mode 1 uses the individual procedure. Either can fail to certify, for instance when a winding is insufficiently resolved. The archived outputs give the mode of each computation. The input archive is a zip of unmodified binary arrays including the sign witnesses. The replay recomputes the bounds for every actual observable and compares to the published numbers. The initial rounding checks an absolute error below \(5\cdot 10^{-11}\) and replay allows a discrepancy below \(4\cdot10^{-11}\). This implies the error bound of §2 even on a successful replay with different roundoff.

Here are details for [logbounds.cpp](code/logbounds.cpp). Enclose the real and imaginary coordinates of every pole in the unit interval based at its floor in units of \(2^{-29}\), by exact rounding in Arb. For absolute differences of integer coordinates \(d\) take endpoints \(\max(0,d-1),d+1\) and for the sum \(s\) of two imaginary coordinates take \(s,s+2\). Sum squares to enclose both squared distances in units of \(2^{-58}\). A positive lower bound on the direct one suffices for separation since \(2^{-29}>10^{-9}\).

For each positive integer endpoint \(v\) form \(b=\lfloor\log_2v\rfloor\) and \(k=\lfloor 8192(v/2^b-1)\rfloor\) by leading bit and shifts. Tabulate
\[
                   t_j=\lfloor 2^{24}\log(1+j/8192)\rfloor,\quad 0\le j\le8192
\]
with unique floors proved by real balls. Thus in units of \(2^{-24}\) the log is between \(bt_{8192}+t_k\) and \(b(t_{8192}+1)+t_{k+1}+1\). Subtract intervals for the two logs and use denominator \(2^{25}\) for the Green function. The common power of two cancels. Each pair contributes to both rows for each of the twelve cuts, swapping endpoints at negative signs. These integer bounds feed the same log margin test.

Input checks bound the absolute floors by \(2^{29},5\cdot2^{27}\) respectively. The largest sum of squares is at most \((2^{30}+1)^2+(5\cdot 2^{28}+2)^2<2^{62}\). All logarithm endpoints are nonnegative and below \(2^{31}\), including after upward rounding. With \(N\le65536\), each signed accumulation has absolute value below \(2^{47}\). C++ uses 64-bit signed integers for these operations, compiled with overflow traps. The count, bounds and table checks precede all pair operations. This approximation can increase the size of the retained matrices. It does not introduce a tolerance into the counts.

## 5. Independent direct receiver

**Numerical.** [bigread.py](code/bigread.py) saves uniform complex samples and the physical step size on \([-L,L]\) only, with \(48N\) steps per \(L\). Its measurement routine takes these two inputs, and knows the probe circles. The two cells split at the middle sample. It never sees the poles, signs, normings, expected counts, target density or the design code's intermediate results. It solves the direct differential equation. It evaluates both the Jensen measurements and the phase winding at radius \(0.245\). The winding starts with the larger of 1,024 and the next power of two at least \(L\) as the angular sample count, and also uses every other point. A mismatch or a phase step above 2 radians at full resolution can trigger doubling. No doubling was needed here. The phase step is a diagnostic, with absolute validation supplied by §§2–3.

For each row all 24 integer readings agree exactly at both angular resolutions. Spectral errors below are the largest absolute differences in the 24 Jensen **densities** at the indicated spatial steps per \(N\) and angular samples per circle. Intensity errors use all eight measurements at each spatial resolution. Entries are rounded up. The endpoint field comparison uses 12 complex values per row.

| \(N\) | largest phase step, full / half | Jensen 24,48 | 24,192 | 48,192 | intensity 24 / 48 | field at ends |
|---:|---:|---:|---:|---:|---:|---:|
| 512 | 0.531 / 1.062 | 1.71e−5 | 6.89e−8 | 7.29e−8 | 1.90e−6 / 4.75e−7 | 1.53e−13 |
| 2,048 | 1.140 / 2.280 | 7.57e−6 | 4.70e−7 | 2.93e−8 | 7.12e−7 / 1.78e−7 | 3.81e−13 |
| 4,096 | 1.077 / 2.153 | 2.99e−6 | 2.39e−8 | 2.89e−9 | 3.15e−7 / 7.87e−8 | 8.11e−13 |

Table entries compare with the stored midpoints. Add the proof tolerance, in particular for the last column. The full simulation uses a larger spatial domain and a different internal cutoff. The bounds in the 24,48 and intensity 24 columns also hold in comparison with that run's stored estimates. See [512](results/big_read_512_0.json), [2,048](results/big_read_2048_0.json), [4,096](results/big_read_4096_0.json). The separate scans are saved as big_scans and the raw signals as big_fields, with suffixes giving size and trial index.


## 6. Certifying the ensemble

**Computer-assisted.** For each pair we store the dyadic inputs and sign witnesses of §4 in `results/certified_N.zip`. For the exact reflectionless fields specified by that file, on both central unit cells and at both propagation planes, verify

* the three integer counts at each of radii \(0.20,0.245,0.29\),
* the three Jensen densities for the outer two circles of that range,
* and the intensity of each cut.

The labels in the archive are **inputs to the verification**, not to the receiver. This test distinguishes two issues. Are the exact ordinary cut-field observables close to the kinetic prediction, and how far are the readings from sampled records from those exact observables? The latter comparison includes the waveform calculation, spatial and angular discretization errors together, for the archived numerical readings. It does not require a pointwise roundoff model for the original simulation. For the different question of rigorously certifying exact scattering solely from a sample file, see [field-only.md](field-only.md).

To repeat the verification of the four archives and summary use `bash submission/reproduce.sh ensemble`. For each size `N` this checks the observable table `results/certified_N.json` before [certstats.py](code/certstats.py) uses it. The verifier always rejects an inconclusive comparison. For example, in trial 171 at 4,096 poles the B right cell after propagation gained a zero on the left-moving band between radii .20 and .245, from 198 to 199. Resolving the change for the Jensen integral required finer angular bisection than the original depth limit 46. Improving the coefficient accuracy alone did not resolve it. The current verifier permits 90 angular bisections, with unchanged acceptance criteria and unchanged depth 34 in radius. The original input passed.

The [summary computation](results/certified_summary.json) uses 160-bit balls, with the stored dyadic readings of the field receiver taken exactly. For a certified scalar entry it uses the stored midpoint with \(10^{-10}\) radius. An integer count is divided by the exact stored binary64 \(L\) to make a density. All reported means, sample standard deviations and their quotients by the square root of the number of pairs are verified within \(10^{-8}\) of the numbers in that JSON. For differences it also reports rigorous upper bounds for the RMS and maximum absolute error. Two counts in brackets enclose the number of trials passing a strict inequality. The standard errors are descriptive statistics of a finite list. The enclosure proof does not place the expectation under the ideal continuous sampling law inside an empirical confidence interval. In particular this is not a certification of the RNG.


### Complete results

**Computer-assisted.** All 1,024 pairs passed, using mode 0. The certificate includes 24,576 central band readings at radius .245 (three bands times two arms times two unit cells times two planes per pair), also the counts at .20 and .29, the corresponding Jensen populations, and 8,192 mean intensities. In 988 of these readings the counts at the two extreme radii differ, accounting for 1,002 zeros between them. The finite population observable cannot in general be replaced by a count of labels with no treatment of the cut. The six cases that needed finer angular subdivision in the original run were indices 171 at 4,096, 40 at 2,048, 146, 187, 198 at 512 and 222 at 128 poles. All passed with the original dyadic data. The stored arrays also passed the optional replay against the generation seeds.

| \(N\) | Pairs | Downstream \(\mathcal C\), mean (SE) | Downstream \(\mathcal S\), mean (SE) | Mean hard \(\mathcal S\) | Both positive | Nonempty annuli |
|---:|---:|---:|---:|---:|---:|---:|
|128|256|.424914 (.009507)|.080654 (.001635)|.080716|255|231|
|512|256|.434036 (.004058)|.081675 (.000688)|.081665|256|252|
|2,048|256|.443401 (.002016)|.083293 (.000340)|.083291|256|256|
|4,096|256|.442216 (.001467)|.083538 (.000218)|.083537|256|249|

Numbers here summarize the true finite waves, with rounded figures from the ball table. The population contrast uses the Jensen weight except in the dedicated hard-count column. At 128 poles trial 85 is a genuine sign reversal. Its \(\mathcal C\) is in \([-.007374,-.007373]\) downstream, with positive \(\mathcal S\). For **each** of the 768 larger pairs, both independently certified inequalities \(\mathcal C>.225,\ \mathcal S>.0425\) hold. These thresholds are half the respective upper endpoints of the earlier, wider continuum bounds.

**Error of the independent receiver.** The next table gives *upper* bounds for absolute discrepancies between the archived field-only readout and exact finite-wave values. The first two columns are RMS on downstream paired contrasts, the next two are maxima on those same contrasts, the last two are maxima on the individual central cell measurements pooled across both planes and arms. Comparisons use the Jensen weight in both instruments, including the logarithmic transition. Relative phase and sample alignment are those of the saved numerical experiment.

| \(N\) | RMS \(\mathcal C\) | RMS \(\mathcal S\) | Max \(\mathcal C\) | Max \(\mathcal S\) | Max intensity | Max band density |
|---:|---:|---:|---:|---:|---:|---:|
|128|1.558e−5|3.355e−5|9.822e−5|3.997e−4|4.444e−5|3.997e−4|
|512|3.404e−6|1.395e−5|2.344e−5|1.603e−4|1.265e−5|1.687e−4|
|2,048|9.610e−7|3.437e−6|4.929e−6|3.961e−5|4.127e−6|3.779e−5|
|4,096|4.240e−7|1.598e−6|2.030e−6|7.592e−6|1.071e−6|2.205e−5|

**Comparison with the kinetic equation.** Run [the rational comparison](certificate/compare.py) after the [signed residual verification](certificate/README.md) and the ensemble verification. It propagates all scalar uncertainties, including those in sample variance estimates, without assuming a distribution for the paired contrasts. Each pair in a table entry is ordered \((\mathcal C,\mathcal S)\). The middle column bounds the absolute discrepancy of the certified list mean from **any** value in the continuum enclosure, in units of that list's paired standard error. The final column gives a lower bound for its distance from zero, the free prediction, in the same units.

| \(N\) | Distance from kinetic, at most | Distance from free, at least |
|---:|---:|---:|
|128|(2.021, 1.779)|(44, 49)|
|512|(2.487, 2.745)|(106, 118)|
|2,048|(.421, .792)|(219, 244)|
|4,096|(1.302, 1.764)|(301, 383)|

At 4,096 poles the entire kinetic intensity enclosure is **above** the list mean, with gap in [.0003358, .0019089]. The list mean for the spectral contrast lies within its enclosure. See [comparison.json](results/comparison.json) for unrounded bounds. These comparisons make no assertion about statistical significance at hundreds of standard deviations. They separate the arithmetic uncertainty, the discrepancy of the direct readout and the visible finite-list scatter.

