# A steering-tolerant blind test with a confidence bound on photon advantage

**Computer-assisted theorem and proposed experiment.** Keep the blind laser experiment of [D12](PULSES.md), including the time-resolving camera, all same-pulse coincidences and binary readout. Now allow a **shared 2% linear steering error** and a **common offset of 0.005** in the image coordinate. A linear error alone can displace a vertex 50 times the pure-placement example in D12. The axial and diagonal images still agree through degree three under this deformation. At the same budget, **over 91.2%** correct is guaranteed for the one counted port under the simultaneous assumptions here, against **under 74.8%** for any ideal camera rule. The camera would need **over four times the nominal dose** to match 91.2% in this experiment. These are worst-case bounds. The stage error bounds here are tighter than in D12. The distorted-source option has its own predeclared test.

**Decision.** At least **171 wins in 200** has camera probability below **0.000167**. The power is above **0.9971**. Use the same 120 million nominal mean incident photons over 20 minutes of live illumination at 10 MHz. The optional correlation control has a separate ledger. The nominal local prediction remains 97.8974%, with 191–199 wins in the 95% prediction interval. Independently of a detailed model of the actual receiver, §6 gives a **99% one-sided confidence bound from the score**. For example, 196 wins would certify a lower bound of **4.82** on the ideal camera dose ratio to match the average conditional success probability. These examples use hypothetical counts. There have been no laboratory runs.

## 1. What the new allowance means

Use one private uniformly random command per laser slot, independently over slots as in D12. At the eight azimuths $\theta_k=k\pi/4$ let $z_k=(\cos\theta_k,\sin\theta_k)$. The two images use even and odd $k$ respectively. Replace the nominal locations by
$$
       x_k=a+d M z_k,\qquad d=1/4,\qquad
          |a|\le0.005,\qquad \|M-I\|_{\rm op}\le e=0.02 .           \tag{U1}
$$
$M$ is real, not necessarily symmetric. The offset and matrix are common to the two images in a round. They may be known perfectly to the camera. Translation cancels from its comparison by changing image coordinates. The maximum physical radius in this separate binary test is 0.26. To keep actual support within 0.25 impose $|a|+d\|M\|\le0.25$ as well, for example with a small common reduction of steering gain. All bounds still hold under this option. These are finite tests of known orientations, separate from the small-support asymptotic reconstruction problem.

* For a steering system with two voltages, calibrate a common offset and a real two-by-two response matrix. Compare the eight actual waveforms with **one** affine map, with singular error $\|M-I\|$ as in (U1). Gain imbalance, nonorthogonality and angular registration can all contribute. A command-dependent residual is a different error, with the smaller allowance of D12. Neither fitting a matrix nor comparing the spot centers alone verifies that allowance.
* Use the same D12 brightness assumptions, $\mu=0.01$, fractional power bound $b=0.0003$, mean fractional error bound $b_0=0.0001$. Retain the single-photon square-root distance tolerance $\xi=0.00007$ relative to each **deformed** point and the common tag law. Include timing, every temporal mode label and any distinguishable marks available to the comparator as in D12. The two positions in a given two-photon pulse refer to one private command. No accessible trigger message or timing pattern may reveal the command. This is still a stringent source requirement.
* In the local receiver use $c_x,c_y\le0.0006,\ w\le10^{-6}$ in D10. Keep the bounds $\eta\in[0.45,0.55]$ common to both images, dark mean at most $3\cdot10^{-8}$ per gate, and $s=\xi+0.0002$ for the total residual root-power error on a deformed point before the common efficiency. The root-power condition must be checked separately from the camera constraint, or both follow from the stronger field assumptions in D12. Use a fixed response per command, independent thinning within a pulse, a fully recovered binary detector on each pulse and independent slots. The same apparatus and phase settings are used for the two images. A common dark rate is required within a round.
* Use 30 million slots per batch and an independent fair swap in every round. Keep the two totals, break ties by a fresh fair coin and commit before the next round. Use mode **affine** in [pair_readout.py](pair_readout.py) as in [LAB](LAB.md). The mode must be chosen before the study. Never retain only the best-performing score or calibration. Validate source conditions independently. The camera ceiling assumes the same private, order-independent preparation mechanism throughout the comparison.

The certification below controls the entire plane and all admissible matrices at once. It does not use an estimate of $M$ calculated from the test data.

## 2. Steering expansion and the one-click bound

Use the intensity units and notation of [D9](AIRY.md). Write
$$
       F(y)=f(|y|)^2,\qquad
       \int F(y)\,\frac{r\,dr}{2}\frac{d\theta}{2\pi}=1 .
$$
Translate by $d v$ in the image plane, identifying the vector $v$ with a complex number. The degree-$k$ terms at angular index $h$ with $k\ge |h|$ and the same parity are
$$
 (-1)^k C_{k,|h|}(r) \exp(-i_{\rm imag} h\theta)
                          v^{(k+h)/2}\bar v^{(k-h)/2}.
$$
For $h\ge0$ put $p=(k+h)/2,\ q=(k-h)/2$. In D9's notation
$$
 C_{k,h}(r)=
       d^k\sum_{j\ge p} c_j\binom jp\binom jq r^{2j-k}
      =\frac{(d/2)^k}{p!q!}\,\mathcal D_h\mathcal L^q F(r).
                                                                    \tag{U2}
$$
The first formula follows by expanding the two conjugate powers, the second by the directional derivative argument of D9 §3. We retain $0\le k\le13$ for a single intensity.

### Selecting angular powers

A vector $v=M z$ for $|z|=1$ can be written $z+\alpha z+\beta\bar z$ with $|\alpha|+|\beta|=\|M-I\|_{\rm op}\le e$. The norm equality follows by choosing the relative phase of the two error terms to align them. The half-difference of the two commanded averages of $z^l$ is one at $l=4$ modulo eight, and zero otherwise. In a product $v^p\bar v^q$ each error factor changes the nominal index $h=p-q$ by at most two and the coefficient mass of the terms with $j$ error factors is at most $\binom kj e^j$. No harmonic of magnitude four can be produced at $k<4$. Therefore a bound on the absolute half-difference is
$$
 A_{k,h}=
 \begin{cases}
 0 & k<4\ \text{or $k$ odd},\\
 (1+e)^k & h=4\bmod 8,\\
 (1+e)^k-1 & h=2\bmod 4,\\
 (1+e)^k-1-ke & h=0\bmod 8 .
 \end{cases}                                                       \tag{U3}
$$
Only indices of the correct parity are used. This also proves exact matching of polynomial moments through degree three. The same bound holds for the product of terms from **two** intensities at a common command, now using the sum of the degrees and the sum of the signed indices. That is essential for the pulsed test.

For either one-click square density, before the $\xi$ and brightness perturbations, retain the undeformed zero harmonic $\sum_{k\ {\rm even}} C_{k,0}$ in a lower bound. For each even term of signed index $h$ subtract $|C_{k,|h|}|$ times
$$
          B_{k,h}=(1+e)^k-1+
                         {\bf1}_{\{h\ne0,\ 4\mid h\}}.
$$
This counts the unperturbed nonconstant harmonics surviving a square average and all errors by absolute sum. Odd terms vanish. Subtract the remainder for a common lower bound $p_*$. For the half-difference, the angular rms is bounded by
$$
        \left[\sum_{h=-13}^{13}
              \left(\sum_{k} A_{k,h}|C_{k,|h|}|\right)^2
                                  \right]^{1/2}+\text{remainder}  \tag{U4}
$$
by angular orthogonality. Use (A2) of D9. The result of [affine_bound.py](affine_bound.py) at $e=0.02$ is the squared-distance bound
$$
                       h_1<6.307\cdot10^{-8}.                     \tag{U5}
$$

### Interval and remainder details

Use D9's $R=64,H=64,W=2^{164},K=7,N=240$. For (U2) with $r\le R$ retain $j\le N$. At the midpoint $x/(2H)$ of the radial cell use the function cell of D12's pulse_bound.py for the Taylor terms through degree $K-1$ in the centered normalized cell coordinate. The numerator of the coefficient is as in (U2) times $R^{2j-k}$, scaled for the $l$th Taylor term by $\binom{2j-k}{l}/R^l$. The multiplier after Horner is $(R/x)^l(r/R)^{k\bmod2}$ with $r$ the midpoint. This restores the odd power and includes the factor $(2H)^{-l}$ as in D12. Add the rounded Horner errors there and, in intensity units, at most
$$
   \frac{(2d)^k}{k!}\left[
        \sum_{l=0}^{K-1}
          \frac{2^l(2R)^{2N+1-l-k}}{l!(2N+1-l-k)!(2H)^l}
                         +\frac{H^{-K}}{K!}\right].
$$
The real Taylor estimate for plane waves of frequency at most two proves this error by taking the displacement derivative of order $k$ before angular extraction. The whole deformed intensity remainder through degree 13 is bounded by $[2d(1+e)]^{14}/14!$, including any command average. Apply the one-click bounds above on each interval by absolute Taylor sums, integrating the measure exactly as in D9.

For $r\ge R$ use D9 §3 on **each** term of (U2), with the same quadratic form in $w,w'$ and the corresponding fixed powers of $d$. The Cauchy error in units of $E/r^3$ is
$$
                2\cdot300^2\frac{[(1+e)/16]^{14}}{1-(1+e)/16}.
$$
This follows by holding the deformed direction fixed and using the increased displacement length. Bound each homogeneous form in the error and numerator terms by the maximum absolute diagonal bound plus half the absolute mixed bound. Lower bound the two nominal diagonal coefficients separately, subtracting half the mixed magnitude and all errors. Apply the last integral in D9 §3. All factors $A,B$ used with integer intervals in the core are rounded up on a $10^{-15}$ grid, upper square roots use ceiling integer square roots, lower ones use floors. Both denominator coefficients and all core lower bounds are checked positive.

## 3. The deformed two-click law

Define $F_0(r)$ as the true **undeformed** continuous-angle intensity mean of D9. Write $F_h(r)$ for its other angular coefficients as in D12. In absolute-index order they are sums over $k$ in (U2), with the harmless common half-turn convention. Let $p_{IJ}$ be the dimensionless lower bound in D12 §2 on the average over the eight nominal vertices of the product of two intensities, divided by $F_0(r)F_0(r')$, for radial bins $I,J$. These are obtained anew for the interval data here.

### Controlling the denominator by a field estimate

For all $r$, angular directions and $|s|\le0.27$ with $r+s\ge0$, we use
$$
        d\,|f'(r+s)|/\sqrt{F_0(r)}\le9/4 .                       \tag{U6}
$$
For $r\le3$ the core check gives $F_0\ge1/256$ and $|f'|\le1/2$ by the pupil second moment. For $r\ge3$ the check is
$$
                  F_0(r)\ge0.023\,(f(r)^2+f'(r)^2).
$$
In the core use $\mathcal L f^2=2 f'^2-2 f^2-4ff'/r$, so by $2|ff'|/r\le f'^2/8+8f^2/r^2$ the energy is at most $(199 C_{0,0}+2304 C_{2,0})/63$. At large radius use $f^2+f'^2\le(1+3/(2R))^2 E/r^3$ in D9 units. Finally $(f^2+f'^2)'=-6 f'^2/r$ bounds growth of the root energy on translation by $(1-0.27/3)^{-3}$, proving (U6).

Let $u=9e/4$. Changing a nominal amplitude to its deformed value costs at most $u\sqrt{F_0}$ by (U6), since the entire segment of both translations has length from the origin at most $d(1+e)$ in displacement space. The rms of a nominal amplitude over the eight vertices is at most $1.001\sqrt{F_0}$, by the relative remainder after the fifth harmonic, checked below. Expand the difference of the two products of amplitudes. Their rms difference over eight commands in units of $\sqrt{F_0 F'_0}$ is at most $u(2.002+u)$. Consequently the transformed mean of the two joint densities is at least $F_0 F'_0\, b_{IJ}^2$, where
$$
                        b_{IJ}=\sqrt{p_{IJ}}-u(2.002+u) .         \tag{U7}
$$
The code rounds $b_{IJ}$ down, retaining a minimum above 0.1245 over the full plane.

### Controlling the numerator in two angles

For each bin compute upper bounds
$$
              X_{I,k,h}\ge\int_I
                 \frac{|C_{k,|h|}(r)|^2}{F_0(r)}\,\frac{r\,dr}2 .
$$
For a fixed pair of signed external angular indices $h,g$, the rms of the truncated half-difference, with weight $1/(F_0 F'_0)$ on the two radial variables, is bounded in bin pair $I,J$ by
$$
         D_{IJ,h,g}=
            \sum_{k,l} A_{k+l,h+g}\sqrt{X_{I,k,h}X_{J,l,g}} .
$$
This uses (U3) at the shared vertex followed by the triangle inequality, then separation of the two radial integrals. Distinct **external** index pairs are orthogonal by Parseval. The inequality $(\sqrt p+\sqrt q)^2\ge p+q$ now gives a squared-distance bound for this part of
$$
                     \sum_{I,J}\frac{2}{b_{IJ}^2}
                                   \sum_{h,g}D_{IJ,h,g}^2 .
$$
The full transformed single intensity remainder is checked to be at most $v F_0$ with $v=10^{-7}$ everywhere by the preceding radial estimates. Either product differs from the product of its degree-13 truncations by at most the two cross terms and the squared error. On averaging over all eight commands, including the absolute bound for a signed average, this costs at most $(2v(1.001+u)^2+v^2)F_0 F'_0$. Add to the **square root** of the displayed bound
$$
            \frac{\sqrt2\,[2v(1.001+u)^2+v^2]}{\min b_{IJ}}
$$
since the normalized integral of $F_0$ is one. Squaring the sum gives the result checked in [affine_joint.py](affine_joint.py),
$$
                         h_2<3.203\cdot10^{-5}.                  \tag{U8}
$$


### Verifying all bins, including the outer field

Use D12's interval rule for $F_h/F_0$ through $h=5$ and lower-endpoint bin rule for $F_2/F_0$ with steps $0.01$. Here each $F_h$ is computed by summing (U2) through degree 13 before bounding the normalized ratios. Add D9's undeformed degree-13 remainder to each included harmonic. Add twelve times that remainder to twice the sum of the absolute retained terms for indices $h>5$ to bound the discarded angular part. Indeed the error itself plus its eleven projections is bounded by twelve times its supremum. The code checks relative error after the fifth harmonic below $0.001$, so the eight-command average of the full intensity is at most $1.001 F_0$. Use lower of pulse_bound.py unchanged for the $p_{IJ}$ lower bounds. In particular both signs of the second harmonic are allowed. For the finite radial cells, use the bounds on individual $C_{k,h}$ in §2 above, squaring absolute upper endpoints and dividing by the lower denominator, with the exact radial weight $x/(4H^2)$.

For the outer region use the two homogeneous charts $(1,t),(t,1)$ on $-1\le t\le1$ as in D12 on the forms multiplying $E/r^3$. In each chart divide the quadratic by $1+t^2$. Omit this denominator temporarily, since it cancels from ratios. Use $D=1024$, midpoint $s/D$ for odd $-D<s<D$, half-width $1/D$ and coefficient scale $A=10^{25}$. Express forms in the central coordinate $D t-s$. In a form with scaled coefficients $a,b,c$ for constant, linear and quadratic terms, multiply through by $D^2$ to obtain
$$
        [aD^2+bDs+cs^2,\quad bD+2cs,\quad c] .
$$
Include coefficient errors bounded at $|Dt|\le |s|+1$, with a unit of rounding at scale $A$. Add remainder bounds multiplied by $A[D^2+(|s|+1)^2]$ where applicable. This is the data for the same ratio and grouping rule. The integral upper bound for a single term in this cell, with upper absolute value $U$ and lower zeroth harmonic $\ell$ in these units, is
$$
 \frac{27}{20}\frac{1/R^2+1/(3R)}{1-3/(4R^2)}
            \frac{2D\, U^2}{A\,\ell\,[D^2+(|s|-1)^2]^2} .
$$
To verify it use the phase $\psi$ of D9. Each chart covers half a phase period up to endpoints, with $|d\psi|=|dt|/(1+t^2)$. An additional $1/(1+t^2)$ occurs once from squared numerator divided by the zeroth coefficient. Sum the $r^{-2}$ bounds over periods from $R$ as in D9, using $\pi>3$. This assigns all the outer contribution according to the same ratio bins as the finite core, without truncating the tail in radius.

The code sums the $X$ upper bounds rounded up to units of $10^{-30}$ and uses upward integer square roots before multiplication. It rounds $A_{k+l,h+g}$ up in units of $10^{-12}$. It uses both symmetries of the result, exchange of the two bins after summation over indices and simultaneous sign reversal of the angular indices. No term of odd total degree survives. The bounds cover 53 bins, including both radius charts and the entire core.

## 4. Time-resolving camera with brightness errors

Apply D12 §3, with (U5) and (U8) for the one- and two-click terms. For three or four clicks use the nominal $h_j$ there and increase the bound on the **root** distance by $\sqrt j\,d e$. This follows by coupling corresponding commands, since the displacement from the undeformed locations costs at most $d e/2$ on each side after removing the common offset. For every $j\le4$ use $d(1+e)$ in place of $d$ in the brightness-weight term in $B_j$ of D12, since all point locations lie this close to the common center. The proof of that term still applies by using the centered reference amplitude translated by $a$. The remaining shape and tag error term $2\sqrt j\,\xi$ is unchanged. For five or more clicks use the same geometric bound as in D12. The resulting squared slot distance divided by $\mu$ satisfies
$$
                       x<4.702\cdot10^{-7}.
$$
Insert this in D12's order formula. At nominal $N=300000$ per batch the camera success probability is below $0.748$. Even at $4N$, adding slots at the same allowed brightness, it is below $0.912$. These inequalities are checked by integer and rational operations in [affine_test.py](affine_test.py).

## 5. Optical score with common deformation

Write $c=0.0006$ and $r_0=de+0.005$. For a point $(x,y)$ let
$$
   L(x)=\mathbb E_t\sin^2(xt_1),\qquad
   Q(x,y)=\mathbb E_t\sin^2(xt_1)\sin^2(yt_2),
$$
with the uniform pupil $t$. The pre-efficiency power before the residual field error is
$$
    w+(c_y-2w)L(x)+(c_x-2w)L(y)
                            +(1-2c_x-2c_y+4w)Q(x,y).
$$
This is D10's reflection decomposition. The marginal coefficients have modulus $\le c$ and the last coefficient belongs to $[1-4c,1]$. Direct integration gives $\mathbb E t_1^2 t_2^2=1/24,\ \mathbb E t_1^4 t_2^2=1/64$ by polar coordinates. Therefore
$$
     \frac{x^2y^2}{24}(1-(x^2+y^2)/8)
                  \le Q(x,y)\le \frac{x^2y^2}{24}
$$
by $u^2-u^4/3\le\sin^2 u\le u^2$ and positivity here. For A, $|xy|\le dr_0+r_0^2/2$ by expansion about an axial command. An upper bound on either square's $Q$ is $q_c=(d+r_0)^4/96$.

Let $\delta$ denote average on B minus average on A. The shared affine map gives
$$
       \delta(x^2 y^2)
             =-\frac{d^4}{4}\Re[(M_{11}-i_{\rm imag} M_{12})^2
                                      (M_{21}-i_{\rm imag} M_{22})^2]
                \ge \frac{d^4}{4}(2-(1+e)^4).
$$
Indeed terms involving the offset vanish by matching through degree three and only the two fourth harmonics remain. Each row as a complex number changes by at most $e$, so the product changes from $-1$ by at most $(1+e)^4-1$. The same fourth-harmonic identity for one row gives $|\delta(x^4)|\le (d^4/4)(1+e)^4$ and likewise for $y$. Since $L(x)=x^2/4-x^4/24$ up to a remainder at most $|x|^6/288$ by D9's series, the pre-residual gap has lower bound
$$
 \begin{aligned}
    G_0={}&(1-4c)\left[\frac{d^4}{96}(2-(1+e)^4)
                                     -q_c(d+r_0)^2/8\right]\\
          &-2c\left[\frac{d^4}{96}(1+e)^4+2(d+r_0)^6/288\right].
 \end{aligned}
$$
Use uniform power caps
$$
    U_A=10^{-6}+c(d+r_0)^2/4+(d r_0+r_0^2/2)^2/24,\quad
    U_B=10^{-6}+c(d+r_0)^2/4+q_c .
$$
The root-power perturbation reduces the gap by at most $2s(\sqrt{U_A}+\sqrt{U_B})+s^2$. Put $V_i=(\sqrt{U_i}+s)^2$. The relative command power errors can cost another $b(V_A+V_B)$.

For the Poisson comparison first thin both hypothetical detected records to efficiency $0.45$ and restore the common dark rate if necessary. This can only decrease optimal ordering success, which is attained by the higher count rule for two ordered means. At that efficiency the smaller mean is at most $N(1+b)(0.45 V_A+3\cdot10^{-6})<2.698$ and the gap is at least $0.45N$ times the corrected gap just computed, exceeding $4.148$. D10's ordering calculation applies with the unrounded bounds. For real binary records the coupling penalty from D12 §4 uses the **upper** efficiency and is at most
$$
    3(30000000)\left[\mu(1+b)(0.55 V_B+3\cdot10^{-6})\right]^2
                       <0.0000128 .
$$
After this penalty the rational success lower bound exceeds 0.912. The binomial bounds in the decision rule follow from the two conditional probabilities as in D10. These proofs also apply if the common hardware and deformation change between rounds while meeting the conditional assumptions in each round. The nominal prediction and 95% range use identical independent rounds at the D12 nominal means.

## 6. A confidence bound from the reported score

**Proved, same rule in three experiments.** This reporting step uses no lower bound on the actual optical success. It still assumes the predeclared blind experiment, the budget and the source and side information model needed for the **camera** ceiling. It makes a fixed-horizon confidence statement for the average conditional win probability of the protocol actually run. It is not a guarantee about future runs after instrument changes.

Let $X_i$ be the win indicator in round $i$ and $p_i$ its conditional expectation given the full trial history strictly before that round. Use $n$ rounds, $W=\sum_i X_i$ and $\bar p=\sum_i p_i/n$. Given the fresh blind orders the $p_i$ may vary. For either $a=2$ or $a=5$ the random variable
$$
                 a^W\bigg/\prod_{i=1}^n (1+(a-1)p_i)
$$
has expectation one by sequential conditioning. So does the arithmetic average of the two variables. By the arithmetic-geometric mean inequality this average dominates
$$
                \tfrac12\{2^W/(1+\bar p)^n+5^W/(1+4\bar p)^n\}.
$$
Use as lower confidence bound the largest $p$ on the grid $0,10^{-5},\ldots,1$ for which this last expression with argument $p$ is at least $100(1+10^{-6})$, or zero if none. By Markov's inequality and monotonicity, the probability that this exceeds $\bar p$ is at most $0.01/(1+10^{-6})$. The small reserve covers the optional private source check in D15. Fix both bets, the grid and the final analysis time before taking data. This calculation is separate from the binomial test against the camera, which can use the sharper known conditional probability ceiling on each round.

The scorer finds the largest multiple of $0.01$ for which the corresponding camera ceiling is strictly below the lower confidence bound, returning zero if no positive ratio is certified. For dose multiple $t$ per batch the ceiling is
$$
    \frac12+\frac12\sqrt{1-\exp(-2tN x')}.
$$
Use $x'=x$ of D10 (Q2) for **square**, $x'=x/(1-\mu x/2)$ from D12 for **pulse** or this chapter for **affine**, always with the appropriate simultaneous source tolerances. The exponential is bounded below as in D10 by a Taylor polynomial through degree 11 at one eighth of the argument raised to the eighth power. The reported threshold searches arguments below 8 only, conservatively. Thus with at least 99% coverage, even matching the mean conditional win chance requires the ideal camera to exceed the reported uniform per-batch dose multiplier when positive. Use the same budget in each round, adding pulse slots at the permitted brightness for pulsed versions. These are ratios of nominal incident exposure units under the specified bounds on actual flux. The comparison does not give the camera license to brighten individual pulses, change the prepared state, access hidden steering bits or repartition a total dose adaptively among the rounds.

| Predeclared model | Hypothetical score | Lower win probability | Lower dose ratio |
|---|---:|---:|---:|
| D10 square | 82/100 | 0.67458 | 1.16 |
| D12 pulse | 168/200 | 0.74325 | 1.19 |
| D13 affine | 171/200 | 0.76147 | 1.13 |
| D13 affine | 191/200 | 0.89045 | 3.33 |
| D13 affine | 196/200 | 0.93122 | 4.82 |
| D13 affine | 199/200 | 0.95864 | 6.52 |

Each row is checked by dose_lower in [pair_readout.py](pair_readout.py), using the rounded-up camera bounds and rational arithmetic. The nominal 95% score interval in D13 maps to 3.33–6.52 for the **reported lower limit**. This range describes shot noise in that limit, not an upper bound on the true ratio. Apply the reporting guarantee to one predeclared primary study only. Controls or multiple comparisons require their own statistical plan.

