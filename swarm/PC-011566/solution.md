# PC-011566 · Testing the link between soft modes and tunneling states in a small glass sample

**Partial result.** This pilot neither confirms nor refutes Ji’s prediction for the density of tunneling two-level systems (TLS). Of 47 distinct nonlinear directions, 36 fall in the frequency interval and none in the required band. The sample band estimate gives $\widehat n_0=0$ for all seven ensembles in the common energy bin. No accepted path has a gap in that bin, so the direct-to-predicted ratio is undefined. An empty band in such a small library says little about the population density. The earlier ratios used a Gaussian-smoothed variant in place of Ji’s band estimate. We withdraw those ratios and the claim of agreement across interactions. All the $10E_{\rm thr}$ windows, and all the $3E_{\rm thr}$ windows at $\Lambda=0.060$, extend outside $E<W$.

In the pooled path library, candidates with small barriers, small asymmetries and low estimated action tend to pass the broad selection cuts. The selection rule uses asymmetry itself. These rankings do not identify what controls the number of TLS per volume and energy across glasses.

## 1. Sample and question

We use the same 30 reference minima to calculate the soft-mode spectrum and to start the search for transitions. Each glass contains $N=500$ unit-mass particles at number density $\rho=0.58$. Diameters have density proportional to $\sigma^{-3}$ on $[1,2.22]$, with
$\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$.
In $q=r/\sigma_{ij}$ we use $q^{-12}$ (IPL12), $q^{-6}$ (IPL6) or $4(q^{-12}-q^{-6})$ (TLJ). A polynomial in $1,q^2,q^4$ makes the value and first two derivatives vanish at 1.25 for the repulsions and 1.75 for TLJ. All energies and frequencies below are in simulation units, with $\hbar=\Lambda$.

The finite swap Monte Carlo preparations are indexed by their nominal parent temperature $T_p$. The mean quenched energy per particle $e_{\rm IS}$ actually rises from 2.302 to 2.428 for IPL12 on going from 0.35 to 0.18 and from 1.100 to 1.198 for IPL6 on going from 0.35 to 0.09. We do not have a calibrated monotone stability series.

The earlier comparisons in the problem record address different observables. [Mocanu et al., Fig. 10](https://arxiv.org/html/2209.09579v3) compare the harmonic quartic amplitude and TLS density at matched exploration time. [Ciarella et al.](https://arxiv.org/pdf/2212.05582) screen candidate transitions using their properties. [Cang and Wang, Fig. 3](https://arxiv.org/pdf/2612.13895) compare near-threshold counts with integrated soft-mode counts. Here we ask whether we can resolve the nonlinear *band* term in the same samples as the paths, and what the path rankings can tell us independently of that comparison.

## 2. Counting the nonlinear modes

### 2.1 Definition and estimator

In the convention of [Ji, Eqs. (1), (9)–(10) and Fig. 2](https://arxiv.org/pdf/2112.10105),
$$
U(s)-U(0)\simeq \tfrac12\omega^2s^2+\kappa s^3/3!+\chi s^4/4!,
\qquad x=\frac{|\kappa|}{\sqrt{\chi}\,\omega}.
$$
For $\chi>0$, the additional stationary points first appear when the discriminant $\kappa^2/4-2\chi\omega^2/3$ of $U'(s)/s$ reaches zero, at $a=\sqrt{8/3}$. At equal well depths the quadratic factor of $U(s)-U(0)$ after removing $s^2$ has a double root, giving $b=\sqrt3$. The estimator uses the narrow region $a\le x\le b$. The submitted upper bound $1.25b$ admitted points beyond the equal-depth line. Applying just the corrected limits to the original 56 values gives zero hits even before removing repeats.

Ji’s $f$ is a density ratio, $\kappa_0 P(\omega_0,\kappa_0)/\int P(\omega_0,\kappa)\,d\kappa$. Here $\kappa_0=\sqrt{3\chi}\,\omega_0$. Estimating a density requires the band width as well as the number of hits. To make the numerical convention explicit, set $u=\omega/\omega_D$ for each refined mode, $y=ux$, $I=[0.04,0.16]$ and $u_0=\omega_0/\omega_D$. Count $m$ distinct directions in $I$ and $k$ of those with $au\le y\le bu$. In the normalized coordinates of Fig. 2 we divide $k$ by the wedge area $(b-a)|I|\bar u$, with $\bar u=0.10$, and $m$ by $|I|$. Multiplying the ratio by $y_0=b u_0$ gives
$$
\widehat f_{\rm band}(u_0)=\frac{b u_0}{(b-a)\bar u}\frac{k}{m}\qquad(m>0).
$$
This uses each direction’s own $\chi$ for $x$ and a broad frequency average in place of conditioning at a point. For $m=0$ we report a missing estimate. With $k=0$ every finite density normalization gives zero for $m>0$.

### 2.2 Refinement and repeats

We keep the submitted harmonic seeds with participation ratio $1/(N\sum_i|\mathbf z_i|^4)<0.12$ for a unit vector and $\omega_h<0.35\omega_D$ for the configuration. We refine each by minimizing
$3\ln(\mathbf z^T H\mathbf z)-2\ln|U^{(3)}[\mathbf z,\mathbf z,\mathbf z]|$
using L-BFGS-B with normalization and translation removal. We use the square root of the resulting curvature for $\omega$ and local analytic directional derivatives for $\kappa,\chi$. Only the reference structure enters. We retain the submitted 80-iteration, five-point finite-difference calculation ($h=0.010$) for comparison, then allow up to 800 iterations with tighter tolerances. The sign of a direction is immaterial.

Within each configuration, visit seeds by increasing $\omega_h$ and retain a direction only if its absolute dot product with every retained direction is below 0.99. Count the retained vectors once for both the band and the median $\chi$. The harmonic mode count used in the spectrum still includes distinct eigenvectors that refine to the same direction. `data/modes.csv` records every seed and its representative, and the two matrices in `data/directions.npz` use that row order.

In IPL6 at $T_p=0.09$, the two old wide-band hits have $x=1.88455,1.92942$, both above $b$. The three starts in configuration 2 with seed indices 0, 1 and 2 have minimum pairwise absolute overlap 0.99980 at the old limit. They converge to $\omega=0.79336$, $x=2.70749$. Keeping one leaves five directions. In IPL6 at 0.35, configuration 2, seeds 0 and 1 also merge after further minimization.

The original estimator evaluated $b$ times a Gaussian kernel density of $x$ at $b$, pooling frequencies and imposing a bandwidth of at least 0.30. This is more than three times the band width. In the 80-iteration replay all IPL12 and TLJ values lie below $a$ (maximum 1.61958). The Gaussian tails alone yield 0.205–0.691 there. We retain that calculation only to trace the previous discrepancy.

### 2.3 What the sample resolves

Only 1 of 56 starts satisfied the original optimizer stopping test. With the longer run all 56 returned success after 100–403 iterations. These are local searches from a restricted seed set, with no assurance that we found every direction. The largest infinity norm of the gradient at a normalized vector was $2.42\times10^{-5}$. The table gives the old median from all starts using finite differences, then the revised median from distinct directions using local derivatives. The column $k/m$ counts band hits among the retained directions in $I$.

| Model and $T_p$ | Configurations | Starts | Distinct | $k/m$ | Old median $\chi$ | Revised median $\chi$ |
|---|---:|---:|---:|---:|---:|---:|
| IPL12 0.70 | 6 | 8 | 7 | 0/5 | 267.72 | 275.33 |
| IPL12 0.35 | 4 | 7 | 7 | 0/5 | 545.80 | 427.20 |
| IPL12 0.18 | 4 | 9 | 8 | 0/7 | 405.23 | 374.68 |
| IPL6 0.35 | 4 | 5 | 4 | 0/4 | 26.21 | 14.97 |
| IPL6 0.09 | 4 | 7 | 5 | 0/5 | 27.78 | 27.78 |
| TLJ 0.70 | 4 | 12 | 10 | 0/7 | 1299.22 | 1342.50 |
| TLJ 0.18 | 4 | 8 | 6 | 0/3 | 1582.71 | 1582.37 |

Changing the overlap threshold to 0.98 or 0.999 leaves every distinct count unchanged. Within each configuration the largest overlap between different groups is 0.699 or less. Restricting harmonic starts to below the estimated first transverse wave frequency $2\pi c_s/L$ leaves 54 starts and the same 36 representatives in $I$. Even dropping the frequency restriction yields zero hits among all 47 directions. The closest has $x=1.61969$, below $a=1.63299$.

The potential is only $C^2$ at the cutoff. For the local derivatives we sum over contacts at $s=0$. For example, with $t_j=(r^{-1}\partial_r)^j\phi(r)$ for a pair potential $\phi$, displacement difference $\mathbf v$ along the unit direction, $A=\mathbf r\cdot\mathbf v$ and $B=\mathbf v\cdot\mathbf v$, the pair contributes $t_3 A^3+3t_2 AB$ to $\kappa$ and $t_4 A^4+6t_3 A^2B+3t_2 B^2$ to $\chi$.

A finite step can change the contact list, affecting the third and fourth derivatives. To separate this effect from optimization, we recomputed five-point differences on the same 47 retained vectors, including pairs entering the cutoff and differencing each pair before summation. The largest discrepancy at $h=0.010$ is IPL12 at 0.35, configuration 1, seed 0. Its original $x=1.02725$ is essentially unchanged by longer minimization at that step size. As the step shrinks, it approaches the analytic value **above** both band edges.

| Step $h$ | Directions with a cutoff crossing | Median absolute change in $x$ from analytic | Band hits | $x$ for this seed | Pairs exiting for this seed |
|---:|---:|---:|---:|---:|---:|
| 0.01000 | 44 | 0.00155 | 0 | 1.02725 | 3 |
| 0.00500 | 38 | 0.000180 | 0 | 1.45203 | 3 |
| 0.00250 | 28 | 0.0000392 | 0 | 2.44874 | 0 |
| 0.00125 | 20 | 0.00000824 | 0 | 2.44864 | 0 |
| Local derivatives | — | — | 0 | 2.44861 | — |

The data are in `data/steps.csv`. These numerical checks leave sampling uncertainty unresolved. For example, with $m=5$ and $u_0=0.10$, changing one classification from outside to inside the band would change the density estimate $\widehat f$ by 3.50. The band estimate is too coarse to resolve a small nonzero density.

## 3. Energy and count comparison

### 3.1 Domain audit

Let $\chi_*$ be the ensemble median over distinct nonlinear directions. With unit particle mass, [Ji, Eqs. (3), (6)–(7)](https://arxiv.org/pdf/2112.10105) gives
$$
\bar\omega=(\Lambda\chi_*/2)^{1/3},\qquad W=\Lambda(\Lambda\chi_*/96)^{1/3},
\qquad \omega_0(E)=\bar\omega[\ln(W/E)]^{1/3}.
$$
With $E_{\rm thr}=2\pi\Lambda^2$, we can check the upper edge before calculating any density,
$$
\frac W{E_{\rm thr}}=\frac{1}{2\pi}\left(\frac{\chi_*}{96\Lambda^2}\right)^{1/3}.
$$

The ranges below span the seven ensembles. Each triple gives the number of ensembles with upper edge strictly below $W$ for edges $1,3,10$ times $E_{\rm thr}$, respectively.

| $\Lambda$ | Submitted $W/E_{\rm thr}$ | Edges below $W$ | Revised $W/E_{\rm thr}$ | Edges below $W$ |
|---:|---:|---:|---:|---:|
| 0.0156 | 1.654–6.488 | 7, 5, 0 | 1.372–6.488 | 7, 5, 0 |
| 0.0250 | 1.208–4.738 | 7, 4, 0 | 1.002–4.737 | 7, 3, 0 |
| 0.0400 | 0.883–3.463 | 5, 2, 0 | 0.732–3.463 | 5, 2, 0 |
| 0.0600 | 0.674–2.643 | 5, 0, 0 | 0.559–2.643 | 5, 0, 0 |

![Distinct directions and the energy domain](figures/fig1_ji_relation_test.png)

**Figure 1.** Rows give the interaction and $T_p$. Left, filled markers denote directions in $I$, and the shaded interval marks the required band. Right, the markers use the revised medians. The dashed lines mark the three proposed upper edges.

Even where a $3E_{\rm thr}$ edge lies below $W$, the old calculation used $E_{\rm thr}$ in $\ln(W/E)$ and $3E_{\rm thr}$ in $\ln(2E/\Delta_{\min})$, reusing the prediction for the larger count window. Changing the second logarithm alone cannot correct that mismatch. We also removed the old substitution $\ln(W/E_{\rm thr})\mapsto 0.5$ for $W\le1.05E_{\rm thr}$. The revised bin calculation rejects any upper edge at or above $W$. `data/windows.csv` gives both the replay and the revised scales.

### 3.2 Common bin

We use the lowest submitted $\Lambda=0.0156$ and the upper half of the interval up to $E_{\rm thr}$, $[E_l,E_h)=[0.5,1)E_{\rm thr}$. This keeps the common upper edge below $W$ and the lower edge well above the nominal cutoff $\Delta_{\min}=10^{-3}E_{\rm thr}$. For the ensemble-averaged density of localized harmonic modes per degree of freedom, $D_L^{(1)}=A_4^{(1)}\omega^4$, we retain the submitted estimator
$$
 A_4^{(1)}=\frac{5n_{\rm fit}}{3N n_{\rm cfg}\omega_{\rm hi}^5},\quad
 \omega_{\rm hi}=\min(0.20\omega_D,\max(1.15\langle 2\pi c_s/L\rangle,2.2)).
$$
Here $n_{\rm fit}$ counts harmonic seeds up to the cutoff, $c_s$ is the estimated transverse sound speed, $L$ is the box side and $\omega_D$ is the ensemble mean of the Debye frequency estimated from sound speeds. The fit assumes the quartic form and uses only 5–11 modes per ensemble. For a density of modes per volume, $D=3\rho D_L^{(1)}$. Using Ji’s per-degree-of-freedom convention directly, the predicted TLS density **per volume per energy**, averaged over the bin of width $\delta E=E_h-E_l$, is
$$
\widehat n_{\rm band}=\frac{1}{\delta E}\int_{E_l}^{E_h}
 \frac{\rho\ln(2E/\Delta_{\min})}{6\Lambda[\ln(W/E)]^2}
 A_4^{(1)}\omega_0(E)^4\,\widehat f_{\rm band}(u_0(E))\,dE.
$$
The factor $\rho=N/V$ converts the per-particle formula to the volume convention. No path outcomes enter this calculation.

The count density is $K/(n_{\rm cfg}V\delta E)$ with $V=N/\rho$. To count a path in $K$ we require its 1D gap on the 500-point grid to lie in the bin, classical endpoint asymmetry $|\Delta E|\le E_h$, and combined weight of the two lowest states above 0.05 on each side of the highest interior crest. We also require a gap of at least $\Delta_{\min}$ after removing the linear endpoint tilt and resetting the endpoint slopes to zero. Equal classical endpoint energies need not give equal quantum well energies. This cutoff is a proxy, with no calibration to an experimental observation time. The search duration is a separate limitation.

The common bin is $[0.000764538,0.001529076)$ to the precision shown. In the table, $u_0$ runs from its high-energy to low-energy value. The last two columns give separate minima over the accepted paths in each ensemble in units of $E_{\rm thr}$. They can occur on different paths.

| Model and $T_p$ | Paths | $W/E_{\rm thr}$ | $u_0$ range | Minimum asymmetry | Minimum gap |
|---|---:|---:|---:|---:|---:|
| IPL12 0.70 | 44 | 3.622 | 0.1028–0.1187 | 2.796 | 3.130 |
| IPL12 0.35 | 27 | 4.193 | 0.1172–0.1337 | 10.521 | 3.389 |
| IPL12 0.18 | 7 | 4.014 | 0.1052–0.1204 | 58.260 | 17.522 |
| IPL6 0.35 | 21 | 1.372 | 0.0444–0.0653 | 8.063 | 2.746 |
| IPL6 0.09 | 8 | 1.686 | 0.0577–0.0765 | 24.087 | 8.476 |
| TLJ 0.70 | 12 | 6.142 | 0.1005–0.1120 | 4.879 | 3.520 |
| TLJ 0.18 | 3 | 6.488 | 0.1085–0.1206 | 328.699 | 34.083 |

All seven $u_0$ ranges lie inside $I$, with $\omega_0$ below the respective fit cutoff. The logarithm $\ln(W/E)$ is positive but as small as 0.316. The domain check alone gives no assurance that an asymptotic approximation is accurate.

**Every ensemble gives $\widehat n_{\rm band}=0$ and $K=0$.** Even before applying the other cuts, no gap falls in this bin on grids of 250, 500 or 1,000 points. The asymmetry cut alone would also reject every path. The ratio $0/0$ is undefined. One count would give density 0.253 for six configurations or 0.379 for four. Under an illustrative independent Poisson model, the central 95% upper endpoint for zero events is $-\ln(0.025)=3.689$ events, or densities 0.933 and 1.399 respectively. These are counting scales only. They omit search incompleteness, correlations and uncertainty in the spectral estimate.

### 3.3 Other energies and numerical sensitivity

The common bin does not exhaust $E<W$. For a screen with upper edge below $W$, both gap and asymmetry would have to lie below $W$. On the 500-point grid, 3 of 488 path–$\Lambda$ combinations meet that necessary condition. At $\Lambda=0.0156$ two such paths, IPL12 and TLJ at $T_p=0.70$, have gaps 0.004786 and 0.007726, above the common bin. The third, IPL12 at 0.70 and $\Lambda=0.060$, has a smaller-side weight of 0.000114, below the cut.

For all paths with asymmetry below $W$, `data/boundary.csv` varies both the mesh and the length of the potential added outside the NEB images (§4). In IPL12 at 0.70, path 54 (zero-based), $\Lambda=0.025$, $W=0.0103860$. With the original tails, the gap is 0.0102978, 0.0103875 and 0.0104328 for 250, 500 and 1,000 points. Increasing the added length on each side from 0.30 to 0.90 and 1.20 times the path length, at nearly the same spacing as the finest grid, gives 0.0068509 and 0.0068496. Which side of $W$ this path falls on depends on the numerical domain. We use these values only to assess sensitivity.

## 4. What the path library can tell us

Three Langevin trajectories start at each minimum. The posted search uses 6,000 total steps per configuration for IPL12 at 0.70 and 4,500 elsewhere, with step 0.005 and quenches every 250 steps. Exploration temperatures differ by preparation. Candidate transitions have configuration displacement $0.08<\delta<4$ and maximum particle displacement above 0.05. We retain the first candidate per unordered pair of largest movers within each configuration, irrespective of observed reversibility. This key can conflate different events. Later transitions may start away from the reference minimum.

The 13-image climbing-image nudged elastic band (NEB) procedure accepts 122 of 154 candidates using the original `ok` flag, reported maximum perpendicular RMS force below 0.05 and barrier below 50. A barrier must exceed the higher endpoint by more than $10^{-4}$. Of those 122 paths, 53 have interior dips. These are candidate transitions, with no assurance of an isolated two-well potential. The 1D solver interpolates energies and tangential slopes with cubic Hermite polynomials. On each end it appends a quadratic tail of length $0.30s_{\max}$ with curvature $\max(1,V''_{\rm end})$. It discretizes $-\Lambda^2\partial_s^2/2+V(s)$ on a uniform grid with a three-point second derivative and zero wavefunction one mesh step beyond each end.

At $\Lambda=0.060$ we use the original 250-point labels for a **path diagnostic only**. The gap is below $3E_{\rm thr}$ on 55 paths. Adding the endpoint-asymmetry and weight cuts leaves 7, or 11 using $10E_{\rm thr}$ throughout. Ensembles contribute only 0–4 hits each. The same two screens give 0 and 2 hits in total at $\Lambda=0.0156$. These broad labels have no time filter and are excluded from the prediction comparison.

Even on its own terms the original comparison did not support agreement across models. For the uncorrected $10E_{\rm thr}$ comparison at $\Lambda=0.060$ in IPL12 at $T_p=0.70$ and 0.35 the observed counts were 2 and 1. The upper endpoints of their central 95% Poisson intervals were 7.225 and 5.572 counts, below the old implied counts of 10.171 and 10.864, respectively. Thus both original ratio intervals excluded unity. These intervals omitted spectral and search uncertainty, and the old denominator mixed energies. They cannot establish failure of Ji’s relation either.

AUC is the fraction of positive–negative pairs ordered correctly, with half credit for ties. A smaller value of each listed property scores higher. The action proxy $s_{\max}\sqrt{2V_b}/\Lambda$ uses arc length and height above the lower endpoint. It is a rectangular-barrier approximation. The straight-line separation $\delta$ removes center-of-mass motion. The participation ratio is $\delta^4/(N\sum_i |\Delta\mathbf r_i|^4)$.

| Property | $3E_{\rm thr}$ | After asymmetry cut | $10E_{\rm thr}$ | After asymmetry cut |
|---|---:|---:|---:|---:|
| Action proxy | 0.960 | 0.625 | 0.996 | 0.992 |
| Barrier $V_b$ | 0.957 | 0.411 | 0.982 | 0.909 |
| Absolute asymmetry | 0.942 | 0.161 | 0.966 | 0.831 |
| Separation $\delta$ | 0.892 | 0.625 | 0.951 | 0.959 |
| Path length $s_{\max}$ | 0.889 | 0.625 | 0.950 | 0.950 |
| Participation ratio | 0.701 | 0.732 | 0.713 | 0.554 |

![Candidate screens and rankings](figures/fig2_dw_micro_predictors.png)

**Figure 2.** Left, the dashed lines give the gap and asymmetry cuts at $3E_{\rm thr}$. The side-weight requirement removes some paths below both lines. Right, restricting the comparison to paths that already pass the asymmetry cut changes the rankings.

At $3E_{\rm thr}$ the conditional comparison has just 7 positives and 8 negatives (56 pairs), down from 805 pooled pairs. At $10E_{\rm thr}$ it has 11 positives and 22 negatives. Omitting the asymmetry cut from the label while retaining the gap and weight criteria leaves the same positives at both thresholds. Restricting the candidate pool changes which negatives are compared. The high pooled AUC for small asymmetry therefore does not establish its predictive value among candidates already close in energy.

Across the 488 records the median absolute relative gap change is 0.202% from 250 to 500 points and 0.061% from 500 to 1,000 (larger grid as reference). Neither refinement changes any broad screen labels with the original tails. This check holds the NEB profile and the outer domain fixed.

These are in-sample rankings of discovered paths. In particular $V_b\ge |\Delta E|$ by construction, and the gap is calculated from the very profile being ranked. Several paths can belong to one configuration. These scores alone cannot distinguish effects on the density of available defects, the probability of finding them and the probability of passing the screen. We have no evidence here that the proposed relation fails, or that a particular property controls a residual across glasses. Resolving those issues requires populated frequency and splitting windows, comparable search coverage, and a justified observation-time model. There is no experimental specific-heat test in this sample.

## 5. Reproduction

From the folder containing this file, run the following with Python, NumPy, SciPy and Matplotlib installed.

```bash
python3 test_methods.py
python3 summarize_and_plot.py
python3 verify.py
```

The analysis reads `data/raw.zip` and rebuilds the results and figures. To regenerate the configurations and paths from the original seeds with a C++17 compiler and OpenMP, use a fresh output directory.

```bash
bash explore.sh replay
python3 summarize_and_plot.py --from-explorer replay --out rebuilt
python3 verify.py --root rebuilt
```

`verify.py` independently recomputes local derivatives from squared pair distances, checks overlaps and band membership, rebuilds path spectra using explicit Hermite basis functions and checks the counts and ranks. `test_methods.py` includes a synthetic nonempty band and a positive bin integral, to test the normalization even with zero counts in the pilot. See `report.md` for versions and the file guide.
