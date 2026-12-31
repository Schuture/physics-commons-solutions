# PC-003901 · Cooling dependence of amorphous mismatch in a 2D liquid

## Executive summary

**Partial result.** In the two-dimensional polydisperse non-additive $r^{-12}$ liquid at number density 1, the excess energy of exchanging disks between inherent structures (ISs) rises on cooling from $T=0.200$ to $0.070$. At $N=576$ and $R=8$, the mean $\Delta E_{\rm IS}/(2\pi R)$ goes from $0.0866\pm0.0026$ to $0.2951\pm0.0026$ (120 pairs per radius, nominal pair standard errors). A harmonic approximation on 12 pairs per radius gives $0.1371$ and $0.3378$. These are properties of a specified cut, exchange and relaxation protocol.

For the unconstrained cavity with $\theta=1$, using the parallel-tempering runs reproduced by the posted simulator (raw trajectories in `replay/`), the cold minus warm change in the two-radius estimate is **$+0.021\pm0.076$** (from $0.0620\pm0.0722$ at $T=0.200$ to $0.0834\pm0.0247$ at $T=0.070$). Rescaling the two biases by their measured overlap contrasts gives **$+0.008\pm0.043$** (from $0.0445\pm0.0403$ to $0.0521\pm0.0161$), holding the contrasts fixed in the error propagation. Neither the sign nor the cause of a change is resolved. The ratios to $T$ also depend on the estimator. At $R=4$ the bulk-subtracted ratio goes from $0.522$ to $0.244$, and the version using both the overlap contrast and the integral profile radius goes from $0.330$ to $-0.106$.

The finite-temperature coefficient for mismatch between actual amorphous states remains undetermined. These proxies supply no established upper or lower bound on it. The share of the published cavity decrease due to rearrangement geometry is also open.

## 1. Model and observables

### 1.1 What is held fixed

The target in random first-order transition theory is the coefficient of a mismatch free energy scaling as $R^\theta$ between amorphous states. [The two common proposals](https://arxiv.org/pdf/1905.08179#page=6) give $d/2=d-1=1$ in two dimensions. Following [Guiselin, Tarjus and Berthier (GTB), Eqs. (7) and (12)](https://arxiv.org/pdf/2201.10183#page=8), we fix $\theta=1$ and use their circular-interface convention, in which a sharp interface of radius $R$ has cost $2\pi R\Upsilon$. The IS size check in Section 2.4 concerns the energy proxy alone.

The periodic box has area $L^2=N$, with $k_B=m=v_0=1$. The diameter distribution is proportional to $\sigma^{-3}$ between $\sigma_{\max}/(2\sigma_{\max}-1)$ and $\sigma_{\max}=1.613048$. Its population mean is one. The code samples this distribution by strata. For $x=r_{ij}/\sigma_{ij}$ and $\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$, the pair potential below $x_c=1.25$ is

$$
v(x)=x^{-12}-28x_c^{-12}+48x^2x_c^{-14}-21x^4x_c^{-16}.
$$

It is zero beyond the cutoff. The model and the overlap window follow [GTB, Section III](https://arxiv.org/pdf/2201.10183#page=6). Each particle's overlap is $q_i=\sum_j \exp[-\ln 2\,(|\mathbf r_i-\mathbf r_{j,0}|/0.22)^4]$ with a numerical cutoff at distance $0.62$. The cavity overlap $Q$ averages $q_i$ with the smooth weights $\phi(|\mathbf r_i-\mathbf x|/R)$ of GTB Eq. (9), using $b=0.07$. The bias is $-\pi R^2\varepsilon Q$ and the exterior is free to move. The periodic bulk comparison uses the average over all particles and bias $-N\varepsilon Q$.

### 1.2 Protocol and numerical checks

[The simulator](rfot_ups.cpp) uses Langevin dynamics (BAOAB, step $0.005$, friction $2$) and diameter-swap Monte Carlo. The reference preparation runs at $T=0.4$, cools in 25 stages and continues at the target temperature in rounds of 50 integration steps and $10N$ swap attempts. The thermostat and sampling schedule differ from GTB's. The temperature attached to an IS labels the **parent preparation**. The exchange itself is followed by zero-temperature relaxation.

For the biased runs, replicas start either from the reference or from a configuration randomized by a burst at $T=0.8$. Each parallel-tempering (PT) round uses 30 integration steps for a cavity or 35 for bulk, $6N$ diameter-swap attempts and neighbor exchanges along the bias ladder. Each cavity reference has one random center. Simulation grids, sample counts and run lengths for PT are in the `meta` records of [the data file](rfot_ups_data.json) and the raw JSONL files in `replay/`.

The simulator's `selftest` checks forces by finite differences, compares cell-list and direct energies and tests the energy partition used below. In a rerun the largest scaled pair-force error was $3.24\times10^{-9}$, the largest absolute bias-force error was $6.89\times10^{-9}$, and the partition residual was $3.55\times10^{-15}$. These local checks do not establish equilibration or check when the integrator refreshes the forces (Section 4).

## 2. Measurements and sensitivity checks

### 2.1 Crossover fields

Let $e_R$ denote the mean of the fields maximizing $\operatorname{Var}_{\varepsilon}(Q)$ **separately for each reference**. [The reweighting code](analyze_rfot.py) uses the multistate Bennett acceptance ratio (MBAR), a 401-point field grid and local parabolic refinement for interior maxima. Write $e_b$ for the corresponding periodic-box mean ($N=64$, $L=8$). The table gives the standard error across $M$ references. The pooled column instead finds one maximum after pooling samples, a diagnostic sensitive to variation between references. All four bulk entries and all six cavity entries are computed directly from the raw JSONL outputs in `replay/` produced by [the simulator](rfot_ups.cpp) and [the driver](run_production.py).

For the overlap-jump rescaling we record $D_R\equiv\Delta Q_R=\langle Q\rangle_{\varepsilon_{\max}}-\langle Q\rangle_{\varepsilon_{\min}}$ from the **pooled** overlap curve and similarly $D_b$ for bulk. The saved field name is `dQ_asym`. These are finite-window differences. For example, at $R=4$ the bias window changes from $[0.120,0.640]$ at $T=0.200$ to $[0.005,0.120]$ at $0.070$. There is no demonstrated extrapolation to plateaus or direct measurement of a jump between two specified states.

| $T$ | System | $M$ | Mean field $\pm$ SE | Pooled peak | $D$ | Mean traversals |
|---:|:---|---:|---:|---:|---:|---:|
| 0.200 | bulk | 8 | $0.1900\pm0.0151$ | 0.1936 | 0.453 | 3.875 |
| 0.165 | bulk | 8 | $0.1474\pm0.0068$ | 0.1458 | 0.506 | 2.125 |
| 0.115 | bulk | 8 | $0.0790\pm0.0074$ | 0.0975 | 0.562 | 0.625 |
| 0.070 | bulk | 8 | $0.0209\pm0.0016$ | 0.0215 | 0.724 | 0.250 |
| 0.200 | $R=2$ | 6 | $0.2732\pm0.0184$ | 0.2680 | 0.572 | 8.167 |
| 0.200 | $R=4$ | 6 | $0.2422\pm0.0310$ | 0.1774 | 0.553 | 0.167 |
| 0.115 | $R=2$ | 4 | $0.1422\pm0.0145$ | 0.1355 | 0.660 | 3.250 |
| 0.115 | $R=4$ | 4 | $0.0839\pm0.0174$ | 0.0772 | 0.593 | 0 |
| 0.070 | $R=2$ | 4 | $0.0711\pm0.0116$ | 0.0758 | 0.649 | 3.000 |
| 0.070 | $R=4$ | 4 | $0.0295\pm0.0042$ | 0.0287 | 0.685 | 0.250 |

The code's `round_trips` counter counts each traversal from one end of the ladder to the other. The last column averages those counts over references. At $R=4$, total traversals are severely limited at every temperature: 1 across 6 references at $T=0.200$, 0 across 4 references at $T=0.115$, and 1 across 4 references at $T=0.070$.

### 2.2 Cavity profiles and the assumed area

The radial contrast $\Delta q(r)$ compares particle overlaps conditional on $Q\ge0.55$ and $Q\le0.30$. The saved `mid_coex` profiles combine **all interior bias replicas**. They need not describe coexistence at a common field. Define $q_{\rm in}$ as the mean contrast over bins with $r<0.6R$. The integral radius is given by

$$
R_{\rm int}^2=\frac{2}{q_{\rm in}}\sum_i r_i\,\Delta r\,\max(\Delta q(r_i),0),
\qquad \Delta r=0.1,\quad r_i<R+4.
$$

An alternative fit uses $\Delta q(r)=A[1-\tanh((r-R_{\rm fit})/w)]/2$. The last column averages the contrast from $R+2.5$ to $R+4$.

| $T$ | $R$ | $R_{\rm int}$ | $R_{\rm fit}$ | $w$ | Far contrast |
|---:|---:|---:|---:|---:|---:|
| 0.200 | 2 | 2.204 | 2.063 | 0.394 | 0.0101 |
| 0.115 | 2 | 2.747 | 1.885 | 1.451 | 0.0521 |
| 0.070 | 2 | 2.644 | 2.099 | 1.191 | 0.0221 |
| 0.200 | 4 | 4.283 | 4.100 | 0.726 | 0.0123 |
| 0.115 | 4 | 4.469 | 4.065 | 1.666 | 0.0139 |
| 0.070 | 4 | 5.129 | 4.104 | 2.997 | 0.1188 |

The fitted profiles broaden on cooling. A persistent far-field offset contributes to the integral with weight proportional to $r$. At $T=0.070$, $R=4$, the contrast still averages $0.1188$ far from the disk and three of four references recorded zero traversals. Incomplete mixing could contribute to this signal. Converting the profile into the area of a rearranging region is a model assumption.

![Conditional radial overlap contrasts at the two cavity radii](figures/radial_profiles.png)

### 2.3 Two-radius changes and ratios to temperature

Under the GTB ansatz $e_R=B(T)+2\Upsilon(T)/R$, a common bulk term $B$ cancels on subtraction. At $R=2,4$, [GTB Eq. (12)](https://arxiv.org/pdf/2201.10183#page=8) gives $Y\equiv\Upsilon_{\rm GTB}=2(e_2-e_4)$. As a sensitivity check we also compute $Y_D=2(e_2D_2-e_4D_4)$. This second expression uses products of averages. The factors vary with radius, temperature and the bias window.

| Two-radius estimate | $T=0.200$ | $T=0.115$ | $T=0.070$ | Change, $0.070$ minus $0.200$ |
|:---|---:|---:|---:|---:|
| Raw $Y$ | $0.0620\pm0.0722$ | $0.1167\pm0.0453$ | $0.0834\pm0.0247$ | **$+0.021\pm0.076$** |
| Rescaled $Y_D$ | $0.0445\pm0.0403$ | $0.0883\pm0.0282$ | $0.0521\pm0.0161$ | **$+0.008\pm0.043$** |

**Error propagation.** Write $s_R$ for the standard error of $e_R$. Treating the distinct reference sets at each radius and temperature as independent gives

$$
s_Y=2\sqrt{s_2^2+s_4^2},\qquad
s_{Y_D}=2\sqrt{D_2^2s_2^2+D_4^2s_4^2},\qquad
s_{\Delta X}=\sqrt{s_X(0.070)^2+s_X(0.200)^2}.
$$

The rescaled error is conditional on fixed $D_R$. It omits uncertainty in the overlaps and covariance with the fitted fields. Neither error includes bias from incomplete sampling. The changes use unrounded data. The one-standard-error ranges are $[-0.055,0.098]$ and $[-0.036,0.051]$. Both span zero. Directly computing per-reference products $\langle e_{R,m} D_{R,m}\rangle$ from the raw trajectories in `replay/` (which retains overlap variance and sample correlation between $e_{R,m}$ and $D_{R,m}$, ranging from $-0.91$ at $T=0.115$ to $+0.79$ at $T=0.070$) gives $0.0384\pm0.0483$ at $T=0.200$, $0.0872\pm0.0231$ at $T=0.115$ and $0.0513\pm0.0187$ at $T=0.070$, for a cooling change of $+0.013\pm0.052$ (one-SE range $[-0.039,0.065]$), widening the uncertainty by roughly $20\%$ and likewise spanning zero. The two estimates reuse the same fields, so comparing their central values is not independent evidence of a physical mechanism.

Two choices illustrate the sensitivity. Using the separation of the two conditional means below and above the mean overlap at the pooled peak (`dQ`) in place of $D_R$ gives $0.0900$ and $0.0267$ at the warm and cold endpoints. Using pooled peaks in the raw formula gives $0.1811$ and $0.0943$. These choices need not estimate the same quantity.

**Single-radius diagnostics.** With an independent bulk estimate $e_b$ we form

$$
\Upsilon_{\rm app}(R)=\frac{R}{2}(e_R-e_b),\qquad
\Upsilon_{\rm geom}^{D}(R;r)=\frac{R^2 e_R D_R-r^2 e_b D_b}{2r}.
$$

The second formula assumes that field work applies over the nominal disk, the bulk cost over a disk of effective radius $r$, and the interface cost over its perimeter. With $r=R_{\rm int}$ this includes both the overlap factor and a possible halo outside the cavity (`Ups_geom_dQasym_R4` at $R=4$).

| Point estimate divided by $T$ | $0.200$ | $0.115$ | $0.070$ |
|:---|---:|---:|---:|
| Two-radius $Y/T$ | 0.310 | 1.015 | 1.191 |
| Two-radius $Y_D/T$ | 0.223 | 0.768 | 0.744 |
| $\Upsilon_{\rm app}(4)/T$ | **0.522** | 0.084 | **0.244** |
| $\Upsilon_{\rm geom}^{D}(4;R_{\rm int})/T$ | **0.330** | −0.089 | **−0.106** |
| IS energy per perimeter divided by $T$ at $R=8$ | 0.433 | 1.834 | 4.216 |
| Harmonic proxy divided by $T$ at $R=8$ | 0.686 | 2.167 | 4.825 |

The two-radius ratios end higher at the cold endpoint, whereas both $R=4$ single-radius ratios end lower. In particular, $\Upsilon_{\rm app}(4)$ goes from $0.1045\pm0.0690$ to $0.0170\pm0.0091$. Its SE is $2\sqrt{s_4^2+s_b^2}$, where $s_b$ is the bulk field SE. Combining leave-one-reference-out jackknife SEs over the cavity and bulk trajectories in `replay/` gives $\Upsilon_{\rm geom}^{D}(4;R_{\rm int})=+0.0660\pm0.0458$ ($/T=+0.330\pm0.229$) at $T=0.200$, $-0.0102\pm0.0236$ ($/T=-0.089\pm0.205$) at $T=0.115$, and $-0.0074\pm0.0039$ ($/T=-0.106\pm0.055$) at $T=0.070$, with jackknife $R_{\rm int}=5.129\pm0.422$ and far-field contrast $0.1188\pm0.0304$ at $T=0.070$. Substituting $R_{\rm fit}$ instead gives $+0.0082$ at the cold endpoint, changing the sign. The assumed bulk subtraction exceeds the field term for $R_{\rm int}$ there. Interpreting the remainder as a physical negative tension or the subtracted amount as a measured geometric share would require independent validation of this area model.

In particular, the legacy field `halo_share_R4` is $(R_{\rm int}^2-R^2)e_b/[R^2(e_R-e_b)]$ at $R=4$. Its denominator is a single-radius excess at one temperature. It contains no change on cooling and gives no fraction of the published two-radius decrease.

![Temperature dependence of the IS, harmonic and cavity observables](figures/ups_vs_T.png)

### 2.4 Disk exchange and the size check

We quench two parent configurations $A,B$ to inherent structures with FIRE. A common disk center is chosen to match particle counts, favoring small differences in occupied area fraction. The hybrid $AB$ has exterior $A$ and interior $B$, with positions and diameters exchanged together. Each orientation receives 800 zero-temperature trial displacements near the initial cut, followed by FIRE minimization of the whole box. The initial interface is sharp. The final positions can relax on either side.

The observable is the mean excess energy per exchanged disk,

$$
\Delta E_{\rm IS}=\tfrac12(E_{AB}+E_{BA}-E_A-E_B),\qquad
Y_{\rm IS}(R)=\frac{\langle\Delta E_{\rm IS}\rangle}{2\pi R}.
$$

In the convention of [Cammarota et al., Eqs. (8)–(9)](https://arxiv.org/pdf/0904.1522#page=4), $E_s^{AB}=E_{AB}-E_B^{\rm int}-E_A^{\rm ext}$. Partitioning the parent pair energies into interior, exterior and crossing pairs gives the identity

$$
\frac{E_s^{AB}+E_s^{BA}}{2}
=\Delta E_{\rm IS}+\frac{E_A^{\rm cross}+E_B^{\rm cross}}{2}.
$$

At $R=8$ the mean crossing term per perimeter goes from $0.1441$ to $0.1127$. Including it gives $0.2307$ and $0.4078$ at the two endpoints. Both energy conventions show an increase in this 2D calculation.

| $T$ | $Y_{\rm IS}(2)$ | $Y_{\rm IS}(3)$ | $Y_{\rm IS}(4)$ | $Y_{\rm IS}(5)$ | $Y_{\rm IS}(6)$ | $Y_{\rm IS}(8)\pm$ SE |
|---:|---:|---:|---:|---:|---:|---:|
| 0.200 | 0.0578 | 0.0675 | 0.0767 | 0.0721 | 0.0819 | $0.0866\pm0.0026$ |
| 0.165 | 0.0965 | 0.1026 | 0.1085 | 0.1157 | 0.1219 | $0.1253\pm0.0026$ |
| 0.135 | 0.1346 | 0.1430 | 0.1470 | 0.1586 | 0.1657 | $0.1697\pm0.0024$ |
| 0.115 | 0.1535 | 0.1732 | 0.1821 | 0.1937 | 0.2058 | $0.2109\pm0.0024$ |
| 0.090 | 0.1827 | 0.2077 | 0.2200 | 0.2330 | 0.2442 | $0.2523\pm0.0025$ |
| 0.070 | 0.1986 | 0.2222 | 0.2515 | 0.2650 | 0.2820 | $0.2951\pm0.0026$ |

At each temperature, $N=576$ uses 30 parents and 120 sampled pairs per radius. The reported IS standard errors are sample standard deviations over pairs divided by $\sqrt n$ and the perimeter. Reuse of parents means these describe pair sampling within a finite pool and omit uncertainty in that pool. As a check on occupied area, at $T=0.070$, $R=8$ the mean excess energy before division by perimeter is $14.833$ for all pairs and $14.863$ for the 100 pairs with area-fraction difference below $0.02$ in magnitude.

For $N=1024$, $T=0.070$ (14 parents, 48 pairs per radius), $Y_{\rm IS}$ is $0.2758\pm0.0040$, $0.3017\pm0.0036$ and $0.2998\pm0.0031$ at $R=6,8,10$, respectively. The last two values are consistent with approximately linear growth of the exchange energy over that interval. There is appreciable radius dependence at smaller sizes. This limited check cannot establish an asymptotic exponent for the energy or for the equilibrium free energy.

### 2.5 Harmonic approximation

For 12 pairs per radius we use the $1152\times1152$ positional Hessians of the two parents and the two relaxed hybrids. With $\ell_X=\ln\det' H_X$ omitting the two translation modes, the harmonic vibrational contribution and the proxy are

$$
\Delta F_{\rm vib}=\frac{T}{4}(\ell_{AB}+\ell_{BA}-\ell_A-\ell_B),\qquad
Y_{\rm harm}=\frac{\langle\Delta E_{\rm IS}+\Delta F_{\rm vib}\rangle_{\rm sub}}{2\pi R}.
$$

Both terms use **the same 12 pairs**. At $R=8$ the energy term on that subset differs from the 120-pair mean.

| $T$ | Subset energy per perimeter | Vibrational term per perimeter | $Y_{\rm harm}(8)$ |
|---:|---:|---:|---:|
| 0.200 | 0.0957 | 0.0414 | 0.1371 |
| 0.165 | 0.1122 | 0.0241 | 0.1363 |
| 0.135 | 0.1614 | 0.0388 | 0.2002 |
| 0.115 | 0.2153 | 0.0339 | 0.2492 |
| 0.090 | 0.2524 | 0.0236 | 0.2760 |
| 0.070 | 0.3121 | 0.0256 | 0.3378 |

The endpoint increase survives the harmonic approximation. The saved `dF_vib_se` covers the vibrational term only. It is not a standard error for the sum.

![Exchange energy versus radius and its contributions at R=8](figures/is_scaling.png)

## 3. Comparison with earlier estimates

[GTB, Fig. 3(b) and Section IV.B](https://arxiv.org/pdf/2201.10183#page=8) reported a roughly 40% drop in their two-radius estimate on cooling, with a rise in that estimate divided by $T$. They discussed a possible bias from the geometry of the domains. Our raw estimates are compatible with either sign of the change.

**Why the rescaling is only a sensitivity check.** For two fixed subsets of configurations, write $\Delta F=F_{\rm hi}-F_{\rm lo}$. Differentiating their restricted free energies with respect to the bias in Section 1 and integrating gives

$$
\frac{\Delta F(0)-\Delta F(\varepsilon^*)}{\pi R^2}
=\int_0^{\varepsilon^*}
\left(\langle Q\rangle_{{\rm hi},\varepsilon}-\langle Q\rangle_{{\rm lo},\varepsilon}\right)d\varepsilon .
$$

The integrand compares the two subsets at **the same field**. The measured $D_R$ compares two **different fields** on a pooled curve. A variance peak also need not imply $\Delta F(\varepsilon^*)=0$ for specified states. Thus multiplying the peak field by $D_R$ changes the estimator without isolating a mechanism for GTB's decrease.

[Cammarota et al.](https://arxiv.org/pdf/0904.1522) found a rising energy scale on cooling for exchanges between minima in a three-dimensional binary mixture. The increase in Section 2.4 is qualitatively similar. An exchange measures the energy left after two chosen structures have been joined and relaxed. A cavity crossover compares overlap fluctuations with a mobile exterior and a bulk contribution. Neither the crossing-pair identity nor the harmonic calculation connects those two measurements by a thermodynamic equality. The origin of the different literature trends remains unresolved.

If $\Upsilon$ were proportional to $T$, the **equilibrium** ratio $\Upsilon/T$ would be constant. This is the ratio that enters the [RFOT balance with configurational entropy](https://arxiv.org/pdf/2610.36071#page=2). The measured IS and harmonic ratios have larger cold endpoint values. The cavity ratios move in different directions depending on the definition (Section 2.3). These observations leave proportionality for the equilibrium coefficient open.

## 4. Caveats and what remains open

1. **Sampling.** Each cavity estimate uses only four to six references per radius. None of the 28 cavity references in [the grid-peak listing](cavity_grid.json) hits a grid boundary, though the difference between per-reference and pooled peaks (for example $0.2422$ vs $0.1774$ at $T=0.200$, $R=4$) still warns of sensitivity to the procedure. At $R=4$, total end-to-end traversals are only 1 across 6 references at $T=0.200$, 0 across 4 at $T=0.115$, and 1 across 4 at $T=0.070$. Extending production threefold at $T=0.200$, $R=4$ (`prod_rounds=960`, $M=6$, seed 20204) increased total traversals from 1 to 24 (every reference completing 1–7 traversals), lowered the per-reference split-half drift from $+0.063\pm0.042$ to $+0.025\pm0.025$, lowered far-field contrast from $0.0123$ to $0.0046$, and shifted $e_4$ from $0.2422\pm0.0310$ to $0.2165\pm0.0253$; substituting this longer warm $R=4$ run shifts the two-radius cooling changes to $-0.030\pm0.067$ raw and $-0.018\pm0.039$ rescaled, both still spanning zero. The single-radius estimates also depend on a small periodic reference box: larger bulk checks ($N=100$, $L=10$, $M=8$) gave $e_b=0.2026\pm0.0080$ at $T=0.200$ (versus $0.1900\pm0.0151$ at $N=64$, $0.74\sigma$) and $0.0227\pm0.0037$ at $T=0.070$ (versus $0.0209\pm0.0016$, $0.42\sigma$), keeping both $R=4$ ratios falling on cooling ($\Upsilon_{\rm app}(4)/T$: $0.396\to0.194$; $\Upsilon_{\rm geom}^D(4;R_{\rm int})/T$ at $0.070$: $-0.159$). The main dataset covers two cavity radii, one cavity box size and one bulk size.

   **Numerical protocol.** The integrator uses cached forces for the first half-step after a preparation swap or a cavity profile sample. In the former case the forces can predate a diameter change. In the latter the profile energy calculation leaves only the pair forces in the cache. A [small diagnostic](replay/force_audit.cpp) checks the two operations. In sensitivity tests with the same seeds, preserving the bias force during radial sampling alone at $T=0.200$, $R=4$ ($M=6$) gave $0.2618\pm0.0220$ (3 traversals), and fixing both the preparation-swap refresh and radial-sampling cache gave $0.1741\pm0.0131$ for warm bulk (versus $0.1900\pm0.0151$), $0.0228\pm0.0020$ for cold bulk (versus $0.0209\pm0.0016$), and $0.2325\pm0.0179$ with 3 traversals for warm $R=4$ (versus $0.2422\pm0.0310$ and 1 traversal)—all within $0.8\sigma$ of the posted-code runs. The [source](rfot_ups.cpp) is kept unchanged for reproducibility.

2. **Geometry.** A conditional radial average loses the shape of an individual rearrangement. There is also an algebraic ambiguity. Write the observed crossover fields as $e_R=B+2\Upsilon/R+g_R$, where $g_R$ collects any departures from the sharp-disk formula, including possible geometry effects. Then $Y=\Upsilon+2(g_2-g_4)$. For any shift $\lambda(T)$, replacing $\Upsilon$ by $\Upsilon+\lambda$ and $g_R$ by $g_R-2\lambda/R$ leaves both fields unchanged. Even at fixed $\theta=1$, assigning part of the change to geometry needs an independent constraint on these corrections. The profile model supplies an assumption about them. It does not measure the fraction of the published drop.

3. **States and bounds.** The disk exchange chooses a pair without optimizing over target states. The harmonic expansion treats small vibrations about selected minima and omits anharmonic motion, changes of basin and the statistical weights of alternative states. Even if relaxing a constraint lowers two free energies by $a$ and $b$, their difference changes by $b-a$, of unknown sign. Here the harmonic and cavity estimates also use different ensembles. Their numerical ordering provides no bracket for $\Upsilon(T)$.

The open questions are the temperature dependence of the mismatch coefficient between actual amorphous states and the geometric contribution to the cavity trend. Addressing them would require a controlled finite-temperature state comparison and an independent characterization of rearranging regions, with adequate mixing and size checks. This study is restricted to two dimensions.

## 5. Reproduction

From the directory containing this file, the following standard-library check uses [the processed data](rfot_ups_data.json).

```bash
python3 review_checks.py
python3 review_checks.py --json
python3 review_checks.py --grid
python3 verify_tables.py
```

[The check](review_checks.py) starts with `bulk_L8`, `cav_N576`, `is_N576`, `is_N1024` and `hess_N576`. It reconstructs the integral radii from the binned profiles, calculates the comparisons before rounding and checks the results against `decomposition`. The JSON option prints unrounded values, including the alternative overlap and radius choices. [The table check](verify_tables.py) compares the six tables above to the component calculations at the displayed precision.

The optional grid check maps [the 4-decimal grid peaks](cavity_grid.json) to the nearest point of each 401-point grid. All six groups satisfy the necessary rounding and interpolation bounds, with zero boundary hits. For field spacing $h$, the parabolic refinement of an interior maximum is at most $h/2$. This also bounds the change in the mean. The standard error changes by at most $h/(2\sqrt{M-1})$ since centering a vector cannot increase its Euclidean norm.

[The full analysis](analyze_all.py) uses NumPy, SciPy and Matplotlib. The default mode rebuilds the derived table and figures from the component summaries into a separate directory.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_all.py --out .tmp/rebuilt
```

All ten raw parallel-tempering JSONL files—the four bulk runs (`replay/bulk_L8_T0.2.jsonl`, `replay/bulk_L8_T0.165.jsonl`, `replay/bulk_L8_T0.115.jsonl`, `replay/bulk_L8_T0.07.jsonl`) and the six cavity runs (`replay/cav_N576_T0.2_R2.jsonl`, `replay/cav_N576_T0.2_R4.jsonl`, `replay/cav_N576_T0.115_R2.jsonl`, `replay/cav_N576_T0.115_R4.jsonl`, `replay/cav_N576_T0.07_R2.jsonl`, `replay/cav_N576_T0.07_R4.jsonl`)—are included in `replay/`. Reanalyze them directly and verify exact agreement with the `bulk_L8` and `cav_N576` entries in `rfot_ups_data.json`:

```bash
python3 analyze_all.py --raw replay --out .tmp/from-replay
python3 raw_diagnostics.py
```

[The raw diagnostics script](raw_diagnostics.py) reproduces directly from `replay/` the per-reference overlap-field covariances, split-half drifts and leave-one-reference-out jackknife uncertainties reported in Sections 2.3 and 4.

The [simulation engine](rfot_ups.cpp) can be compiled and checked separately.

```bash
mkdir -p .tmp/rfot-ups
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -std=c++17 -fopenmp -march=native rfot_ups.cpp -o .tmp/rfot-ups/rfot_ups
.tmp/rfot-ups/rfot_ups selftest
```

For fresh simulations, [the driver](run_production.py) lists the command schedules with `--list`, uses the PT metadata for run lengths and grids, runs the reference seeds separately and combines the rows in order.

```bash
python3 run_production.py --list
python3 run_production.py bulk
python3 run_production.py cavity
python3 analyze_all.py --raw .tmp/rfot-ups/prod --out .tmp/replay
```

Use `python3 run_production.py all` to include the longer IS and Hessian runs as well. Existing outputs in the work directory are reused.

**Reproducibility and update of the cavity dataset.** Replaying the four bulk schedules with the posted code reproduced all four earlier archived bulk summaries identically (mean-field differences $<10^{-15}$, identical traversal counts). By contrast, none of the six earlier archived cavity summaries—including the warm $R=4$ run ($0.2250\pm0.0347$, 9 traversals)—was reproduced bit-for-bit by the posted code, and neither disabling `-march=native` nor preserving the bias force during radial sampling recovered that archived run. Because the original cavity trajectories were absent and their producing binary/settings could not be identified, all six cavity entries in `rfot_ups_data.json`, `cavity_grid.json`, `figures/` and Sections 2–3 now use the reproducible runs generated by the posted code and stored in `replay/`. Because Langevin MD is chaotic and `-march=native` enables hardware-dependent fused multiply-add contraction, bitwise trajectory equality requires matching CPU, compiler and flags, while independent builds reproduce the runs statistically (for example, an independent rerun at $T=0.200$, $R=4$ gave $0.251\pm0.016$ with 1 traversal, consistent with $0.2422\pm0.0310$ and 1 traversal here). The [report](report.md) tabulates the full comparison against the earlier archive and documents spot-checks of the IS endpoints.
