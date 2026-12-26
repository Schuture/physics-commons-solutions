# PC-002132 · Finite avalanche windows in Brunel networks

## Result and scope

**Partial numerical result.** In this current-based, delta-synapse model, the settings that pass a truncated power-law screen depend on the lower fit endpoint and the realization. I withdraw the proposed necessary thresholds on burstiness. The survey includes settings on both sides of a diffusion-model instability. Even the main size series has loop gain **1.037**, close to the model threshold of one. A short wait for silence after a pulse cannot locate a phase boundary.

<!-- begin headline -->
At lower endpoints **2, 3 and 5**, the 130 active runs across 5 seeds give **55/57/32** size hits, **17/7/0** duration hits and **17/7/0** joint hits, respectively. The original 11 size and 5 joint hits among 26 active runs refer only to seed 1 at endpoint 2. Three of those 11 size hits have gains below one (0.983, 0.844, 0.932).
<!-- end headline -->

With $C_E=400$, $g=5$, $\eta=0.80$, $J=0.4$ mV, $D=1.8$ ms and fixed sampling fraction $f=0.02$, the reported 99.9th percentiles rise from 35.44 to 584.18 spikes and from 7.95 to 116.71 mean-ISI bins as $N$ increases from 2,000 to 128,000. The bins shrink. In physical time the duration percentile falls from 30.62 to 6.74 ms. Neither a diverging cutoff nor saturation follows from these finite records. At the largest size the mean-count slope is 1.342 over ten durations within 2–12 bins. The marginal exponent ratio changes from 1.267 to 1.342 with the fit supports.

At the lower drive $\eta=0.75$ the calculated gain rises to **1.110**. In this new comparison joint hits at a common lower endpoint occur only at the largest size tested, 32,000 neurons. Two of three seeds pass at endpoint 2. The asymptotic relation in an independently established non-critical synchronous irregular (SI) regime remains open.

## 1. What is tested

### Model and observables

PC-002132 asks whether scaling persists as the network grows at fixed sampling fraction and fixed parameters. [Touboul and Destexhe (2017)](https://arxiv.org/abs/1503.08033v5) reported apparent scaling, and [Destexhe and Touboul (2021)](https://arxiv.org/pdf/2002.08813) showed that truncated fits can pass crackling tests in Brunel and surrogate simulations. [Beggs (2022)](https://www.frontiersin.org/journals/computational-neuroscience/articles/10.3389/fncom.2022.703865/full) discussed a different transition near $g=2.95$ under weak drive. Choosing $g$ above that value leaves the location of an oscillatory instability in $(C_E,g,\eta,J,D)$ unresolved. Here the questions are which *finite* ranges pass, how they move with $N$, and how comparisons of exponents depend on those ranges.

In the [Brunel model](https://pubmed.ncbi.nlm.nih.gov/10809012/) implemented in `brunel_sim.cpp`, 80% of neurons are excitatory. Each neuron receives $C_E$ excitatory and $C_I=\mathrm{round}(C_E/4)$ inhibitory inputs chosen uniformly without replacement from the corresponding pools, excluding itself. The membrane time constant is 20 ms, threshold 20 mV, reset 10 mV and refractory time 2 ms. Between spikes the voltage decays toward zero. At step length $h$ the update outside refractoriness is

$$
v_i\leftarrow e^{-h/\tau_m}v_i + J(n_{E,i}+n_{\mathrm{ext},i})-gJ n_{I,i}.
$$

Recurrent counts arrive after delay $D$. Initial voltages are uniform between zero and threshold. Independent external Poisson counts have mean $\eta\,\theta h/(J\tau_m)$, with $\eta=\nu_{\mathrm{ext}}/\nu_{\mathrm{thr}}$. $J$ is in mV and $D,h$ in ms. A seed changes the graph, initial conditions, external noise and recorded subset. Settings with a common seed can share random streams.

We uniformly sample $\mathrm{round}(fN)$ cells and jitter spike timestamps uniformly within the simulation step. For each run we sort the pooled recorded spikes, set

$$
b=\frac{t_{\rm last}-t_{\rm first}}{n_{\rm spk}-1}
   \simeq \frac{1}{fN\bar r_{\rm rec}}
$$

with $b$ and the inverse rate in the same units. We assign spike $i$ to bin $\lfloor t_i/b\rfloor$ from the start of recording. Each maximal nonempty run gives count $S$ and duration $T$ in bins, including runs touching the edges. We report the binned physical duration $bT$. All size comparisons within a family use fixed $f$. The cross-sectional survey has the exceptions listed in Section 2.

$F_1$ is variance divided by mean of whole-population counts in 1 ms bins and $z_1$ is their zero fraction. The voltage index $\chi=\sqrt{\mathrm{Var}_t(\langle v_i\rangle_i)/\langle\mathrm{Var}_t(v_i)\rangle_i}$ uses the **first 500 cells**, sampled every 0.5 ms in the survey and the new size series. These are excitatory cells. The historical `cv_rec` pools within-cell ISIs over recorded cells. Section 3 also measures individual-cell CVs. None of these summary statistics determines a phase.

### Window definition

For $x=S$ or $T$ and each $l=x_{\min}\in\{2,3,5\}$ separately, normalize $p_a(k)\propto k^{-a}$ over all integers $l\le k\le u$. Use discrete maximum likelihood ($0.05\le a\le6$). The original scan tries 22 geometrically spaced upper endpoints from $2l$ to the observed maximum, rounded to unique integers, and requires at least 200 observations in the interval. Runs with fewer than 300 avalanches or mean population rate below 0.05 Hz are skipped. A **strict window** is the widest scanned interval satisfying all of

* $u\ge 10l$ (at least one decade, applied before rounding),
* discrete $\mathrm{KS}\le0.03$,
* $R_{\rm exp}>2$ and $R_{\rm LN}>2$ against the fitted discrete exponential and **bounded-parameter** discrete lognormal on the same interval.

For each competitor $q$, $d_i=\log p_a(x_i)-\log q(x_i)$ and $R=\sqrt n\,\bar d/\sqrt{\overline{(d-\bar d)^2}}$. The exponential competitor uses $q(k)\propto e^{-\lambda k}$ with $-20\le\log\lambda\le 2$. A joint hit means **both marginals in the same run at the same lower endpoint**. Their upper endpoints may differ. Width is $\log_{10}(u/l)$. The data files keep sub-decade widths for inspection. Zero means no candidate passed the KS and likelihood filters, and blank fields distinguish skipped runs or unavailable fits. A screen failure does not exclude other windows.

`window_audit.py` recomputes KS on **every integer**. The old function sampled only observed values and could miss discrepancies immediately before a jump. The `legacy_*` fields repeat that test on the same data. The analysis checks every archived seed-1 endpoint for $l=2,3$ against `data/phase_map.json`. The `*_search.csv` files list all one-decade candidates down to the widest passing interval, or all such candidates if none passes.

**Interpretation of “strict”.** This is the submission's operational screen. The alternative lognormal has $\mu\in[-20,20]$ and $\sigma\in[0.05,15]$ in natural-log units. Its bounds matter. Setting $\mu=(1-a)\sigma^2$ in the unrestricted lognormal gives

$$
 k^{-1}\exp[-(\log k-\mu)^2/(2\sigma^2)]
 \ \propto\ k^{-a}\exp[-(\log k)^2/(2\sigma^2)] .
$$

On any of these finite supports the normalized mass tends pointwise to $p_a$ as $\sigma\to\infty$. Thus the unrestricted lognormal likelihood supremum is at least the fitted power-law likelihood. A positive advantage here depends on the restricted comparison or numerical fit. We do not interpret $R$ as a calibrated significance test. The upper-endpoint search and dependence between avalanches are additional reasons for caution.

**Check of the optimizer.** We can independently maximize the bounded lognormal likelihood on the relevant intervals. Put $t=1/\sigma^2$, $c=t\mu$ and $y=\log k$. The log mass before normalization is $-y+cy-ty^2/2$. The log likelihood is concave in $(t,c)$ since the log normalizer is a log-sum-exp of affine functions. The constraints $1/225\le t\le400$ and $-20t\le c\le20t$ are linear. On the edge $c=-20t$, `verify.py` solves for equality of the fitted and empirical means of $20y+y^2/2$. It then checks that the empirical mean of $y$ is below its fitted mean, so the derivative toward increasing $c$ is negative. An interior root along the edge with this sign is a global maximum on the bounded region.

### Loop gain

`exact_theory.py` uses [threshold integration](https://pubmed.ncbi.nlm.nih.gov/17930077/) for a Fokker–Planck **diffusion approximation**. The name of the file is historical. With $\rho=C_I/C_E$ and stationary rate $\nu_0$, the input mean and variance are $\mu_0=C_EJ\tau_m[\nu_{\rm ext}+(1-\rho g)\nu_0]$ and $\sigma_0^2=C_EJ^2\tau_m[\nu_{\rm ext}+(1+\rho g^2)\nu_0]$. Linear response to the two input moments gives

$$
L(\omega)=e^{-i\omega D}C_E\tau_m
  [J(1-\rho g) R_{\mu}(\omega)+J^2(1+\rho g^2)R_{\sigma^2}(\omega)] .
$$

We report $G$, the largest **signed** real part at interpolated crossings of $\operatorname{Im}L=0$ from 1 to 400 Hz. The base grid has 1 Hz spacing and a voltage step of at most $\min(0.05\,\mathrm{mV},\sigma_0/30)$. The separate 0.05 Hz point checks the low-frequency response. The original diagnostic places $G>1$ on the unstable side of the asynchronous fixed point and $G<1$ on its stable side. Negative entries mean that the crossings found in this band have negative real parts. `loop_gains.py` uses each row's actual $J,D,C_E,g,\eta$ and repeats the computation with half the voltage and frequency steps. All 21 parameter matches to the archived `theory_hopf.json` agree to $10^{-8}$. Across the 28 settings and two controls the largest absolute change in $G$ on refinement is 0.000811, with no change of side. The zero-frequency derivative from differentiating the limits of the stationary firing-rate integral agrees with a finite difference to $2\times10^{-9}$ in loop gain. The real part at 0.05 Hz differs from that finite difference by at most 0.00154. See `verify.py` and `data/loop_gains.csv` for these checks, unrounded gains and crossing frequencies.

This is a finite-band diagnostic. Its numerical resolution does not cover error from the diffusion approximation, shared input, finite synaptic jumps or nonlinear dynamics. A finite network can burst on the nominally stable side. An above-one value alone cannot establish SI, a limit cycle, or a distance in parameter space from every transition.

## 2. Survey by cutoff, seed and gain

The survey uses seeds 1–5, with 1 the original realization. The 28 settings retain the submitted 1.5 s warm-up, recording lengths (6–30 s), $h$ (0.05 or 0.1 ms), $N$ and $f$. Rows 11, 12 and 21 have $N=5{,}000,f=0.05$. Row 28 has $N=1{,}000,f=0.50$. All other rows have $N=5{,}000,f=0.10$. The original counts therefore describe a mixed survey. Rows 18 and 22 fail the eligibility criteria for every seed. All other settings have five active runs. Nine active seed-1 rows (3, 6–8, 11–12, 20–21, 24) have $b/h<4.3$, reaching 1.28 in row 11. These measurements have limited time resolution. We show the $b/h\ge 4.3$ subset separately as a sensitivity check. This empirical split gives no guarantee of convergence.

### 2.1 Counts

<!-- begin counts -->
Each triplet is the number of settings or runs passing at **2 / 3 / 5**, in that order. “All” in a column requires passing at every cutoff in the same run. The last four rows are overlapping subsets across seeds. Each setting–seed pair counts once within a row.

| Seed or subset | Active | $S$ | $T$ | Both | $S$ all | $T$ all | Both all |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Seed 1 | 26 | 11/14/6 | 5/1/0 | 5/1/0 | 5 | 0 | 0 |
| Seed 2 | 26 | 12/11/7 | 1/1/0 | 1/1/0 | 5 | 0 | 0 |
| Seed 3 | 26 | 10/9/5 | 4/1/0 | 4/1/0 | 3 | 0 | 0 |
| Seed 4 | 26 | 10/10/6 | 3/2/0 | 3/2/0 | 4 | 0 | 0 |
| Seed 5 | 26 | 12/13/8 | 4/2/0 | 4/2/0 | 5 | 0 | 0 |
| All runs | 130 | 55/57/32 | 17/7/0 | 17/7/0 | 22 | 0 | 0 |
| $N=5{,}000, f=0.10$ | 110 | 45/48/24 | 12/6/0 | 12/6/0 | 14 | 0 | 0 |
| $G<1$ | 55 | 14/16/11 | 3/6/0 | 3/6/0 | 5 | 0 | 0 |
| $G>1$ | 75 | 41/41/21 | 14/1/0 | 14/1/0 | 17 | 0 | 0 |
| $b/h\ge 4.3$ | 85 | 36/38/15 | 10/5/0 | 10/5/0 | 6 | 0 | 0 |

Across the 780 active marginal screens, evaluating KS on the full integer support changed 0 selected upper endpoints and 0 one-decade classifications. The lognormal fit returned $\mu\le -19.99$ in 168 of 168 passing intervals. The lower bound on this competitor is important for interpreting the counts.
<!-- end counts -->

For 412 examined survey intervals of at least a decade, KS and the exponential comparison passed and the original $R_{\rm LN}$ was positive. These are the cases where improving the lognormal fit could affect a decision. A nonpositive log-likelihood difference cannot become positive by improving the rival. The independent edge check above preserved all 168 passes and 244 rejections. The nearest recalculated scores on either side of 2 were 1.99900 and 2.00512. This checks numerical optimization **within** the stated parameter limits.

**Counterexamples to the proposed thresholds.** For seed 1, moving from $l=2$ to $l=3$ retains all 11 size hits and adds the three below. All three have $C_E=400$, $g=5$, $J=0.2$ mV, $N=5{,}000$ and $f=0.10$. The duration hits change from rows 5, 6, 11, 13 and 23 to row 19 alone.

<!-- begin examples -->
| Row | $\eta$ | $D$ (ms) | $G$ | $F_1$ | $\chi$ | $z_1$ | $S$ interval | Decades |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 0.80 | 1.8 | 1.138 | 22.0 | 0.293 | 0.0706 | 3–82 | 1.44 |
| 27 | 0.80 | 4.0 | 1.066 | 12.6 | 0.289 | 0.0638 | 3–154 | 1.71 |
| 19 | 0.90 | 1.8 | 0.964 | 64.6 | 0.385 | 0.0074 | 3–215 | 1.86 |
<!-- end examples -->

**Holding the setting and records fixed.** In row 19 the size counts at $l=2,3,5$ are **0/5, 5/5, 5/5**, and the joint counts are **0/5, 5/5, 0/5**. At $l=3$ the size upper ends range from 214 to 244 spikes and the duration upper ends from 34 to 43 bins. All five realizations have $z_1$ between 0.0063 and 0.0102 (rounded). Row 14 has three size hits at $l=3$, with $F_1$ between 21.2 and 24.7 in the passing records.

**Holding the lower endpoint fixed.** Even at $l=2$, row 9 in seed 3 passes for size on 2–111 spikes with $F_1=38.46$, and row 25 in seed 2 passes on 2–202 spikes with $\chi=0.344$. Both runs have $N=5{,}000$ and $f=0.10$. Their mean-ISI bins span more than 11 integration steps each. See `m09_s3` and `m25_s2` in `data/map_windows.csv`.

The proposed conjunction $F_1\gtrsim50$, $\chi\gtrsim0.41$, $z_1\gtrsim0.03$ fails as a cutoff-independent condition. There is no replacement threshold claim.

### 2.2 All settings

Of the original 11 size hits at $l=2$, **rows 5, 6 and 9 are on the stable side** ($G=0.983,0.844,0.932$). Rows 5 and 6 also pass for duration in that seed. At $l=2$ the size hits in rows 5, 6 and 9 recur in **5/5, 4/5 and 5/5** seeds, respectively. Row 23 is the parameter choice for the principal size series, where $G=1.037$ and the sampling fraction changes to 0.02 for the whole series.

<!-- begin survey -->
Here “Active” counts eligible seeds. Each triplet counts passing seeds at **2 / 3 / 5**. A dash marks a setting with no eligible run. [Window endpoints and widths by seed](WINDOWS.md) give the actual intervals.

| Row | $C_E$ | $g$ | $\eta$ | $J$ (mV) | $D$ (ms) | $G$ | Active | $S$ | $T$ | Both |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1000 | 4.2 | 0.85 | 0.1 | 1.5 | 1.265 | 5 | 5/1/0 | 0/0/0 | 0/0/0 |
| 2 | 1000 | 4.5 | 0.85 | 0.1 | 1.5 | 1.160 | 5 | 4/3/0 | 2/0/0 | 2/0/0 |
| 3 | 1000 | 4.5 | 0.90 | 0.1 | 1.5 | 1.032 | 5 | 5/5/4 | 0/0/0 | 0/0/0 |
| 4 | 1000 | 5 | 0.88 | 0.1 | 1.5 | 1.033 | 5 | 5/3/0 | 1/0/0 | 1/0/0 |
| 5 | 1000 | 5 | 0.90 | 0.1 | 1.5 | 0.983 | 5 | 5/3/0 | 1/0/0 | 1/0/0 |
| 6 | 1000 | 5 | 1.00 | 0.1 | 1.5 | 0.844 | 5 | 4/5/5 | 2/1/0 | 2/1/0 |
| 7 | 1000 | 5 | 1.20 | 0.1 | 1.5 | 0.754 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |
| 8 | 1000 | 5 | 1.50 | 0.1 | 1.5 | 0.719 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |
| 9 | 1000 | 6 | 0.90 | 0.1 | 1.5 | 0.932 | 5 | 5/3/1 | 0/0/0 | 0/0/0 |
| 10 | 1000 | 8 | 0.90 | 0.1 | 1.5 | 0.947 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |
| 11 | 1000 | 6 | 4.00 | 0.1 | 1.5 | 1.117 | 5 | 5/5/5 | 5/1/0 | 5/1/0 |
| 12 | 1000 | 8 | 3.00 | 0.1 | 1.8 | 1.209 | 5 | 5/4/3 | 0/0/0 | 0/0/0 |
| 13 | 400 | 4.5 | 0.80 | 0.2 | 1.8 | 1.195 | 5 | 4/4/0 | 3/0/0 | 3/0/0 |
| 14 | 400 | 5 | 0.80 | 0.2 | 1.8 | 1.138 | 5 | 0/3/1 | 0/0/0 | 0/0/0 |
| 15 | 400 | 6 | 0.80 | 0.2 | 1.8 | 1.111 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |
| 16 | 400 | 8 | 0.80 | 0.2 | 1.8 | 1.195 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |
| 17 | 400 | 10 | 0.80 | 0.2 | 1.8 | 1.264 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |
| 18 | 400 | 5 | 0.75 | 0.2 | 1.8 | -0.024 | 0 | – | – | – |
| 19 | 400 | 5 | 0.90 | 0.2 | 1.8 | 0.964 | 5 | 0/5/5 | 0/5/0 | 0/5/0 |
| 20 | 400 | 5 | 1.00 | 0.2 | 1.8 | 0.872 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |
| 21 | 400 | 5 | 1.50 | 0.2 | 1.8 | 0.737 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |
| 22 | 400 | 5 | 0.80 | 0.1 | 1.8 | -0.002 | 0 | – | – | – |
| 23 | 400 | 5 | 0.80 | 0.4 | 1.8 | 1.037 | 5 | 5/5/5 | 3/0/0 | 3/0/0 |
| 24 | 400 | 5 | 0.80 | 0.8 | 1.8 | 0.908 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |
| 25 | 400 | 5 | 0.80 | 0.2 | 0.8 | 1.157 | 5 | 3/4/0 | 0/0/0 | 0/0/0 |
| 26 | 400 | 5 | 0.80 | 0.2 | 2.5 | 1.117 | 5 | 0/1/2 | 0/0/0 | 0/0/0 |
| 27 | 400 | 5 | 0.80 | 0.2 | 4.0 | 1.066 | 5 | 0/3/1 | 0/0/0 | 0/0/0 |
| 28 | 80 | 5 | 0.90 | 0.2 | 1.8 | 0.641 | 5 | 0/0/0 | 0/0/0 | 0/0/0 |

Requiring all three cutoffs in all 5 seeds leaves 2 settings for size (rows 11, 23), 0 for duration and 0 for both. This intersection describes repeatability on this grid.
<!-- end survey -->

The two repeatable size cases need different qualifications. In row 11, at high drive and $f=0.05$, a mean-ISI bin spans only 1.27–1.28 integration steps. In row 23, at $f=0.10$, the bin spans 5.86–6.13 steps. The size upper endpoints in that row range from 104 to 136, 95 to 107 and 80 to 98 spikes at the three cutoffs. Duration passes in 3 of 5 seeds at 2 and in none at 3 or 5. This is also the setting with $G=1.037$.

`data/map_windows.csv` has one row per setting, seed, observable and cutoff, including $b$, run length, avalanche count, diagnostics, endpoints, widths, exponents, KS, both $R$ values and the fitted lognormal parameters. `data/map_states.csv` groups by setting. `data/map_summary.json` also separates stable-side, unstable-side and better-resolved runs. These are descriptive counts over a chosen grid, without population-frequency or independent-binomial interpretations.

![Gain and reproducibility of the size and duration screens](figures/fig1_phase_map.png)

## 3. Higher-gain comparison and pulse control

### 3.1 Fixed $g=5$ at lower drive

Holding $C_E=400$, $J=0.4$ mV, $D=1.8$ ms and $f=0.02$ fixed, we reduce $\eta$ from 0.80 to **0.75**. This raises the calculated gain from 1.037 to **1.110**. The comparison tests the same avalanche protocol at a larger margin in the approximation. We use $B=(\alpha-1)/(\tau-1)$ for the marginal ratio and $\gamma$ for the conditional slope, defined in Section 5. Each size has a 2 s warm-up, 15 s recording, $h=0.05$ ms and seeds 1–3. For every record we re-bin the saved spikes and check both avalanche arrays. We also compute the median of within-cell ISI CVs among recorded cells with at least ten intervals. Population spectral peaks use 0.5 ms counts, a mean subtraction and eight nonoverlapping Hann-windowed segments. We average their periodograms and locate the maximum at frequencies of 2 Hz or higher.

<!-- begin higher -->
Avalanche counts and peak frequencies show the range across seeds. Other entries are means of the three run-level summaries.

| $N$ | Avalanches per run | Rate (Hz) | $\chi$ | Median cell CV | Spectral peak (Hz) | $b$ (ms) |
|---:|---:|---:|---:|---:|---:|---:|
| 4,000 | 547–553 | 4.51 | 0.645 | 0.864 | 14.4–14.9 | 2.767 |
| 8,000 | 1,044–1,091 | 4.57 | 0.606 | 0.874 | 14.9–15.5 | 1.370 |
| 16,000 | 2,033–2,193 | 4.62 | 0.595 | 0.867 | 15.5 | 0.677 |
| 32,000 | 4,117–4,247 | 4.55 | 0.581 | 0.879 | 15.5–16.0 | 0.342 |

The 99th percentiles below average over all subsets of 400 avalanches within each run and then over seeds. Section 4 gives the order-statistic calculation. The millisecond conversion precedes seed averaging. Hit counts use the full record at **2 / 3 / 5**.

| $N$ | $S$ 99% | $T$ 99% (bins) | $T$ 99% (ms) | $S$ hits | $T$ hits | Both |
|---:|---:|---:|---:|---:|---:|---:|
| 4,000 | 45.62 | 8.25 | 22.84 | 0/0/0 | 0/0/0 | 0/0/0 |
| 8,000 | 67.36 | 12.89 | 17.66 | 1/0/0 | 0/0/0 | 0/0/0 |
| 16,000 | 110.52 | 19.91 | 13.48 | 2/0/0 | 0/0/0 | 0/0/0 |
| 32,000 | 178.87 | 31.92 | 10.91 | 2/2/0 | 3/0/0 | 2/0/0 |

A size threshold in spikes need not equal a duration threshold in bins. As a sensitivity check we compare **every pair of passing supports within a recording**, including different lower endpoints. We keep the selected marginal supports and use the conditional regression of Section 5, requiring at least four duration points with 20 or more avalanches each. The paired difference intervals use 500 block resamples. Regression durations are listed explicitly.

| Run | $S$ fit | $T$ fit | $\tau$ | $\alpha$ | Regression $T$ | $\gamma$ | $B$ | 95% interval for $\gamma-B$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `c32000_s1` | 3–101 | 2–22 | 2.417 | 2.659 | 2, 3, 4, 5, 6, 7 | 1.270 | 1.171 | [-0.052, 0.182] |
| `c32000_s2` | 2–114 | 2–23 | 2.277 | 2.595 | 2, 3, 4, 5, 6 | 1.325 | 1.249 | [-0.048, 0.184] |
| `c32000_s2` | 3–103 | 2–23 | 2.328 | 2.595 | 2, 3, 4, 5, 6 | 1.325 | 1.201 | [0.021, 0.212] |
| `c32000_s3` | 2–106 | 2–22 | 2.238 | 2.513 | 2, 3, 4, 5, 6, 7 | 1.260 | 1.222 | [-0.052, 0.124] |
<!-- end higher -->

All 3,600 recorded cell histories meet the ISI-count requirement. Across the 12 runs the median individual CV ranges from 0.862 to 0.883. The population spectra peak between 14.4 and 16.0 Hz. The smallest $b/h$ is 6.76. Thus irregular firing at the cell level coexists with population bursts here even when the window screen fails.

From 4k to 32k the equal-sample 99th percentiles increase from 45.62 to 178.87 spikes and from 8.25 to 31.92 bins. In physical time the latter falls from 22.84 to 10.91 ms. At 32k all three runs pass for duration at $l=2$, and two also pass for size there. The remaining run passes for size at $l=3$. This is evidence over four sizes, with joint hits at a common cutoff only at the largest size.

The two comparisons for seed 2 at 32k hold the duration interval and the five conditional means fixed. Changing the size interval from 2–114 to 3–103 shifts the ratio from 1.249 to 1.201. The 95% interval for the difference changes from including zero to excluding it. All four comparisons use 40 blocks, with 500 usable differences each. The two seed-2 comparisons use overlapping fits on one record. The small number of well-populated duration values limits the test.

See [Figure 6](figures/fig6_higher_gain.png) for the rate trace, synchrony, cell irregularity and individual seed estimates. The recordings and fits are in `data/higher_gain.npz`, `data/higher_gain_runs.csv`, `data/higher_gain_windows.csv` and `data/higher_gain_summary.json`. These finite observations describe coherent activity and individual variability. A larger value of $G-1$ in the diffusion calculation does not establish separation from a transition in the finite-jump model.

### 3.2 What does first silence measure?

A 50 ms drive increment $\Delta\eta=1.5$ starts 800 ms into the original $N=8{,}000$, $\eta=0.80$, $f=0.05$ recording. We pair each pulse trajectory (seeds 200–207) with an unperturbed run from the same seed and check agreement of all population counts before the pulse. In both runs we start the clock at 850 ms and look for the start of the first empty whole-population 0.5 ms bin in the next 150 ms.

<!-- begin silence -->
Both conditions reach an empty bin in **8/8 trials**. The no-pulse waiting times in seed order are 2.5, 0, 1.5, 5.5, 65.5, 4.5, 64 and 2.5 ms (median **3.5**, mean 18.25). With the pulse they are 9.5, 10.5, 4, 8.5, 5, 13, 12 and 6 ms (median **9.0**, mean 8.5625). Two long unperturbed waits have a large influence on the mean. See `data/silence.csv` and [Figure 5](figures/fig5_checks.png).
<!-- end silence -->

This is a waiting time for an empty bin. It depends on the burst phase, binning and the drive. A relaxation rate of a perturbation relative to unperturbed dynamics, or its change toward an instability, would require a different measurement. We draw no inference about critical slowing down.

## 4. What grows with network size?

### 4.1 Principal series near the predicted threshold

Here $G=1.037$, $g=5$, $\eta=0.80$, $C_E=400$, $J=0.4$ mV, $D=1.8$ ms and $f=0.02$ throughout. The columns $Q_S,Q_T$ follow the submitted 99.9th-percentile protocol. We average over available seeds at each size (1 and 2 through 16k, then seed 1). Warm-up lasts 2 s through 64k and 2.5 s at 128k. Each run through 64k uses all its avalanches since $n_{\rm av}<8{,}000$. At 128k the original estimate averages 20 random subsets of 3,000 of the 6,275 avalanches. Quantiles use linear interpolation. The physical-time column averages $bQ_T$ **within runs**. Bin widths, avalanche counts and windows in this table refer to seed 1. A dash is a failed one-decade screen. Entries under $S,T$ are upper endpoints for $l=2/3/5$ in order.

<!-- begin principal -->
| $N$ | Seconds | $h$ (ms) | $n_{\rm av}$ | $b$ (ms) | Mean $\chi$ | $Q_S$ | $Q_T$ bins | $Q_T$ ms | $S$ upper ends | $T$ upper ends |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,000 | 35 | 0.05 | 1,125 | 3.8372 | 0.646 | 35.44 | 7.95 | 30.62 | –/–/– | –/–/– |
| 4,000 | 22 | 0.05 | 1,357 | 1.8672 | 0.568 | 50.64 | 13.32 | 25.11 | –/–/– | –/–/– |
| 8,000 | 15 | 0.05 | 1,828 | 0.9590 | 0.523 | 80.03 | 17.63 | 16.84 | 25/–/– | –/–/– |
| 16,000 | 10 | 0.05 | 2,775 | 0.4660 | 0.492 | 125.11 | 28.28 | 13.18 | 56/46/– | –/–/– |
| 32,000 | 7 | 0.025 | 3,624 | 0.2319 | 0.499 | 206.39 | 44.75 | 10.38 | 128/–/94 | 27/–/– |
| 64,000 | 5 | 0.02 | 5,313 | 0.1190 | 0.473 | 342.44 | 70.69 | 8.41 | 247/211/191 | 81/56/– |
| 128,000 | 3 | 0.01 | 6,275 | 0.0578 | 0.481 | 584.18 | 116.71 | 6.74 | 684/436/374 | 134/100/– |
<!-- end principal -->

At 2k the underlying means are 35.438 and 7.945. At 128k using every observation gives 601.73 spikes and 118.45 bins. The automated $l=2$ fits at 128k extend to the sample maxima (2.53 and 1.83 decades). The $l=5$ size fit passes, but the duration fit does not. Passing intervals can span an upturn in the empirical density. The first negative log-slope in the 18-bin size diagnostic is weak ($-0.022$ near 231 spikes), and the minimum is positive with 20 bins. We therefore treat 230 as a sensitivity endpoint, without claiming a sharply located bump-free region. See `data/fss_windows.csv` and `data/fit_supports.json`.

**Equal sample size check.** A fitted upper endpoint is constrained by the search grid, and an extreme quantile can be determined by very few events. As a separate check, `size_audit.py` computes the expected interpolated quantile over all size-1,000 subsets of the seed-1 histograms, without replacement. For the $j$th order statistic of an $M$-subset, full-sample rank $r$ has weight $\binom{r-1}{j-1}\binom{n-r}{M-j}/\binom{n}{M}$, obtained by choosing the smaller and larger ranks. We interpolate the two order-statistic means. This controls count, without increasing the number of independent bursts in a trajectory.

<!-- begin matched -->
| $N$ | $S$ 99% | $S$ 99.9% | $T$ 99% (bins) | $T$ 99.9% (bins) |
|---:|---:|---:|---:|---:|
| 2,000 | 27.98 | 32.72 | 6.00 | 7.00 |
| 4,000 | 42.00 | 50.91 | 9.93 | 12.49 |
| 8,000 | 64.05 | 77.78 | 15.14 | 17.74 |
| 16,000 | 95.63 | 116.86 | 21.99 | 27.19 |
| 32,000 | 160.36 | 201.69 | 35.27 | 43.95 |
| 64,000 | 209.81 | 321.13 | 46.45 | 68.21 |
| 128,000 | 188.21 | 559.03 | 44.33 | 112.60 |
<!-- end matched -->

The seven-point log-log slopes against $N$ are 0.679 for size and 0.635 for duration under the original protocol, and 0.678 and 0.651 for the fixed-sample 99.9th percentiles. At 99% the latter slopes are 0.508 and 0.512 and both quantiles **decrease** in the last doubling. The last record is only three seconds. Its two halves by avalanche index give 99th percentiles 267.48 versus 147.63 spikes and 60.2 versus 38 bins. These slopes describe finite ranges. The differences between quantiles and the short records preclude an inference of asymptotic divergence from these fits.

There is a separate physical-time observation. The higher-resolution runs in `data/deep_dive.json` (different recordings from the table through 64k) have duration-density minima near 8.5, 18.4, 37.3 and 73.0 bins at 16k, 32k, 64k and 128k. Multiplying each by its **own** $b$ gives 3.87, 4.29, 4.30 and 4.22 ms. The associated local peaks give 7.96, 6.61, 5.38 and 5.39 ms. These few-ms features are distinct from the high quantiles. Their apparent stability over four sizes does not give a bound at arbitrary $N$.

### 4.2 Other series and numerical sensitivity

* A turnover occurs for $C_E=400$, $g=4.5$, $\eta=0.80$, $J=0.2$ mV, $D=1.8$ ms, $f=0.05$. Despite $G=1.195$, mean $\chi$ falls from 0.500 at 2k to 0.135 at 64k. From 32k to 64k the original $Q_S$ falls from 288.03 to 115.41 and $Q_T$ from 58.75 to 35.10. This is a caution about phase assignment and finite-range extrapolation. We have not identified the cause.
* Holding connection probability $\varepsilon=0.1$ instead gives $C_E=0.08N$. At $g=5$, $\eta=0.90$, $J=0.2$ mV and $D=1.8$ ms the diffusion gain changes from 0.641 at 1k through 0.964 at 5k and 1.007 at 8k to 1.051 at 16k (`data/theory_hopf.json`). The fixed-$f=0.05$ simulation sequence using this rule therefore varies predicted stability along with $N$.
* In a separate $N=16{,}000$ check of the principal series, $h=0.1,0.05,0.025,0.0125$ ms gives rates 6.520, 6.688, 6.695, 6.682 Hz and $Q_T=26.0,27.4,29.8,26.5$ bins (subsamples capped at 2,500). The corresponding $Q_S$ values are 123.6, 120.0, 124.4, 122.0. These variations include finite-record noise. This check does not establish convergence of every small-bin survey row or the largest network.

See `data/fss_audit.csv` for the seven historical size series with saved histograms, `data/deep_dive.json` for the $g=6,\eta=0.75$ comparison and numerical checks, and [Figures 2](figures/fig2_fss_pdfs.png), [3](figures/fig3_fss_cutoffs_and_slopes.png) and [5](figures/fig5_checks.png). Figure 2 groups neighboring integers on a logarithmic grid and displays bins with at least three observations. The fits use the ungrouped integer distributions. The historical family names are identifiers, including the prefixes `SI`, `AI` and `deep`.

## 5. Does the exponent relation hold?

Write $P(S)\propto S^{-\tau}$, $P(T)\propto T^{-\alpha}$ and $\langle S\mid T\rangle\propto T^\gamma$ on stated intervals, and $B=(\alpha-1)/(\tau-1)$. Agreement of fitted slopes is meaningful only to the extent the ranges describe a common scaling regime. We compare the fits explicitly.

At 128k, the principal series has $G=1.037$. The historical `crk_full` weighted regression of $\log\langle S\mid T\rangle$ on $\log T$ retains only $T=2,3,\ldots,10,12$ (at least 20 observations each). It gives $\hat\gamma=1.342$ with a 95% percentile block interval $[1.305,1.371]$. The conditional range is at most $\log_{10}(12/2)=0.778$ decades. The unweighted slope is 1.382. The following rows change the **marginal fits** on the same data. A yes in the last column means both listed supports pass the interval filters of Section 1 even if they were chosen outside the scan.

<!-- begin supports -->
| Support choice | $S$ | $T$ | $\hat\tau$ | $\hat\alpha$ | $B$ | Both pass? |
|:---|---:|---:|---:|---:|---:|---:|
| Automated, $l=2$ | 2–684 | 2–134 | 1.906 | 2.152 | 1.272 | yes |
| Earlier flank choice | 2–230 | 2–73 | 1.978 | 2.239 | 1.267 | no |
| Same upper ends | 3–230 | 3–73 | 1.945 | 2.203 | 1.273 | no |
| Same upper ends | 5–230 | 5–73 | 1.900 | 2.163 | 1.293 | no |
| `crk_full` | 3–419 | 2–87 | 1.908 | 2.218 | 1.342 | yes |
| `crk_flank` | 3–331 | 2–73 | 1.921 | 2.239 | 1.345 | no |
| Ends from populated conditional range | 3–32 | 2–12 | 2.014 | 2.268 | 1.251 | no |
<!-- end supports -->

For the earlier flank choice, $n_S=2{,}738$, $\mathrm{KS}_S=0.01335$, $R_{\rm LN,S}=3.2996$, and $n_T=2{,}142$, $\mathrm{KS}_T=0.00908$, **$R_{\rm LN,T}=1.9977<2$**. Independently optimizing on the lognormal boundary gives 1.99795, still below 2. Rounding to 2.00 obscures the failed duration criterion. The `crk_flank` name refers to a duration cutoff, while its count fit extends above 230. In the last row the count endpoints are the rounded conditional means at 2 and 12. The marginal duration fit includes 11 even though the regression omits it.

In `crk_full`, the marginal duration upper end is the integer 99.5th percentile (minimum 10), and the size endpoints come from the fitted conditional line extrapolated to the duration fit endpoints. The regression uses approximate inverse-variance weights $(\bar S_T/\mathrm{SE}_T)^2$ capped at ten times their 95th percentile. Resampling the ordered pairs in 40 consecutive blocks with replacement, with 250 draws and fixed supports, yields a 95% interval of $[-0.048,0.044]$ for **$\gamma-B$**. For the analogous separate 64k run the estimate is 1.352 versus 1.359 with difference interval $[-0.054,0.036]$. At 32k it is 1.340 versus 1.228 with $[0.042,0.177]$. In a resample a retained duration must still have five observations, with at least four usable durations needed for the slope. The intervals do not account for support search or graph-to-graph variation. Comparing a different ratio to the interval for $\gamma$ alone is not a joint test.

The $g=6$, $\eta=0.75$, $J=0.4$ mV, $C_E=400$, $D=1.8$ ms control ($G=1.171$, $f=0.04$) illustrates the limitation. The historical `crackling_main` diagnostic at 32k gives $\gamma=1.380$ versus $B=1.050$ and difference interval $[0.215,0.431]$. The regression there uses only $T=2$–6. This disagreement on short supports and the agreement for selected supports at 128k do not settle the requested asymptotic equality.

## 6. Interpretation and open limits

Mean-ISI binning converts a burst of fixed physical width into more bins as the recorded population grows. Empty bins inside the burst can also split it. For an illustrative independent Poisson process with mean one per bin, runs have $P(T=t)=e^{-1}(1-e^{-1})^{t-1}$. For a prescribed rate trajectory with integrated bin intensities bounded above by $\Lambda$ independently of size, conditional independence gives

$$
\Pr(T\ge t\mid\text{run starts},\text{rate path})
\le (1-e^{-\Lambda})^{t-1}.
$$

Indeed, every one of the next $t-1$ bins must be occupied, each with probability at most $1-e^{-\Lambda}$. This gives a characteristic scale of order $e^\Lambda$ at large $\Lambda$, with no hard maximum. The bound assumes a prescribed bin width given the intensity, idealizing the empirical mean-ISI rule. The peak of a burst-aligned average does not bound individual bin intensities in a network. A shrinking bin also does not ensure that the rate varies slowly over a whole avalanche.

For comparison, the 128k time-varying Poisson surrogate driven by population counts gives $\gamma=1.309$ and $B=1.321$, and a mixture that freezes a sampled rate for each avalanche gives 1.323 and 1.325. The conditional ranges differ (2–11 and 2–26). The second simulation samples rates weighted by the probability of an empty bin followed by an occupied one and approximates large count sums by a normal draw. See [Figure 4](figures/fig4_mechanism.png) and `run_deep_dive.py`. As in the broader context of [Muñoz (2018)](https://arxiv.org/abs/1712.04499) and [Chan, Kok and Ching](https://arxiv.org/abs/2405.20658v2) on coherent bursting in adaptive neurons, such models motivate comparisons. Their behavior does not derive the network's exponents.

The finite windows, growth of some upper quantiles, turnover of others and support sensitivity of $B$ address the empirical parts of PC-002132. A parameter region whose distance from relevant phase boundaries has been established in the finite-jump network, a limiting cutoff law at fixed recording fraction, and an exponent test on widening common supports would require further evidence.

## 7. Reproduction

From this folder run `bash run_all.sh` for the data-based reanalysis and `python3 verify.py` for the consistency checks. The latter reconstructs the search grids, checks the selected power-law and exponential fits with independent score equations, and recomputes the KS distances and likelihood contrasts from the saved observations and parameters. [README.md](README.md) describes the saved inputs, output columns, simulation commands and older runs. All tables use counts and unrounded comparisons before display rounding.

