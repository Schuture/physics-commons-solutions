# Which signatures of neural criticality transfer from spikes to field recordings?

## 1. Answer for the simulated recordings

**The answer depends on the observation operator and on the statistic.** In a spatial branching model we can compare readouts of the *same activity* to the imposed mean number of offspring $m$. A continuous, unfiltered field with broad spatial overlap tracks the population decay well. After filtering and peak detection, the field avalanche size exponent varies little across the six positive values of $m$. In particular, the crackling relation fits the sparse grid spikes increasingly closely over the sweep, whereas the overlapping field retains a large mismatch.

The main comparison uses a 20 mm square network, 64 electrodes, 4 ms avalanche bins and six subcritical settings $m=0.85,0.90,0.95,0.98,0.99,0.995$. We also ran a zero-recurrence control. Field events are positive-excursion peaks above 3 channel standard deviations (SD) after 0.1–200 Hz filtering. DCC denotes the absolute difference between the size–duration slope predicted from the two marginal exponents and the slope fitted to the conditional means. All DCC values below are computed **within each run first**.

| Signature | 64 grid spikes | Disjoint field tiles | Overlapping $1/r$ field | What agrees? |
|---|---|---|---|---|
| Avalanche size exponent $\alpha$ | 2.693 to 1.936 | 0.976 to 1.564 | 1.508–1.614 | The same $m$ gives different exponents. A field slope close to 1.5 occurs well below the transition. |
| Crackling mismatch (DCC) | 0.215 to 0.033 | 0.053–0.062 at $m\geq0.98$ | 0.825–1.100 | Grid spikes and tiles both give small discrepancies at the top of the sweep. This agreement is lost with broad overlap. |
| Profile collapse error | 0.158–0.282 | 0.023–0.041 | 0.030–0.152 | Good shape collapse can accompany a large DCC. |
| Multistep regression (MR), continuous fields before filtering | 0.826 to 0.984 | 0.824 to 0.984 | 0.847 to 0.994 | Broad pooling brings the mean estimate closer to $m$ here. |
| Long-window detrended fluctuation analysis (DFA), continuous fields before filtering | 0.525 to 0.975 | 0.563 to 0.998 | 0.581 to 1.191 | Population values rise from 0.583 to 1.237. Filtering and event detection matter (§4.1). |

**Two checks on interpretation.** First, even a small DCC need not mean quadratic scaling. At $m=0.995$ the fitted grid-spike slope is 1.285. Second, using spontaneous MR to predict a separate simulated step response gives a direct test of inference. The unfiltered $1/r$ field gives 14.2% mean absolute percentage error for the measured population relaxation time and 6.7% for normalized gain (§4.3).

With temporal filtering, a paired measurement offers a conditional alternative. For a single geometric mode, a stable causal filter changes the amplitude at **field-leading lags** while preserving the mode's decay factor whenever the amplitude survives. In five simulated conditions with two causal filters, the largest observed absolute errors in $m$ were approximately **0.01199 for the population, 0.02336 for the 64 grid neurons and 0.02720 for 640 random neurons** (§4.4). These are finite-record observations. Modal mixtures, weak signals, noncausal filtering and delayed inhibitory dynamics limit the inference.

This is a **partial, model-only result**. We do not determine whether a particular biological preparation is critical.

## 2. Relation to prior work and the open problem

[Pinheiro Neto, Spitzner & Priesemann (2022)](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1010678) showed that overlap, electrode spacing and binning can obscure differences in avalanche-size distributions. Their discussion and Fig. F of S1 Text also address size–duration scaling, including difficulties under coarse sampling and a shifted exponent under subsampling. The present test quantifies the mismatch for paired readouts across a controlled sweep, compares it with continuous-signal estimators, and checks response predictions on separate simulated trials.

[Srinivasan et al. (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11335857/) study recovery of parabolic scaling under fractional sampling by changing temporal resolution and firing threshold. Their Eq. 2 uses $\beta$ for the duration exponent denoted by $\tau$ here. We use the **absolute value** of the slope difference in their Eq. 3. Our primary spike comparison keeps the bin and detection rule fixed. It does not test an optimized recovery procedure.

The problem record also describes a [biophysical burst model compared with coarse electrical recordings](https://doi.org/10.1038/s41467-023-42465-2) and [calcium-event decomposition](https://pmc.ncbi.nlm.nih.gov/articles/PMC13742520/). The distinction here is access to simultaneous simulated spikes, known spatial pooling and a known input. Experimental validation with both modalities recorded in the same preparation remains open.

## 3. Models and analytical predictions

### 3.1 Paired readouts

**Spatial branching network.** [sim_branching.cpp](sim_branching.cpp) evolves binary sites on a periodic square lattice of spacing 0.1 mm. The main network has $200^2=40{,}000$ sites. In a step $\delta t=2$ ms, each active site generates a Poisson number of descendants with mean $m$. Displacements follow a rounded two-dimensional Gaussian with component SD 0.3 mm. For repeated targets the lattice rule searches nearby sites for a vacant location. Poisson immigration has nominal mean $Nh_0$ per step, with $h_0=\bar s(1-m)$ and $\bar s=0.002$ for 1 Hz per neuron. Thus changing $m$ changes recurrence while keeping the target mean fixed. In the 17 main runs, the largest absolute difference between the recorded offspring ratio and target was about 0.00040. Controls include lower drive, several array spacings, and a random-position network with a fixed interaction radius chosen for about 1,000 neighbors per site.

**Spikes.** An $8\times8$ array has default spacing 0.5 mm. We distinguish the spike count from the nearest distinct neurons (`raster64_grid`, called `raster64` in Parts D and E2) from a spatially random sample (`sub_64`). Both have fraction $64/40{,}000=0.0016$ in the main model. Larger random subsets include 640 neurons. `pop_A` is the full count. Which 64 neurons are selected matters for inference.

**Fields.** For electrode $k$, $V_k(t)=\sum_i G_{ki}s_i(t)$ before filtering. `unscreened_1r` uses $G_{ki}=1/\sqrt{r_{ki}^2+d_0^2}$ with periodic distance $r_{ki}$ and $d_0=0.01$ mm. `no_overlap` uses disjoint square windows, with both coordinate distances strictly below half the electrode spacing (16 sites per tile in the main lattice). The other kernels multiply the broad kernel by $e^{-r/\lambda}$ or use Gaussian weights. The continuous analyses use the array sum. Event analyses filter and standardize **per electrode** before summing detections.

[analyze_transfer.py](analyze_transfer.py) implements causal exponential smoothing with pole $a=e^{-\delta t/\tau_s}$ and Butterworth bandpasses (order parameter 2). `bp_` denotes forward–backward, zero-phase filtering. `bp_causal_` denotes one forward pass. `synbp_10_0.1_200` applies a 10 ms causal exponential and then the zero-phase 0.1–200 Hz bandpass. We distinguish causal from zero-phase filtering throughout.

**Second model.** [sim_lif2d.cpp](sim_lif2d.cpp) simulates 10,000 current-based leaky integrate-and-fire (LIF) neurons, 80% excitatory and 20% inhibitory, on a 10 mm torus. Synaptic time constants are 5 and 10 ms, delay 1 ms, membrane time constant 20 ms and refractory period 2 ms. Integration uses 0.5 ms (also 0.25 ms in one check) with recording every 2 ms. The fields pool spikes, unsigned current $|I_E|+|I_I|$, or signed net current $I_E-|I_I|$. Here population MR is a reference statistic. There is no assigned branching ratio for these LIF runs.

### 3.2 Analytical scope

The following statements distinguish identities under specified statistical assumptions from observations in the simulations. [theory.py](theory.py) evaluates the covariance predictions.

**Theorem 1. Spatial weights, response and variance.** Write $\bar V=\sum_i g_i s_i$, where $g_i=\sum_kG_{ki}$. In the homogeneous linear branching approximation $\mathbb E[s_i]=h/(1-m)$ for uniform *per-neuron* drive $h$. Therefore

$$
\frac{\partial\mathbb E[\bar V]}{\partial h}=\frac{\sum_i g_i}{1-m}.
$$

A stable linear time-invariant filter multiplies this steady response by its DC gain $\sum_j h_j$. With fixed spatial weights and fixed nonzero gain, normalization at $m_0$ gives $(1-m_0)/(1-m)$. A filter with zero DC gain has zero asymptotic response to a constant increment. A ratio of finite-window responses can still be nonzero or change sign.

For independent Bernoulli sites of mean $\bar s$, summing the diagonal covariance gives

$$
\frac{\mathrm{Var}(\bar V)}{\mathbb E[\bar V]}=(1-\bar s)\frac{\sum_i g_i^2}{\sum_i g_i},\qquad
\rho_{kl}=\frac{\sum_iG_{ki}G_{li}}{\sqrt{\sum_iG_{ki}^2\sum_iG_{li}^2}}.
$$

At $m=0$ the predicted $1/r$ Fano factor is 18.245 versus 18.272 measured. The mean and nearest-neighbor overlap correlations are about 0.545 and 0.757. For a Gaussian pair, the ratio of joint 3 SD exceedance probability to its independent value is $\Phi_2(-3,-3;\rho)/\Phi(-3)^2$, about 166 for $\rho=0.757$. This is a Gaussian pointwise benchmark, distinct from peak detection.

For a uniform random subset of fixed size $n$ of equal-mean binary sites, averaging over subsets weights each off-diagonal pair by $n(n-1)/[N(N-1)]$. Thus the mean subsample Fano factor is $1-\bar s + \frac{n-1}{N-1}(\mathrm{FF}_{\mathrm{pop}}-1+\bar s)$. The large-$N$ subsampling approximation in `theory.py` uses $n/N$ for the mixing coefficient. A localized electrode grid need not be representative of this subset average.

**Theorem 2. Continuous autocovariance and filtering.** In the sparse-firing linear approximation, spatial Fourier modes evolve as independent innovations driving first-order autoregressions with factors $\mu=m_{\mathbf q}=m\,\mathrm{Re}\,\hat w(\mathbf q)$, where $\hat w(\mathbf 0)=1$. Set $\sigma_\eta^2=\bar s(1-\bar s)/\langle(1-m_{\mathbf q}^2)^{-1}\rangle_{\mathbf q}$ to match the site variance. The $k$-step covariance of the array sum is

$$
C_{\bar V}(k)=\frac{1}{N}\sum_{\mathbf q}|\hat g(\mathbf q)|^2
\frac{\sigma_\eta^2}{1-\mu^2}\,R_k(\mu,a),\qquad k\ge 0.
$$

Without temporal filtering $R_k=\mu^k$. For $Y_t=aY_{t-1}+(1-a)X_t$ acting on one mode $X$, the variance ratio $R_0$ and normalized autocorrelation $r_k$ are

$$
R_0=\frac{(1-a)(1+a\mu)}{(1+a)(1-a\mu)},\qquad
r_k=\frac{R_k}{R_0}=
\frac{a(1-\mu^2)a^k-\mu(1-a^2)\mu^k}
     {(a-\mu)(1+a\mu)} .
$$

Indeed $\mathrm{Cov}(X_t,Y_t)/\mathrm{Var}(X_t)=(1-a)/(1-a\mu)$ by summing the geometric filter. Taking the variance of the filter recursion gives $R_0$, and $R_k=aR_{k-1}+(1-a)^2\mu^k/(1-a\mu)$ gives the expression above.

* For an unfiltered mixture, spatial weights on modes with $0\le\mu<m$ lower the successive covariance ratio relative to $m$. Broad spatial pooling emphasizes the long-wavelength modes. The degree of bias in a finite-window fit depends on the kernel and sampled locations.
* For one mode with $0<\mu,a<1$, $r_k$ is invariant under swapping $\mu$ and $a$. For distinct poles it has the form $A p^k - B q^k$ with $p=\max(a,\mu)>q=\min(a,\mu)>0$ and $A=1+B>1$. Then $r_{k+1}-p r_k=B(p-q)q^k>0$. The decay ratio approaches $p$ from above. For equal poles $r_k=a^k[1+k(1-a^2)/(1+a^2)]$, with the same strict inequality for finite $k$. At $\mu=0$ the ratio is $a$. The single-mode inequality does not bound a multimode MR fit relative to the global $m$.
* A causal bandpass multiplies the power spectrum by $|H|^2$ and a forward–backward pass by $|H|^4$. Removing frequencies near zero can introduce negative autocorrelation lobes. The numerical bandpass calculation groups mode weights into 100 bins and uses a 65,536-point Fourier transform.

For Part A the mean absolute differences between measured MR and MR fitted to the model covariance are 0.00184 (187 unfiltered cases), 0.00158 (440 exponential), 0.00233 (440 bandpass) and 0.00481 (187 combined). The respective maxima are 0.00915, 0.01004, 0.02550 and 0.06216. These 1,254 comparisons reuse recordings across kernels and filters. They quantify agreement with the observation model, separately from error relative to $m$.

**Theorem 2B. Negative-lag cross-covariance.** Define $C_{s,V}(\ell)=\mathrm{Cov}(s_t,V_{t+\ell})$. A negative lag means the field precedes the spikes. Suppose for a given unfiltered mode

$$
C_{s,V}(-k)=C_{s,V}(0)\mu^k,\quad k\ge 0,\quad |\mu|<1.
$$

For a causal time-invariant filter $Y_t=\sum_{j\ge0} h_jV_{t-j}$ with $\sum_j|h_j|<\infty$, absolute summability permits taking the covariance termwise. Thus

$$
C_{s,Y}(-k)
=\sum_{j\ge0}h_j C_{s,V}(-k-j)
=C_{s,V}(0)\,\mu^k\, G(\mu),\qquad
G(\mu)=\sum_{j\ge0} h_j\mu^j.
$$

For nonzero $\mu$, $G(\mu)=H(1/\mu)$ in the $z^{-1}$ convention. At zero $G(0)=h_0$ (the first filter tap). The identity holds even when the gain vanishes. A decay ratio identifies the pole only when its denominator is nonzero. In particular a zero gain removes that mode. For the exponential, $G(\mu)=(1-a)/(1-a\mu)$.

This is the sense in which filter poles cancel. A sum of modes still has the form $\sum_{\mathbf q} b_{\mathbf q}G(m_{\mathbf q})m_{\mathbf q}^k$ with spatial cross-weights $b_{\mathbf q}$. Only the uniform mode has the intended global factor $m$ in this model. Filtering can change the relative weights, so the theorem alone gives no accuracy guarantee for a sparse readout. Delays and inhibitory feedback can invalidate the assumed geometric decay. An acausal filter also uses terms outside the assumed lag range. The result concerns a linear filtering step. It does not apply to thresholded field peaks.

## 4. Numerical results

### 4.1 Continuous signals and MR

![Figure 1. MR across observation operators, spatial overlap and single-mode filter bias.](figures/fig1_overlap_reversal_and_mr.png)

**Figure 1.** Part A has 300 s per run at 2 ms resolution and 2 or 3 seeds per $m$. We fit $b\hat m^k$ to normalized autocovariances by nonlinear least squares over lags 1–30 (2–60 ms), following the multistep approach of [Wilting & Priesemann (2018)](https://www.nature.com/articles/s41467-018-04725-4). The code truncates at the first nonpositive value when at least three positive lags remain, otherwise using a short fallback window. A noise guard returns zero for a very weak early signal or fitted amplitude ($3/\sqrt{150{,}000}\simeq0.00775$ here). The fit constrains $0\le b\le10$ and $0\le\hat m\le0.99999$. A guarded zero does not resolve a decay time.

Values are seed means with one standard error where shown. There are three seeds for $m=0,0.95,0.99$ and two at the other settings. The spike subsample in this table is **random**. The last column uses the event count at 2 ms resolution before avalanche binning.

| True $m$ | `pop_A` ($f=1$) | `sub_64` ($0.0016$) | LFP tile (none) | LFP $1/r$ (none) | LFP $1/r$ (`syn_20`) | LFP $1/r$ (`bp_4_40`) | ThrLFP $1/r$ ($3\sigma$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | **0.9051** $\pm$ 0.0011 | **0.7132** $\pm$ 0.0008 | 0.0039 $\pm$ 0.0001 |
| 0.850 | 0.8509 $\pm$ 0.0018 | 0.7369 $\pm$ 0.0230 | 0.8239 $\pm$ 0.0056 | **0.8465** $\pm$ 0.0010 | 0.9344 $\pm$ 0.0005 | 0.8027 $\pm$ 0.0004 | 0.5882 $\pm$ 0.0042 |
| 0.900 | 0.8985 $\pm$ 0.0004 | 0.8261 $\pm$ 0.0159 | 0.8819 $\pm$ 0.0019 | **0.8959** $\pm$ 0.0011 | 0.9475 $\pm$ 0.0000 | 0.8264 $\pm$ 0.0019 | 0.6723 $\pm$ 0.0006 |
| 0.950 | 0.9499 $\pm$ 0.0005 | 0.9113 $\pm$ 0.0065 | 0.9338 $\pm$ 0.0028 | **0.9466** $\pm$ 0.0011 | 0.9673 $\pm$ 0.0005 | 0.8496 $\pm$ 0.0011 | 0.7549 $\pm$ 0.0112 |
| 0.980 | 0.9796 $\pm$ 0.0006 | 0.9640 $\pm$ 0.0010 | 0.9641 $\pm$ 0.0004 | **0.9775** $\pm$ 0.0005 | 0.9846 $\pm$ 0.0003 | 0.8632 $\pm$ 0.0008 | 0.8187 $\pm$ 0.0107 |
| 0.990 | 0.9898 $\pm$ 0.0003 | 0.9801 $\pm$ 0.0009 | 0.9779 $\pm$ 0.0012 | **0.9887** $\pm$ 0.0003 | 0.9920 $\pm$ 0.0002 | 0.8659 $\pm$ 0.0013 | 0.8417 $\pm$ 0.0071 |
| 0.995 | 0.9951 $\pm$ 0.0003 | 0.9912 $\pm$ 0.0003 | 0.9838 $\pm$ 0.0001 | **0.9938** $\pm$ 0.0004 | 0.9955 $\pm$ 0.0003 | 0.8682 $\pm$ 0.0003 | 0.8592 $\pm$ 0.0154 |

The largest absolute difference between the **seed-mean** unfiltered $1/r$ estimate and target in Part A is 0.004109 at $m=0.90$ (rounded). At $m=0.95$, MR rises from 0.9338 for tiles through 0.9339, 0.9353, 0.9374 and 0.9401 for screening lengths 0.2, 0.5, 1 and 2 mm, to 0.9466 without screening. The effect of temporal smoothing is clear at $m=0$, where 20 ms smoothing gives 0.9051 versus the filter pole 0.9048. Fitting later lags (15–80) yields 0.9542 for that filter at $m=0.95$. It can reduce the transient bias when the network is slower than the filter, at the cost of lower signal.

DFA fits linearly detrended fluctuations on log scales. From 20 geometrically spaced integer window sizes, we retain those in the 64–2048 sample range. For Part A this selects 10 sizes from 79 through 1,529 samples. At $m=0.995$ the population, unfiltered field, grid spikes, field events and 4–40 Hz field give 1.237, 1.191, 0.975, 0.618 and 0.094 respectively. The 4–40 Hz field spans only 0.034–0.094 across the sweep. These slopes characterize a finite window.

For the ratio of seed-mean variances at $m=0.995$ to those at $m=0.90$, the population gives 19.91, grid spikes 1.49, random 64 spikes 1.17, tiles 4.54, unfiltered $1/r$ 14.32, and 20 ms smoothed $1/r$ 28.20. The thresholded $1/r$ event count gives 0.193. Thus the variance trend of the peaks differs from the underlying population trend.

### 4.2 Avalanche scaling and the crackling relation

![Figure 2. Size exponents, corrected crackling mismatch, DFA and the paired high-m spike and tile estimates.](figures/fig2_avalanches_crackling_dfa.png)

**Figure 2.** Positions on the horizontal axes mark the tested values, with equal spacing for legibility. Panels A and B use 4 ms bins and field peaks after 0.1–200 Hz filtering at 3 SD. A–C show seed means with one standard error. D expands the small mismatches for grid spikes and tiles, with a line joining observations from the same realization.

**Definitions and direction of the relation.** Standardize each field channel and take one maximum per positive excursion if it exceeds threshold. Count the detected events across channels, or count the recorded spikes directly. An avalanche is a maximal sequence of nonempty bins, dropping runs touching a recording boundary. $S$ counts events and $D$ counts bins. Write

$$
P(S)\propto S^{-\alpha},\qquad P(D)\propto D^{-\tau},\qquad
\mathbb E[S\mid D]\propto D^\gamma .
$$

In the continuum scaling approximation, take the joint scaling ansatz $P(S\mid D)=D^{-\gamma} f(S/D^\gamma)$, with $\gamma>0$ and the requisite moments finite. Integrating over $D$ and substituting $u=S/D^\gamma$ gives $P(S)\propto S^{-1-(\tau-1)/\gamma}$ away from cutoffs. Thus $\tau-1=\gamma(\alpha-1)$ and the statistic used here is

$$
\boxed{\gamma_{\rm pred}=\frac{\tau-1}{\alpha-1}},\qquad
\mathrm{DCC}=\left|\gamma_{\rm pred}-\gamma_{\rm fit}\right|.
$$

For example $\alpha=1.5,\ \tau=2$ predicts $\gamma=2$. The joint scaling assumption is substantive. A power-law fit of the conditional mean alone does not imply the identity.

**Fits and missing values.** We keep the original discrete truncated maximum likelihood fits, with each exponent constrained to the range 0.1–6. In the primary comparison both lower endpoints are 2. Upper limits are the integer 99.5th percentiles capped at 64 for $S$ and 25 for $D$, falling back to the capped observed maximum if the proposed upper limit is below 7 or 5, respectively. We require at least 100 avalanches and 50 observations in each marginal fit used. The independently fitted slope is unweighted ordinary least squares on $\log\mathbb E[S\mid D]$ versus $\log D$, using durations 2–24 with at least 20 avalanches each and at least three such durations. The conditional means use all sizes at a retained duration. The random 64 control allows the marginal duration fit to extend to 30 bins, but its actual upper endpoint never exceeds 10 here. The raw population control uses caps of 200 and 60 for size and duration.

Following the original 0.05 safety margin on the denominator, we require finite exponents, $\alpha>1.05$ and $\tau>1$. These are analysis choices to avoid division near a singularity and to restrict the comparison to exponents compatible with positive scaling of extended tails. With no admissible prediction both entries are missing. With a prediction but too few duration groups, only DCC is missing. The margin is **not** a significance threshold for DCC. A dash in a table means unavailable.

[The fit table](results/crackling.csv) lists 1,189 records across the sweeps, controls, prefixes and LIF settings. There are 1,053 admissible predictions and 1,035 available DCCs. These are counts of saved fits, including duplicates and analyses of the same traces. For auditing, the last two columns show the formal ratio and absolute difference wherever calculable, including outside the stated domain. Only the guarded estimates enter the summaries.

**Main comparison.** Within each seed we use the unrounded $\alpha,\tau,\gamma_{\rm fit}$ to compute $\gamma_{\rm pred}$ and then the absolute discrepancy. We average these discrepancies with equal seed weight. In general this differs from taking a ratio of mean exponents, or an absolute difference of mean slopes.

| $m$ | Seeds | Grid spikes DCC | Random 64 DCC | Tile DCC | Overlapping $1/r$ DCC |
|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.233 ± 0.009 | 0.214 ± 0.012 | — | 1.224 ± 0.033 |
| 0.850 | 2 | 0.215 ± 0.013 | 0.208 ± 0.007 | — | 0.878 ± 0.010 |
| 0.900 | 2 | 0.136 ± 0.021 | 0.156 ± 0.014 | 0.886 ± 0.094 | 0.825 ± 0.094 |
| 0.950 | 3 | 0.086 ± 0.057 | 0.117 ± 0.015 | 0.196 ± 0.028 | 0.842 ± 0.001 |
| 0.980 | 2 | 0.058 ± 0.031 | 0.210 ± 0.098 | 0.053 ± 0.006 | 0.915 ± 0.017 |
| 0.990 | 3 | 0.040 ± 0.013 | 0.083 ± 0.016 | 0.062 ± 0.032 | 1.100 ± 0.048 |
| 0.995 | 2 | 0.033 ± 0.023 | 0.092 ± 0.019 | 0.056 ± 0.036 | 0.914 ± 0.091 |

Each populated cell uses all seeds in the row. For the grid and $1/r$ field at all six positive $m$ values, and tiles at the top three, every $\alpha$ exceeds 1.47 and every $\tau$ exceeds 1.70. The near-one guard removes none of the fits behind those comparisons. The tile size exponents at $m=0,0.85$ average 0.104 and 0.976, respectively, and every seed there fails the denominator check. For example, at 0.85 the formal ratios are $-5.565$ and $-7.129$, incompatible with the positive-slope scaling ansatz. The monotonic fall over positive $m$ is specific to the **grid** spike means in this sweep. The random 64 sample fluctuates more. Among the three highest $m$ values, the tile discrepancy is comparably small to that of grid spikes. In contrast the $1/r$ discrepancy remains large and is nonmonotone. These checks measure internal consistency within a modality. The fitted exponents can still differ across modalities.

| Readout | $m$ | Size $\alpha$ | Duration $\tau$ | $\gamma_{\rm pred}$ | $\gamma_{\rm fit}$ | DCC |
|---|---:|---:|---:|---:|---:|---:|
| Grid spikes | 0.850 | 2.693 | 3.236 | 1.321 | 1.106 | 0.215 |
| Grid spikes | 0.995 | 1.936 | 2.224 | 1.308 | 1.285 | 0.033 |
| Tiles | 0.995 | 1.564 | 1.778 | 1.381 | 1.417 | 0.056 |
| $1/r$ | 0.850 | 1.614 | 2.292 | 2.103 | 1.225 | 0.878 |
| $1/r$ | 0.990 | 1.571 | 2.438 | 2.521 | 1.421 | 1.100 |
| $1/r$ | 0.995 | 1.508 | 2.153 | 2.274 | 1.359 | 0.914 |

For example, at $m=0.995$ the two grid runs have signed predicted-minus-fitted differences of about $-0.0098$ and $+0.0556$. Their mean absolute value is 0.0327. The simultaneous $1/r$ field fits have 990 and 1,048 avalanches but only **five duration means** each. Two or three seeds give limited precision, and a small mismatch does not establish a power law, a quadratic slope, or a transition.

**Distribution and shape checks.** Over $0.85$–$0.995$ the $1/r$ size exponent varies little (1.508–1.614). On the fitted support the power law scores higher than the exponential (mean normalized log-likelihood differences $+3.7$ to $+8.7$) but lower than the truncated lognormal (mean log likelihood, power law minus lognormal, about $-53$ at 0.90, $-33$ at 0.95, $-4.8$ at 0.99). These are relative fit comparisons. At $m=0$ the exponent is 1.364 and the comparison with the exponential reverses ($-21.6$).

Shape collapse separately optimizes an exponent in $[0.5,3]$. The code interpolates mean profiles onto 50 points in fractional time, rescales by $D^{1-\gamma_{\rm col}}$ and minimizes the time-averaged across-duration variance divided by the squared range of the mean curve. It uses at least three duration groups with $4\le D\le40$ and at least 20 profiles per group, taking at most the first 5,000 per duration. Field collapse errors as low as 0.030 at $m=0.98$ coexist with DCC 0.915. Optimizing the collapse exponent does not impose the marginal scaling relation.

**Sensitivity at $m=0.95$.** The following are individual runs, not seed means. For seed 41 we change one operation at a time on the same $1/r$ traces. Bandpasses in this table are zero-phase. Other than the last row the detector is a 3 SD excursion peak, with a 4 ms bin.

| Filter or detector | $\alpha$ | $\tau$ | $\gamma_{\rm pred}$ | $\gamma_{\rm fit}$ | DCC |
|---|---:|---:|---:|---:|---:|
| None | 1.634 | 2.239 | 1.955 | 1.387 | 0.567 |
| 10 ms exponential | 1.489 | 2.278 | 2.613 | 1.538 | 1.075 |
| 20 ms exponential | 1.430 | 2.444 | 3.356 | 1.622 | 1.734 |
| 10 ms then 0.1–200 Hz | 1.503 | 2.470 | 2.924 | 1.441 | 1.484 |
| 1–100 Hz | 1.588 | 2.668 | 2.839 | 1.345 | 1.494 |
| 4–40 Hz | 1.460 | 2.659 | 3.608 | 1.163 | 2.445 |
| 30–100 Hz | 1.547 | 3.137 | 3.906 | 1.037 | 2.869 |
| 0.1–200 Hz, default | 1.627 | 2.378 | 2.199 | 1.358 | 0.841 |
| 0.1–200 Hz, upward crossing | 1.468 | 1.973 | 2.077 | 1.550 | 0.528 |

For example the combined filter gives a size slope near 1.5, KS distance 0.029 and collapse error 0.066 from 1,719 avalanches, while the prediction exceeds the fitted slope by 1.484. Switching from peaks to upward crossings **decreases** DCC. The zero-recurrence control at seed 11 under a 20 ms exponential gives size exponent 2.229 and DCC 0.588.

| Varied setting | Values in order | Size exponent | DCC |
|---|---|---|---|
| Peak threshold, field (SD) | 1.5, 2, 3, 4 | 1.361, 1.455, 1.627, 1.773 | 1.748, 1.364, 0.841, 0.526 |
| Bin, field (ms) | 2, 4, 8, 16 | 1.827, 1.627, 1.407, 1.175 | 0.540, 0.841, 1.726, 5.505 |
| Bin, grid spikes (ms) | 2, 4, 8, 16 | 2.853, 2.312, 1.891, 1.602 | 0.094, 0.008, 0.120, 0.351 |
| Electrode spacing, field (mm), Part B seed 301 | 0.2, 0.5, 1, 2 | 1.214, 1.583, 1.899, 2.197 | 4.265, 0.925, 0.285, 0.210 |

The spacing sweep has a different seed and length from the first three rows. Its unfiltered field MR values are 0.9461, 0.9477, 0.9488 and 0.9496. The large field mismatches at 16 ms or 0.2 mm partly reflect the sensitivity of the ratio to a size exponent approaching one. Extrapolating the main DCC range to other settings would therefore be misleading.

### 4.3 Held-out step responses

![Figure 3. Example step response, relaxation predictions and finite-window gains.](figures/fig3_perturbation_and_susceptibility.png)

**Figure 3.** Panel A illustrates a Part A pulse ensemble at $m=0.95$ (seed 41, 120 trials, nominal 15% increase). The colored curves use this seed’s spontaneous MR to predict the population response. The shaded region is the step. The quantitative test in B–D uses the independent Part E1 ensemble, with 800 trials per condition except 600 at $m=0.995$. Its uniform step $\Delta h=10^{-3}(1-m)$ gives a nominal 50% steady increase. The input varies with the imposed $m$ but is specified by the experiment. We compare response **per unit input**. In order of increasing $m$, the steps last 150, 200, 300, 500, 800 and 1,000 samples. Each trial has 100 baseline samples and an off period as long as the step. At each $m$ the trial sequence runs continuously after burn-in. It uses a separate random stream from the spontaneous fits. An additional localized Gaussian stimulus has width 0.2 mm.

For each $m$ we first take the Part A seed mean $\tilde m$ of spontaneous MR. Without fitting to the step traces the predicted relaxation time, asymptotic gain per site and gain ratio are

$$
\hat t=-\delta t/\log\tilde m,\qquad \hat g=(1-\tilde m)^{-1},\qquad
\hat R(m)=\hat g(m)/\hat g(0.90).
$$

The observed time comes from fitting a decaying exponential to the baseline-subtracted trial-mean population response after switch-off. The fit stops before the first sample below 5% of the mean response in the final ten samples of the step if at least five samples after switch-off precede that crossing. Otherwise it uses the full off period. Observed gain is the baseline-subtracted population average over the second half of the step divided by $\Delta h$, normalized at 0.90. Mean absolute percentage errors (MAPEs) average $100|\mathrm{prediction}/\mathrm{target}-1|$ equally over the six nonzero $m$ values, including the normalization point. Columns 1 and 3 compare with model formulas. Columns 2 and 4 compare with **measured held-out population** responses for every estimator.

| Spontaneous readout | Time vs $-\delta t/\log m$ | Time vs E1 | Gain vs $1/(1-m)$ | Gain ratio vs E1 |
|---|---:|---:|---:|---:|
| Full population | 1.2% | 12.4% | 1.2% | 3.7% |
| **Unfiltered $1/r$ field** | **9.4%** | **14.2%** | **9.2%** | **6.7%** |
| $1/r$, 0.1–200 Hz | 15.7% | 18.7% | 15.5% | 13.3% |
| $1/r$, 10 ms then 0.1–200 Hz | 23.8% | 31.8% | 22.7% | 22.9% |
| Unfiltered tiles | 37.7% | 39.0% | 37.1% | 26.3% |
| 64 grid spikes | 37.8% | 39.1% | 37.2% | 25.8% |
| 64 random spikes | 45.8% | 48.1% | 44.5% | 4.7% |
| $1/r$, 20 ms exponential | 59.3% | 60.4% | 56.4% | 25.0% |
| $1/r$, 4–40 Hz | 69.2% | 69.2% | 67.9% | 54.9% |
| $1/r$, 3 SD events | 84.2% | 84.3% | 82.0% | 47.4% |

The random subset happens to give a good normalized ratio despite its large absolute gain error. At $m=0.99$ the observed population time is 284.5 ms against a nominal 199.0 ms. Finite-trial estimation error contributes to the measured comparisons.

Directly measuring gain in each modality is a separate check. In increasing order of nonzero $m$, the finite-step linear prediction gives ratios of 0.67, 1.00, 2.00, 4.99, 9.96 and 19.40, using the late average of $(1-m^k)/(1-m)$ from step onset. Measured population ratios are 0.67, 1.00, 2.03, 4.73, 11.16 and 19.64. Unfiltered $1/r$ ratios are 0.66, 1.00, 2.11, 4.51, 11.02 and 19.02. With 20 ms smoothing they are 0.66, 1.00, 2.11, 4.50, 11.05 and 18.96. For a bandpass the steady response to a constant input vanishes. Panel D shows signed late-step ratios on a symmetric logarithmic scale, linear between $-1$ and $1$. For causal 4–40 Hz the late reference increment is only about 0.49% of the unfiltered field increment at $m=0.90$. The ratios range from $-37.11$ to $5.69$. These unstable ratios do not estimate steady susceptibility.

The E1 and LIF step diagnostics start their causal filters at zero at the beginning of a 2,000-sample baseline pad. With the very slow 0.1 Hz band edge a startup transient persists. We do not use those `bp01` step traces as response targets. The spontaneous 0.1–200 Hz fits in the prediction table use zero-phase filtering.

The localized pulse gives estimated RMS spreads of 2.24, 2.87, 4.09 and 5.16 mm at $m=0.95,0.98,0.99,0.995$. A steady infinite-plane diffusion approximation $\sqrt{2w^2+2\sigma^2m/(1-m)}$ with $w=0.2$ mm and $\sigma=0.3$ mm gives 1.87, 2.98, 4.23 and 5.99 mm. Baseline subtraction and finite geometry limit this comparison. At the two lower values of $m$, baseline subtraction led to a zero after clipping the squared spread at zero.

### 4.4 Negative-lag test of Theorem 2B

![Figure 5. Causal filters, all three spike readouts and absolute negative-lag errors.](figures/fig5_theorem2b_xcorr.png)

**Figure 5.** The horizontal positions are the five tested settings, equally spaced. Left panels show the low-pass and right panels the causal bandpass. In Part B, swapping model and filter factors near 0.90 and 0.81873 gives similar field-only MR estimates (0.9226 and 0.9272). Part E2 pairs a 500 s $1/r$ field trace with each spike readout (seed 1101). We fit the normalized cross-covariance at field-leading lags $-1$ through $-30$ using the MR fitting rule of §4.1. These are the `mr_neg` values, excluding lag zero. The noise threshold here is $3/\sqrt{250{,}000}=0.006$. The numerical fit targets a positive amplitude and decay factor. The covariance identity alone also permits negative amplitudes. The full population, 64 grid neurons and 640 random neurons are respectively `pop_A`, `raster64` and `sub_640`. “Auto” fits the field alone. LP is the 40 ms causal exponential and BP the **causal** 4–40 Hz filter.

| $m$ | LP auto | LP population | LP 64 | LP 640 | BP auto | BP population | BP 64 | BP 640 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.95115 | 0.00000 | 0.00000 | 0.00000 | 0.65316 | 0.00000 | 0.00000 | 0.00000 |
| 0.85 | 0.96276 | 0.86199 | 0.83614 | 0.86581 | 0.79924 | 0.84641 | 0.84454 | **0.82280** |
| 0.90 | 0.96864 | 0.90246 | 0.89149 | 0.90634 | 0.82135 | 0.90264 | **0.87664** | 0.90519 |
| 0.95 | 0.97902 | 0.94922 | 0.93769 | 0.94908 | 0.86244 | 0.94967 | 0.93850 | 0.95019 |
| 0.99 | 0.99503 | 0.99165 | 0.98672 | 0.99165 | 0.88853 | 0.98246 | 0.97371 | 0.97335 |
| Max. absolute error | — | 0.01199 | 0.01386 | 0.01581 | — | 0.00754 | 0.02336 | **0.02720** |

The largest absolute error in these 30 fits is $|0.82279578-0.85|\simeq0.02720422$ for the 640-neuron bandpass pairing. Even for the grid alone the maximum is about 0.02335518 at $m=0.90$. At $m=0$ the negative-lag fit returns zero by the noise convention. These maxima describe this seed, the two filters and the five tested points. They are not uniform bounds.

**Filter initialization check.** Zero initial states reproduce the saved `thm2b_xcorr` series above. The default filtering routine otherwise uses steady prehistory at the first sample. Running those same five traces with that initialization (`thm2b_xcorr_steady`) gives 0.82317 at the worst point, error 0.02683. This distinction affects the finite-record estimates, while Theorem 2B concerns a stationary covariance.

**Limits of the method.** For the causal bandpass, evaluating $G(m)$ via the impulse response gives 0.4061, 0.3784, 0.2423, 0.0780, 0.0251 and 0.0071 as $m$ increases from 0.85 through 0.995 (Part F). The uniform mode becomes weak relative to other modes and noise. The last value is a gain calculation only. The E2 sweep ends at 0.99. Zero-phase 0.1–200 Hz filtering at $m=0$ gives a grid cross-correlation of 0.0336 at lag $-1$ versus 0.1346 at zero, illustrating acausal leakage.

For the 60 s balanced LIF check with 1 ms conduction delay (`bal_g4.0`), the first negative population autocorrelation occurs at 24 ms and population MR is 0.8286. The shorter run uses the same seed as Part D and reproduces its first 60 s. After 40 ms smoothing, the unsigned-current field's cross-correlation with population spikes changes from 0.0825 at lag zero to $-0.0025$ at lag $-1$ (fitted value 0). For the spike-based field it changes sign at $-5$ (fit 0.5532). This violates the positive single-pole description required for the simple estimator.

### 4.5 Size, length, controls and the LIF comparison

![Figure 4. System size, time step and LIF readouts.](figures/fig4_convergence_and_lif.png)

**Figure 4 and Part C.** At fixed electrode count, random 64-spike MR declines as the system grows. Continuous $1/r$ MR varies much less. These single-seed values do not establish size invariance. The 10, 20, 40 and 60 mm runs last 200, 200, 160 and 100 s, respectively. The last two columns use the default 3 SD field peaks.

| $m$ | $L$ (mm) | $N$ | Population MR | Random 64 MR | $1/r$ MR | Tile MR | $1/r$ peak $\alpha$ | $1/r$ DCC |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.95 | 10 | 10,000 | 0.9485 | 0.9332 | 0.9451 | 0.9292 | 1.618 | 0.722 |
| 0.95 | 20 | 40,000 | 0.9495 | 0.9200 | 0.9458 | 0.9302 | 1.581 | 0.666 |
| 0.95 | 40 | 160,000 | 0.9487 | 0.8772 | 0.9471 | 0.9364 | 1.548 | 1.041 |
| 0.95 | 60 | 360,000 | 0.9479 | 0.7938 | 0.9450 | 0.9287 | 1.665 | 0.852 |
| 0.99 | 10 | 10,000 | 0.9899 | 0.9880 | 0.9874 | 0.9744 | 1.577 | 1.035 |
| 0.99 | 20 | 40,000 | 0.9905 | 0.9815 | 0.9890 | 0.9804 | 1.539 | 1.318 |
| 0.99 | 40 | 160,000 | 0.9896 | 0.9657 | 0.9892 | 0.9797 | 1.556 | 0.749 |
| 0.99 | 60 | 360,000 | 0.9888 | 0.9478 | 0.9858 | 0.9713 | 1.587 | 0.342 |

At $m=0.99$ the two largest sizes have only three duration means each for fitting the field slope. The size series also changes recording length, which matters for DCC.

**Recording length.** Each row below comes from a single 800 s realization at $L=20$ mm (seed 801). The entries are nested prefixes, with filtering and event detection performed once on the full record. They are dependent checks, not independent replicates. Both slopes and the duration exponent for each prefix are now stored in `T_conv`.

| $m$ | Quantity | 50 s | 100 s | 200 s | 400 s | 800 s |
|---:|---|---:|---:|---:|---:|---:|
| 0.95 | Continuous $1/r$ MR | 0.9487 | 0.9475 | 0.9479 | 0.9466 | 0.9464 |
| 0.95 | $1/r$ peak $\alpha$ | 1.664 | 1.628 | 1.646 | 1.633 | 1.622 |
| 0.95 | $1/r$ DCC | 0.393 | 0.692 | 0.702 | 0.772 | 0.868 |
| 0.95 | Grid-spike DCC | 0.086 | 0.161 | 0.115 | 0.034 | 0.034 |
| 0.99 | Continuous $1/r$ MR | 0.9864 | 0.9886 | 0.9877 | 0.9881 | 0.9885 |
| 0.99 | $1/r$ peak $\alpha$ | 1.550 | 1.559 | 1.578 | 1.556 | 1.565 |
| 0.99 | $1/r$ DCC | 0.474 | 0.418 | 0.890 | 0.844 | 0.926 |
| 0.99 | Grid-spike DCC | 0.053 | 0.045 | 0.040 | 0.009 | 0.007 |

At $m=0.99$ the number of retained field duration means grows from 3 to 7 as the record grows from 50 to 800 s. At 800 s the predicted and measured slopes are 2.262 and 1.336. The large change in DCC over short prefixes cautions against inferring convergence from the size exponent alone.

**Time step.** Setting $m=\exp[-\delta t/(40\,\mathrm{ms})]$ with a 20 ms synaptic filter and a 4–60 ms physical fitting window, steps of 1, 2 and 4 ms give population time estimates of 40.04, 39.11 and 37.45 ms. The corresponding unfiltered field estimates are 37.35, 36.74 and 35.86 ms. The smoothed estimates are 59.57, 58.43 and 57.69 ms. The discretization changes the estimates without explaining the filter bias. The C2 and C3 continuous smoothing checks use zero initial states, matching the archived runs. This choice does not enter the zero-phase field avalanche fits.

**Controls in Part B.** These use the same 4 ms, 3 SD field definition.

* With an array spanning the 20 mm torus, unfiltered tile MR is 0.9492 and 0.9898 at $m=0.95,0.99$. The $1/r$ peak size exponents are 2.265 and 2.520, and DCC is 0.129 and 0.126. A broad kernel alone is insufficient to predict the outcome without array geometry.
* At 0.1 Hz drive and $m=0.90,0.95,0.99$, the unthresholded population size exponents at the native step are 0.984, 1.177 and 1.436. The $1/r$ peak size exponents are 1.496, 1.413 and 1.446 with DCC 2.001, 2.384 and 1.595. The zero-recurrence field control gives DCC 1.442.
* For fixed random-position neighborhoods at $m=0,0.95,0.99$, unfiltered $1/r$ MR is 0.0000, 0.9484 and 0.9877. The peak size exponents are 1.514, 1.637 and 1.591 with DCC 1.122, 0.651 and 0.758.

**Part D. LIF network.** Here S, U and N denote fields constructed from spikes, unsigned and net currents respectively. Recorded rates across the main runs span 3.59–16.40 Hz. The primary runs use 100 s of activity at a 0.5 ms integration step. The final row uses a 0.25 ms step and 60 s.

| Run | Population MR | Grid MR | $1/r$ S MR | $1/r$ U MR | $1/r$ N MR |
|---|---:|---:|---:|---:|---:|
| `poisson_null` | 0.0000 | 0.0000 | 0.0000 | 0.6854 | 0.6854 |
| `subcrit_g6.0` | 0.7545 | 0.7195 | 0.7619 | 0.7878 | 0.6597 |
| `bal_g4.0` | 0.8288 | 0.8030 | 0.8271 | 0.8484 | 0.7732 |
| `exc_g3.5` | 0.8646 | 0.8332 | 0.8566 | 0.8717 | 0.8271 |
| `exc_g3.0` | 0.9144 | 0.8747 | 0.9083 | 0.9147 | 0.8962 |
| `strong_g3.5` | 0.8748 | 0.8645 | 0.8724 | 0.8808 | 0.8392 |
| `bal_g4.0_dt025` | 0.8441 | 0.8199 | 0.8347 | 0.8549 | 0.7839 |

With recurrent coupling off, currents retain the synaptic timescale (the AMPA pole over 2 ms is 0.6703). The net-current estimate is lower than the unsigned estimate in the recurrent cases, consistent with cancellation of excitatory and inhibitory fluctuations. For `bal_g4.0` their fitted post-step times are 1.13 and 10.12 ms, respectively. Figure 4C uses `sub_64` random spikes. Their MR is zero under the guard for `subcrit_g6.0`, and can exceed the population estimate for the stronger excitation settings.

**LIF DCC.** Grid spikes and fields use 4 ms bins. The six field columns use 0.1–200 Hz and 3 SD peaks. S here is the *field proxy* pooling spikes, distinct from the grid-spike count.

| Run | Grid | $1/r$ S | $1/r$ U | $1/r$ N | Tile S | Tile U | Tile N |
|---|---:|---:|---:|---:|---:|---:|---:|
| `poisson_null` | 0.801 | 1.978 | — | — | 1.317 | — | — |
| `subcrit_g6.0` | 1.320 | 1.819 | — | — | 2.752 | 1.636 | — |
| `bal_g4.0` | 0.772 | 1.909 | 6.676 | 5.697 | 0.901 | 1.487 | 0.534 |
| `exc_g3.5` | 0.389 | 2.652 | 11.958 | 6.282 | 0.307 | 1.420 | 0.639 |
| `exc_g3.0` | 0.176 | 2.673 | — | — | 0.163 | 0.838 | 0.326 |
| `strong_g3.5` | 0.880 | — | — | — | 0.950 | 1.182 | 0.757 |
| `bal_g4.0_dt025` | 0.549 | 1.609 | — | — | 0.298 | 1.349 | 0.826 |

Among the five recurrent 0.5 ms runs the overlapping S field has four admissible DCCs (1.819–2.673). The overlapping U and N fields have two each. Their large values are especially sensitive to the denominator. For example `exc_g3.5` U gives $\alpha=1.155$, $\tau=3.021$, predicted slope 13.069 and fitted slope 1.112. Missing entries reflect insufficient duration groups or the exponent guard. In `strong_g3.5` the overlapping S, U and N size exponents are 1.042, 0.745 and 0.944. Removing just the 0.05 margin for S would yield a formal mismatch of 25.563, illustrating the instability. For the balanced S field, halving the integration step changes DCC from 1.909 to 1.609. These tests do not support one common mismatch for all field proxies.

## 5. What remains open

* The paired simulations separate observation effects from changes in recurrence. Biological spikes and fields were not jointly measured here. A paired test would fit spontaneous recordings, specify the measurement filters and geometry, and compare predicted with measured responses to a withheld input in the same preparation.
* The isotropic 2D weights omit laminar dipoles, phase reversals and much of the biophysics of extracellular potentials. The branching sweep stops at $m=0.995$. The analysis leaves strong oscillations and sustained supercritical activity open.
* Few seeds, finite fit ranges, partial overlap of the size and duration fitting regimes, and weak late responses all limit inference. DCC measures consistency of fitted exponents conditional on the readout and event definition. It is neither a calibrated distance to the transition nor an absolute goodness-of-fit test. The held-out comparison evaluates predictions from MR, without calibrating DCC to $m$.

## 6. Reproduction

See [README.md](README.md) for the compact data, raw-data replay options and single-core commands. From this folder run

```bash
python3 recompute_dcc.py
python3 test_revision.py
python3 verify_tables.py
python3 verify_claims.py
python3 make_figures.py
```

[recompute_dcc.py](recompute_dcc.py) checks every stored prediction and discrepancy, including the prefix statistics and Part F copies. [test_revision.py](test_revision.py) independently checks the direction of scaling, missing-value rules and quantitative contrasts. [verify_tables.py](verify_tables.py) checks the rounded comparisons in the solution and README. [run_all.sh](run_all.sh) rebuilds the data from the simulators.
