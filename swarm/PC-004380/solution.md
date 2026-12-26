# PC-004380 · QED radiation and secondary pairs in Z-pole heavy-flavor and tau measurements

**Partial result at $\sqrt{s}=M_Z$.** These are sensitivities of a specified parton-level extraction model. The size assigned to missing orders depends on assumed scale factors. Numerical errors below describe integration precision conditional on those choices.

## Executive Summary

**The comparison of absolute forward–backward asymmetry uncertainties depends on the selection.** Write $r_q=u(A_{\rm FB}^q)/u(A_{\rm FB}^\mu)$. The denominator is the muon modeling budget.

<!-- begin:headline -->
<!-- end:headline -->

For context, the *posted* matched S4 estimates (b 1.320, c 2.183) relied on a statistically unresolved muon interference shift. In that same table b gave **0.800** at matched S2, **0.569** at matched S3 bare, **0.613** at matched S3 dressed and **0.766** for S4 vs S2. Charm gave **0.762** for S4 vs S3 bare. Section 7 shows both sets side by side. We withdraw the general ordering and the specific claim that the b uncertainty exceeds the muon one.

The retained **rate** budgets are $u(R_b)=8.25\times10^{-6}$ and $u(R_c)=1.14\times10^{-5}$ for S4, and $u(R_\mu)=1.224\times10^{-2}$ for S2. Relative uncertainty ratios to $R_\mu$ are 0.165 and 0.284 under matched S4, or 0.067 and 0.115 for S4 vs S2. These point estimates are consistent with a reduction for these selections. Ratios also depend on charge, denominator cancellations, migration and the treatment of collinear radiation.

For **tau polarization**, $u(\langle P_\tau\rangle)=1.33\times10^{-3}$ and the companion $u(A_{\rm FB}^{{\rm pol},\tau})=1.00\times10^{-3}$. Two assumed hadronic decay and reconstruction variations account for over 99.9% of the **squared** budgets. Section 5 separates them from perturbative decay and production effects.

## 1. Question and scope

[The electroweak working group, Sec. 2.1.1 and Table 2](https://arxiv.org/pdf/2609.18607#page=6) motivates the comparison with lepton uncertainties by photon inclusiveness and identifies the missing quantitative assessment. Its current reference scales for $R_\ell$ and $A_{\rm FB}^{\ell}$ are $12\times10^{-3}$ and $5\times10^{-4}$. They refer to different analyses. Neither scale fixes an acceptance-specific IFI shift. For context see [Jadach and Skrzypek on QED unfolding](https://arxiv.org/abs/1903.09895) and [the Tera-Z report, Table 2](https://arxiv.org/pdf/1809.01830#page=9).

The targets are pole quantities. The code measures ratios and asymmetries **after cuts**. To specify the connection, consider a fixed additive correction for each selected observable $O$,

$$
\widehat O_{\rm pole}(m)=O_{\rm data}^{\rm sel}-
             [O_{\rm MC}^{\rm sel}(m)-O_{\rm ref}^{\rm pole}].
$$

With data and reference held fixed, a change of radiative model $m$ gives $-\Delta O_{\rm MC}^{\rm sel}$ in this prescription. Tables quote MC shifts with the **simulation** sign and budgets in absolute units. The reference cancels. This choice assumes unit response and omits a detector response matrix, dilution and a simultaneous fit of pole parameters. The computed selected central values are not estimates of the underlying widths or pole asymmetries.

## 2. Physics model and selections

[ew_params.py](code/ew_params.py) and [qed_mc.cpp](code/qed_mc.cpp) use $M_Z=91.1876$ GeV, $\Gamma_Z=2.4952$ GeV, $\alpha(0)^{-1}=137.035999084$, $\alpha(M_Z^2)^{-1}=128.952$, $\alpha_s=0.118$, $\sin^2\theta_{\rm eff}^{\ell}=0.23153$ and $\sin^2\theta_{\rm eff}^b=0.2328$. The quark masses $(m_b,m_c,m_{u,d},m_s)$ are $(4.78,1.50,0.20,0.30)$ GeV. The effective Born calculation includes photon and Z exchange and a quark QCD factor. For example, `born_observables` in [the semi-analytic data](data/semi_analytic_results.json) gives $R_b=0.21424$, $R_c=0.17155$, $R_\mu=20.610$, and $A_{\rm FB}^{b,c,\mu}=0.10299,0.07342,0.01610$ before cuts.

### 2.1 Photons and initial–final interference (IFI)

The program records correlated scheme weights on each phase-space point. `CEEX2`, `EEX2`, etc. are **internal model labels**. See [the CEEX formalism](https://arxiv.org/abs/hep-ph/0006359) and [the KKMCee update](https://arxiv.org/abs/2611.39062) for the physics context. This independent approximation has no precision certification from either reference.

* In the zero-resolved-photon integral, `compute_born_hel` uses the opposite-helicity pairs, vertex factors and box residuals. The one-photon integral uses massive Dirac currents, ISR evaluated at the reduced invariant and FSR at $s$, with an approximate box weight. It uses a mixture of beam and outgoing dipole proposals. The ISR branch estimates the other proposal's density with lab angles.
* For two or more resolved photons the code samples ISR and FSR multiplicities, log energies and dipole directions, boosts the recoiling system, and uses eikonal and collinear weights. IFI uses a product of per-photon interference ratios involving shifted Breit–Wigner propagators. It lacks exact two-photon spin amplitudes and a coherent sum over all photon assignments.
* With $\epsilon=2k_0/\sqrt{s}$ the nominal separator is $10^{-4}$. The virtual/soft IFI model contains
$$
Y_{\rm int}=Q_e Q_f\frac{\alpha(0)}{\pi}
 \left[4\ln\epsilon\ln(C_-/C_+)+2\left({\rm Li}_2(C_+)-{\rm Li}_2(C_-)\right)\right].
$$
  Here $C_-,C_+$ are the regulated $-t/s,-u/s$ in `yfs_factor_int`. The resonance factor uses $-2Q_e Q_f(\alpha/\pi)\ln(t/u)\ln[(\bar M_Z^2-s)/\bar M_Z^2]$ in the amplitude, with $\bar M_Z^2=M_Z^2-i s\Gamma_Z/M_Z$. The model sets $Y_{\rm int}=0$ for $t\ge -10^{-4}s$ or $u\ge -10^{-4}s$ and clips it to $[-2,2]$ elsewhere. In particular the posted `li2_complex` series stops at its first zero Bernoulli coefficient. We retain this convention when testing the posted integrand. These formulas alone do not determine a cut-dependent integrated shift.

For scheme $m$, let $W_m=\sum_i w_{mi}$, $F_m=\sum_i h_i w_{mi}$, where $h=+1$ in the forward hemisphere and $-1$ in the backward one. Then $A_m=F_m/W_m$. The ablation of interest is

$$
d_{\rm IFI}=A_{\tt CEEX2}-A_{\tt CEEX2\_noIFI}.
$$

The same kinematics, cuts and signed directions enter both terms. The `noFSR` ablation removes IFI as well as FSR. This sensitivity proxy can therefore overlap with the IFI term.

### 2.2 Rates and secondary pairs

For each selection, the Monte Carlo uses $R_q^{\rm sel}=W_q/\sum_{u,d,s,c,b}W_f$ and $R_\mu^{\rm sel}=\sum_f W_f/W_\mu$ with the same five quarks. In particular, for S2 and S3 the numerator of the simulated $R_\mu$ **also** receives that selection. The budget assigns no extra effective-quark-mass variation to $R_\mu$, an inclusive-hadron *uncertainty assumption* only. This distinction matters for interpreting the original rate comparison.

[qed_pairs_and_radiators.py](code/qed_pairs_and_radiators.py) integrates ISR and initial-state pairs for the rate, forward-minus-backward and polarization numerators separately. The `ISPP` choices are variants inspired by [ZFITTER](https://arxiv.org/abs/hep-ph/9908433). `ISPP1` adds the pair kernel on the Born distribution. `ISPP3` uses fixed ISR ratios. `ISPP4` convolves hard pairs at remaining energy fraction $z_p$ with ISR up to $1-(1-v_{\rm cut})/z_p$, using the zero-loss result for pair losses below $2\times10^{-4}$. Real emission is combined with a matched soft/virtual piece. `ISS` adds a leading-log singlet term. The inclusive final-state (FS) pair kernel follows [Hoang et al.](https://arxiv.org/abs/hep-ph/9407338) with massive secondary fermions and massless primary emitters.

The semi-analytic integrals use the nominal energy cut only, with full angular acceptance. The correspondence is $v_{\rm cut}=0.99$ for S0/S1, 0.36 for S2/S4/S4b and 0.19 for S3. Transferring this component to a thrust or acollinearity selection is an approximation. Pair momenta do not pass through the multiphoton event cuts.

### 2.3 Selections

Directions refer to the negatively charged lepton or the primary quark relative to the incident electron. Let $z=s'/s$ use the invariant mass of the two selected objects, and $\xi=\pi-\angle(f,\bar f)$. For a cone of radius $R$, a photon within $R$ radians of the nearer fermion is added to it.

| Label | Objects | Cuts |
|---|---|---|
| `S0_incl` | bare | $z>0.01$, no angular cut |
| `S1_had_loose` | $R=0.25$ | $z>0.01,\ \xi<0.30,\ \lvert\cos\theta\rvert<0.95$ |
| `S2_lep_med` | bare | $z>0.64,\ \xi<0.20,\ \lvert\cos\theta\rvert<0.90$ |
| `S3_tight_bare`, `S3_tight_dress05` | bare or $R=0.05$ | $z>0.81,\ \xi<0.10,\ \lvert\cos\theta\rvert<0.90$ |
| `S4_hf_tag` | $R=0.50$ for $z$ | $z>0.64,\ \lvert\cos\theta_T\rvert<0.85,\ T>0.85,\ E_{\rm vis}/\sqrt{s}>0.50$ |
| `S4b_hf_isoveto` | S4 | also veto isolated photons of energy $>10$ GeV farther than 0.20 rad from both fermions |
| `V_0.99` | bare | $z>0.01,\ \lvert\cos\theta\rvert<0.90$, no $\xi$ cut |

S4 thrust and visible energy use the two bare fermions and photons within 0.50 rad of either or with energy above 1 GeV. Thrust is oriented toward the primary fermion, and its $z$ direction sets $h$. The calculation enumerates partitions through six objects and iterates above that. The tag is ideal primary-flavor and sign identification with a separate inclusive single-tag migration variation for the rates in Section 4. Matched S4 applies this same axis definition to the muon. The two cross-selection comparisons use S4 on quarks and a bare lepton cut on muons.

## 3. Numerical checks

### 3.1 Semi-analytic checks

In [semi_analytic_results.json](data/semi_analytic_results.json), the absolute difference between the integrated FS-pair Dalitz kernel and the analytic kernel on seven test points is at most $7.11\times10^{-15}$. At $v_{\rm cut}=0.36$, changing the pair separator from $10^{-4}$ to $10^{-7}$ changes `ISPP1` $\sigma_\mu$ from 1.47756509 to 1.47756523 nb. Raising the `ISPP4` quadrature parameter from 64 to 512 changes $\sigma_\mu$ from 1.478994 to 1.478966 nb and $A_{\rm FB}^b$ from 0.09899439 to 0.09899432. These are internal tests of the implemented kernels.

The stored lineshape comparison with [Ablinger et al., Table 1](https://arxiv.org/abs/2004.04287) also shows limitations. With fixed width the first-order peak shifts are 185.69 and 185.64 MeV, respectively, but the corresponding width shifts are 515.88 and 539.41 MeV. The simplified Breit–Wigner and leading-log proxies do not reproduce all the published shifts. None of these tests validates an angular IFI integral.

### 3.2 Muon IFI, cutoff and sampling precision

**The previous analytic validation is withdrawn.** We have no independent analytic evaluation of the `V_0.99` shift with these weights and cuts. The negative values in the cutoff scan are individual Monte Carlo draws. In particular, there are *two* 400,000-event runs at $\epsilon=10^{-4}$. [mc_conv.json](data/mc_conv.json) contains both. The revised summary keeps their indices and seeds separately. The three size-scan rows reuse seed 4001 and must not be counted as independent replications.

<!-- begin:scan -->
<!-- end:scan -->

[replay_conv.cpp](code/replay_conv.cpp) reruns the original muon seeds to recover the missing covariance. For each independent-event stratum $k$ of size $N_k$, with the $1/N_k$ already in the weights, form

$$
X_i=w_{+,i}\frac{h_i-A_+}{W_+}
     -w_{-,i}\frac{h_i-A_-}{W_-},\qquad
\widehat{\mathrm{var}}(d)=\sum_k\frac{N_k\sum_{i\in k}X_i^2-(\sum_{i\in k}X_i)^2}{N_k-1}.
$$

Here $+$ and $-$ denote IFI on and off. The global $A,W$ include all strata. Rejected proposals count as zero. This first-order ratio variance uses the recorded on/off cross products by hemisphere in [replay.json](data/ifi/replay.json). The replay repeats the same events and adds no independent statistics. Neither a single-curve error nor treating the two schemes as independent would give this paired error.

<!-- begin:oldcheck -->
<!-- end:oldcheck -->

![Muon IFI shifts for five 400k runs, the posted production estimate and two independent scrambled runs](figures/muon_ifi_scan.png)

The mass runs in the same archive are separate diagnostics. For example, changing the light-quark mass from 0.10 to 0.50 GeV gives 4.38861 to 4.41512 nb for the up-quark S2 rate and 4.10525 to 4.10774 nb for S4. The S2 maximum of 4.41613 nb occurs at 0.30 GeV. The archived single-curve weight errors are about 0.01 nb here. These point estimates motivated an explicit mass sensitivity for bare cuts, but establishing collinear cancellation would require a separate calculation.

### 3.3 Off-peak diagnostic

![On/off cross section ratios in the five-energy S1 scan](figures/ifi_lineshape_benchmark.png)

[mc_scan_ifi.json](data/mc_scan_ifi.json) gives a separate S1 cross-section test. Fit $W_+/W_- -1$ against $\sqrt{s}-M_Z$ at five energies between 88.2 and 94.2 GeV. Converting the fitted slope $b$ to $b(\Gamma_Z/2)^2/2$ gives a local peak-displacement proxy of $-0.278$ MeV for muons and $+0.015$ MeV for summed hadrons. The plotted errors use a single-curve weight proxy and the fit scatter. This differs from the LEP analysis in [Jadach et al.](https://arxiv.org/abs/hep-ph/9907547). A cross-section slope cannot calibrate the on-peak asymmetry difference.

### 3.4 Higher-statistics recalculation at fixed $\epsilon=10^{-4}$

[ifi_batches.cpp](code/ifi_batches.cpp) calls the same `simulate_channel` integrands, normalization and selections as the original. The focused mode retains `CEEX2`, `CEEX2_noIFI` and `CEEX2_noFSR`. A `compare` mode checks signed and total weights against the full code on the same pseudorandom draws. For 100,000 muon proposals (seed 999) and 10,000 each for b and c (seeds 1000, 1001), all three schemes and eight cuts agreed to within $10^{-11}$ of the corresponding total weight. Rates and tau budgets continue to use the original eight 400,000-event batches per flavor. The three unpolarized asymmetries use a new disjoint sample, including both the IFI and no-FSR differences.

<!-- begin:sample -->
<!-- end:sample -->

Each batch has separate randomized Sobol integrations for zero, one and multiple resolved photons, with more points allocated to the last integral. Each coordinate uses independent binary lower-triangular scrambling with unit diagonal and a digital shift. A digital shift makes any fixed point uniform on the coordinate grid over randomizations. The generator uses 53 bits per coordinate. Points within a batch are correlated. For the multiple-photon stratum, let $p_{ij}\propto \lambda_I^i\lambda_F^j/(i!j!)$ over $2\le i+j\le12$ with the generator's Poisson means. For cumulative probabilities $C_l$ over these cells and a common uniform $U$, the allocation is

$$
n_l=\lfloor N_2 C_l+U\rfloor-\lfloor N_2 C_{l-1}+U\rfloor.
$$

Thus $E[n_l]=N_2 p_l$. Each occupied cell uses a fresh scrambled net prefix and the same global stratum normalization as before. This samples the conditional distribution directly. We retain the posted $P(n\ge2)$ prefactor even though counts above 12 are excluded from the conditional law.

The old rejection loop had a 200-try limit. For independent Poisson counts, $n=i+j$ is Poisson with mean $\lambda_I+\lambda_F$, where $\lambda_f=2Q_f^2(\alpha/\pi)[\ln(s/m_f^2)-1]\ln(1/\epsilon)$. Across these three flavors, $[1-P(2\le n\le12)]^{200}<4.8\times10^{-28}$ at the nominal separator. The unconditioned $P(n>12)$ is below $9.7\times10^{-9}$. These are proposal probabilities only. [verify_review.py](code/verify_review.py) evaluates both. The C++ self-test checks the Sobol directions against Boost, the first 1,024 points for balance in each of 50 coordinates, and the rounded cell counts against the direct Poisson formula.

Let $d_j$ be the difference of the two asymmetries within batch $j$. We use $\bar d=\sum_j d_j/B$ and $s_d=\mathrm{sd}(d_j)/\sqrt B$, with the sample standard deviation across **independent scrambles**. An event-level variance formula requiring independent points would be inappropriate for these nets. Central asymmetries and the no-FSR difference use ratios of pooled sums as in the original. [ifi_summary.json](data/ifi_summary.json) also gives the pooled IFI difference, its delete-one error, and separate estimates from each half of the sample.

<!-- begin:stability -->
<!-- end:stability -->

## 4. Real and virtual secondary pairs

These are **shifts**, before the uncertainty assignments in Section 6. Rows below subtract `base_no_pairs` from the indicated `pair_table` entry in [semi_analytic_results.json](data/semi_analytic_results.json). The nominal `kniehl` hadronic vacuum-polarization model uses $(R_\infty,R_0,R_1)=(4.0,-8.31,13.1)$. The file also contains `ISPP-1` and three dispersive choices.

<!-- begin:pairshifts -->

| $v_{\rm cut}$ | Pair model | $\Delta R_b$ | $\Delta R_c$ | $\Delta R_\mu$ | $\Delta A_{\rm FB}^b$ | $\Delta A_{\rm FB}^c$ | $\Delta A_{\rm FB}^\mu$ | $\Delta P_\tau$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 0.19 | ISPP4 | −2.42e−7 | +2.90e−7 | −1.78e−4 | −1.75e−5 | −4.49e−5 | −7.62e−5 | +8.81e−6 |
| 0.36 | ISPP1 | −6.29e−7 | +7.72e−7 | −4.62e−4 | −4.18e−5 | −1.07e−4 | −1.82e−4 | +2.14e−5 |
| 0.36 | ISPP3 | −3.29e−7 | +4.15e−7 | −2.42e−4 | −1.90e−5 | −4.37e−5 | +6.91e−6 | +1.58e−5 |
| 0.36 | ISPP4 | −4.04e−7 | +5.31e−7 | −2.97e−4 | −1.98e−5 | −5.10e−5 | −8.63e−5 | +1.08e−5 |
| 0.36 | ISPP4 + ISS | −4.16e−7 | +5.48e−7 | −3.05e−4 | −2.00e−5 | −5.16e−5 | −8.72e−5 | +1.10e−5 |
| 0.99 | ISPP4 | −1.87e−6 | +2.55e−6 | −1.26e−3 | −2.21e−5 | −5.75e−5 | −9.47e−5 | +1.98e−5 |
| 0.99 | ISPP4 + ISS | −2.25e−5 | +2.74e−5 | −1.31e−2 | −2.68e−5 | −8.26e−5 | −1.08e−4 | +1.22e−4 |

<!-- end:pairshifts -->

The singlet effect on $R_\mu$ grows when low invariant masses are allowed. For $A_{\rm FB}^\mu$ the change from multiplicative to convoluted photon dressing at 0.36 even reverses the sign. This motivates reporting which scheme-spread rule was used.

The FS calculation sums $(\alpha(0)/\pi)^2 Q_f^2 N_{c,f'} Q_{f'}^2(\rho^R+\rho^V)$ for $f'=e,\mu,\tau,u,d,s,c,b$. For instance `fs_incl.mu.by_species.e` gives $+2.77824\times10^{-3}$ real and $-2.74655\times10^{-3}$ virtual, leaving $+3.16873\times10^{-5}$. The following linearized rate shifts use the flavor-weighted hadronic average from `secondary_hq_tagging`.

<!-- begin:fsrates -->

| Variation | $\Delta R_b$ | $\Delta R_c$ | $\Delta R_\mu$ |
|---|---:|---:|---:|
| Inclusive first-order FSR | −4.273e−5 | +6.541e−5 | −2.781e−2 |
| Inclusive FS pairs, real + virtual | −2.584e−6 | +3.956e−6 | −1.682e−3 |
| Mixed FSR term in the model | +7.133e−7 | −1.092e−6 | −1.352e−4 |
| Secondary heavy-flavor single tag | +4.735e−7 | +7.820e−6 | — |
| Replacing $\alpha(0)$ by $\alpha(M_Z^2)$ in first-order FSR | −2.679e−6 | +4.100e−6 | −1.743e−3 |

<!-- end:fsrates -->

The single-tag term counts a secondary $q\bar q$ from another primary flavor with unit efficiency. It is a migration scale, with no simulated vertex reconstruction. The last row is a diagnostic of possible double counting, excluded from the quadrature sum. FS pairs are assigned directly only to rates. Angular and polarization pair budgets retain initial-state pair sensitivity but have no explicit FS pair migration calculation.

## 5. Polarized tau templates

[tau_decay_qed.py](code/tau_decay_qed.py) uses four production-angle bins over $-0.9<\cos\theta_\tau<0.9$ and 20 decay bins. For $\pi\nu,e\nu\nu,\mu\nu\nu$ take $0.05<E_{\rm charged}/E_{\rm beam}<1$ and for $\rho\nu$ use the polarimeter $\omega\in[-1,1]$. The decay pseudo-data use $\mathcal A_\tau=\mathcal A_e=0.147$ and exponentiated templates. For leptonic channels the dressed comparison has a cone parameter of 0.05 rad in both data and template. The separate production histograms implement the angular and decay cuts. The S2 production **moment** in the budget also uses the S2 mass and acollinearity cuts. Combining those sensitivities factorizes production and decay.

In each angular bin the fit normalizes $(1+P)t_++(1-P)t_-$ over accepted bins after mixing, then fits the angular dependence $P(c)=-(\mathcal A_\tau+z_c\mathcal A_e)/(1+z_c\mathcal A_\tau\mathcal A_e)$, $z_c=2c/(1+c^2)$. The two outputs are $-\mathcal A_\tau$ and $-3\mathcal A_e/4$. The leptonic spectra are based on [Arbuzov and Melnikov](https://arxiv.org/abs/hep-ph/0205172) and [Arbuzov](https://arxiv.org/abs/hep-ph/0206036). The pion and rho radiators are sensitivity models.

[The tau results](data/tau_qed_results.json) use normalized weights proportional to branching fraction times analyzing sensitivity squared, approximately $(0.3175,0.5339,0.0752,0.0734)$ for $(\pi,\rho,e,\mu)$. Combining weighted shifts in quadrature gives

<!-- begin:decay -->

| Change | Contribution to $\langle P_\tau\rangle$ sensitivity |
|---|---:|
| First order vs exponentiated, bare, all four modes | 3.43e−4 |
| Second-order leading log vs exponentiated, bare, all four | 3.77e−5 |
| First order vs exponentiated, dressed leptonic modes | 1.10e−7 |
| Pion structure term, weighted half difference of the two signs | 6.08e−4 |
| Rho reconstruction, weighted 50% $\pi^0$–photon merging variation | 1.19e−3 |

<!-- end:decay -->

Only the last three rows enter the nominal decay budget. The pion term assumes a signed amplitude parameter `sd_sign*1.5e-3` in the migration model. The rho variation uses the assumed 0.72/0.28 directional weights modified by the merge fraction. The nominal companion polarization-asymmetry decay uncertainty is set to **0.75 times** the combined polarization sensitivity by prescription. It should be interpreted as a scale choice for that observable. Omitting all decay terms leaves production sensitivities $1.11\times10^{-5}$ and $7.84\times10^{-6}$ respectively. The small dressed spread is comparable to or smaller than the template self-fit precision. The separate rho production fit even returns $+0.19094$ on the Born histogram. These observations limit the interpretation of the decay model.

## 6. Modeling prescription and numerical uncertainty

[build_tables_and_budget.py](code/build_tables_and_budget.py) combines magnitudes in quadrature,

$$
u^2=u_{\rm ISR}^2+u_{\rm FSR}^2+u_{\rm IFI}^2+
 u_{\rm pairs}^2+u_{m_q}^2+u_{\tau\,\rm decay}^2 .
$$

This is a working assumption about modeling terms. Correlations of *numerical estimates* are treated separately.

1. **ISR.** Combine the absolute `YFS_EEX3` minus `YFS_EEX2` change in the semi-analytic calculation with half the range of `KF_FOT2_3`, `QEDE_FOT2_4` and `Prag_FOT2_5`. The one-dimensional YFS variant lacks a finite normalization factor and is excluded from that range.
2. **FSR.** Use $h\lvert O_{\tt CEEX2}-O_{\tt CEEX2\_noFSR}\rvert$. The default $h$ is 0.02. For $R_{b,c}$ and $A_{\rm FB}^{b,c}$ it is 0.025 in S1/S4/S4b and 0.015 in S0. The muon uses 0.02 even in S4. At S0 only, use the inclusive $3Q_f^2\alpha/(4\pi)$ rate shifts in Section 4 instead of the MC difference for the three rates. Keep the larger of this scaled estimate and the absolute MC `EEX3` minus `EEX2` step if that step exceeds twice its paired SE. For an asymmetry the common EEX rescaling cancels at fixed flavor up to rounding.
3. **IFI.** Retain the posted rule for comparability,
$$
u_{\rm IFI}^2=[0.15(\lvert\bar d\rvert+s_d)]^2+g_f^2,\qquad
g_q=\lvert Q_q\rvert\,\frac{\alpha(0)}{\pi}\frac{\alpha_s}{\pi}
       \frac{\Gamma_Z}{M_Z}\,c_O .
$$
   The mixed floor uses $c_O=1$ for quark asymmetries and 0.2 for $R_q$, and $g_f=0$ for leptons. The added $s_d$ is a **finite-sample allowance**. It can set the scale when the estimate is consistent with zero. Section 7 also removes this allowance with all other inputs held fixed. Neither the allowance nor the 15% multiplier is a confidence bound.
4. **Pairs.** Combine the `ISPP4`–`ISPP3` difference, half the `ISPP4` range over four hadronic inputs and the absolute change from adding `ISS`. For keys starting with `AFB` (including the companion tau observable), cap the first term at 35% of the `ISPP4` shift from no pairs. For rates, add the FS pair, migration and mixed FSR terms in quadrature. Use 15% of the inclusive FS-pair shift for S0/S1/S4/S4b. Else use 50% for $R_{b,c}$ and 100% for $R_\mu$. Take the full single-tag and mixed FSR shifts where applicable.
5. **Other terms.** Add an effective light-quark-mass sensitivity only for $R_b,R_c$ with bare S2/S3 cuts, $u_{m_q}/\lvert R_q\rvert=0.226(\alpha/\pi)\,2\ln(5)\lvert\ln v_{\rm cut}\rvert/4$. Section 5 specifies the decay contribution.

### 6.1 Component budgets

All entries below are absolute. The central column is the selected simulation value. The last column is the SE of that central estimate across batches. It does not enter the sum. Smaller paired errors for differences are possible because the same events enter both schemes.

<!-- begin:budget -->
<!-- end:budget -->

[final_budget.json](data/final_budget.json) gives the breakdown for all selections. Its `summary_sensitivity_ho05` changes the default FSR factor to 0.05, taking $u(R_\mu)$ in S2 to $2.92\times10^{-2}$. Its `improved` entries retain the posted hypothetical scale reductions, including factors 0.08 on ISR, 0.15 on the photonic IFI term and FSR, and 0.30 on the two hadronic decay variations. They are scenarios only. Reference scales in the following plot are indicative, using the tabulated ceilings or proxy conversions in [ew_params.py](code/ew_params.py).

![Model budgets and numerical precision relative to reference scales](figures/budget_vs_fccee.png)

### 6.2 Numerical error on the asymmetry comparison

[ifi_analysis.py](code/ifi_analysis.py) uses 50,000 nonparametric bootstrap resamples (seed 43802026). Each resample draws whole batches with replacement, independently for each flavor. The batch indices within a flavor are common to all schemes and cuts. The two ratios use the **same** resampled muon denominator. Each draw recalculates the IFI mean, its SE, the pooled no-FSR difference, the absolute values, the quadrature sums and the ratios. Thus numerator noise, denominator noise and within-flavor covariance are included. The displayed ratio errors are the sample standard deviations of the resampled ratios. The accompanying percentiles describe numerical dispersion only. With a finite number of independent batches the SEs are estimates, and the quoted percentiles have no guarantee of exact coverage. A two-sample jackknife deletes one batch at a time from each flavor in turn, adding the two jackknife variances.

The semi-analytic ISR and pair inputs, mixed floor, scales, generator, cutoff and selections are fixed in this calculation. The error bars do not describe those systematics. The legacy [paired_diff_stats.json](data/paired_diff_stats.json) remains a record of the eight original batches. For the revised unpolarized asymmetries use [the new paired estimates](data/ifi_summary.json). The rates and tau terms retain their original statistics, including noisy differences.

## 7. Matched and cross-selection comparisons

### 7.1 Absolute asymmetry uncertainties

A ratio below one means the modeled absolute uncertainty is smaller for that quark than for the muon. For each row the first cut applies to the quark. An identical muon selection is understood unless another is specified. The posted columns reproduce the original calculation for audit only. **Use the revised columns for inference within this model.**

<!-- begin:ratios -->
<!-- end:ratios -->

The old matched S4 muon estimate was $\bar d=+2.604\times10^{-7}$ with $s_d=1.670\times10^{-4}$. Hence $u_{\rm IFI}^\mu=2.51\times10^{-5}$ was almost entirely the added SE. Holding the original non-IFI muon budget ($3.971\times10^{-5}$ in quadrature) and the original quark totals fixed, inserting $4\times10^{-4}$ as $\lvert\bar d\rvert+s_d$ gives **0.861** and **1.425**. Using the reviewer's external $(3.4\pm1.3)\times10^{-4}$ as $(\bar d,s_d)$ gives **0.766** and **1.267**. These substitutions test sensitivity to the muon input. They are kept separate from the new sample.

<!-- begin:precision -->
<!-- end:precision -->

The result depends on the selections. Both the quark and muon budgets can change through the IFI and FSR differences. Changing an energy or angular cut can also change the semi-analytic terms. The charge factor of IFI alone does not fix the ordering. Near the pole, division by the small selected $A_{\rm FB}^\mu$ would make relative-asymmetry comparisons especially unstable.

### 7.2 Rate uncertainties

The table gives $u(R_q)/u(R_\mu)$ and $[u(R_q)/|R_q^{\rm sel}|]/[u(R_\mu)/|R_\mu^{\rm sel}|]$ from the original rate prescription. These columns are point estimates. The high-statistics recalculation concerns asymmetries only.

<!-- begin:rates -->
<!-- end:rates -->

The relative rate ratios are smaller in S4 than for the artificial bare-quark S2 selection. Dressing S3 changes both the accepted radiation and the explicit $m_q$ assignment. These comparisons do not isolate a causal effect of recombination alone. The auxiliary scans below show rate differences from the original MC only. The left panel combines the `CEEX2`–`CEEX1` step with 15% of the IFI shift. The right panel uses the no-FSR variation. Neither panel includes the full pair budget.

![Rate diagnostics versus the energy cut and dressing cone](figures/inclusivity_reduction.png)

## 8. Limitations and remaining work

* The result covers the model at one energy and a stated soft separator. Statistical precision at that point cannot establish physical cutoff independence, the missing higher orders or the amplitude accuracy. The archived samples serve as numerical checks only.
* The multiphoton stratum uses an ISR-like FSR finite constant with a collinear hard weight. For example, the original S0 muon `CEEX2_noISR` to `Born` rate ratio is about 1.0046 versus 1.0017 from the inclusive first-order formula. The S0 rate substitution addresses this only in that budget. The higher-order fractions and the capped pair term are judgments. The components may overlap.
* A realistic extraction requires a QED–QCD shower, hadronization, charge and flavor tagging, calibrated tau decays and photon reconstruction, plus acceptance and dilution uncertainties. The quark effective masses and unit-efficiency secondary tags are proxies. The present budgets omit full four-fermion amplitudes, detailed angular pair transfer, exact multiphoton residuals and higher-order electroweak and mixed terms. The tau companion asymmetry scaling in particular merits an independent fit.

## 9. Reproduction

From the folder containing this file, use Python 3.10+ with NumPy 2, SciPy and Matplotlib. The quick path uses the supplied integration sums and original data.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 code/combine_batches.py data/mc_main_batches.json data/mc_main.json data/paired_diff_stats.json
python3 code/build_tables_and_budget.py
python3 code/review_tables.py --check
python3 code/verify_review.py
```

For the new integrations use GCC with C++17 and the header-only Boost.Random Sobol engine. The Python package versions are in [requirements.txt](requirements.txt). The C++ runs used GCC 11.4 and Boost 1.74. Run `bash code/run_ifi.sh`, then repeat the quick path. The driver also reruns the original muon convergence and production draws with second moments. Individual batch seeds and stratum sizes are recorded in [data/ifi](data/ifi). The [data guide](data/ifi/README.md) includes a short standard-library check of the muon shifts. Small floating-point differences can depend on compiler and math libraries.

To regenerate the older inputs as well, run the following before the quick path. Use the supplied full samples to avoid this longer step when checking only the revision.

```bash
mkdir -p .build
g++ -O3 -std=c++17 code/qed_mc.cpp -o .build/qed_mc
.build/qed_mc main_batches data/mc_main_batches.json 3200000
.build/qed_mc scan_ifi data/mc_scan_ifi.json 600000
.build/qed_mc conv data/mc_conv.json 400000
python3 code/qed_pairs_and_radiators.py
python3 code/combine_batches.py data/mc_main_batches.json data/mc_main.json data/paired_diff_stats.json
python3 code/tau_decay_qed.py data/mc_main.json data/tau_qed_results.json
```

To refresh computed text after regenerating the budgets, run `python3 code/review_tables.py`. The main numerical records are [final_budget.json](data/final_budget.json) and [ifi_summary.json](data/ifi_summary.json).

