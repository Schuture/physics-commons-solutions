# PC-004380 · QED radiation and secondary pairs in Z-pole heavy-flavor and tau measurements

**Partial result at $\sqrt{s}=M_Z$.** These are sensitivities of a specified parton-level extraction model. The size assigned to missing orders depends on assumed scale factors. Numerical errors below describe integration precision conditional on those choices.

## Executive Summary

**The comparison of absolute forward–backward asymmetry uncertainties depends on the selection.** Write $r_q=u(A_{\rm FB}^q)/u(A_{\rm FB}^\mu)$. The denominator is the muon modeling budget.

<!-- begin:headline -->

After fixing four interference bugs in the parton-level Monte Carlo, the matched **S4** initial–final interference (IFI) shifts at $\epsilon=10^{-4}$ are **(+3.64 ± 0.22) × 10⁻⁴** (μ), **(+1.11 ± 0.15) × 10⁻⁴** (b), and **(−1.89 ± 0.15) × 10⁻⁴** (c), restoring mass independence and approximate $Q_e Q_f$ charge scaling. The revised matched S4 absolute asymmetry uncertainty ratios to muons are **0.283 ± 0.030 for b** and **0.499 ± 0.034 for c**. Both S4 bootstrap 2.5th–97.5th percentile intervals ([0.223, 0.340] for b and [0.434, 0.567] for c) lie well below one. Using S2 for muons and S4 for quarks gives 0.251 ± 0.026 (b) and 0.442 ± 0.029 (c). Under matched S3 bare cuts the ratios are 0.240 ± 0.014 (b) and 0.511 ± 0.017 (c).

The revised S4 asymmetry budgets for b, c and μ are 1.98e−5, 3.48e−5 and 6.98e−5. The S2 muon budget is 7.88e−5. All ± values here are numerical standard errors (SEs) conditional on the stated model, keeping the posted one-SE allowance in the IFI rule. Section 7 also gives the matched result without that allowance.

<!-- end:headline -->

For context, the *original* posted matched S4 estimates (b 1.320, c 2.183; $u(A_{\rm FB}^b)=6.20\times 10^{-5}$, $u(A_{\rm FB}^c)=1.03\times 10^{-4}$) suffered from both a statistically unresolved muon shift and four interference bugs in `qed_mc.cpp`, while the intermediate revision's S4 estimates (b 1.084, c 0.966; $6.88\times 10^{-5}$, $6.14\times 10^{-5}$) still carried those four bugs. Both earlier sets are withdrawn. Section 2.1 documents all four bugs and their fixes, Section 3.5 demonstrates mass independence and charge scaling, and Section 7 shows all three sets side by side. Within this parton-level model, all eight matched and cross-selection comparisons now yield heavy-flavor asymmetry modeling budgets well below the muon budget ($0.14\text{--}0.31$ for b and $0.25\text{--}0.75$ for c).

The regenerated **rate** budgets are $u(R_b)=7.04\times10^{-6}$ and $u(R_c)=1.26\times10^{-5}$ for S4, and $u(R_\mu)=1.24\times10^{-2}$ for S2. Relative uncertainty ratios to $R_\mu$ are 0.333 and 0.746 under matched S4, or 0.056 and 0.126 for realistic S4 vs S2. These point estimates remain consistent with a reduction for these selections. Ratios also depend on charge, denominator cancellations, migration and the treatment of collinear radiation.

For **tau polarization**, $u(\langle P_\tau\rangle)=1.33\times10^{-3}$ and the companion $u(A_{\rm FB}^{{\rm pol},\tau})=1.00\times10^{-3}$. Two assumed hadronic decay and reconstruction variations account for over 99.9% of the **squared** budgets. Section 5 separates them from perturbative decay and production effects.

## 1. Question and scope

[The electroweak working group, Sec. 2.1.1 and Table 2](https://arxiv.org/pdf/2609.18607#page=6) motivates the comparison with lepton uncertainties by photon inclusiveness and identifies the missing quantitative assessment. Its current reference scales for $R_\ell$ and $A_{\rm FB}^{\ell}$ are $12\times10^{-3}$ and $5\times10^{-4}$. They refer to different analyses. Neither scale fixes an acceptance-specific IFI shift. For context see [Jadach and Skrzypek on QED unfolding](https://arxiv.org/abs/1903.09895) and [the Tera-Z report, Table 2](https://arxiv.org/pdf/1809.01830#page=9).

The targets are pole quantities. The code measures ratios and asymmetries **after cuts**. To specify the connection, consider a fixed additive correction for each selected observable $O$,

$$
\widehat O_{\rm pole}(m)=O_{\rm data}^{\rm sel}-
             [O_{\rm MC}^{\rm sel}(m)-O_{\rm ref}^{\rm pole}].
$$

With data and reference held fixed, a change of radiative model $m$ gives $-\Delta O_{\rm MC}^{\rm sel}$ in this prescription. Tables quote MC shifts with the **simulation** sign and budgets in absolute units. In particular, $R_\mu=\Gamma_{\rm had}/\Gamma_\mu$ is the leptonic comparator and $R_q=\Gamma_q/\Gamma_{\rm had}$ for $q=b,c$. The reference cancels. This choice assumes unit response and omits a detector response matrix, dilution and a simultaneous fit of pole parameters. The computed selected central values are not estimates of the underlying widths or pole asymmetries.

## 2. Physics model and selections

[ew_params.py](code/ew_params.py) and [qed_mc.cpp](code/qed_mc.cpp) use $M_Z=91.1876$ GeV, $\Gamma_Z=2.4952$ GeV, $\alpha(0)^{-1}=137.035999084$, $\alpha(M_Z^2)^{-1}=128.952$, $\alpha_s=0.118$, $\sin^2\theta_{\rm eff}^{\ell}=0.23153$ and $\sin^2\theta_{\rm eff}^b=0.2328$. The quark masses $(m_b,m_c,m_{u,d},m_s)$ are $(4.78,1.50,0.20,0.30)$ GeV. The effective Born calculation includes photon and Z exchange and a quark QCD factor. For example, `born_observables` in [the semi-analytic data](data/semi_analytic_results.json) gives $R_b=0.21424$, $R_c=0.17155$, $R_\mu=20.610$, and $A_{\rm FB}^{b,c,\mu}=0.10299,0.07342,0.01610$ before cuts.

### 2.1 Photons and initial–final interference (IFI)

The program records correlated scheme weights on each phase-space point. `CEEX2`, `EEX2`, etc. are **internal model labels**. See [the CEEX formalism](https://arxiv.org/abs/hep-ph/0006359), [Jadach and Yost (arXiv:1801.08611)](https://arxiv.org/abs/1801.08611), and [the KKMCee update](https://arxiv.org/abs/2611.39062) for the physics context. This independent approximation has no precision certification from those references.

* **Zero resolved photons (Stratum 0).** `eval_born_ceex0` sums over all four final-state helicities $(h_c, h_d)$ for arbitrary fermion mass $m_f$, applies the Greco resonance factor $\exp(\Delta B_4^Z(s))$ exclusively to the $Z$-exchange amplitude ($\Delta B_4^\gamma \equiv 0$, Eq. 29 of arXiv:1801.08611), and evaluates the $\gamma\gamma$ and $\gamma Z$ box residuals linearly as $|\mathcal{M}_0|^2 + 2\,\mathrm{Re}(\mathcal{M}_0^*\,\delta\mathcal{M}_{\rm box})$ on opposite-helicity channels (regulated at $C_-, C_+ > 10^{-4}$). The complex dilogarithm `li2_complex` skips zero odd Bernoulli terms ($B_{2k+1}=0$ for $k\ge 1$) and passes exact reflection/inversion identities to $<10^{-15}$.
* **One resolved photon (Stratum 1).** Uses exact massive Dirac currents with ISR evaluated at $s'=(p_a+p_b-k)^2$ and FSR at $s=(p_a+p_b)^2$, applying the Greco factor at amplitude level ($\exp[\Delta B_4^Z(s')]$ on ISR $Z$ and $\exp[\Delta B_4^Z(s)]$ on FSR $Z$). Both branches of the ISR/FSR balance-heuristic mixture evaluate the FSR dipole proposal density in the $(p_a+p_b-k)$ rest frame.
* **Two or more resolved photons (Stratum 2).** Samples conditional product-Poisson multiplicities ($2 \le n_I + n_F \le 12$), log energies and dipole directions, boosts the recoiling system, and evaluates a coherent $\gamma+Z$ eikonal partition sum over all $2^{n_h}$ ISR/FSR photon assignments ($n_h = \min(n, 10)$ hardest photons) with collective shifted invariants $s_S = (p_a + p_b - \sum_{j \in S} k_j)^2$, per-partition Greco factors $\exp[\Delta B_4^Z(s_S)]$ on $Z$ only, and unrecoiled final-state momenta $(p_{c0}, p_{d0})$ matching the FSR sampling axis. The quadratic form over $2^{n_h} \times 2^{n_h}$ assignment pairs is evaluated exactly in $O(n_h 2^{n_h})$ time via a Kronecker product (`kronecker_sym2`). Exact two-real spin amplitudes and exact 3-body hard-FSR Dalitz weights are not included.
* **Virtual/soft IFI form factor.** With $\epsilon=2k_0/\sqrt{s}$ (nominal $10^{-4}$), the exact real soft-photon interference angular integral for arbitrary fermion mass $m_f$ is

  $$
  \int\frac{d\Omega_k}{4\pi}\,\omega^2 S_{\rm int}(k)
  = 2 Q_e Q_f \ln\frac{(p_a\!\cdot\! p_c)(p_b\!\cdot\! p_d)}{(p_a\!\cdot\! p_d)(p_b\!\cdot\! p_c)}
  = 4 Q_e Q_f \ln\frac{C_-}{C_+},
  $$

  where `eff_cm_cp` defines $a=\sqrt{(p_a\!\cdot\! p_c)(p_b\!\cdot\! p_d)}$, $b=\sqrt{(p_a\!\cdot\! p_d)(p_b\!\cdot\! p_c)}$, $C_- = a/(a+b)$, $C_+ = b/(a+b)$ (reducing to $(1\mp\beta_e\beta_f\cos\theta)/2$ in $2\to 2$ CM kinematics). The virtual/soft IFI exponent and resonance logarithm use these same $(C_-, C_+)$:

  $$
  Y_{\rm int}=Q_e Q_f\frac{\alpha(0)}{\pi}
   \left[4\ln\epsilon\ln(C_-/C_+)+2\left({\rm Li}_2(C_+)-{\rm Li}_2(C_-)\right)\right],\qquad
  \Delta B_4^Z(s')=-2 Q_e Q_f\frac{\alpha(0)}{\pi}\ln\frac{C_-}{C_+}\ln\frac{\bar M_Z^2-s'}{\bar M_Z^2},
  $$

  with $\bar M_Z^2 = M_Z^2 - i s'\Gamma_Z/M_Z$ and no artificial zeroing step on $Y_{\rm int}$ or $\Delta B_4^Z$.

#### Root cause of the superseded heavy-flavor IFI anomalies

The prior revision gave S4 shifts (in $10^{-4}$) of $+3.12$ ($\mu$), $+4.37$ ($b$) and $-3.76$ ($c$), and `V_0.99` shifts of $+1.51$, $+4.52$ and $-3.19$, violating the leading-order $Q_e Q_f$ scaling ($+1/3$ for $b$, $-2/3$ for $c$; Eq. 35 of arXiv:1801.08611), while lowering $m_b \to m_\mu$ shifted `S0_incl` from $+10.1\times 10^{-4}$ to $+3.4\times 10^{-4}$. Four distinct code bugs in the earlier `qed_mc.cpp` produced those errors:

1. **Massive-fermion virtual/soft IR mismatch (caused the $m_b \to m_\mu$ drift).** `yfs_factor_int` and `yfs_delta_B4_res` evaluated $\ln(t/u)$ using Mandelstam $t = m_e^2+m_f^2-2 p_a\!\cdot\! p_c$ and $u = m_e^2+m_f^2-2 p_a\!\cdot\! p_d$, where $-t/s = (1 - 2\beta_f\cos\theta + \beta_f^2)/4$ and $-u/s = (1 + 2\beta_f\cos\theta + \beta_f^2)/4$. As $|\cos\theta|\to 1$, $\ln(t/u) \to 2\ln[(1-\beta_f)/(1+\beta_f)]$, **twice** the exact real soft-interference logarithm $\ln[(1-\beta_f\cos\theta)/(1+\beta_f\cos\theta)]$. Thus $\ln\epsilon$ and $\ln(\Gamma_Z/M_Z)$ failed to cancel for massive quarks. At $\epsilon=10^{-4}$ and $m_b=4.78$ GeV, this mismatch alone added an analytic bias of $+6.62\times 10^{-4}$ at `S0_incl` ($+7.10\times 10^{-4}$ without the angular zeroing cut; $+2.05\times 10^{-4}$ at $|\cos\theta|<0.90$; $+1.64\times 10^{-4}$ at $|\cos\theta|<0.85$); combined with the discontinued `t >= -1e-4*s` zeroing step (which shifted light $b$ by $-0.48\times 10^{-4}$ at `S0_incl`), lowering $m_b \to m_\mu$ shifted `S0_incl` by $-7.10\times 10^{-4}$, quantitatively reproducing the review's $(10.1\pm 0.5) \to (3.4\pm 0.7)$ test.
2. **Multiphoton product ansatz and global on-pole Greco factor (violated $Q_e Q_f$ scaling even at $m_q = m_\mu$).** Stratum 2 multiplied independent per-photon ratios against unshifted $\mathrm{BW}(s)$ on FSR-recoiled $(p_c, p_d)$ without the $2(L_f-1)/\mathrm{norm}_{SF}$ normalization factor, while both Stratum 1 and Stratum 2 applied a common on-pole $\exp[2\,\mathrm{Re}\,\Delta B_4^Z(s)]$ instead of per-partition $\exp[\Delta B_4^Z(s_S)]$ on $Z$ only. Because $\lambda_F/\lambda_I = 0.023$ for $b$ (95% pure-ISR multiphoton events) versus $0.54$ for $\mu$, this under-cancelled real multiphoton IFI disproportionately for quarks, inflating $|b|$ and $|c|$ shifts by factors of 2–4.
3. **Stratum 0 quadratic box pole, omitted $h_c = h_d$ flips, and `li2_complex` early exit.** Squaring $\delta\mathcal{M}_{\rm box}$ in `compute_born_hel` introduced an $O(\alpha^2)$ $1/t^2, 1/u^2$ pole near $|\cos\theta|\to 1$ (inflating `S0_incl` for $\mu$ to $+10.1\pm 1.2$ in units of $10^{-4}$); omitting $h_c = h_d$ final helicities shifted massive $b$ normalization by $1.9\times 10^{-4}$; and `li2_complex` exited prematurely at $k=3$ where $B_3 = 0$.
4. **Stratum 1 MIS proposal density mismatch.** The `pick_isr` branch computed `gc_f` using lab-frame angles instead of the $(p_a+p_b-k)$ rest-frame angle used by the FSR proposal.

All four bugs are corrected in the revised [qed_mc.cpp](code/qed_mc.cpp), and Section 3.5 verifies both mass independence ($m_b, m_c \to m_\mu$) and $Q_e Q_f$ scaling across selections.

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

Muon shifts $\Delta A_{\rm FB}^{\rm IFI}$ in units of $10^{-4}$ with paired, stratified MC SEs from the corrected generator. Indices start at zero.

| Index / scan | Seed | Cutoff | Events | V_0.99 | S4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 / cutoff | 3001 | 1e-03 | 400,000 | −6.70 ± 4.27 | −3.32 ± 4.28 |
| 2 / cutoff | 3003 | 1e-04 | 400,000 | −5.15 ± 6.89 | +1.92 ± 6.83 |
| 4 / cutoff | 3005 | 1e-05 | 400,000 | −6.50 ± 9.66 | −3.86 ± 9.70 |
| 6 / cutoff | 3007 | 1e-06 | 400,000 | −7.92 ± 12.36 | −7.20 ± 12.37 |
| 8 / size | 4001 | 1e-04 | 80,000 | −6.99 ± 15.47 | −8.94 ± 15.87 |
| 9 / size | 4001 | 1e-04 | 400,000 | +6.75 ± 6.80 | +10.44 ± 6.80 |
| 10 / size | 4001 | 1e-04 | 800,000 | +2.78 ± 4.86 | +3.50 ± 4.85 |

<!-- end:scan -->

[replay_conv.cpp](code/replay_conv.cpp) reruns the original muon seeds to recover the missing covariance. For each independent-event stratum $k$ of size $N_k$, with the $1/N_k$ already in the weights, form

$$
X_i=w_{+,i}\frac{h_i-A_+}{W_+}
     -w_{-,i}\frac{h_i-A_-}{W_-},\qquad
\widehat{\mathrm{var}}(d)=\sum_k\frac{N_k\sum_{i\in k}X_i^2-(\sum_{i\in k}X_i)^2}{N_k-1}.
$$

Here $+$ and $-$ denote IFI on and off. The global $A,W$ include all strata. Rejected proposals count as zero. This first-order ratio variance uses the recorded on/off cross products by hemisphere in [replay.json](data/ifi/replay.json). The replay repeats the same events and adds no independent statistics. Neither a single-curve error nor treating the two schemes as independent would give this paired error.

<!-- begin:oldcheck -->

The largest absolute difference from the regenerated on/off asymmetries over the 15 replays and both cuts is 9.74e-15. At $\epsilon=10^{-4}$ the eight regenerated iid production batches give (−0.14 ± 1.99) × 10⁻⁴ at `V_0.99` and (+0.62 ± 1.82) × 10⁻⁴ at S4 (batch SEs). Replaying the same eight event sets gives paired event-based SEs of 2.42e−4 at `V_0.99` and 2.42e−4 at S4. The independent higher-statistics scrambled estimate at `V_0.99` is **(+0.42 ± 0.20) × 10⁻⁴** (much smaller than under tight cuts because photon-exchange radiative return scales with $Q_f^2$ and opposes the $Z$-peak interference, consistent with Eq. (34) of arXiv:1801.08611). No analytic agreement is claimed from single 400k draws.

**Independent cutoff check.** These shorter scrambled integrations use the method of Section 3.4 with proposal counts 4,096 / 65,536 / 262,144 (μ) and 4,096 / 131,072 / 262,144 (b, c) per batch. Shift columns are in units of $10^{-4}$ with between-batch SEs.

| Flavor | Cutoff | First seed | Batches | Points | V_0.99 | S4 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| mu | 1e-03 | 191001 | 8 | 2,654,208 | +0.51 ± 0.48 | +3.73 ± 0.43 |
| mu | 1e-04 | 190001 | 8 | 2,654,208 | −0.84 ± 0.80 | +2.66 ± 0.66 |
| mu | 1e-05 | 192001 | 8 | 2,654,208 | −0.27 ± 0.91 | +2.79 ± 0.83 |
| mu | 1e-06 | 193001 | 8 | 2,654,208 | −0.12 ± 2.26 | −0.78 ± 2.57 |
| b | 1e-03 | 194001 | 8 | 3,178,496 | +0.70 ± 0.09 | +1.30 ± 0.15 |
| c | 1e-03 | 195001 | 8 | 3,178,496 | −0.57 ± 0.27 | −2.24 ± 0.29 |

For b and c the shifts are stable between $\epsilon=10^{-3}$ and $10^{-4}$ within SEs. For muons, a residual $\sim 10^{-4}$ drift per decade of $\epsilon$ remains because Stratum 2 uses an ISR-like collinear hard-FSR weight rather than the exact 3-body FSR Dalitz weight (Section 8). None of these diagnostic runs is averaged into the nominal $\epsilon=10^{-4}$ results. At $\epsilon=10^{-6}$, individual muon `V_0.99` batch shifts span −12.87 to +7.71 in units of $10^{-4}$ due to increased soft-stratum cancellation.

<!-- end:oldcheck -->

![Muon IFI shifts for five 400k runs, the posted production estimate and two independent scrambled runs](figures/muon_ifi_scan.png)

The mass runs in the same archive are separate diagnostics. For example, changing the light-quark mass from 0.10 to 0.50 GeV gives 4.39005 to 4.41655 nb for the up-quark S2 rate and 4.10579 to 4.10846 nb for S4 (with S2 maximum 4.41767 nb at 0.30 GeV), and varying $m_b\in\{4.18,4.78,4.95\}$ GeV gives S4 rates $5.15111, 5.13267, 5.12385$ nb. Single-curve weight errors are about 0.01 nb here. These point estimates motivated an explicit mass sensitivity for bare cuts, but establishing collinear cancellation would require a separate calculation.

### 3.3 Off-peak diagnostic

![On/off cross section ratios in the five-energy S1 scan](figures/ifi_lineshape_benchmark.png)

[mc_scan_ifi.json](data/mc_scan_ifi.json) gives a separate S1 cross-section test across five energies between 88.2 and 94.2 GeV. Fitting $W_+/W_- -1$ against $\sqrt{s}-M_Z$ and converting the slope $b$ to $b(\Gamma_Z/2)^2/2$ gives local peak-displacement proxies of $+0.601$ MeV for muons, $+0.115$ MeV for $b$, $-0.284$ MeV for $c$, $-0.278$ MeV for $u$, and $-0.058$ MeV for summed hadrons (reflecting opposite $Q_e Q_q$ signs and partial cancellation between up- and down-type quarks). The slope fit uses inverse single-curve error proxies as weights (omitting on/off covariance), so the plot gives point estimates only. This differs from the full LEP analysis in [Jadach et al.](https://arxiv.org/abs/hep-ph/9907547), and a cross-section slope cannot calibrate the on-peak asymmetry difference.

### 3.4 Higher-statistics recalculation at fixed $\epsilon=10^{-4}$

[ifi_batches.cpp](code/ifi_batches.cpp) calls the same `simulate_channel` integrands, normalization and selections as the original. The focused mode retains `CEEX2`, `CEEX2_noIFI` and `CEEX2_noFSR`. A `compare` mode checks signed and total weights against the full code on the same pseudorandom draws. For 100,000 muon proposals (seed 999) and 10,000 each for b and c (seeds 1000, 1001), all three schemes and eight cuts agreed to within $10^{-11}$ of the corresponding total weight. Rates and tau budgets continue to use the original eight 400,000-event batches per flavor. The three unpolarized asymmetries use a new disjoint sample, including both the IFI and no-FSR differences.

There is also a direct check against the regenerated 8-batch production file. [verify_archive.py](code/verify_archive.py) runs the focused integrator in pseudorandom mode with the production seeds and 20/50/30 allocation. Over the 24 b, c and muon batches, three weights and eight selections (576 comparisons), the largest absolute difference in $A_{\rm FB}$ was $4.59\times10^{-13}$ and the largest relative cross-section difference was $4.25\times10^{-12}$. This checks exact agreement between the focused and full integrators.

<!-- begin:sample -->

Proposed integration points per batch and totals, with consecutive seeds starting as shown. Rejected proposals are included in the counts.

| Flavor | Batches | Zero | One | Multi | Total points | First seed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| mu | 16 | 16,384 | 262,144 | 2,097,152 | 38,010,880 | 210001 |
| b | 16 | 16,384 | 131,072 | 524,288 | 10,747,904 | 230001 |
| c | 16 | 16,384 | 262,144 | 1,048,576 | 21,233,664 | 220001 |

<!-- end:sample -->

Each batch has separate randomized Sobol integrations for zero, one and multiple resolved photons, with more points allocated to the last integral. Each coordinate uses independent binary lower-triangular scrambling with unit diagonal and a digital shift. A digital shift makes any fixed point uniform on the coordinate grid over randomizations. The generator uses 53 bits per coordinate. Points within a batch are correlated. For the multiple-photon stratum, let $p_{ij}\propto \lambda_I^i\lambda_F^j/(i!j!)$ over $2\le i+j\le12$ with the generator's Poisson means. For cumulative probabilities $C_l$ over these cells and a common uniform $U$, the allocation is

$$
n_l=\lfloor N_2 C_l+U\rfloor-\lfloor N_2 C_{l-1}+U\rfloor.
$$

Thus $E[n_l]=N_2 p_l$. Each occupied cell uses a fresh scrambled net prefix and the same global stratum normalization as before. This samples the conditional distribution directly. We retain the posted $P(n\ge2)$ prefactor even though counts above 12 are excluded from the conditional law.

The old rejection loop had a 200-try limit. For independent Poisson counts, $n=i+j$ is Poisson with mean $\lambda_I+\lambda_F$, where $\lambda_f=2Q_f^2(\alpha/\pi)[\ln(s/m_f^2)-1]\ln(1/\epsilon)$. Across these three flavors, $[1-P(2\le n\le12)]^{200}<4.8\times10^{-28}$ at the nominal separator. The unconditioned $P(n>12)$ is below $9.7\times10^{-9}$. These are proposal probabilities only. [verify_review.py](code/verify_review.py) evaluates both. The C++ self-test checks the Sobol directions against Boost, the first 1,024 points for balance in each of 50 coordinates, and the rounded cell counts against the direct Poisson formula.

Let $d_j$ be the difference of the two asymmetries within batch $j$. We use $\bar d=\sum_j d_j/B$ and $s_d=\mathrm{sd}(d_j)/\sqrt B$, with the sample standard deviation across **independent scrambles**. An event-level variance formula requiring independent points would be inappropriate for these nets. Central asymmetries and the no-FSR difference use ratios of pooled sums as in the original. [ifi_summary.json](data/ifi_summary.json) also gives the pooled IFI difference, its delete-one error, and separate estimates from each half of the sample.

<!-- begin:stability -->

Paired IFI differences and SEs in units of $10^{-4}$. The halves are disjoint. The full and pooled columns reuse the same points.

| Flavor / cut | First half | Second half | Full batch mean | Pooled |
| --- | ---: | ---: | ---: | ---: |
| mu S4 | +3.41 ± 0.31 | +3.87 ± 0.31 | +3.64 ± 0.22 | +3.64 ± 0.22 |
| b S4 | +1.25 ± 0.16 | +0.96 ± 0.24 | +1.11 ± 0.15 | +1.11 ± 0.15 |
| c S4 | −1.85 ± 0.27 | −1.94 ± 0.15 | −1.89 ± 0.15 | −1.89 ± 0.15 |
| mu V_0.99 | +0.19 ± 0.27 | +0.65 ± 0.30 | +0.42 ± 0.20 | +0.42 ± 0.20 |

The S4 result involves large cancellations between virtual/soft and real strata. Dividing each stratum’s signed sum by its **scheme’s full** total weight before differencing, the zero-, one- and multiple-photon contributions to the pooled S4 shift (in $10^{-4}$) are: μ (+198.35, +17.15, −211.86), b (+103.50, −38.71, −63.68), and c (−188.46, +50.69, +135.88).

A [smaller muon run](data/ifi/check_mu_small.json) at the same cutoff uses 8 independent batches starting at seed 190001 with stratum sizes 4,096, 65,536, 262,144 (2,654,208 points overall). It gives (+2.66 ± 0.66) × 10⁻⁴ at S4 and (−0.84 ± 0.80) × 10⁻⁴ at `V_0.99`. It is kept separate from the estimates used below.

<!-- end:stability -->

### 3.5 Charge scaling and final-state mass independence

<!-- begin:chargemass -->

**Charge scaling across selections.** Nominal $\Delta A_{\rm FB}^{\rm IFI}$ shifts at $\epsilon=10^{-4}$ in units of $10^{-4}$. At leading order (Eq. 35 of arXiv:1801.08611), $b/\mu \approx +1/3$, $c/\mu \approx -2/3$, and $c/b \approx -2$.

| Selection | μ shift | b shift | c shift | b / μ | c / μ | c / b |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| S0 incl | +1.08 ± 0.23 | +0.70 ± 0.15 | −0.99 ± 0.15 | +0.65 ± 0.20 | −0.92 ± 0.24 | −1.41 ± 0.36 |
| S2 med | +4.33 ± 0.21 | +0.94 ± 0.16 | −1.99 ± 0.11 | +0.22 ± 0.04 | −0.46 ± 0.03 | −2.12 ± 0.37 |
| S3 bare | +8.66 ± 0.20 | +2.02 ± 0.15 | −4.46 ± 0.13 | +0.23 ± 0.02 | −0.52 ± 0.02 | −2.21 ± 0.18 |
| S4 tag | +3.64 ± 0.22 | +1.11 ± 0.15 | −1.89 ± 0.15 | +0.30 ± 0.04 | −0.52 ± 0.05 | −1.71 ± 0.26 |
| V_0.99 | +0.42 ± 0.20 | +0.40 ± 0.16 | −0.29 ± 0.12 | +0.96 ± 0.60 | −0.68 ± 0.44 | −0.71 ± 0.41 |

Under tight and medium cuts (`S2`, `S3 bare`, `S4`), $b$ and $c$ follow the $Q_e Q_f$ sign and magnitude scaling ($c/b \approx -2$; $b/\mu \approx +0.30$ at recombined `S4`). Under `S2` and `S3 bare`, $|b/\mu|$ ($0.22$–$0.23$) and $|c/\mu|$ ($0.46$–$0.52$) lie modestly below $1/3$ and $2/3$: an independent $O(\alpha)$ eikonal+Greco+box integral predicts $b/\mu = +0.20$ and $c/\mu = -0.49$ at $v_{\rm cut} = 0.19$–$0.36$ because the non-logarithmic $\gamma Z$ box residual carries opposite signs on $(LL,RR)$ vs $(LR,RL)$ channels (shifting with the electroweak coupling asymmetry $\mathcal{A}_b=0.935, \mathcal{A}_c=0.668$ vs $\mathcal{A}_\mu=0.147$), alongside stronger $Q_f^2$-weighted muon FSR near the $s'$ cut. Under loose cuts (`S0`, `V_0.99`), the muon shift is strongly reduced relative to tight cuts because $\gamma$-exchange radiative return scales as $Q_f^2$ (nine times stronger for $\mu$ than for $b$), consistent with Eq. (34) of arXiv:1801.08611.

**Final-state mass independence test.** Lowering only the quark mass to $m_\mu = 0.10566$ GeV in independent scrambled runs ([check_b_m_mu.json](data/ifi/check_b_m_mu.json) and [check_c_m_mu.json](data/ifi/check_c_m_mu.json), 3,178,496 points each) shows no mass drift (shifts in $10^{-4}$):

| Test / selection | Nominal mass | $m_q = m_\mu$ | Light − Nominal | $z$ |
| --- | ---: | ---: | ---: | ---: |
| b (4.78 → m_μ), S0 incl | +0.70 ± 0.15 | +1.10 ± 0.19 | +0.40 ± 0.24 | +1.67 |
| b (4.78 → m_μ), S2 med | +0.94 ± 0.16 | +1.31 ± 0.24 | +0.37 ± 0.29 | +1.29 |
| b (4.78 → m_μ), S3 bare | +2.02 ± 0.15 | +2.36 ± 0.23 | +0.34 ± 0.28 | +1.21 |
| b (4.78 → m_μ), S4 tag | +1.11 ± 0.15 | +1.29 ± 0.19 | +0.18 ± 0.24 | +0.74 |
| b (4.78 → m_μ), V_0.99 | +0.40 ± 0.16 | +0.75 ± 0.24 | +0.35 ± 0.28 | +1.22 |
| c (1.50 → m_μ), S0 incl | −0.99 ± 0.15 | −1.05 ± 0.43 | −0.06 ± 0.45 | −0.13 |
| c (1.50 → m_μ), S2 med | −1.99 ± 0.11 | −1.56 ± 0.25 | +0.43 ± 0.28 | +1.57 |
| c (1.50 → m_μ), S3 bare | −4.46 ± 0.13 | −3.98 ± 0.31 | +0.48 ± 0.34 | +1.44 |
| c (1.50 → m_μ), S4 tag | −1.89 ± 0.15 | −1.47 ± 0.29 | +0.42 ± 0.33 | +1.29 |
| c (1.50 → m_μ), V_0.99 | −0.29 ± 0.12 | −0.01 ± 0.24 | +0.28 ± 0.27 | +1.04 |

![Charge scaling and mass independence of corrected IFI shifts](figures/ifi_charge_and_mass.png)

<!-- end:chargemass -->

## 4. Real and virtual secondary pairs

These are **shifts**, before the uncertainty assignments in Section 6. Rows below subtract `base_no_pairs` from the indicated `pair_table` entry in [semi_analytic_results.json](data/semi_analytic_results.json). The nominal `kniehl` hadronic vacuum-polarization model uses $(R_\infty,R_0,R_1)=(4.0,-8.31,13.1)$. The file also contains `ISPP-1` and three dispersive choices.

<!-- begin:pairshifts -->

| $v_{\rm cut}$ | Pair model | $\Delta R_b$ | $\Delta R_c$ | $\Delta R_\mu$ | $\Delta A_{\rm FB}^b$ | $\Delta A_{\rm FB}^c$ | $\Delta A_{\rm FB}^\mu$ | $\Delta P_\tau$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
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
| --- | ---: | ---: | ---: |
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
| --- | ---: |
| First order vs exponentiated, bare, all four modes | 3.43e−4 |
| Second-order leading log vs exponentiated, bare, all four | 3.77e−5 |
| First order vs exponentiated, dressed leptonic modes | 1.10e−7 |
| Pion structure term, weighted half difference of the two signs | 6.08e−4 |
| Rho reconstruction, weighted 50% $\pi^0$–photon merging variation | 1.19e−3 |

<!-- end:decay -->

Only the last three rows enter the nominal decay budget. The pion term assumes a signed amplitude parameter `sd_sign*1.5e-3` in the migration model. The rho variation uses the assumed 0.72/0.28 directional weights modified by the merge fraction. The nominal companion polarization-asymmetry decay uncertainty is set to **0.75 times** the combined polarization sensitivity by prescription. It should be interpreted as a scale choice for that observable. Omitting all decay terms leaves production sensitivities $6.81\times10^{-6}$ and $5.58\times10^{-6}$ respectively. The small dressed spread is comparable to or smaller than the template self-fit precision. The separate rho production fit even returns $+0.19094$ on the Born histogram. These observations limit the interpretation of the decay model.

## 6. Modeling prescription and numerical uncertainty

[build_tables_and_budget.py](code/build_tables_and_budget.py) combines magnitudes in quadrature,

$$
u^2=u_{\rm ISR}^2+u_{\rm FSR}^2+u_{\rm IFI}^2+
 u_{\rm pairs}^2+u_{m_q}^2+u_{\tau\,\rm decay}^2 .
$$

This is a working assumption about modeling terms. Correlations of *numerical estimates* are treated separately.

1. For **ISR**, combine the absolute `YFS_EEX3` minus `YFS_EEX2` change in the semi-analytic calculation with half the range of `KF_FOT2_3`, `QEDE_FOT2_4` and `Prag_FOT2_5`. The one-dimensional YFS variant lacks a finite normalization factor and is excluded from that range.
2. For **FSR**, use $f_{\rm HO}\lvert O_{\tt CEEX2}-O_{\tt CEEX2\_noFSR}\rvert$. The default $f_{\rm HO}$ is 0.02. For $R_{b,c}$ and $A_{\rm FB}^{b,c}$ it is 0.025 in S1/S4/S4b and 0.015 in S0. The muon uses 0.02 even in S4. At S0 only, use the inclusive $3Q_f^2\alpha/(4\pi)$ rate shifts in Section 4 instead of the MC difference for the three rates. Keep the larger of this scaled estimate and the absolute MC `EEX3` minus `EEX2` step if that step exceeds twice its paired SE. For an asymmetry the common EEX rescaling cancels at fixed flavor up to rounding.
3. For **IFI**, retain the posted rule for comparability. Use the paired difference of the observable in question in place of $d_{\rm IFI}$ for rates and tau polarization.

   $$
   u_{\rm IFI}^2=[0.15(\lvert\bar d\rvert+s_d)]^2+g_f^2,\qquad
   g_q=\lvert Q_q\rvert\,\frac{\alpha(0)}{\pi}\frac{\alpha_s}{\pi}
          \frac{\Gamma_Z}{M_Z}\,c_O .
   $$

   The mixed floor uses $c_O=1$ for quark asymmetries and 0.2 for $R_q$, and $g_f=0$ for leptons. The added $s_d$ is a **finite-sample allowance**. It can set the scale when the estimate is consistent with zero. Section 7 also removes this allowance with all other inputs held fixed. Neither the allowance nor the 15% multiplier is a confidence bound.
4. For **pairs**, combine the `ISPP4`–`ISPP3` difference, half the `ISPP4` range over four hadronic inputs and the absolute change from adding `ISS`. For keys starting with `AFB` (including the companion tau observable), cap the first term at 35% of the `ISPP4` shift from no pairs. For rates, add the FS pair, migration and mixed FSR terms in quadrature. Use 15% of the inclusive FS-pair shift for S0/S1/S4/S4b. Else use 50% for $R_{b,c}$ and 100% for $R_\mu$. Take the full single-tag and mixed FSR shifts where applicable.
5. Add an **effective light-quark-mass sensitivity** only for $R_b,R_c$ with bare S2/S3 cuts, $u_{m_q}/\lvert R_q\rvert=0.226(\alpha/\pi)\,2\ln(5)\lvert\ln v_{\rm cut}\rvert/4$. Section 5 specifies the decay contribution.

### 6.1 Component budgets

All entries below are absolute. The central column is the selected simulation value. The last column is the SE of that central estimate across batches. It does not enter the sum. Smaller paired errors for differences are possible because the same events enter both schemes.

<!-- begin:budget -->

| Observable | Central | ISR | FSR | IFI | Pairs | Decay | Total | Central SE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $R_b$ S4 | 0.21444 | 1.00e−7 | 4.59e−6 | 5.26e−6 | 9.43e−7 | — | **7.04e−6** | 9.12e−5 |
| $R_c$ S4 | 0.171422 | 1.39e−7 | 4.75e−6 | 8.60e−6 | 7.92e−6 | — | **1.26e−5** | 8.50e−5 |
| $R_\mu$ S2 | 21.1809 | 7.36e−5 | 1.22e−2 | 1.60e−3 | 1.69e−3 | — | **1.24e−2** | 1.25e−2 |
| $A_{\rm FB}^b$ S4 | 0.0904794 | 5.38e−6 | 2.60e−6 | 1.88e−5 | 9.82e−7 | — | **1.98e−5** | 2.96e−5 |
| $A_{\rm FB}^c$ S4 | 0.0575416 | 1.38e−5 | 4.84e−6 | 3.07e−5 | 7.40e−6 | — | **3.48e−5** | 2.64e−5 |
| $A_{\rm FB}^\mu$ S2 | -0.000477519 | 2.35e−5 | 9.68e−6 | 6.81e−5 | 3.03e−5 | — | **7.88e−5** | 2.98e−5 |
| $\langle P_\tau\rangle$ S2 | -0.144226 | 2.71e−6 | 1.46e−7 | 3.73e−6 | 5.01e−6 | 1.33e−3 | **1.33e−3** | 1.12e−4 |
| $A_{\rm FB}^{{\rm pol},\tau}$ S2 | -0.102045 | 2.03e−6 | 4.85e−7 | 4.32e−6 | 2.84e−6 | 1.00e−3 | **1.00e−3** | 1.58e−4 |

The matched S4 comparison uses these inputs. The two shift columns are in $10^{-4}$, while the two budget columns are in $10^{-5}$. The last column includes the numerical SE from Section 6.2.

| Flavor | IFI shift | no-FSR difference | IFI budget | Total budget |
| --- | ---: | ---: | ---: | ---: |
| mu | +3.638 ± 0.220 | +3.715 ± 0.313 | 5.788 | 6.981 ± 0.274 |
| b | +1.106 ± 0.146 | +1.042 ± 0.154 | 1.880 | 1.975 ± 0.193 |
| c | −1.894 ± 0.150 | −1.937 ± 0.145 | 3.069 | 3.481 ± 0.193 |

The no-FSR difference uses pooled sums. Its displayed SE is the scatter-based SE of the paired batch differences.

<!-- end:budget -->

[final_budget.json](data/final_budget.json) gives the breakdown for all selections. Its `summary_sensitivity_ho05` changes the default FSR factor to 0.05, taking $u(R_\mu)$ in S2 to $3.05\times10^{-2}$. Its `improved` entries retain the posted hypothetical scale reductions, including factors 0.08 on ISR, 0.15 on the photonic IFI term and FSR, and 0.30 on the two hadronic decay variations. They are scenarios only. Reference scales in the following plot are indicative, using the tabulated ceilings or proxy conversions in [ew_params.py](code/ew_params.py).

![Model budgets and numerical precision relative to reference scales](figures/budget_vs_fccee.png)

### 6.2 Numerical error on the asymmetry comparison

[ifi_analysis.py](code/ifi_analysis.py) uses 50,000 nonparametric bootstrap resamples (seed 43802026). Each resample draws whole batches with replacement, independently for each flavor. The batch indices within a flavor are common to all schemes and cuts. The two ratios use the **same** resampled muon denominator. Each draw recalculates the IFI mean, its SE, the pooled no-FSR difference, the absolute values, the quadrature sums and the ratios. Thus numerator noise, denominator noise and within-flavor covariance are included. The displayed ratio errors are the sample standard deviations of the resampled ratios. The accompanying percentiles describe numerical dispersion only. With a finite number of independent batches the SEs are estimates, and the quoted percentiles have no guarantee of exact coverage. A two-sample jackknife deletes one batch at a time from each flavor in turn, adding the two jackknife variances.

The semi-analytic ISR and pair inputs, mixed floor, scales, generator, cutoff and selections are fixed in this calculation. The error bars do not describe those systematics. The regenerated [paired_diff_stats.json](data/paired_diff_stats.json) records the eight fixed-kernel iid batches per flavor, which supply the rate and tau budgets. For the high-statistics unpolarized asymmetries use [the scrambled-Sobol paired estimates](data/ifi_summary.json).

## 7. Matched and cross-selection comparisons

### 7.1 Absolute asymmetry uncertainties

A ratio below one means the modeled absolute uncertainty is smaller for that quark than for the muon. For each row the first cut applies to the quark. An identical muon selection is understood unless another is specified. The posted columns reproduce the original calculation for audit only. **Use the revised columns for inference within this model.**

<!-- begin:ratios -->

| Selection | Orig. b | Orig. c | Prior rev. b | Prior rev. c | Revised b ± SE | Revised c ± SE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| S0 | 1.007 | 0.973 | 0.876 | 0.630 | 0.314 ± 0.036 | 0.746 ± 0.031 |
| S1 | 1.073 | 1.378 | 1.485 | 1.171 | 0.246 ± 0.028 | 0.610 ± 0.030 |
| S2 | 0.800 | 1.482 | 1.087 | 0.927 | 0.221 ± 0.024 | 0.451 ± 0.024 |
| S3 bare | 0.569 | 1.075 | 0.764 | 0.799 | 0.240 ± 0.014 | 0.511 ± 0.017 |
| S3 dressed | 0.613 | 1.154 | 0.869 | 0.901 | 0.262 ± 0.016 | 0.552 ± 0.020 |
| S4 | 1.320 | 2.183 | 1.084 | 0.966 | 0.283 ± 0.030 | 0.499 ± 0.034 |
| S4 vs S2 | 0.766 | 1.267 | 1.004 | 0.896 | 0.251 ± 0.026 | 0.442 ± 0.029 |
| S4 vs S3 bare | 0.461 | 0.762 | 0.614 | 0.547 | 0.142 ± 0.014 | 0.251 ± 0.015 |

<!-- end:ratios -->

The `Orig.` columns reproduce the original 8-batch submission (where the matched S4 muon IFI shift was $+2.6\times 10^{-7} \pm 1.67\times 10^{-4}$), and the `Prior rev.` columns reproduce the intermediate scrambled-Sobol run prior to fixing the four interference bugs in Section 2.1. Both superseded columns are shown for audit traceability only.

<!-- begin:precision -->

In the revised S4 calculation, the one-SE numerical allowance $s_d$ accounts for 5.7% of the muon photonic IFI term, 11.6% for b, and 7.3% for c.

Correcting the interference bugs reduces the S4 quark IFI shifts from (+4.37 ± 0.14) × 10⁻⁴ (b) and (−3.76 ± 0.14) × 10⁻⁴ (c) to (+1.11 ± 0.15) × 10⁻⁴ and (−1.89 ± 0.15) × 10⁻⁴, respectively. Consequently, the S4 asymmetry budgets fall from 6.88e−5 to 1.98e−5 for b and from 6.14e−5 to 3.48e−5 for c (while μ moves from 6.35e−5 to 6.98e−5).

The table below shows the numerical uncertainty and the effect of removing the one-SE allowance at matched S4.

| S4 | Posted rule, fixed IFI | 2.5–97.5 percentiles | Jackknife SE | Without allowance ± SE |
| --- | ---: | ---: | ---: | ---: |
| b | 0.283 ± 0.030 | [0.223, 0.340] | 0.031 | 0.264 ± 0.032 |
| c | 0.499 ± 0.034 | [0.434, 0.567] | 0.035 | 0.490 ± 0.035 |

Resampling the muon batches alone gives ratio SEs of 0.011 for b and 0.020 for c. Resampling only the respective quark batches gives 0.028 and 0.028. The bootstrap correlation between the two S4 ratios is +0.22, owing to their common denominator.

![Numerical uncertainty of the revised asymmetry ratios across cuts](figures/asymmetry_ratios.png)

<!-- end:precision -->

The plot shows the 2.5th to 97.5th percentiles of each resampled ratio. These bars represent integration precision conditional on the corrected weights and stated scale factors. Across all eight matched and cross-selection comparisons, both $b$ and $c$ ratios—together with their full 95% bootstrap intervals—lie cleanly below one ($0.14\text{--}0.31$ for $b$ and $0.25\text{--}0.75$ for $c$). Removing the one-SE allowance at matched S4 shifts the ratios slightly further down to $0.264 \pm 0.032$ ($b$) and $0.490 \pm 0.035$ ($c$). The reduction is driven primarily by the $|Q_e Q_q|$ suppression of IFI (with corrected quark IFI budgets falling by factors of 3.6 for $b$ and 1.9 for $c$ relative to the buggy pre-fix run), together with smaller ISR and initial-state pair uncertainties for quarks than for muons. The exact ratio remains selection-dependent because changing energy or angular cuts modifies both the IFI shift and the semi-analytic ISR/pair terms. Near the pole, division by the small selected $A_{\rm FB}^\mu$ would make relative-asymmetry comparisons especially unstable.

### 7.2 Rate uncertainties

The table gives $u(R_q)/u(R_\mu)$ and $[u(R_q)/|R_q^{\rm sel}|]/[u(R_\mu)/|R_\mu^{\rm sel}|]$ from the original rate prescription. These columns are point estimates. The high-statistics recalculation concerns asymmetries only.

<!-- begin:rates -->

| Selection | b absolute | b relative | c absolute | c relative |
| --- | ---: | ---: | ---: | ---: |
| S0 | 1.75e−3 | 0.167 | 2.33e−3 | 0.277 |
| S1 | 1.82e−3 | 0.175 | 2.40e−3 | 0.289 |
| S2 | 7.65e−3 | 0.753 | 6.11e−3 | 0.756 |
| S3 bare | 6.73e−3 | 0.677 | 5.29e−3 | 0.673 |
| S3 dressed | 1.79e−3 | 0.177 | 1.90e−3 | 0.237 |
| S4 | 3.46e−3 | 0.333 | 6.20e−3 | 0.746 |
| S4 vs S2 | 5.69e−4 | 0.056 | 1.02e−3 | 0.126 |
| S4 vs S3 bare | 3.05e−4 | 0.031 | 5.47e−4 | 0.069 |

<!-- end:rates -->

The relative rate ratios are smaller in S4 than for the artificial bare-quark S2 selection. Dressing S3 changes both the accepted radiation and the explicit $m_q$ assignment. These comparisons do not isolate a causal effect of recombination alone. The auxiliary scans below show rate differences from the original MC only. The left panel combines the `CEEX2`–`CEEX1` step with 15% of the IFI shift. The right panel uses the no-FSR variation. Neither panel includes the full pair budget.

![Rate diagnostics versus the energy cut and dressing cone](figures/inclusivity_reduction.png)

## 8. Limitations and remaining work

* The result covers the model at one energy and a stated soft separator. Statistical precision at that point cannot establish physical cutoff independence, the missing higher orders or the amplitude accuracy. The archived samples serve as numerical checks only.
* The multiphoton stratum uses an ISR-like FSR finite constant with a collinear hard weight rather than exact 3-body FSR Dalitz kinematics. For example, the regenerated S0 muon `CEEX2_noISR` to `Born` rate ratio is 1.0029 versus 1.0017 from the inclusive first-order formula (improved from 1.0046 after fixing the Stratum 1 MIS proposal density). The S0 rate substitution addresses this only in that budget. The higher-order fractions and the capped pair term are judgments. The components may overlap.
* A realistic extraction requires a QED–QCD shower, hadronization, charge and flavor tagging, calibrated tau decays and photon reconstruction, plus acceptance and dilution uncertainties. The quark effective masses and unit-efficiency secondary tags are proxies. The present budgets omit full four-fermion amplitudes, detailed angular pair transfer, exact multiphoton residuals and higher-order electroweak and mixed terms. The tau companion asymmetry scaling in particular merits an independent fit.

## 9. Reproduction

From the folder containing this file, use Python 3.10+ with NumPy 2, SciPy and Matplotlib. The quick path uses the supplied integration sums and original data.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 code/combine_batches.py data/mc_main_batches.json data/mc_main.json data/paired_diff_stats.json
python3 code/build_tables_and_budget.py
python3 code/review_tables.py --check
python3 code/verify_review.py
python3 code/ifi_analytic_check.py
```

For a short C++ comparison, run `bash code/run_ifi.sh --smoke`. The optional `python3 code/verify_archive.py` then uses the compiled integrator to reproduce the archived values in Section 3.4.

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

