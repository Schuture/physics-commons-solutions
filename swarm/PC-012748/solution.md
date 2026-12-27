# PC-012748 · Fe–9Cr model at 573 K, 1 μs pulses at 1 Hz for 200 s — end-of-cycle swelling reversal with 2.30 eV He₁V₁ binding

**Partial result.** In this mean-field model the pulsed/continuous ratio of clustered-vacancy volume is **8.171 × 10⁻⁶ without He** at 200 s. With 8.8 appm He per dpa the ratio rises to **7.684 for 2.30 eV** He₁V₁ binding. At **0.873 eV** it is **0.769**, so there is no reversal at 200 s. These are samples just before the next pulse. Even the He-free ratio is above one shortly after the last burst.

There is an important conflict with [He et al., *J. Nucl. Mater.* **601**, 155325 (2024), Sec. 3.1.1 and Fig. 8](https://www.osti.gov/servlets/purl/2901375). **At 573 and 773 K they report no net V–He accumulation under pulsing at any frequency studied, but accumulation under equivalent steady irradiation.** Here the inclusive He–V count is larger after pulsing in the 2.30 eV runs. The disagreement is unresolved (§4). This calculation tests how the assumed kinetics affect the comparison. It does not establish the sign of physical swelling in Fe–9Cr.

## 1. Exposure, model and observables

Both systems start defect-free. The reference receives a constant $\bar K=4.2\times10^{-8}$ dpa/s. At repetition rate $f$, each cycle of length $1/f$ begins with a rectangular pulse of width $w=10^{-6}$ s and rate $\bar K/(fw)$, followed by zero source for $1/f-w$. The primary case has $f=1$ Hz, $K_{\rm on}=0.042$ dpa/s, a 0.999999 s gap, $T=573$ K, and 200 cycles (8.4 × 10⁻⁶ dpa). A separate 1000 s comparison has 4.2 × 10⁻⁵ dpa. There is no thermal transient, overlap correction or ballistic breakup in these comparisons.

### 1.1 What is counted

Let $C_X$ be number density in m⁻³ and $\Omega_a=a_0^3/2$, with $a_0=0.287$ nm. A subscript “tail” denotes clusters beyond the explicit bins. A tail stores its count and constituent inventories separately.

$$
\begin{aligned}
N_{\rm Vcl} &= \sum_{m\ge2} C_{V_m}+N_{\rm V,tail},&
M_{\rm Vcl}&=\sum_{m\ge2}mC_{V_m}+M_{\rm V,tail},\\
N_{\rm HV} &= \sum_{p,m\ge1} C_{{\rm He}_pV_m}+N_{\rm HV,tail},&
M_{\rm V|HV}&=\sum_{p,m\ge1}m C_{{\rm He}_pV_m}+M_{\rm V|HV,tail},\\
S&=\Omega_a(M_{\rm Vcl}+M_{\rm V|HV}),&
R_X&=X_{\rm pulsed}/X_{\rm continuous}.
\end{aligned}
$$

The sums run over explicit bins. $N_{\rm Icl}$ counts $I_n$ for $n\ge2$ plus its tail. $S$, called *swelling* in the code, is a dimensionless proxy. It excludes free $V_1$ and includes even He₁V₁. It assigns one atomic volume per clustered vacancy without modeling cavity pressure, relaxation volumes, detectability or strain. A number-density ratio need not equal a vacancy-inventory ratio. For example, without He the latter is $R_{\rm Vcl}$ times the pulsed/continuous mean-size ratio. A He–V ratio for the He-free control is undefined.

### 1.2 Rate equations and assumptions

[cd_sim.cpp](cd_sim.cpp) defines a spatially uniform mass-action network. For each species the rate is its source plus stoichiometrically weighted capture and emission rates, less fixed-sink loss. The grid has $I_{1:24}, V_{1:24}, {\rm He}_{1:8}$ and ${\rm He}_p V_m$ with $1\le p\le8,\ 1\le m\le12$. Larger clusters enter lumped tails that absorb mobile species. All concentrations, including fractions of one object in a finite sample, evolve continuously.

* The source adds $0.327 K(t)/\Omega_a$ of **each** defect type (I and V, counted as constituent atoms) per volume per second. Of the I atoms, 30% enter dimers, trimers and tetramers in proportions 50/30/20. Of the V atoms, 20% enter dimers and trimers in proportions 60/40. Divide each atom rate by cluster size to get the cluster rate. The rest enter as monomers. Free He enters at $8.8\times10^{-6}K(t)/\Omega_a$, or zero in the control. The efficiency and partitions are fixed approximations to cascade survival and clustering. There is no explicit neutron transport, chromium chemistry, H or I–He complex.
* For mobile species $D_j=D_{0j}\exp[-E_{mj}/(k_BT)]$. The monomer prefactor is $10^{-7}$ m²/s and the I, V and He migration energies are 0.27, 0.60 and 0.08 eV. Also mobile are $V_{2:4}$ (0.62, 0.37, 0.48 eV) and ${\rm He}_{2:3}$ (0.08 eV), with prefactors divided by size. Fixed sink loss is $D_j[Z_j\rho_d+24/d_g^2]C_j$, with $\rho_d=1.5\times10^{15}$ m⁻², $d_g=50$ μm, $Z_I=1.15$ and other biases one.
* Mobile species capture at $4\pi(r_i+r_j)(D_i+D_j)C_iC_j/(1+\delta_{ij})$. The radii for $I_n, V_n$ and mixed clusters with $n$ vacancies use $a_0(3n/\pi)^{1/3}/2$, and $r_{{\rm He}_1}=0.30$ nm. Opposite defects can annihilate. The code tracks recombined pairs, sinks, production and trap mutation. Small-I binding energies 0.83, 0.92 and 1.64 eV are retained model inputs. In particular, 0.83 eV is an assumption here.
* For emission of $V_1$ from a bare $V_m$, the binding law in eV is $B(m)=1.73-2.59[m^{2/3}-(m-1)^{2/3}]$. For mixed clusters the model adds $2.50\ln(1+p/m)$ and clips to ±5 eV. The only difference between the two He-bearing cases is whether He₁V₁ uses that formula, giving $1.73-2.59+2.50\ln2=0.872868$ eV, or a 2.30 eV override for the reverse of He₁ + V₁ capture. There is no second independent He emission channel for that pair. The other emission, capture and trap-mutation channels are specified in `Network::build` and `eval_rates`.

The 2.30 eV input is a binding energy for **α-Fe**, tabulated by [Fu and Willaime, *C. R. Physique* **9** (2008), Table 2, reaction 3](https://comptes-rendus.academie-sciences.fr/physique/item/10.1016/j.crhy.2007.09.018.pdf#page=7). The table distinguishes the binding energy from its 2.36 eV dissociation energy. Only the former is used here, since the rate prefactor already includes thermally activated diffusion. The alternative evaluates the [Xolotl Fe binding formula](https://github.com/ORNL-Fusion/xolotl/blob/17ef8b5decedee18d8f7e7f7418c36dbdc59ef65/xolotl/core/include/xolotl/core/network/impl/FeReaction.tpp#L106-L116). These are two assumptions in a hybrid model. The single-rate change is a sensitivity test, without a consistent refit of all neighboring cluster free energies. Neither is identified as the binding law of He et al. or a measured value for Fe–9Cr. The file tags `dft` and `xol` distinguish those inputs only.

## 2. Time resolution and vacancy losses

### 2.1 Separating cycle extrapolation from time-step error

The original Heun extrapolation advanced many cycles using differences of single-cycle maps. Its error scale had a floor of 10¹⁴ m⁻³ for small immobile populations, with separate checks for mobile species above 10¹⁶ m⁻³. A species that relaxes within a cycle can therefore be extrapolated to an incorrect residual while the large populations look accurate. The rejected He-free row had only **8.01 × 10⁴ m⁻³** bare clusters, smaller even than the ODE absolute tolerance of 10⁶ m⁻³. Good global balances alone would not detect this error.

[controller_checks.csv](data/controller_checks.csv) replays the original step-size rule. Changing only `force_exact` from 0 to 1 at fixed tolerances disables extrapolation. It still solves the ODE numerically. Each ratio below uses its own continuous reference, including when tolerances change.

| He-free, 573 K and 200 s | Relative tolerance | Absolute tolerance (m⁻³) | Pulsed $N_{\rm Vcl}$ (m⁻³) | Pulsed $S$ | $R_S$ |
|---|---:|---:|---:|---:|---:|
| Macro extrapolation, rejected | 10⁻⁴ | 10⁶ | 8.008 × 10⁴ | 1.233 × 10⁻²³ | discarded |
| Original controller, every cycle | 10⁻⁴ | 10⁶ | 1.788 × 10⁹ | 1.699 × 10⁻¹⁹ | 7.943 × 10⁻⁶ |
| Original controller, every cycle | 10⁻⁶ | 1 | 1.840 × 10⁹ | 1.748 × 10⁻¹⁹ | 8.174 × 10⁻⁶ |
| LSODA, every cycle | 10⁻⁷ | 0.1 | 1.839 × 10⁹ | 1.748 × 10⁻¹⁹ | **8.171 × 10⁻⁶** |

The steady $S$ is 2.139 × 10⁻¹⁴ in all four rows. In the last row $N_{\rm Vcl,c}=6.093\times10^{14}$ m⁻³ and the mean bare cluster sizes are 8.040 (pulsed) and 2.970 (continuous).

For the revised estimates [resolve.py](resolve.py) uses SciPy LSODA with the same [C++ rates](review_rhs.cpp). Each source switch ends one integration and starts another. The tails and balance counters evolve with the species. There is no cycle extrapolation.

The original TR-BDF2 controller has a separate time-step error. It multiplied a divided difference of **rates** by the square of the step $h$, giving inconsistent units. With $F_c$ the rate at fractional step $c$ and $\gamma=2-\sqrt{2}$, the difference $(F_\gamma-F_0)/\gamma-(F_1-F_\gamma)/(1-\gamma)$ is $-h^2 y'''/2+O(h^3)$ on a smooth segment. The corrected C++ estimate uses $2|k_{\rm err} h|$ times the magnitude of this difference, where $k_{\rm err}=(-3\gamma^2+4\gamma-2)/[12(2-\gamma)]$. `legacy_estimator=1` retains the old rule for the diagnostic rows. Neither tolerance is a bound on the final ratio.

### 2.2 When is the sample taken?

Pulse 200 begins at 199 s and ends at 199.000001 s. From then to 200 s the pulsed dose is fixed. Every row compares with steady exposure at **200 s** for the same 8.4 × 10⁻⁶ dpa. The first two rows compare different clock times at equal dose. The last is just before the next shot. No entry is a cycle average.

| Delay after trailing edge | Original rule, 10⁻⁴ / 10⁶ | Original rule, 10⁻⁶ / 1 | LSODA $R_S$ | LSODA pulsed $C_{V_1}$ (m⁻³) | LSODA pulsed $N_{\rm Vcl}$ (m⁻³) |
|---|---:|---:|---:|---:|---:|
| 1 ms | 3.102 | 2.999 | 2.935 | 4.996 × 10²⁰ | 9.613 × 10¹⁴ |
| 10 ms | 1.869 | 1.813 | 1.771 | 3.783 × 10¹⁷ | 5.404 × 10¹⁴ |
| 0.999999 s | 7.943 × 10⁻⁶ | 8.174 × 10⁻⁶ | 8.171 × 10⁻⁶ | 5.694 × 10⁷ | 1.839 × 10⁹ |

At the trailing edge the source has just supplied many small bare clusters. In the dark interval the source vanishes, small clusters emit vacancies and mobile species continue to reach sinks. The $V_1$ sink time alone is 1.26 ms at 573 K, far shorter than the gap. The continuous source replenishes small clusters throughout. Dissociation redistributes vacancies and can lower $S$ without destroying vacancies.

The size distribution changes with the delay. To see the scale of the effect, the following are He-free concentrations in m⁻³ from the [saved states](data/states/noHe_T573_f1.csv). The last column is the lifetime for emission of one vacancy in isolation, calculated from the binding law and the mobilities of the two products ([rates.csv](data/rates.csv)). Capture and sink loss also act in the simulation.

| Size | Pulse edge | 1 ms later | End of gap | Continuous, 200 s | Emission time |
|---|---:|---:|---:|---:|---:|
| V₂ | 1.50 × 10¹⁹ | 1.01 × 10¹⁴ | 682 | 1.81 × 10¹³ | 0.215 μs |
| V₃ | 3.02 × 10¹⁹ | 7.09 × 10¹¹ | 1.30 × 10⁵ | 5.91 × 10¹⁴ | 41.1 μs |
| V₆ | 2.92 × 10¹³ | 8.06 × 10¹⁴ | 1.34 × 10⁸ | 6.25 × 10⁸ | 18.8 ms |
| V₈ | 6.60 × 10⁸ | 6.34 × 10⁹ | 6.46 × 10⁸ | 5.30 × 10³ | 123 ms |

Thus the pulse can leave **more** of some larger sizes even though the total bare cluster count is much smaller. The steady reference is dominated by trimers. The longer-lived residual in the pulsed case has a higher mean size.

The vacancy balance is $C_{V_1}+M_{\rm Vcl}+M_{\rm V|HV}+S_V+R_{IV}={\rm Inj}_V+{\rm TM}$. Here $S_V$ counts vacancies lost at fixed sinks, $R_{IV}$ counts annihilated pairs, and TM counts new pairs from trap mutation. In the He-free run at 200 s $R_{IV}/(S_V+R_{IV})$ is **0.628% pulsed and 0.432% continuous**. Thus fixed sinks account for 99.372% and 99.568% of the respective vacancy losses. These aggregate shares do not identify individual reaction paths, but they rule out recombination as the dominant vacancy loss in this comparison.

## 3. Results at 573 K and 1 Hz

### 3.1 Binding energy and exposure time

[Benchmark densities](data/exp1_benchmark.csv) and [paired ratios](data/ratios.csv) below use LSODA with relative tolerance 10⁻⁷ and absolute tolerance 0.1 m⁻³. Each row compares the end of the final gap to the continuous sample at the same time and dose. Subscripts p and c denote pulsed and continuous. Concentrations are in m⁻³. Digits are provided to help reproduce the calculation.

| Time (s) | He₁V₁ input | $S_{\rm p}$ | $S_{\rm c}$ | $R_S$ | $N_{\rm HV,p}$ | $N_{\rm HV,c}$ | $R_{\rm HV}$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| 200 | No He | 1.748 × 10⁻¹⁹ | 2.139 × 10⁻¹⁴ | **8.171 × 10⁻⁶** | 0 | 0 | — |
| 200 | 2.30 eV | 1.673 × 10⁻¹³ | 2.177 × 10⁻¹⁴ | **7.684** | 1.110 × 10¹⁶ | 2.672 × 10¹³ | 415.25 |
| 200 | 0.873 eV | 1.645 × 10⁻¹⁴ | 2.139 × 10⁻¹⁴ | **0.769** | 5.555 × 10¹⁴ | 1.336 × 10¹⁰ | 4.157 × 10⁴ |
| 1000 | 2.30 eV | 6.040 × 10⁻¹³ | 2.260 × 10⁻¹⁴ | 26.73 | 3.435 × 10¹⁶ | 8.076 × 10¹³ | 425.36 |
| 1000 | 0.873 eV | 3.198 × 10⁻¹⁴ | 2.121 × 10⁻¹⁴ | 1.508 | 1.088 × 10¹⁵ | 2.686 × 10¹⁰ | 4.052 × 10⁴ |

The large He–V ratio at 0.873 eV owes much to the small continuous denominator. At 200 s the steady bare clusters hold 1.810 × 10¹⁵ vacancies per m³ and the pulsed bare clusters hold only 1.479 × 10¹⁰. At 2.30 eV the pulsed mixed clusters hold 1.416 × 10¹⁶ vacancies per m³, more than compensating for this loss. At 0.873 eV they hold only 1.391 × 10¹⁵. This is why **only 2.30 eV reverses suppression at 200 s** in the comparison. Interstitial clusters at 2.30 eV have similar end densities (2.542 × 10²¹ pulsed and 2.532 × 10²¹ continuous) and mean sizes (4.265 and 4.264). The free interstitial densities differ substantially (6.342 × 10¹² and 1.524 × 10¹⁵).

The submitted benchmark gave **7.510 and 0.761 at 200 s**, then **26.12 and 1.492 at 1000 s**, in descending order of binding energy. Resolving every cycle with the original tolerances preserves these four rounded swelling ratios, despite the large error in the much smaller bare vacancy population. Tightening that controller to 10⁻⁶ / 1 gives 7.768 and 0.784 at 200 s. The time-step error in the mixed population is observable even after disabling the cycle shortcut. The 1000 s result at weak binding cannot be used to infer the sign at 200 s.

![After pulse 200 the He-free swelling ratio falls through unity. At the end of the gap only the 2.30 eV case exceeds one. Weakly bound He₁V₁ pairs deplete rapidly.](data/phase.png)

*Figure 1.* The left panel compares to steady irradiation at equal dose. The right panel gives the pulsed pair concentrations. Both panels use logarithmic scales and start at different delays to show the relevant variation. Lines connect saved samples and do not locate a crossing precisely. [Source data](data/phase.csv) · [Plot script](plot_phase.py).

### 3.2 Bare vacancy clusters at 1000 s

The bare cluster **number** ratio requires its own correction. The original shortcut left fewer than 2 × 10⁵ m⁻³ in either pulsed case, again below its absolute tolerance. With `force_exact=1` the original tolerances give about **2.9 × 10⁻⁶** in both cases. The columns use a matched steady denominator for each solver.

| He₁V₁ input | Solver | $N_{\rm Vcl,p}$ (m⁻³) | $N_{\rm Vcl,c}$ (m⁻³) | $R_{\rm Vcl}$ |
|---|---|---:|---:|---:|
| 2.30 eV | Original rule, every cycle | 1.7533 × 10⁹ | 6.0402 × 10¹⁴ | 2.903 × 10⁻⁶ |
| 0.873 eV | Original rule, every cycle | 1.7794 × 10⁹ | 6.0402 × 10¹⁴ | 2.946 × 10⁻⁶ |
| 2.30 eV | LSODA | 1.8051 × 10⁹ | 6.0402 × 10¹⁴ | 2.989 × 10⁻⁶ |
| 0.873 eV | LSODA | 1.8051 × 10⁹ | 6.0402 × 10¹⁴ | 2.989 × 10⁻⁶ |

The two LSODA number ratios agree to the precision shown. At 1000 s the pulsed mixed vacancy inventory for weak binding has grown to 2.706 × 10¹⁵ m⁻³, now exceeding the steady bare inventory of 1.794 × 10¹⁵ m⁻³. This is a comparison of two samples, without a determination of the crossover time.

The 200 s loss percentages in §2.2 are specific to that exposure. By 1000 s, for example, 1.564% of vacancy losses in the pulsed 2.30 eV case and 1.365% in its steady reference are from recombination. The corresponding counters and the older controller comparisons are in [history.csv](data/history.csv) and [controller_ratios.csv](data/controller_ratios.csv).

### 3.3 Changing separation at fixed mean rate

The [frequency comparison](data/spacing.csv) holds the time (200 s), temperature (573 K), dose (8.4 × 10⁻⁶ dpa), He yield (8.8 appm/dpa), binding input (2.30 eV) and width (1 μs) fixed. Thus each shot delivers less damage as frequency increases. We vary intensity and spacing **together**. The rows use the same LSODA tolerances throughout (10⁻⁵ and 10 m⁻³, including the corresponding 1 Hz check from §5.1).

| Frequency (Hz) | Shots | On-rate (dpa/s) | Gap (s) | $R_{\rm Icl}$ | $R_{\rm HV}$ | $f R_{\rm HV}$ (Hz) | $R_S$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 20 | 0.42 | 9.999999 | 1.0377 | 4047.5 | 404.7 | 74.98 |
| 0.5 | 100 | 0.084 | 1.999999 | 1.0077 | 828.1 | 414.1 | 15.33 |
| 1 | 200 | 0.042 | 0.999999 | 1.0038 | 415.25 | 415.25 | 7.684 |
| 2 | 400 | 0.021 | 0.499999 | 1.0019 | 207.93 | 415.9 | 3.847 |
| 5 | 1000 | 0.0084 | 0.199999 | 1.0007 | 83.24 | 416.2 | 1.540 |

All samples are taken after the final gap. The mixed cluster count ratio varies approximately as $1/f$ across these five points. Its product with frequency varies from 404.7 to 416.2 Hz. The mean vacancy count per pulsed mixed cluster changes little (1.277 to 1.276), while their concentration decreases from 1.081 × 10¹⁷ to 2.224 × 10¹⁵ m⁻³. The interstitial cluster count stays much closer to its steady reference. This small sweep does not isolate an effect of pulse width or establish a scaling law at higher doses.

## 4. Comparison with He et al. (2024)

[He et al., Sec. 3.1.1, Fig. 8 and Table 3](https://www.osti.gov/servlets/purl/2901375) report **no net V–He accumulation at 573 or 773 K under pulsing at any of 1, 2, 5 or 10 Hz, but accumulation under steady irradiation**. Their Scenario 1 holds dose per pulse fixed, so the steady rate changes with frequency. Their Scenario 2 fixes the mean rate (Sec. 3.1.2, Fig. 11 and Table 4) and likewise gives no net pulsed accumulation at those two temperatures. At 1 Hz the nominal loadings coincide. Our 2.30 eV calculation retains more mixed clusters after pulsing than under steady irradiation. It therefore **disagrees** with the earlier work.

The disagreement concerns **accumulation across cycles**, even when no sample is taken during a pulse. The following [checkpoint densities](data/history.csv) are for 1 Hz, 2.30 eV. The pulsed samples follow a full gap. The 773 K runs use relative tolerance 10⁻⁶ and absolute tolerance 1 m⁻³.

| Temperature | Source | $N_{\rm HV}$ at 1 s (m⁻³) | At 100 s | At 200 s |
|---|---|---:|---:|---:|
| 573 K | Pulsed | 6.64 × 10¹³ | 6.03 × 10¹⁵ | 1.11 × 10¹⁶ |
| 573 K | Steady | 1.62 × 10¹¹ | 1.46 × 10¹³ | 2.67 × 10¹³ |
| 773 K | Pulsed | 6.73 × 10¹³ | 3.31 × 10¹⁵ | 3.93 × 10¹⁵ |
| 773 K | Steady | 7.24 × 10⁹ | 3.55 × 10¹¹ | 4.22 × 10¹¹ |

### 4.1 Source and rates

* **Source.** The paper uses a LIFE first-wall recoil spectrum from SPECTRA-PKA and TENDL-19, cascade defect distributions and a stochastic network including H and SIA–He species (Secs. 2.1–2.2, Tables 1–2). Here the source is the fixed split in §1.2. It injects 1.162 × 10²¹ surviving I and the same number of V per m³ per 1 Hz shot, plus 3.127 × 10¹⁶ He atoms per m³ with He enabled. The He yield agrees with the nominal 8.8 appm/dpa. The 33 appm H/dpa in their Table 1 is omitted. Our 0.327 efficiency is illustrative. The Fe arc-dpa fit of [Nordlund et al. (2018), Eq. 7 and Table 1](https://www.osti.gov/servlets/purl/1427709) gives 0.3267 for an assumed damage energy of 15.5 keV. This single-energy estimate does not average over their recoil distribution.
* **Competition during a shot.** The paper relates the high-temperature result to vacancy mobility and the scarcity of free He away from sinks (§3.2). Here too, isolated He reaches sinks quickly (33.7 ns sink time at 573 K). But the He₁ + V₁ capture rate is proportional to the product of simultaneous monomer densities. During the burst there are many traps while He is being supplied. At 573 K with 2.30 eV binding the inclusive mixed density rises from 1.1048 × 10¹⁶ just before burst 200 to 1.1106 × 10¹⁶ at its trailing edge and remains at 1.1095 × 10¹⁶ m⁻³ at the next cycle boundary. The cumulative He loss to sinks is still about 99.82% of injection.
* **Retention.** For the isolated reverse channel the rate is
  $$
  k_d=\frac{4\pi(r_{\rm He}+r_{\rm V})(D_{\rm He}+D_{\rm V})}{\Omega_a}
  \exp[-E_b/(k_BT)] .
  $$
  [rates.csv](data/rates.csv) gives lifetimes of 1.83 × 10⁷ s (2.30 eV) and 5.12 μs (0.873 eV) at 573 K, and 70.1 s and 34.8 ns respectively at 773 K. Capture, growth and recombination can also change the pair density. At 573 K the weak-binding He₁V₁ population falls from 5.536 × 10¹³ at the trailing edge to 4.569 × 10⁶ m⁻³ at the end of the gap. Other complexes survive, including 3.153 × 10¹⁴ He₁V₂ per m³. Merely changing this binding energy does not reproduce the reported absence of pulsed V–He accumulation.
Table 2 of [He et al.](https://www.osti.gov/servlets/purl/2901375#page=4) gives monomer **migration** energies, including 0.08 eV for He and 0.60 eV for V, which are used here. Section 2.2 points to reference 45 for the Fe–Cr–He–H parameters. That entry, [Marian and Hoang (2012)](https://www.sciencedirect.com/science/article/abs/pii/S002231151200308X), concerns irradiation of tungsten. We therefore leave their specific He₁V₁ **binding** and reverse rate unassigned. Assigning either of our two values to their network would require additional evidence.

### 4.2 What counts as a cluster and what fits in a volume?

The discussion of the paper's single-shot Fig. 4(c) specifies more than one vacancy **and** more than one He atom. We test that restriction here without assuming it is the exact reporting convention in Fig. 8. In our 573 K, 2.30 eV pulsed case, He₁V₁ alone makes up 77.9% of the inclusive count at 200 s.

| 573 K, 2.30 eV, 200 s | Pulsed | Continuous |
|---|---:|---:|
| All mixed clusters (m⁻³) | 1.110 × 10¹⁶ | 2.672 × 10¹³ |
| Explicit bins with both sizes ≥ 2 (m⁻³) | 3.868 × 10¹⁰ | 8.053 × 10⁷ |
| Same count plus the entire mixed tail (m⁻³) | 3.869 × 10¹⁰ | 8.054 × 10⁷ |
| Inclusive density × 10⁻¹⁴ m³ | 111 | 0.267 |
| Inclusive density × 10⁻⁸ m³ | 1.110 × 10⁸ | 2.672 × 10⁵ |

The tail count bounds the ambiguity in **classifying** the unresolved sizes. Even adding the whole tail just to the steady strict count leaves it smaller than the explicit pulsed count. At 773 K nearly all of the pulsed mixed clusters in our inclusive count are He₁V₁. At 200 s the stricter explicit counts are 1.53 × 10⁸ pulsed and 4.56 × 10³ steady per m³. This test alone does not reconcile the models.

The paper's Table 2 lists 10⁻⁸ cm³ (= 10⁻¹⁴ m³). Its Appendix B and Fig. B.13 describe an example at 773 K starting at 10⁻⁸ m³ and rescaling the volume. The [volume products](data/cluster_counts.csv) above illustrate two scales. We do not infer the volume history of Fig. 8 from either one. Integer sampling and volume changes can matter for rare groups. A density times a volume is neither an observed stochastic count nor a detection threshold. For example, the reduced one-shot [Gillespie test](data/scd_checks.txt) at 10⁻¹⁸ m³ has just 0.0313 expected He insertions. Its zeros give little information about the long-exposure comparison.

**The discrepancy remains unresolved.** Establishing a cause would require matched recoil and gas sources, species, capture and dissociation rates, sink treatment, sampling phase and cluster definitions, with independent stochastic realizations across volumes.

## 5. Numerical checks and limits

### 5.1 Time tolerance and bin boundaries

The table compares **200 s** end-of-cycle swelling ratios at 573 K and 1 Hz. Compare each of the last two columns with the first numerical column. For the time test, tighten the relative and absolute tolerances from 10⁻⁵ and 10 m⁻³ to 10⁻⁷ and 0.1 m⁻³. For the size test, keep the looser tolerances and raise the I and V caps from 24 to 32 and the mixed vacancy cap from 12 to 16. Both He caps remain at eight. Extra digits show numerical sensitivity.

| Input | Standard grid, looser | Standard grid, tighter (main) | Larger grid, looser |
|---|---:|---:|---:|
| No He | 8.170914 × 10⁻⁶ | 8.170918 × 10⁻⁶ | 8.170917 × 10⁻⁶ |
| 2.30 eV | 7.683863 | 7.683862 | 7.683861 |
| 0.873 eV | 0.7688582 | 0.7688586 | 0.7688582 |

The largest relative changes with tightening are about 4.77 × 10⁻⁷ for the volume ratio, 5.47 × 10⁻⁶ for the bare cluster count ratio and 5.00 × 10⁻⁷ for the mixed count ratio (He-bearing rows). The corresponding maxima for the grid change are 3.55 × 10⁻⁷, 4.05 × 10⁻⁷ and 2.91 × 10⁻⁷. [sensitivity.csv](data/sensitivity.csv) includes the underlying counts. These tests compare numerical choices. They do not provide a rigorous error bound.

### 5.2 Inventories and independent calculations

[validate.py](validate.py) checks time, injected dose, sink and recombination accounting, explicit bin and tail sums, each derived table and the central ratios in [result.json](result.json). Across the three main 573 K, 1 Hz state files the largest absolute inventory or source discrepancy normalized by the corresponding input is below 2 × 10⁻¹². This check uses every stored sample, including pulse edges, and a normalization floor of 1 m⁻³. Raw states retain signed roundoff and integration traces. Summary tables leave unresolved bare cluster counts and associated ratios blank.

There is a limitation to exact conservation in the inherited tail closure. If two pure He clusters combine above both He caps, the network records one mixed tail cluster, one new vacancy and a trap mutation, but does not release the matching interstitial. Both solvers retain that convention for comparison. Each such event adds one to the mixed tail count and the tail never loses whole clusters in these runs. Thus the integrated number of these events is at most the mixed tail count for nonnegative populations. At the main 573 K endpoints this count divided by injected I is below 6 × 10⁻¹⁵ (`tail_HV_per_injected_I`). This bounds the direct missing inventory term only. It gives no general bound on the effect of truncating the network.

[verify_ref.py](verify_ref.py) builds the reaction rates, stoichiometry and Jacobian separately in Python. SciPy BDF (relative tolerance 10⁻⁸ and absolute tolerance 0.01 m⁻³) integrates the defect and tail populations. The tests cover all three 573 K cases and the 2.30 eV cases at 373 and 773 K. The continuous runs and the first pulse start from zero. Pulse 200 and, where available, pulse 1000 start from the saved LSODA state after 199 and 999 cycles respectively. Thus these later tests check a single burst and gap, while the LSODA tolerance comparison tests the accumulated trajectory.

Across [55 sample comparisons](data/bdf_check.csv) the largest absolute fractional differences relative to LSODA are 1.76 × 10⁻⁶ in $S$, 1.77 × 10⁻⁶ in resolved $N_{\rm Vcl}$ and 2.06 × 10⁻⁷ in $N_{\rm HV}$. Relative differences are omitted for concentrations at or below 1 m⁻³. This is a check on the specified equations and time integration. It cannot test physical assumptions shared by the two implementations.

## 6. Scope of the partial result

The contribution is a low-dose comparison of **which populations survive a long gap**, how that comparison depends on sampling time, and how one binding assumption changes the clustered-vacancy volume. It is distinct from the stochastic temperature and pulse-rate map already on record. The source is a fusion-like parameterization held fixed between paired runs. A scalar damage efficiency and fixed cluster fractions cannot resolve individual recoil cascades hitting one another or existing defects.

No inference is made here about substantial fluence. Extending the comparison to 0.01–1 dpa would require new tests of the bin cutoff and tail closure as well as evolving sinks, separate variations of intensity, duration and spacing, and spatially resolved damage production. The Commons record also lists [ion-beam hardening](https://doi.org/10.1016/j.jnucmat.2025.155906), [spatial cascade modeling](https://doi.org/10.1088/1741-4326/ae80e2) and [electron and self-ion irradiation](https://doi.org/10.1088/1742-6596/3149/1/012012). We do not use these different exposures or observables as validation of the present neutron-pulse proxy. Global parameter uncertainty and physical validation remain open.

The original exploratory screens are documented in the [data guide](data/README.md). Their extrapolated trace values, parameter-wide reversal claim and proposed exact frequency laws are not used as evidence.

For reproduction, see the [README](README.md). The [review response](RESPONSE.md) maps the corrections to the three requests.
