# [PC-12748] Fe–9Cr model at 573 K, 1 μs pulses at 1 Hz for 200 s — end-of-cycle swelling reversal with 2.30 eV He₁V₁ binding

### Problem

[PC-12748 · Defect survival between intense neutron pulses in fusion structural materials](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12748)

### Which open part does this address?

This partial result concerns defects left between bursts at very low dose. It compares pulsed and continuous sources at the same mean displacement rate and dose in one spatially uniform model with fixed sinks.

### Earlier submissions this builds on

None.

### Result

At 573 K the model receives 200 rectangular 1 μs pulses at 1 Hz. The on-rate is 0.042 dpa/s, the average is 4.2 × 10⁻⁸ dpa/s and the dose is 8.4 × 10⁻⁶ dpa. The dislocation density is fixed at 1.5 × 10¹⁵ m⁻². Swelling here means the vacancy inventory in bare and He-bearing clusters times the atomic volume. It includes even one He bound to one vacancy.

| Model input | Pulsed/continuous swelling at the end of cycle 200 |
|---|---:|
| No He | **8.171 × 10⁻⁶** |
| 8.8 appm He/dpa, 2.30 eV | **7.684** |
| 8.8 appm He/dpa, 0.873 eV | **0.769** |

Only 2.30 eV reverses suppression in this comparison. The submitted benchmark gave 7.510 and 0.761 at 200 s. Its 1.492 at weak binding was for 1000 s. The revised estimates above resolve each pulse and gap with LSODA.

These are **end-of-cycle** values just before the next shot. The submitted time-step rule with each cycle resolved gives 7.94 × 10⁻⁶ without He, or 8.17 × 10⁻⁶ with tighter tolerances. At 1 and 10 ms after the final burst the corresponding original-tolerance ratios are 3.10 and 1.87, compared with 2.94 and 1.77 with LSODA. All use the same dose. Bare clusters can dissolve and mobile vacancies reach sinks during the long gap. Recombination accounts for only 0.628% of pulsed and 0.432% of steady He-free vacancy losses at 200 s.

At 573 K and 1000 s the corrected end-of-cycle **bare vacancy cluster number ratios** with the original tolerances and every pulse resolved are 2.903 × 10⁻⁶ (2.30 eV) and 2.946 × 10⁻⁶ (0.873 eV). LSODA gives 2.989 × 10⁻⁶ for both to the precision shown. The 1000 s LSODA swelling ratios are 26.73 and 1.508, respectively.

At 573 K, 2.30 eV and fixed 200 s dose, the end-of-cycle He–V count ratio decreases from 4047 at 0.1 Hz to 83.24 at 5 Hz, approximately inversely with frequency across five samples. Both the per-shot intensity and the gap change with frequency.

**Disagreement with earlier work.** [He et al. (2024), Sec. 3.1.1 and Fig. 8](https://www.osti.gov/servlets/purl/2901375) report the opposite He–V result at **573 and 773 K**. At every frequency studied there is **no net V–He accumulation under pulsing, but accumulation under steady irradiation**. Here the 2.30 eV model retains more mixed clusters under pulses. At 573 K and 200 s the inclusive density ratio is 415.25. At 773 K and 200 s the corresponding densities are 3.93 × 10¹⁵ pulsed and 4.22 × 10¹¹ steady per m³. Requiring at least two He and two V still gives more pulsed clusters at both temperatures. The simplified source, rates and absence of finite-volume sampling may matter. The disagreement remains unresolved.

### Claim

Partial model result. Substantial fluence, spatial cascade interactions, separately varying pulse width and spacing across a full dose history, and global parameter uncertainty remain open.

### Materials

[Revised solution](solution.md) · [Reproduction notes](README.md) · [Data](data/) · [Review response](RESPONSE.md)
