# PC-012746: Transient water transport in a vapor-fed CO₂-to-CO MEA

**Claim:** Partial result. This folder contains a 1D transient, two-phase, non-isothermal finite-volume water-balance model of a gas-fed CO₂-to-CO/H₂ anion-exchange-membrane (AEM) electrolyzer (AEM, catalyst layer [CL], diffusion medium [DM], and lumped cathode channel [CH]), extending [Heydari et al. (2026)](https://doi.org/10.1016/j.cej.2026.174240) with time-dependent storage, soft steric ion packing, substituted literature parameters, and no transport refitting to imaging transients. Full derivations, tables, and caveats are in [solution.md](solution.md).

## Summary of results

### 1. Current step to 200 mA cm⁻² (hydrated 50 µm AEM; `solution.md` §5.1)

- **Imposed electro-osmotic drag:** At 200 mA cm⁻², the assumed drag law ($\xi_L = 1$, $\xi_V = 0.5$ with liquid/vapor interpolation) sets an electro-osmotic drag flux of **−20.718 mmol m⁻² s⁻¹** toward the anode at the anode/membrane boundary (pure-liquid limit **−20.729 mmol m⁻² s⁻¹**). This term follows directly from the imposed current and drag input rather than being a model prediction.
- **1 ms reaction and MEA water balance:** The bicarbonate–hydroxide reaction R5 ($\mathrm{HCO_3^- + OH^- \rightleftharpoons CO_3^{2-} + H_2O}$) does **not** offset drag, because charge transfer simultaneously consumes **10.358 mmol m⁻² s⁻¹** in the CL:
  - *Unconditioned initialized startup (no pre-hold):* R5 = +20.712, R1/R2 = −0.00041, charge transfer = −10.358 → net reaction source **+10.353**; with anode flux −20.690 and channel flux −0.544, the MEA loses water at 1 ms (whole-MEA storage rate **−9.794 mmol m⁻² s⁻¹**).
  - *Conditioned 0.01 → 200 mA cm⁻² step (after 900 s at 0.01 mA cm⁻², primary (16,10,12) mesh):* R5 = +20.697, R1/R2 = −0.01870, charge transfer = −10.358 → net reaction source **+10.320**; with anode flux −20.612 and channel flux +0.012, the MEA loses water at 1 ms (whole-MEA storage rate **−10.304 mmol m⁻² s⁻¹**: −9.309 in the AEM, −1.242 in the CL, and +0.248 in the DM). Both a finer (32,20,20) mesh and Radau IIA (`rtol=1e-7`) reproduce +10.320 for the net reaction source.
- **90% response times:** The crossings of **0.120 s** (CL HCO₃⁻), **0.355 s** (peak CL temperature), **2.019 s** (minimum AEM hydration $\lambda$), and **5.989 s** (CL saturation) belong only to the unconditioned initialized startup (unweighted CL cell means, coarser sampling) and should not be transferred to a conditioned step. For the conditioned 0.01 → 200 mA cm⁻² step (thickness-weighted CL means), the 90% first-passage sampling brackets are:

| Mesh | Mean CL HCO₃⁻ (s) | Peak CL temperature (s) | Minimum AEM $\lambda$ (s) | Mean CL saturation (s) |
|---|---:|---:|---:|---:|
| (16,10,12) | 0.03225–0.03300 | 0.313–0.321 | 3.90–4.00 | 17.90–18.32 |
| (32,20,20) | 0.03152–0.03226 | 0.313–0.321 | 3.56–3.65 | 11.89–12.17 |

### 2. Steady comparison and 1000 mA cm⁻² mesh refinement (`solution.md` §3.1–§3.2)

- **Two distinct transitions in the hydrated 50 µm case:** Net water consumption crosses near zero around 130 mA cm⁻² (bracketed at **120–130 mA cm⁻²** in 2400 s holds on three meshes), in approximate agreement with Heydari et al. (2026). However, the anode water flux reverses much earlier, between **50 and 60 mA cm⁻²** in 2400 s holds (between 50 and 100 mA cm⁻² in the original 300 s sweep: −0.107 to +0.300 mmol m⁻² s⁻¹), disagreeing with the ~130 mA cm⁻² reversal reported by Heydari et al.
- **Refined 1000 mA cm⁻² endpoints:** Coarse 1000 mA cm⁻² endpoints are not relied upon. Dedicated refinement up to (768,448,384) gives an anode flux of **−1.164 mmol m⁻² s⁻¹** (−1.171 on alternate stretch-3 grading with tighter tolerances) and normalized net consumption **−0.1635** (−0.1637 alternate) for the hydrated 50 µm, 8 M case. All six thickness and ion-packing cases retain consistent signs across 400, 800, and 1600 cells and the alternate 1600-cell grading (maximum last-doubling changes ≤ 0.012 mmol m⁻² s⁻¹ in anode flux and < 0.00008 in Net/St; independent fresh starts change 1600-cell anode fluxes by < 0.00015 mmol m⁻² s⁻¹), while the channel liquid film continues to accumulate.

### 3. Operando imaging protocol proxies (`solution.md` §5.2)

- **Bohn et al. (2025) proxy:** After 600 s at 400 mA cm⁻² and 60 s rest at 0.01 mA cm⁻², the 40 µm, 23 °C, 100% RH, 0.5 M KHCO₃ model proxy regains **0.0888 µL cm⁻²** in CL liquid, CL ionomer, and DM liquid (**0.0552 µL cm⁻²** in DM liquid; 0.0924 with doubled drag; 0.0935 with 0.1 M KOH). No direct ratio against experimental GDL values is claimed as a validation error (see Notes below).
- **Disch et al. (2022) proxy:** The 74 µm, 0.1 M KOH proxy gives monotone cathode drying from 25 to 300 mA cm⁻² (−0.184 to −0.312 µL cm⁻² across 15 min holds relative to the 0.01 mA cm⁻² hold), capturing the drying direction from 50 to 200 mA cm⁻² but missing the experimental low-current wetting at 25 mA cm⁻² and high-current reversal at 300 mA cm⁻² ([Disch et al., 2022](https://doi.org/10.1038/s41467-022-33694-y)).
- **Marufu et al. (2026) proxy:** Under 45/15 min pulsing (200 mA cm⁻² to 100, 50, or 20 mA cm⁻² at 40 °C, 0.5 M KOH), lower-current pulses raise CL saturation and reduce peak channel liquid holdup by up to ~30% at 20 mA cm⁻² (2.864 vs 4.089 µL cm⁻²), using Ag CO/H₂ kinetics rather than the Cu ethylene chemistry of [Marufu et al. (2026)](https://doi.org/10.1039/D6EY00012F).

## Notes

- **Bohn et al. (2025) protocol differences:** Publisher text for [Bohn et al., *ACS Energy Letters* 10, 975–981 (2025), Fig. 3](https://doi.org/10.1021/acsenergylett.4c03003) associates **2.2 µL cm⁻² with low humidity** and **2.4 µL cm⁻² with high humidity** in the GDL at **50 °C** in **0.1 M KHCO₃**, whereas the model proxy ran a single pulse at **23 °C**, **100% RH**, and **0.5 M KHCO₃** and sums CL liquid, CL ionomer, and DM liquid. These differences in temperature, humidity, electrolyte, cycling, and measured region preclude using a direct ratio against 2.2 µL cm⁻² as a validation error or as evidence for a unique refill mechanism; accordingly, no such ratio is reported here.
- **Scope and open items:** The model describes a 1D gas-fed CO/H₂ cell with assumed or substituted transport parameters (Heydari et al.'s Table S1 was not used, and no transport parameters were fitted to imaging transients). Liquid-product chemistry, salt precipitation and dissolution, electrowetting, open cathode K⁺ removal, 2D channel/land transport, spatially matched operando water-map validation, and validated dry-out or flooding onset prediction without refitting remain open. CL saturation response timing is sensitive to mesh resolution and initial state, and four low-transport/high-current cases in the onset scan hit wall-time limits without returning trajectories.

## Files and reproduction

Tested with Python 3.10, NumPy 2.2.6, SciPy 1.15.3, and Matplotlib 3.10.8 ([requirements.txt](requirements.txt)).

- [solution.md](solution.md): full equations, tables, figures, and limitations.
- [result.json](result.json): structured summary of verified results and caveats.
- [ISSUE.md](ISSUE.md) / [RESPONSE.md](RESPONSE.md): platform issue summary and review reply.
- [model_params.py](model_params.py), [transient_mea_solver.py](transient_mea_solver.py): model parameters and finite-volume solver.
- [step_budget.py](step_budget.py), [run_refinement.py](run_refinement.py), [rerun_baselines.py](rerun_baselines.py), [run_validation.py](run_validation.py), [run_transients.py](run_transients.py), [run_onset_conv.py](run_onset_conv.py): simulation drivers.
- [verify_results.py](verify_results.py), [verify_tables.py](verify_tables.py), [make_figures.py](make_figures.py), [reproduce_all.sh](reproduce_all.sh): independent audits, figure generation, and staged reproduction.

```bash
python3 verify_results.py       # independent numerical audit of saved JSON
python3 verify_tables.py        # check printed tables in solution.md and README.md against JSON
bash reproduce_all.sh check     # verify saved data and regenerate all 6 figures
bash reproduce_all.sh review    # rerun baseline controls, step audit, crossings, and 1000 mA cm^-2 suite
bash reproduce_all.sh all       # regenerate both legacy and revised suites
```
