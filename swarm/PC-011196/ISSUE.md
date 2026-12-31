# [PC-11196] Solution: Model limits and conditional bounds for electroweak chiral-bias sign selection in an amino-acid/peptide cycle and a Soai benchmark

### Problem

[PC-11196 · Amplification of an electroweak-scale chiral energy bias by prebiotic autocatalysis](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11196)

### Which open part does this address?

It addresses whether fluctuations and racemization of physically measured or estimated size permit or exclude electroweak sign selection: it shows that the mass-balanced amino-acid/peptide cycle fails to amplify at the monomer racemization rate measured for the LL-Pro-Pro/PL catalyst system (1.51e-5 s⁻¹), gives conditional volume, duration, and diffusivity bounds if that racemization is suppressed below the cycle cutoff (extending Kondepudi & Nelson's 1985 well-mixed lake estimate to measured cross-species kinetics, imperfect mixing, colored-OU thermal noise, uncatalyzed background, and racemization), and gives a mixing-volume shortfall for one Soai model. It remains open whether any single closed prebiotic network, with all rate, racemization and transition-state parity-violation values measured or calculated for the same molecules, achieves electroweak sign selection.

### Earlier submissions this builds on

None

### Result

In a mass- and volume-balanced, catalyst-retaining two-compartment Higgs–Blackmond cycle model (C_mon=C_dim=0.10 M, LL-Pro-Pro selectivity from Yu et al. 2024 with measured uncatalyzed background k_bg=2.02e-6 s⁻¹, Deng et al. 2024 ligation ratio R=1.27, τ_eff=1.0, catalyst replacement fraction f=0.0810 at 100% ligation or f=0.0762 at 94% conversion, retained homodimer racemization at Steen et al. 2013 sediment Ala 2.30e-11 s⁻¹), inserting the monomer racemization rate measured for this Ala + PL + LL-Pro-Pro catalyst system (k_rac,cat=1.51e-5 s⁻¹, Yu et al. 2024) prevents amplification altogether: ρ=0.958 at 100% ligation and ρ=0.959 at 94% conversion (no choice of τ_eff rescues R=1.27 because ρ_raw≤0.525 at 100% and ≤0.511 at 94%; R=2.13 and 3.00 also fail, and even deconvolving constant k_rac,cat from Table 2's 6 h data leaves ρ=0.971–0.972 at R=1.27). Positive sign-selection volume and time estimates therefore hold only under the undemonstrated condition that Compartment 1 monomer racemization is suppressed below the cycle cutoff k_rac,mon,max=3.01e-6 s⁻¹ at 100% ligation (2.66e-6 s⁻¹ at 94% conversion; a ≥5.0–5.7× reduction) while retained homodimer racemization stays below 3.40e-8 s⁻¹ (2.78e-8 s⁻¹ at 94%). Separating pyruvate (pyr) and pyridoxamine (PM) between compartments does not by itself secure this suppression, because pyr and PM form in situ during Compartment 1 transamination (even in a reversible Compartment 1 ODE starting from pyr(0)=PM(0)=0 with zero direct aldimine racemization, in-situ pyr+PM buildup prevents amplification for K_rac<2.37–2.70, giving ρ=0.977–0.978 at K_rac=1.0), and Yu et al. (2024) Fig. 7 likewise observes L-Ala ee erosion in L-Ala + PL + LL-Pro-Pro without initially added pyr or PM. If monomer racemization were suppressed in situ to the sediment Ala baseline (2.30e-11 s⁻¹), ≥99% sign selection at g=ΔE/RT=4.03e-14 (1e-10 J/mol, 298.15 K; exact stochastic bleed shot noise and finite-conversion ligation variance included) would require V≥1.12e4 L (6.21e3 L without bleed noise), t=15.3 yr (ρ=1.0209), and D_eff≥4.13e-10 m²/s at 100% ligation, or V≥1.02e4 L (5.50e3 L without bleed noise), t=18.5 yr (ρ=1.0172), and D_eff≥3.20e-10 m²/s at 94% conversion—both within aqueous molecular diffusion (1e-9 m²/s) without fine-tuning τ_eff (partial suppression to 1.0e-6 s⁻¹ gives V≥8.35e3 L / 23.8 yr at 100% or V≥7.06e3 L / 30.7 yr at 94%). The inputs also come from different chemical species, and ground-state parity-violating energy magnitudes stand in for the transition-state bias. In a calibrated dimeric-catalyst model of the non-prebiotic Soai reaction (consistent k_R/k_S=1+g bias and conservative production-only shot noise), the same bias needs V≥5.52e6–9.24e6 L, above the estimated coherent mixing volume of 5.3e4–1.68e5 L at D=1e-4 m²/s (10 mL flask shot-noise floor 2.35e-6–3.04e-6 J/mol).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Kondepudi & Nelson (1983), Phys. Rev. Lett. 50, 1023-1026
- Kondepudi & Nelson (1985), Nature 314, 438-441
- Hochberg, Buhse, Micheau & Ribó (2023), PCCP 25, 31583-31595
- Higgs & Blackmond (2025), PNAS 122(20), e2423683122, https://pmc.ncbi.nlm.nih.gov/articles/PMC12107090/
- Yu, Darú, Deng & Blackmond (2024), PNAS 121(7), e2315447121 (PMC10873602)
- Deng, Yu & Blackmond (2024), Nature 626, 1019-1024 (preprint rs-3694563/v2)
- Steen, Jørgensen & Lomstein (2013), PLoS One 8(8), e71648 (PMC3741123)
- Quack, Seyfang & Wichmann (2022), Chem. Sci. 13, 10598-10643 (PMC9491092)
- Trapp (2020), Front. Chem. 8, 615800

### Notes

Catalyst mass and volume conservation in the two-compartment cycle is enforced by retaining fraction 1−f of the 0.10 M homodimer pool in volume (1−f)V, purging/bleeding fraction f = χ C_mon exp(−τ_eff)/(2(1+R) C_dim) (0.0810 at 100% ligation, 0.0762 at 94% conversion), ligating the separated surviving monomers in Compartment 2 at volume f V (0.454–0.483 M, matching Deng et al. 2024's 0.40 M scale) with removal of inactive heterodimers, and recombining volume f V of new 0.10 M homodimer with the retained (1−f)V stream. Strict full catalyst replacement (f=1) fails at C_mon=0.10 M (ρ=0.447 at 100%, 0.417 at 94%; requiring C_mon≥0.472–0.544 M). The conditional volume, duration, and diffusivity bounds above rely on an undemonstrated in-situ mechanism suppressing Compartment 1 monomer racemization below 3.01e-6 s⁻¹ (2.66e-6 s⁻¹ at 94%), cross-species parameter stitching, and ground-state-for-transition-state PVED substitution. All calculations, discrete-molecule stochastic/MC checks, convergence tables, and figures are reproducible via `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_all.py`.
