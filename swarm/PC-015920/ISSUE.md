# [PC-15920] Solution: Detailed-balance promoter models can give constant switching correlation time T_C: state-number bounds and gap-gene-like examples

### Problem

[PC-15920 · When is quasi-equilibrium valid for transcriptional control of Drosophila gap genes?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15920)

### Which open part does this address?

Addresses whether reversible dynamics can reproduce average transcription together with published summary statistics of promoter switching in gap genes: in the model examples given, energy-consuming promoter cycles are not required for these. It remains open whether raw single-allele trajectories, dwell-time distributions, non-stationary dynamics or multi-factor inputs require broken detailed balance.

### Earlier submissions this builds on

None

### Result

For connected finite-state Markov promoter models with exact detailed balance and mass-action TF binding, a concentration-independent T_C with varying P_ON is impossible for N≤3, for N=4 unless P_min=0 and P_max=1, and for N=5 with 0<P_min<P_max<1, while explicit exact constructions exist at N=4 (P_min=0, P_max=1), 5 and 6. A 30-state, 14-site MWC-squared model gives T_C=1.37 min at all concentrations (V=0.730/min), P_max/P_min=1000, TF residence times 1.0–7.15 s, Hill coefficient 3.198, autocorrelation mismatch 5.0e-3 from a two-state process, and 1.8212 bits information capacity. For two-row M-site ladders with uniform binding rate, unbinding rates within a ratio Ω, and P_min=1/(E+1), P_max=E/(E+1), detailed balance requires Ω^M≥E².

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- B. Zoller, A. Bénichou, T. Gregor, G. Tkačik, Invariant nonequilibrium dynamics in gene regulation optimize information flow, Proc. Natl. Acad. Sci. U.S.A. 123(28):e2524855123 (2026); arXiv:2507.12395, https://pmc.ncbi.nlm.nih.gov/articles/PMC13367843/
- P.-T. Chen, M. Levo, B. Zoller, T. Gregor, A conserved coupling of transcriptional ON and OFF periods underlies bursting dynamics, Nat. Struct. Mol. Biol. 32, 1959–1971 (2025), https://pmc.ncbi.nlm.nih.gov/articles/PMC13137155/
- B. Zoller, T. Gregor, G. Tkačik, Eukaryotic gene regulation at equilibrium, or non?, Curr. Opin. Syst. Biol. 31, 100435 (2022), https://pmc.ncbi.nlm.nih.gov/articles/PMC9802646/
- J. Holehouse, Quantifying Broken Detailed Balance in Transcription, npj Complexity 3, 10 (2026); arXiv:2405.12897, https://arxiv.org/abs/2405.12897
- W. Bialek, Ambitions for theory in the physics of life, SciPost Phys. Lect. Notes 84 (2024); arXiv:2401.15538, https://arxiv.org/abs/2401.15538
