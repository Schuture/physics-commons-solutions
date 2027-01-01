# [PC-5933] Solution: Particle injection in 2D relativistic reconnection PIC: magnetically dominated electron-proton bifurcation, guide-field, size, and sheet-geometry trends

### Problem

[PC-5933 · Dominant particle-injection mechanism into nonthermal power-law spectra in relativistic collisionless reconnection](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5933)

### Which open part does this address?

Addresses how injection into spectrally verified nonthermal power-law tails, split into direct (parallel on B≥E or E>B), Fermi and pickup contributions with E>B tracked separately, varies with guide field, magnetization, system size, current-sheet geometry, and species in 2D magnetically dominated (σ_i > 1, σ_tot > 1) pair and electron-proton reconnection. Dimensionality (3D), asymptotic large-box scaling (L_x/d_e ≥ 1600, L_x/d_i ≫ 10²), and the physical mass ratio 1836 remain open.

### Earlier submissions this builds on

None

### Result

In 2D3V PIC (39 runs, upstream θ_e=0.36, L_x ≤ 200 d_e for pairs, L_x ≤ 35 d_i and mass ratio μ ≤ 64 for electron-proton), magnetically dominated electron-proton runs (σ_i = 4.00–6.25, σ_tot = 3.94–5.88 > 1) produce verified nonthermal power-law tails in the magnetic-separatrix reconnected population (A_y > A_{y,sep}) for both species and show a robust species bifurcation at their measured lower spectral edges: at μ=16, σ_e=100 (σ_i=6.25, σ_tot=5.88, b_g=0, force-free, L_x=140 d_e=35 d_i), electrons (tail 3.24–52.4 m_e c², 1.21 dec, p=1.90; edge 3.07 m_e c²) are 84.1% direct / 7.4% Fermi / 8.5% pickup (99.2% no E>B) while protons (tail 2.18–40.2 m_e c², 1.27 dec, p=1.77; edge 2.37 m_e c²) are 29.6% direct / 5.7% Fermi / 64.7% pickup (70.4% motional, 99.4% no E>B, rising to 46.5% Fermi at 12.5 m_e c²); at μ=25, σ_e=150 (σ_i=6.00, σ_tot=5.77, b_g=0, force-free, L_x=28 d_i), electrons (tail 3.81–68.3 m_e c², 1.25 dec, p=1.73; edge 3.49 m_e c²) are 91.7% direct (99.9% no E>B; second seed: 93.9% direct) while protons (post-peak tail 13.1–68.3 m_e c², 0.72 dec, p=1.88; edge 14.0 m_e c²) are 24.0% direct / 49.3% Fermi / 26.7% pickup (76.0% motional, 99.2% no E>B; second seed: 0.96-dec tail 8.68–78.4 m_e c², 69.8% motional at 8.03 m_e c²); at μ=64, σ_e=256 (σ_i=4.00, σ_tot=3.94, b_g=0, relativistic Harris, L_x=17.5 d_i), electrons (tail 8.36–230.5 m_e c², 1.44 dec, p=1.98; edge 7.57 m_e c²) are 44.5% direct / 13.5% Fermi / 41.9% pickup (57.2% no E>B) while protons (post-peak tail 54.5–199.6 m_e c², 0.56 dec, p=2.54; edge 62.7 m_e c²) are 0.0% direct / 59.7% Fermi / 40.3% pickup (100% motional, 35.5% no E>B). The earlier μ=64, σ_e=50 run (σ_i=0.78, σ_tot=0.77) lies outside the magnetically dominated regime and lacks an extended proton tail. In pair runs at σ_pair=12, b_g=0 (force-free), direct acceleration drops from 50.9% to 13.5% as L_x grows from 60 to 180 d_e (8.6% at the measured 3.20 m_e c² edge of L_x=180 d_e), while guide fields b_g=0.2–1.0 drive 100% no E>B and direct E_∥ dominance. At σ_pair=50, b_g=0 (threshold 11.5 m_e c²), our force-free L_x=100 d_e run (88.7% no E>B, 91.9% magnetized) disagrees with arXiv:2610.22118 Table 2 (L_x=1600 d_e: 50%/70%) due to residual force-free core B_y (median min|B_y|/B_0=0.180, dropping to 0.068 at L_x=140 d_e); switching to a zero-initial-B_y Harris sheet reproduces their positive box-size trend (L_x=100→200 d_e: 24.7%→43.8% no E>B and 32.8%→53.7% magnetized in the matched 1-L_x/c window, and 74.7%/78.6% vs 90%/93% at σ_pair=12, L_x=100 d_e).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- French, Guo, Li, Zhang, Liu, Daughton & Li, arXiv:2610.22118, https://arxiv.org/abs/2610.22118
- French, Werner & Uzdensky, JPP (2026), arXiv:2508.14886, https://arxiv.org/abs/2508.14886
- French, Guo, Zhang & Uzdensky, ApJ (2023), arXiv:2210.08358, https://arxiv.org/abs/2210.08358
- Kilian et al., ApJ (2020), arXiv:2001.02732, https://arxiv.org/abs/2001.02732
- Guo et al., SSR (2025), arXiv:2506.19938, https://arxiv.org/abs/2506.19938
