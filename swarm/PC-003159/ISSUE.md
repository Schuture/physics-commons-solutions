# [PC-3159] Solution: PVI structures and ion-scale waves in near-Sun wind: PSP conditional heating budget and 2D3V hybrid-PIC current-sheet tests

### Problem

[PC-3159 · Interaction between coherent intermittent structures and wave turbulence in solar-wind dissipation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3159)

### Which open part does this address?

Addresses how ion-scale wave activity is associated with or modifies intermittent structures, their conditional share of modeled heating in three near-Sun regimes, non-adiabatic CGL/entropy diagnostics in PSP observations, and net pressure-strain work plus endpoint global Maxwellian proxy in 2D3V hybrid-PIC. Still open: core-beam separated 3D VDF analysis of resonant transfer at individual events, simultaneous multi-spacecraft measurement of Pi-D, p-theta and J.E' conditioned on PVI and wave polarization, independent kinetic irreversibility diagnostics and integer-period peculiar-velocity FPC separation of secular n=1 resonance in 3D hybrid-kinetic turbulence simulations with electron Landau damping and minor ions.

### Earlier submissions this builds on

None

### Result

In 1,427 PSP intervals of 224 s (13.3-24.6 R_sun), the strictly left-hand wave fraction anti-correlates with sub-ion kurtosis (Spearman rho=-0.525, -0.235, -0.260 in sub-Alfvénic imbalanced, super-Alfvénic imbalanced and low-cross-helicity wind). Across the three regimes, PVI>3 regions have median 224 s interval occupancy fractions of 1.04-1.27% while carrying median 224 s interval fractions of 24.2-31.6% (Q_SH-weighted pooled shares 27.5-35.2% in mean occupancy 1.04-1.25%) of raw model-estimated stochastic heating Q_SH (not Parseval-calibrated). Higher strictly-LH wave activity is associated with lower median 224 s PVI>3 Q_SH fractions in R1 (17.9% vs 27.0%) and R2 (20.6% vs 31.6%), though this observational comparison does not establish causal diversion: in R2 the LH-rich group has a larger median absolute modeled contribution inside PVI>3 (2.32e-11 vs 3.97e-12 W m^-3). In 2D3V hybrid-PIC with an imposed double force-free current sheet and fluid electrons (beta=0.3, dB_w/B0=0.30, with pure parallel LH-ICWs travelling along B0 in both uniform lobes), parallel ion-cyclotron waves broaden the sheet more rapidly over t<=15 (w_late/w0=2.01 [2.06 at 256^2], versus 1.76 for oblique kinetic Alfvén waves of matched total energy E_w(0)=0.118; by t=30 ICW saturates at 2.02 while matched-energy KAW catches up to 2.00), concentrate net shear Pi-D work 3.2x inside PVI>3 (6.56% [6.82%, 3.1x at 256^2; 4.05x at t=30] versus 1.07% [1.1x; 1.65x at t=30] for matched-energy KAW), yield net int_PiD dominating net int(-p*theta) (at 256^2: 81.4% vs 17.2% of dEth_i for ICW and 73.9% vs 26.2% for KAW; endpoint global Maxwellian proxy dS_Maxw=+0.274 for ICW and +0.294 for matched-energy KAW, with transient decreases during KAW oscillations and no independent local irreversibility metric), enhance lab-frame signed perpendicular FPC work density 3.1-3.5x inside PVI>3 in the predicted counter-streaming velocity band around v_par=-1.22 v_A (+3.91e-4 at 128^2, +3.92e-4 at 256^2 over t=3-15, i.e., 0.75 wave periods using full lab velocities, without isolating secular n=1 resonance from bulk and oscillatory work), and change ln(mu) at 128^2 by +0.623 inside PVI>3 versus +0.277 outside (+0.165 versus +0.188 for matched-energy KAW; at 256^2 late-window dln_mu_in=+0.296 vs +0.275 due to local |B|_in phasing while t>=3 dln_Tperp stays +0.368 vs +0.143).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Verscharen, Klein & Maruca (2019), arXiv:1902.03448, https://arxiv.org/abs/1902.03448
- Raouafi et al. (2023), arXiv:2301.02727, https://arxiv.org/abs/2301.02727
- Bowen et al. (2024), Nature Astronomy 8, 482, arXiv:2306.04881, https://arxiv.org/abs/2306.04881
- Bowen et al. (2024), ApJL 972, L8, arXiv:2406.10446, https://arxiv.org/abs/2406.10446
- Shankarappa et al. (2024), ApJ 973, 20, arXiv:2407.02708, https://arxiv.org/abs/2407.02708
- Bowen et al. (2025), arXiv:2509.20654, https://arxiv.org/abs/2509.20654
- Johnston, Squire & Meyrand (2025), arXiv:2409.07015, https://arxiv.org/abs/2409.07015
- Huang & Howes (2025), arXiv:2507.19436, https://arxiv.org/abs/2507.19436
- Xi et al. (2026), arXiv:2607.17484, https://arxiv.org/abs/2607.17484
- Vadher et al. (2026), arXiv:2609.20760, https://arxiv.org/abs/2609.20760
