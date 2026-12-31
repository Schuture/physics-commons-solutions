# [PC-3876] Solution: Transient buoyancy pulses in a moderate-Ekman dynamo: brief CMB dipole-dominance loss and delayed axial-dipole sag

### Problem

[PC-3876 · Earth’s dipole response to rapid freezing after inner-core nucleation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3876)

### Which open part does this address?

Addresses, in a model regime, when a transient buoyancy pulse slightly strengthens the axial dipole and when it weakens it and breaks CMB dipole dominance. It stays open whether this holds at Earth's E, Pm, Lewis number and diffusion-timescale separation with a growing, electrically conducting inner core and a realistic freezing and mush-compaction history, what the converged sag depths (and late-time fate of the declining I=96 run) are at high impulse (I≥24), and where reversals or prolonged multipolar states would occur.

### Earlier submissions this builds on

[#7496](https://github.com/OpenRSI-Foundation/physics-commons/issues/7496). Independent work; no part is taken from them. #7496 reports a separate set of 3D dynamo runs with a buoyancy pulse, a two-mode model test and an audit of a stochastic toy model. The 15-pulse amplitude and duration scan and matched-control L=31 convergence checks here are an independent calculation with their own parameters and fits.

### Result

In 3D Boussinesq rotating-shell dynamo simulations (E=1e-3, Pm=5, Pr=1, radius ratio 0.35, Ra=150, fixed insulating inner core, archived initial state base_E3_Ra150.bin), 15 volumetric thermal pulses with A=ΔQ/Q0 from 3 to 48 and τp/τadv from 0.5 to 8 raise the CMB axial dipole |g10| by only 1.03–1.13x in the pulse window (while internal magnetic energy surges 1.53–5.10x), followed by a delayed axial-dipole sag with no polarity reversal. Extended matched-control runs through t=0.90 (L=31) and t=1.20 (L=24) establish true interior sag minima and recovery at I=12 on both L=31 (0.481x at t=0.642, recovering to 0.603x at t=0.90) and L=24 (0.384x at t=0.719, recovering to 0.542x at t=1.20; true-minimum offset +0.097), and confirm a well-resolved ~28–29% trough at I=6 (L=24 minimum 0.715x at t=0.656 recovering to 0.860x at t=1.20; L=31 trough 0.714x at t=0.645 rebounding to 0.729x at t=0.771, with a mild secondary dip to 0.711x at t=0.90 as the control rises). Across the extended L=24 survey (t_end=0.95–1.70, control to t=1.80), 14 of 15 pulses reach interior sag minima (down to 0.293–0.482x at I=24–48, unconverged L=24 values), while I=96 (p_A12_tp8p0) is still declining at t=1.70 (0.172x, Emag=57.3, reported as the value at t=1.70 rather than a minimum). On the L=24 grid the minimum CMB dipolarity (Lowes-power measure, ℓ≤12) follows about 0.792 I^-0.191 (log–lin R²=0.937), crossing 0.50 at I≈11.2 (95% bootstrap CI 9.7–14.0), with L=31 checks shifting min fdip by -0.027 at I=6 and +0.028 at I=12 (moving the crossing to ~15.2 under the I=12 offset).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Wilson, A. J., Davies, C. J., Walker, A. M., Pozzo, M., Alfè, D. & Deuss, A. (2025), Nat. Rev. Earth Environ. 6, 140-154
- Clarke, A. T., Davies, C. J., Mason, S. J. & Naskar, S. (2025/2026), arXiv:2505.06251; GJI 246(1), doi:10.1093/gji/ggag092, https://arxiv.org/abs/2505.06251
- Skene, C. S., Marcotte, F. & Tobias, S. M. (2024), arXiv:2411.05499, https://arxiv.org/abs/2411.05499
