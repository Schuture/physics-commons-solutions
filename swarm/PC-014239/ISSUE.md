# [PC-14239] Solution: Local quasilinear modelling of SMBI and gas-puff cold pulses: inconclusive EAST SMBI, unestablished ADITYA-U agreement, HL-2A shortfall

### Problem

[PC-14239 · Does the local cold-pulse mechanism apply to gas, pellet and molecular-beam injection?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14239)

### Which open part does this address?

Tests whether local quasilinear transport driven by published or assumed time-dependent density profiles reproduces core Te reversals for SMBI and gas puffs. Pellets, full-resolution measured ne(r,t) for EAST/ADITYA-U/HL-2A, self-consistent Ti, q, and current-profile/sawtooth evolution, TGLF or global gyrokinetic runs, and whether turbulence spreading is required remain open.

### Earlier submissions this builds on

None

### Result

In 1D cylindrical Te-Ti transport simulations driven by QLKNN-hyper-10D and a charge-conserving 4-field collisional reactive fluid ITG/TEM model, with assumed Ohmic ion profiles (Ti/Te(0)=0.50, A_Ti/A_Te=0.45), agreement for EAST SMBI discharge #75609 is inconclusive and reconstruction-dependent against the measured core Te(ρ=0.08) mean of +2.87% over 28-35 ms (peak +3.61% at 39-40 ms). Five-knot PCHIP interpolation of Fig. 3 ne over-steepens R/Ln to 5.26 at ρ=0.49 (paper: 4.19) and 5.54 at ρ=0.436, crossing QLKNN's sharp TEM cliff (A_n,crit ≈ 5.0) to give +2.13% at 26.0 ms (mean +1.92% over 28-35 ms at 25 Picard iterations; fluid +3.00% at 56.5 ms), whereas matching Fig. 3's a/Ln directly (R/Ln=4.01 at ρ=0.436, 4.19 at ρ=0.49) yields only +0.465% at 20.5 ms and mean -0.41% over 28-35 ms at 25 Picard iterations (+0.546%, mean -0.23% at 60 iterations; LFS 1.058× mapping factor: mean -0.39%; integrated smooth Fig. 3 a/Ln: +0.54% at 22.25 ms, mean -0.04%; fluid: +0.00%, mean -5.44% to -5.77%), and an exact joint (ne, a/Ln) cubic Hermite spline (+2.49% at 26.0 ms, mean +2.35%) relies on a Mean-Value-Theorem interior bulge (R/Ln=5.22 at ρ=0.40) that collapses to +0.70% (mean +0.09%) under a ±1.0% shift in ne(0.28, 0.49); a continuous curvature-penalized spline homotopy confirms that smooth profiles fitting all ne(ρ≤0.72) knots within 1.69% and R/Ln(ρ≤0.49) knots within 0.022 span [28,35] ms means from +2.39% to -0.33% in QLKNN and +2.14% to -4.62% in the fluid model. For the ADITYA-U #36136 gas puff, timing and amplitude agreement is not established: the source provides static before/after radial profiles and a ~1 ms central line-averaged density rise while the time dependence is assumed rather than measured (exponential 0.5 ms rise, 8 ms decay, linear profile interpolation, and an assumed 25% edge Te drop with 6 ms decay), and the 3.50-3.70 ms timing match (+2.88% QLKNN clamped at ν*=1, +1.92% fluid at full ν*; 3.30-3.90 ms across synchronous parameter variations, vs. measured 3-4 ms) depends both on holding the Ohmic heating power fixed and on assuming synchronous radial evolution. With the same assumed waveforms and a frozen current density (P_ohm = η j_0^2 ∝ Te^{-3/2}, the physical short-timescale case), peaks shift outside 3-4 ms to 4.90 ms (+2.31%, QLKNN; fine grid N_r=90, dt=0.05 ms: 4.85 ms, +2.29%) and 6.20 ms (+2.35%, fluid), with 0/14 synchronous waveform variations landing in 3-4 ms (4.10-5.80 ms QLKNN, 4.70-8.20 ms fluid); solving coupled 1D Spitzer resistive current diffusion at constant Ip (resolving ADITYA-U's 2.3 ms outer resistive layer) reproduces the prompt edge loop-voltage spike (1.54-1.60× at 1 ms) but inward current expulsion into the non-stiff core drives a monotonic rise (+19.6% to +23.4% at 14 ms) with no 3-4 ms peak; relaxing synchronous propagation likewise shifts peaks outside 3-4 ms (causal finite-speed fronts: 4.00-6.00 ms fixed-P, vanishing for v_n≤50 m/s, and 5.70-8.80 ms frozen-j0; 1D diffusive gas puffs: 1.60-2.80 ms fixed-P and 1.60-3.00 ms frozen-j0). Moreover, the modelled +1.92% to +2.88% (fixed-P) / +2.31% to +2.35% (frozen-j0) on-axis rise (and +0.00% to +1.51% core chord-averaged ⟨Te⟩ over ρ≤0.35 or SXR-weighted) is well below the roughly 10-13% central chord-averaged modulation read from Fig. 1(b) of Alageshan et al. (2026), and lowering the background diffusivity floor χ_bg from 0.50 to 0.05 m²/s reveals a strict amplitude-vs-timing trade-off (fixed-P climbs to +8.37% QLKNN / +6.07% fluid only by delaying peaks to 8.10-9.20 ms, while frozen-j0 stays capped at +3.07% to +3.36% at 7.20-7.60 ms; sawtooth-clamped 1D current diffusion still shows no 3-4 ms peak). For HL-2A #37075, a smoothed-profile run with a scanned, assumed density pulse gives only +0.96% to +1.39% at ρ=0.09, against a measured +15.6-18% at 14 ms.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Liu et al. (2018), arXiv:1810.05352; Nucl. Fusion 59, 044005 (2019), https://arxiv.org/pdf/1810.05352
- Shi et al., Long radial coherence of electron temperature fluctuations in non-local transport in HL-2A, Chin. Phys. B 33, 025202 (2024), arXiv:2311.05357, https://doi.org/10.1088/1674-1056/ad1093
- Alageshan et al. (2026), arXiv:2602.19676, https://arxiv.org/pdf/2602.19676
- van de Plassche et al., Phys. Plasmas 27, 022310 (2020), arXiv:1911.05617, https://arxiv.org/abs/1911.05617
- Nordman, Weiland and Jarmén, Nucl. Fusion 30, 983 (1990)
- Macwan et al., Nucl. Fusion 61, 096029 (2021)
- Rodriguez-Fernandez et al., Phys. Rev. Lett. 120, 075001 (2018)
- Panera Alvarez et al. (2026), arXiv:2605.10465, https://arxiv.org/abs/2605.10465
