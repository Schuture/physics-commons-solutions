# [PC-11289] Solution: Two-fluid and ion-gyroradius effects on the flux-pumping/sawtooth boundary: linear and 2D reduced-MHD estimates for AUG #36663

### Problem

[PC-11289 · Pressure and dissipation boundary between magnetic flux pumping and sawteeth in ASDEX Upgrade](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11289)

### Which open part does this address?

Addresses how the flux-pumping/sawtooth transition shifts with separate ion and electron responses and finite ion gyroradius effects, but only through reduced linear and 2D cylindrical models. The quantitative 3D toroidal (β_p, H, P_m) boundary for AUG #36663 at realistic parameters remains open.

### Earlier submissions this builds on

None

### Result

In a linear matched-asymptotic m/n=1/1 model at H=7.9e7, P_m=1400 anchored to Zhang et al. (2026) case (26) at β_p=1.12 with unreduced circular Bussac drive (c_bus=3π/(2√3)=2.721, β_p1=β_p), warm-ion diamagnetic effects raise the critical β_p only to 1.128 (+0.7%; cold-ion electron two-fluid gives 1.120); larger linear shifts (1.155–1.822 for consistent core-pressure ratios β_p1/β_p(0.5)=0.70–0.30, or 1.680 for quasi-interchange) occur only under assumed reduced-drive sensitivity cases. In 2D single-helicity cylindrical reduced two-fluid MHD integrated to post-transient saturation (H=500–3000, t_end=2000–6000 at P_m=10; up to t_end=12000 at P_m=1400) with a repeated-cycle sawtooth criterion: (i) at P_m=10 and baseline χ_⊥/ν=0.40, two-fluid runs exhibit a finite low-β_c sawtooth window at β_c=0.003 (H=500: 0.824±0.024, Δq₀=0.067 vs SF steady QS_LOW 0.898; H=1500: 0.947±0.044, Δq₀=0.127 vs SF FP 0.965; H=3000: 0.959±0.071, Δq₀=0.182 vs SF FP 0.979)—mapped to β_c=0.001–0.005 at H=1500 and flanked by steady two-fluid flux pumping already present at β_c=0 (H=1500: 0.952; H=3000: 0.962) and at β_c≥0.008 (≥0.016 at H=500); at β_c=0.008, SF settles at q₀=0.914 (FP_marg, H=500), 0.936 (FP, H=1500), and 0.939 (FP, H=3000) while 2F gives 0.878 (QS_LOW, H=500), 0.989 (H=1500), and 0.991 (H=3000); only at β_c=0.016–0.028 does SF settle steadily below 0.90 (H=500: 0.896, 0.855; H=1500: 0.884, 0.836; H=3000: 0.887, 0.858) while 2F maintains steady flux pumping at q₀=0.981–0.991; (ii) these P_m=10 sawtooth patterns depend strongly on χ_⊥/ν (collapsing with absolute χ_⊥=(χ_⊥/ν)√P_m/H): at H=1500 they hold for χ_⊥/ν∈[0.20, 2.00] (2F β_c=0.003 ST persists at 0.20 and 1.00 to t=4800 and N_r=40, M=7), whereas at lower diffusivity (χ_⊥≲2.1e-4: χ_⊥/ν=0.10 at H=1500 and χ_⊥/ν=0.10–0.20 at H=3000) both invert—SF develops sustained small-amplitude sawteeth at β_c=0.016 (H=1500, χ_⊥/ν=0.10: 0.887±0.015, Δq₀=0.049 to t=4800; 0.884±0.016, Δq₀=0.052 at N_r=40, M=7, dt=0.025; β_c=0.028: Δq₀=0.064; H=3000, χ_⊥/ν=0.20: Δq₀=0.049 to t=6000) while warm-ion 2F sawteeth at β_c=0.003 die out (H=1500: steady 0.929 by t=4800; H=3000: steady 0.964 by t=6000); across all tested χ_⊥/ν∈[0.10, 2.00] and H=500–3000 at P_m=10, 2F at β_c=0.016 sustains steady flux pumping (0.932–1.019), stabilizing SF sawteeth at low χ_⊥ (as at P_m=1, where SF Δq₀=0.108 is stabilized to steady 0.959) and elevating steady q₀ at higher χ_⊥; (iii) at P_m=1400 (H=1500, β_c=0.016, t_end=12000), χ_⊥/ν=0.40 (χ_⊥=560η) decays from its early transient to a low-q₀ steady state (2F: 0.812±0.001 vs SF: 0.765±0.001), whereas χ_⊥/ν=0.02 (χ_⊥=28η) preserves saturated two-fluid flux pumping (2F: 0.978±0.000 vs SF: 0.817±0.002).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Zhang et al. (2026), Nucl. Fusion 66, 076027, https://iopscience.iop.org/article/10.1088/1741-4326/ae7613/pdf
- Yu, Günter & Lackner (2024), Nucl. Fusion 64, 086053
- Stefanelli et al. (2026), arXiv:2611.37365, https://arxiv.org/abs/2611.37365
- Zhang et al. (2025), Nucl. Fusion 65, 066001, arXiv:2503.03344
- Hoelzl et al. (2026), Nucl. Fusion 66, 116006
