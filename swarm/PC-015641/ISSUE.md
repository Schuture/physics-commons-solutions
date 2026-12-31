# [PC-15641] Solution: Gauge-invariant expanded-ensemble sampler for localized bubbles in 3D SU(2)-Higgs: volume scaling of the entry barrier to 60³

### Problem

[PC-15641 · Efficient sampling of critical bubbles in the 3D SU(2)-Higgs lattice theory at large volume](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15641)

### Which open part does this address?

Addresses the missing demonstration, with fluctuating gauge fields, of a gauge-invariant, detailed-balance sampler whose biasing variable resolves localized bubbles. Still open: volume scaling into the full-core bubble regime (L=32–60 headline runs intentionally bound O_3≤8.5 for the entry ladder and do not sample full-core bubbles O_3≥10), full-box canonical bubble-branch free energies without importance-sampling overlap collapse, supercooled critical-bubble sampling with this sampler, reproduction of published nucleation rates, the dynamical prefactor and the continuum limit.

### Earlier submissions this builds on

None

### Result

At β_G=8.0, x_n=0.018301, β_H=0.3450806 (coexistence, one lattice spacing), a gauge-invariant, exact-detailed-balance 4-window local expanded-ensemble sampler with a common global ceiling M_max=24,000 (N_cov=V identically, zero bulk clipping) gives volume-independent ensemble round-trip times of 606.1±105.5, 555.6±106.9, 571.4±124.7, 441.2±75.7 and 428.6±93.5 sweeps for L=24, 32, 40, 48, 60 (constant fit 501.0 sweeps, χ²/dof=2.80/4; power-law fits V^(-0.14±0.09) sweeps and V^(+0.86±0.09) wall seconds) across a V-invariant fixed-window-centre entry barrier of 24.4–25.9 e-folds (O_3<6, rising to weighted mean 63.9±0.4 e-folds across L=24–60 at O_3 in [8.0,8.5), χ²/dof=3.45/4). Exact canonical reweighting on the covered support Ω_cov via 1/(m N_cov) and Rao–Blackwellized 1/G_eff (3D DFT) is validated both at L=6 with a partial rbar_hi=2.85 cut (naive 1/m biased at z=-2.92; exact 1/(m N_cov) z=-0.30 and 1/G_eff z=-0.42) and at L=16 coexistence across a 19.3-e-fold barrier (eer_L16_val vs gl_L16: zero-shift χ²/dof=8.45/19 for 1/(m N_cov) and 6.19/19 for 1/G_eff, removing a +0.632±0.007 e-fold naive 1/m bias in the partial-coverage zone rbar in (3.25,3.50)). At L=24, eeloc4_L24_fc resolves full-core 3D bubbles (O_3 in [5.0,12.48], rt=5, ert=32, τ_ERT=781.2±138.1 sweeps) and measures the well-sampled (ESS=82–176) fixed-window-centre profile F_can^fix(O_3)-F_0 from 25.62±0.47 at [5.0,5.5) to 92.40±0.67 at [10.5,11.0) and 111.19±0.70 at [12.0,12.5) (conditioned on M≤22,000, which begins binding for O_3≥9.0). Earlier L=24 EE-loc4 and low-k canonical F(M) claims for M>2,500 (including the biased 1/m-ln(24³) low-k match, the 58.1/55.4 values at M=16,000, the denser-core canonical explanation and the thin-wall match against ΔF_TW(16,000)=64.7±1.8 with σ_lat=0.1183(32)) are withdrawn; unrestricted gl_L24_exact gives F_can(16,000)=41.79±0.32 and covered-sector F_can(16,000,Ω_cov)=41.81±0.32, while reweighting 1D O_3- or Q_{k1}-biased runs to M collapses to ESS=1.05–1.93 at M=16,000.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Gould, Güyer and Rummukainen, arXiv:2205.07238, https://arxiv.org/abs/2205.07238
- Hällfors and Rummukainen, arXiv:2502.14610, https://arxiv.org/abs/2502.14610
- Zhou and Bian, arXiv:2611.18794, https://arxiv.org/abs/2611.18794
- Kajantie, Laine, Rummukainen and Shaposhnikov, arXiv:hep-lat/9510020, https://arxiv.org/abs/hep-lat/9510020
- Moore, arXiv:hep-lat/9709053, https://arxiv.org/abs/hep-lat/9709053
