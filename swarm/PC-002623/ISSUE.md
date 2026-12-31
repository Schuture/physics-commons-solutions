# [PC-2623] Solution: Loss of uniform elongation in irradiated EUROFER97: a hardening-plus-loop-clearance model and no-softening baselines tested on 43 tensile conditions

### Problem

[PC-2623 · What controls the loss of uniform elongation in neutron-irradiated ferritic–martensitic steels?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2623)

### Which open part does this address?

It evaluates, for EUROFER97 and its variants only, continuum Considère models with and without loop-clearance softening against 43 multi-reactor bulk tensile conditions, ruling out strict constant-instability-stress strain shifting and unmodified-work-hardening additive/RSS baselines while showing that bulk (UE_p, σ_PIS) data alone do not decide between loop-clearance softening and no-softening enhanced-recovery mechanisms for the onset of necking. Deciding the dominant necking-onset mechanism in bulk specimens, extension to F82H and conventional 9-12Cr steels, prediction of irradiated yield stress, and the dose and temperature dependence of the clearance/recovery parameters remain open.

### Earlier submissions this builds on

None

### Result

A Considère model with a two-step dislocation-loop-clearance softening law (M3), taking irradiated yield stress as input and with two parameters (ε0 = 0.0229, f_cl = 0.568) fitted to one 2.1 dpa Bridgman true stress-strain curve (RMSE 7.99 MPa), predicts uniform plastic elongation zero-fit with RMSE 0.78% on 33 EUROFER97 conditions irradiated at ≤350 °C (0.74% on all 43; σ_PIS RMSE 26.4 MPa low-T, 0/33 false zeros), against 1.07% for strict constant-instability-stress shifting (M1; 22/33 false zeros, σ_PIS RMSE 51.9 MPa) and 3.00% / 3.75% for unmodified-work-hardening root-sum-square (M2b) and additive (M2a) baselines. In all 20 paired HFIR conditions near 3 dpa the measured plastic-instability stress rose by 50.6–230.7 MPa rather than staying constant, ruling out strict M1 alongside unmodified-θ0 M2a/M2b. However, M3 is a predictive continuum fit that does not decide between loop-clearance softening and no-softening work-hardening exhaustion for the onset of necking: other strictly non-softening (θ > 0) models calibrated on the same 2.1 dpa curve capture 85–120% of the observed mean elongation loss (5.09% → 1.46%)—including partial strain-shift plus offset σ0(ε+εs)+c (M1b: εs = 0.0750, c = 40.9 MPa, Fig. 21a RMSE 7.11 MPa; transferred with c = 0.261Δσy, mean UE_p 1.38%, RMSE 1.18%, σ_PIS RMSE 41.3 MPa, 18/33 false zeros) and homogeneous Kocks–Mecking enhanced dynamic recovery without softening (M2c-Add: β = 1 + 7.11Δσy/σy0, Fig. 21a RMSE 7.21 MPa, zero-fit low-T mean UE_p 1.47%, RMSE 0.51%, σ_PIS RMSE 28.2 MPa, 0/33 false zeros; M2c-RSS: RMSE 0.77%, σ_PIS RMSE 23.8 MPa, 0/33 false zeros). Softening and monotonic no-softening models diverge only on post-necking / post-peak diagnostics (the 2.1 dpa Bridgman θ(ε) plateau-and-recovery and the 21 dpa 1D axisymmetric necking-bar post-peak slopes), which remain consistent with post-peak softening at high dose without settling the bulk necking-onset mechanism.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- T. S. Byun and K. Farrell, Acta Mater. 52, 1597 (2004)
- T. S. Byun et al., Acta Mater. 56, 1044 (2008)
- U. F. Kocks and H. Mecking, Prog. Mater. Sci. 48, 171 (2003)
- Bhattacharya et al., Fusion Eng. Des. 173, 112935 (2021)
- Bhattacharya et al., J. Phys. Energy 4, 034003 (2022)
- Yuan et al., Phil. Mag. Lett. 105, 2512307 (2025), https://publikationen.bibliothek.kit.edu/1000183364/162729464
- Chakin et al., Nucl. Mater. Energy 45, 102034 (2025), https://publikationen.bibliothek.kit.edu/1000187660/171189354
- Terentyev et al., J. Nucl. Mater. 635, 157169 (2026/2027)
