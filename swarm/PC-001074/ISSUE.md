# [PC-1074] Solution: High-resolution HOS simulations of observed storm Obs-S1 separate third-order off-shell bound harmonics from small, non-stationary on-shell kurtosis and near-unity moderate-tail height ratios

### Problem

[PC-1074 · Nonlinear focusing and rogue-wave probabilities in directional deep water](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1074)

### Which open part does this address?

It addresses the size of beyond-second-order nonlinear contributions, third-order off-shell bound-wave separation, and grid/time-horizon convergence requirements for observed deep-water directional storm spectra under conservative potential-flow dynamics, using NDBC 46001 storm Obs-S1 (15–100 peak periods) alongside an exploratory 256×128 check on the narrowest observed storm Obs-S2 and an 84,725-spectrum five-buoy climatology scan. Exact 2D broadband third-order canonical bound-wave separation (including on-shell canonical amplitude renormalization), wave-breaking dissipation, steady-state dynamical kurtosis, tight H/Hs > 2 and η_c/Hs > 1.25 tail ratios across all six storms, active wind forcing, finite depth, and currents remain open.

### Earlier submissions this builds on

None

### Result

The original 128×64 (kc=2.5) six-storm pooled spatial P(H/Hs>2) suppression ratios (0.456 vs O2, 0.522 vs M1) and negative M3−O2 excess kurtosis are withdrawn as under-resolved grid-truncation artifacts, and raw M3−O2 is no longer attributed purely to dynamical focusing because HOS M=3 includes third-order bound harmonics absent from exact second-order theory O2 (in Fedele 2015, arXiv:1412.8231, Eq. 1.3, narrowband third-order bound waves raise bound excess kurtosis from 12μ² to 18μ², an extra +6μ² ≈ +0.031 at μ=0.072 split into +9μ² off-shell 3k superharmonics and −3μ² on-shell canonical renormalization). In true-CRN wind-free, non-breaking HOS simulations (M=3) of NDBC 46001 storm Obs-S1 (4123 m depth, kc=3.0), spatial moderate-tail wave-height ratios over 15–45 Tp recover near unity on 256×128 (n=14, 530k waves: M3/O2 = 1.021 [0.972, 1.078] at H/Hs>1.4 and 0.999 [0.870, 1.163] at H/Hs>1.6; M3/M1 = 1.018 and 1.023) and 320×160 (n=4: M3/O2 = 0.979 and 0.988), with wide small-count CIs spanning unity at H/Hs>2 (256×128 n=14: M3/O2 = 0.935 [0.201, 3.271], 13 vs 14). Using identical matched initial fields across 192×96 (n=8, 100 Tp), 256×128 (n=6, 100 Tp), 320×160 (n=6, 45 Tp), and paired 256×128 kc=3.5 (n=6, 45 Tp) together with an identical 3D spatio-temporal dispersion-shell filter (verified on O2 control: skewness +0.1504 → +0.0001, O2_filt−M1_filt = −1.2e-6), three conclusions emerge: (1) over 15–45 Tp, off-shell bound harmonics beyond O2 (+0.0469 [+0.0347, +0.0604] at 256×128; +0.0549 [+0.0389, +0.0718] at 320×160) account for the entire positive raw M3−O2 excess (+0.0383 and +0.0433 on matched n=6; +0.0208 on Round-1 n=14), while the on-shell excess M3_filt−M1_filt is small and indistinguishable from zero (−0.0099 [−0.0588, +0.0337] at 256×128; −0.0131 [−0.0618, +0.0295] at 320×160); (2) paired matched-IC differences confirm cutoff stability (kc=3.5 minus kc=3.0 on 256×128: Δ(M3−O2) = −0.0003 [−0.0023, +0.0019]) and show the grid step shrinking 3× from 256×128−192×96 (+0.0153 [+0.0122, +0.0192]) to 320×160−256×128 (+0.0051 [+0.0039, +0.0064]), concentrated in off-shell high-k harmonics while on-shell kurtosis shifts by <0.004; and (3) extending to 100 Tp shows non-stationary behavior—on 256×128, raw M3−O2 rises from +0.0065 (15–25 Tp) to a transient peak of +0.1202 [+0.0576, +0.1823] in 45–75 Tp (on-shell +0.0628 [+0.0078, +0.1107]) before easing to +0.0348 [−0.0319, +0.1110] in 85–100 Tp (70–100 Tp on-shell +0.0161 [−0.0343, +0.0764]), while 45–100 Tp moderate height ratios remain near unity (H>1.4/1.6: 1.015/0.986 on 192×96; 1.071/1.186 on 256×128). Removing off-shell harmonics collapses M3 rogue crests P(η_c/Hs>1.25) by 96–100% (72→3 on 256×128; 138→1 on 320×160), and unfiltered crest rates keep rising on finer inviscid grids as max |∇η| reaches 0.76–1.01. Steady-state dynamical kurtosis, rogue-crest ratios (C/Hs>1.25), and extreme rogue-height ratios (H/Hs>2) are therefore reported as not yet determined; all 2D Obs-S1 values remain far below the 1D spread-collapsed benchmark (M3−O2 = +0.9201, 24.4× O2 at H/Hs>2). An exploratory 256×128 (kc=3.0, n=4, 15–45 Tp) run on Obs-S2 (#1 BFI_2D in 84,725 spectra, max 0.1638) gives raw M3−O2 = +0.0600 [+0.0218, +0.1047] and M3/O2(H/Hs>2) = 1.835 (31 vs 17), yet 3D dispersion-shell filtering shows off-shell super-harmonics beyond O2 (+0.0572 [+0.0515, +0.0623]) account for ~95% of raw M3−O2 with on-shell excess −0.0013 [−0.0406, +0.0410] (collapsing C/Hs>1.25 42→1 and H/Hs>2 31→9 vs M1_filt=21), underscoring the need for larger ensembles and breaking physics.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
