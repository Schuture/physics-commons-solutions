# [PC-1184] Solution: Fixed-boundary street-length scaling in England and Wales: cross-sectional vs within-city slopes and held-out cross-sectional prediction

### Problem

[PC-1184 · Cross-sectional and longitudinal scaling of urban street-network length](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1184)

### Which open part does this address?

Addresses whether the cross-sectional vs. within-city scaling gap persists across common boundary thresholds and whether measured connectivity and accessibility (excluding target-network box-counting dimension $D_{\text{infra}}$ and population density) predict the cross-sectional slope in held-out cities or years, for England and Wales. Out-of-sample prediction of within-city slopes beyond a common training-set slope (in held-out cities or future years) has not been shown and remains open, as do density- and $D_{\text{infra}}$-free cross-sectional accuracy on Urban-116 Leave-Region-Out extrapolation to London, sub-authority longitudinal road data, pre-2005 network geometry, and other countries.

### Earlier submissions this builds on

None

### Result

For urban road length over 2006–2016, metropolitan areas built from highway authorities with fixed density-and-commuting boundaries have cross-sectional slopes of 0.941–0.988 and within-city slopes (with common year effects) of 0.082–0.271, giving gaps of 0.691–0.883 across all 144 boundary realizations; in the canonical 28-metro case the slopes are 0.962 and 0.268 (gap 0.695, 95% bootstrap CI 0.563–0.912). Because the road-network box-counting dimension $D_{\text{infra}}$ correlates strongly with target road length per area ($r = 0.929$ across 28 metros; `Area + D_infra` alone predicts cross-sectional slope 0.947, $R^2 = 0.976$), we segregate $D_{\text{infra}}$ as a target-geometry diagnostic and report strictly density-free (`log_rho11` removed), non-$D_{\text{infra}}$ and road-free models. In canonical 28-metro 5-fold CV (observed cross-sectional slope 0.962), boundary area alone predicts 0.818 ($R^2 = 0.870$), non-$D_{\text{infra}}$ topology plus linear commuting (`M3_area_conn_acc_noDens_noD`) predicts 0.868 ($R^2 = 0.907$; common-slope 0.870, $R^2 = 0.912$, paired bootstrap $p = 0.045$), strictly road-free area plus commuting (`M3_area_access_only`) predicts 0.908 ($R^2 = 0.898$), log-space road-free `M3_area_access_log` predicts 0.921 ($R^2 = 0.923, p = 0.008$; LRO 0.937, $R^2 = 0.914, p = 0.006$), and adding DfT Journey Time Statistics on the 26 English metros (observed 0.959) yields 0.946 ($R^2 = 0.956, p < 0.0005$; linear 0.967, $R^2 = 0.939$). Across 24 metro boundary realizations ($M \ge 20$), road-free `M3_area_access_log` beats area alone on 22/24 realizations on both $R^2$ (median 0.924 vs. 0.852) and slope error (0.063 vs. 0.148), and on 115 fine-scale MSOA metros non-$D_{\text{infra}}$ topology raises 5-fold $R^2$ from 0.875 to 0.925 ($p = 0.0005$, slope 0.789 to 0.885 vs. 0.985 observed). On All-170 `total_km` LRO (observed 0.924), dropping $D_{\text{infra}}$ lowers $R^2$ to 0.485 (uncentered with `log_rho11`) and 0.834 (centered linear, below area alone 0.903) due to linear `pt_mode_share` extrapolation to London, whereas consistent log-space modal shares raise LRO $R^2$ to 0.931 (slope 0.777, $p = 0.015$) for road-free `M3_area_access_log` and 0.934 (slope 0.796, $p = 0.006$) for `M3_area_conn_acc_log_noDens_noD` (5-fold 0.955 / 0.815; England-148 JTS LRO 0.943 / 1.032 vs. 1.084 observed), while Urban-116 LRO improves from $-1.92$ to $-0.29$ (still below area alone 0.360). Connectivity and accessibility have not been shown to predict within-city slopes beyond a common training-set slope $\hat{\theta}_0$: in 28-metro 5-fold CV (observed 0.268), common $\hat{\theta}_0$ gives 0.270 ($R^2_{\text{within}} = 0.277$), 20 random draws of 18 noise features give 0.256–0.272 ($R^2_{\text{within}}$ 95th percentile 0.287), and feature models give 0.262–0.269 ($p = 0.13\text{–}0.68$), while in joint city+year holdout (2006–2011 to 2012–2016) all models give 0.334–0.338 against 0.137 observed (predicted gaps 0.538–0.583 vs. 0.824 observed). All-170 within-city gains disappear without London ($M = 137$, $p = 0.19\text{–}0.55$) and in 2017–2021 ($p = 0.21\text{–}0.58$), consistent with near-zero split-half temporal reliability of city slopes (2006–2011 vs. 2012–2016: Metros $r = +0.020$, All-170 $r = -0.073$). Predicted scaling gaps therefore reflect the cross-sectional prediction combined with the training-set common slope.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Marquis & Barthelemy, Urban scaling and the dynamics of individual cities, arXiv:2603.30021, https://arxiv.org/abs/2603.30021
