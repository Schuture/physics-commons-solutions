# [PC-3396] Solution: Partial result on electroweak baryogenesis in conformal two-Higgs-doublet models

### Problem

[PC-3396 · Electroweak baryogenesis in a classically conformal extension of the Standard Model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3396)

### Which open part does this address?

We investigate a CP-violating top-Yukawa source and its transport during a classically conformal electroweak transition. The singlet-free calculation samples a discrete 120-point grid with prescribed wall velocities on a domain-converged transport interval, without percolation, computed wall speeds or post-reheating washout. The two singlet-extended thermal histories include completion, computed wall speeds and washout, but both benchmarks are excluded by the cited $B_s$ mixing constraint. An allowed thermal history yielding the observed baryon asymmetry and a class-wide exclusion both remain open.

### Earlier submissions this builds on

None.

### Result

The singlet-free calculation uses a 120-point grid with $\rho_{ee}=0$ and $\lambda_4=\lambda_5\in\{0,-1,-1.5,-2,-2.5\}$. We evaluate transport at all 23 points passing the original Higgs-coupling, sampled quartic-positivity and electron-EDM screens on the domain-converged interval $-1000\le zT_n\le3000$ (uniform wall spacing $\Delta(zT_n)=0.125$ across $[-20,30]$ with smoothly stretched geometric tails, tolerance $10^{-6}$). Across all 69 evaluations, the converged maxima of $|Y_B|/Y_B^{\rm obs}$ at $v_w=0.10,0.30,0.55$ are **0.099871** (signed $+0.099871$, grid 37: $\lambda_2=0.5$, $\lambda_4=\lambda_5=-2$, $\lambda_7=0$, $\rho_{tt}=0.2e^{i\pi/4}$), **0.127857** (signed $-0.127857$, grid 14: $\lambda_2=0.5$, $\lambda_4=\lambda_5=-1$, $\lambda_7=0$, $\rho_{tt}=0.5e^{i\pi/4}$) and **0.116618** (signed $-0.116618$, grid 14), with overall maximum **0.127857** at $v_w=0.30$.

All 69 evaluations agree to $\le2.7\times10^{-8}$ with exact infinite-domain invariant-subspace asymptotic boundary conditions and the analytic symmetric-phase tail integral; extending to $[-1500,4000]$ leaves grids 14 and 37 unchanged to 7 decimal places (§3.4). These are production estimates at prescribed speeds without percolation, computed wall velocities, reheating, dilution or washout. The original screens do not include $B_s$ mixing, and a fixed field direction missed by the 2,000-point positivity sample gives negative values of the tested quartic, so the screen does not establish physical vacuum stability.

In the gauged $U(1)_X$ extension, both **BM-A and BM-B are excluded** under the $B_s$ mixing constraint discussed with [Fig. 5 of arXiv:2509.14708](https://arxiv.org/html/2509.14708v1#S3.F5). With $\rho_{tt}=-0.5i$ and charged-Higgs masses 350 and 360 GeV, the leading-order shifts in $\Delta M_s$ are **+8.68%** and **+8.41%** relative to the SM. The same calculation gives **+2.75%** at the approximate reference boundary of 382 GeV and $|\rho_{tt}|=0.30$.

The two thermal examples are retained only as excluded illustrations. The two friction models yield $Y_B^{\rm fin}/Y_B^{\rm obs}=0.609,0.868$ for BM-A and $0.277,0.387$ for BM-B. The photon-mediated three-loop self-energy insertion at $p_{\rm sub}^2=0$ alone gives 2.20 and 0.95 times the JILA 2023 electron-EDM limit, respectively; other three-loop contributions are missing.

### Claim

Partial result.

### Checker verdict

The available check verifies submission format only.

### Materials

[Solution](solution.md) · [Reproduction guide](README.md) · [Singlet-free scan](scan.csv) · [Mixing calculation](bs_mixing.py) · [Machine-readable result](result.json)

### Sources used

The charged-Higgs box functions follow [Modak and Oda, Eqs. (47)–(50)](https://arxiv.org/pdf/2007.08141#page=7). The comparison uses [Nguyen Dang Bao Nhi and Eibun Senaha, Fig. 5](https://arxiv.org/html/2509.14708v1#S3.F5). Section 10 of [solution.md](solution.md) lists the thermal, transport and EDM references and the prior work named in the problem.
