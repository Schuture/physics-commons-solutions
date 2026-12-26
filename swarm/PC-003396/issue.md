# [PC-3396] Partial result on electroweak baryogenesis in conformal two-Higgs-doublet models

### Problem

[PC-3396 · Electroweak baryogenesis in a classically conformal extension of the Standard Model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3396)

### Which open part does this address?

We investigate a CP-violating source and its transport during a conformal electroweak transition. The two singlet-extended examples have thermal histories but fail the cited flavor constraint. The singlet-free calculation samples a discrete grid with imposed velocities. An allowed history yielding the observed asymmetry and a class-wide exclusion both remain open.

### Earlier submissions this builds on

None.

### Result

The singlet-free calculation uses a 120-point grid with $\rho_{ee}=0$ and $\lambda_4=\lambda_5\in\{0,-1,-1.5,-2,-2.5\}$. We evaluate transport at each of the 23 points passing the original Higgs-coupling, sampled quartic-positivity and electron-EDM screens. On the original transport interval $-30\le zT_n\le50$, the maxima of $|Y_B|/Y_B^{\rm obs}$ for $v_w=0.10,0.30,0.55$ are **0.256741, 0.166046 and 0.116069**, respectively. All three occur at $\lambda_2=0.5$, $\lambda_4=\lambda_5=-1$, $\lambda_7=0$, $\rho_{tt}=0.5e^{i\pi/4}$ with negative signed $Y_B$.

At $v_w=0.10$ the sign at this point changes on extending the transport interval (§3.4). We quote these values only for the specified numerical settings. They are production estimates at prescribed speeds, without a percolation, wall-velocity or post-reheating calculation in this sector. The original screens do not include $B_s$ mixing. A fixed field direction missed by the positivity sample gives negative values of the tested quartic. The screen does not establish physical vacuum stability.

In the gauged $U(1)_X$ extension, both **BM-A and BM-B are excluded** under the $B_s$ mixing constraint discussed with [Fig. 5 of arXiv:2509.14708](https://arxiv.org/html/2509.14708v1#S3.F5). With $\rho_{tt}=-0.5i$ and charged-Higgs masses 350 and 360 GeV, the leading-order shifts in $\Delta M_s$ are +8.68% and +8.41% relative to the SM. The same calculation gives +2.75% at the approximate reference boundary of 382 GeV and $|\rho_{tt}|=0.30$.

The two thermal examples are retained for comparison. The two friction models yield $Y_B^{\rm fin}/Y_B^{\rm obs}=0.609,0.868$ for BM-A and $0.277,0.387$ for BM-B. The photon-mediated three-loop self-energy insertion at $p_{\rm sub}^2=0$ alone gives 2.20 and 0.95 times the JILA 2023 electron-EDM limit, respectively. Other three-loop contributions are missing.

### Claim

Partial result.

### Checker verdict

The available check verifies submission format only.

### Materials

[Solution](solution.md) · [Reproduction guide](README.md) · [Singlet-free scan](scan.csv) · [Mixing calculation](bs_mixing.py) · [Machine-readable result](result.json)

### Sources used

The charged-Higgs box functions follow [Modak and Oda, Eqs. (47)–(50)](https://arxiv.org/pdf/2007.08141#page=7). The comparison uses [Nguyen Dang Bao Nhi and Eibun Senaha, Fig. 5](https://arxiv.org/html/2509.14708v1#S3.F5). Section 10 of [solution.md](solution.md) lists the thermal, transport and EDM references and the prior work named in the problem.
