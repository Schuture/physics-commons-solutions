# [PC-2605] Solution: RFOT and shear modulus: equilibrated analysis sensitivity and physical-aging barrier decoupling in a 3D polydisperse glass former

### Problem

[PC-2605 · Origin of the quantitative link between structural relaxation time and plateau shear modulus within RFOT](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2605)

### Which open part does this address?

It measures plateau shear modulus $G_p$, athermal $G_{\rm IS}$, local dipolar stiffness $\kappa$, $T$-jump activation barriers, and cavity point-to-set length $\xi_{\rm PTS}$ simultaneously in regenerated swap-equilibrated states ($T=0.200$ to $0.068$, with $T=0.062$ withdrawn after a 370k-sweep equilibration diagnostic) and during physical aging ($T_i=0.25\to T_{\rm age}=0.075$, $t_w=1$ to $5000$). In equilibrium, it establishes that the below-$T_{\rm MCT}$ barrier split and Hybrid Elastic-RFOT exponent $\psi$ are not uniquely determined across plateau-modulus and fixed-vs-free attempt-time choices. Out of equilibrium, it establishes an analysis-robust decoupling: for $t_w=300\text{–}5000$, $G_p$ reaches $85\text{–}101\%$ of equilibrated $T=0.075$ while the barrier stays $35\text{–}41\%$ below equilibrium under free $t_0$ ($25\text{–}28\%$ below even under shared $t_0$). The problem remains open for independently fixing the equilibrium attempt-time/softening law below $T_{\rm MCT}$, for deeper equilibrated states ($T\le 0.062$), for directly measured deep-supercooled relaxation times, for other glass formers, and for a quantitative model of late-aging barriers.

### Earlier submissions this builds on

None

### Result

In simulations of a 3D non-additive polydisperse soft-sphere liquid ($n=12$, $\epsilon=0.2$, $\rho=1.0$, $N=1000$, $T_{\rm MCT}=0.104$) across 7 demonstrably equilibrated temperatures ($T=0.200$ to $0.068$; multi-chain Swap MC burn-in $20\text{k}\text{–}250\text{k}$ sweeps $=7.2\text{–}17.1\,\tau_{F_s}^{\rm swap}$, total $35\text{k}\text{–}430\text{k}$ sweeps/chain; $T=0.062$ withdrawn) with 4-point 100%-relaxed $T$-jump Arrhenius fits passing linearity checks over the reheating window ($\chi^2_{\rm red}=0.09\text{–}1.45$), the equilibrium barrier split below $T_{\rm MCT}$ ($0.104\to 0.068$) and Hybrid Elastic-RFOT exponent $\psi$ ($B=c\,G_p\,\xi_{\rm PTS}^\psi$) are not uniquely pinned down across analysis choices: with free-$t_0$ extrapolated $B_{\rm eff}$ (benchmarked directly at $T=0.104$, where equilibrium MD $\tau_{Q05}^{\rm MD}=974.2$ matches the pure 4-point free-$t_0$ $T$-jump prediction $994.0$ within $2\%$, vs. $632.0$ for shared $t_0$), finite-$T$ $G_p$ carries $24.0\text{–}48.5\%$ of below-$T_{\rm MCT}$ $\Delta\ln B_{\rm eff}$ across $G_{\rm step}(1,2,5)$ and $G_{\rm SF}(5,10)$ ($36.4\text{–}68.5\%$ full range) and $\psi\in[0.72, 1.65]$ across modulus definitions and $\xi_{\rm PTS}$ brackets ($1.12\pm 0.09$ on $G_{\rm step}(2),\xi_{\rm rand}$; $0.85\pm 0.07$ on $\xi_{\rm avg}$; $0.73\pm 0.07$ on $\xi_{\rm fwd}$), whereas with a shared attempt time ($E_a^{\rm glob}$ or $E_a^{\rm sc}$), $G_p$ carries $44.6\text{–}99.6\%$ below $T_{\rm MCT}$ ($57.5\text{–}108.0\%$ full range) and $\psi$ collapses to $0.05\text{–}0.52$ ($0.14\pm 0.16$ on $G_{\rm step}(2)$, consistent with pure shoving). During physical aging ($T_i=0.25\to T_{\rm age}=0.075$, $t_w=300\text{–}5000$), macroscopic $G_{\rm step}(2)$ reaches $85\text{–}101\%$ of equilibrated $T=0.075$ ($G_{\rm step}(1)$ $83\text{–}93\%$, $G_{\rm IS}$ $89\text{–}95\%$) while $B_{\rm eff}$ remains $35\text{–}41\%$ below equilibrium and shared-$t_0$ $E_a^{\rm glob}$ remains $25\text{–}28\%$ below equilibrium, tracking depressed local dipolar stiffness $\kappa_{\rm geom}$ ($53\text{–}81\%$ of equilibrium).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- G. Biroli & J.-P. Bouchaud, The RFOT Theory of Glasses: Recent Progress and Open Issues, C. R. Phys. 24(S1), 1-15 (2023), arXiv:2208.05866, https://arxiv.org/abs/2208.05866
- M. Ozawa & G. Biroli, Elasticity, Facilitation and Dynamic Heterogeneity in Glass-Forming Liquids, Phys. Rev. Lett. 130, 138201 (2023), arXiv:2209.08861, https://arxiv.org/abs/2209.08861
- J.-P. Bouchaud, Why is the Dynamics of Glasses Super-Arrhenius?, 29th Solvay Conference on Physics Proceedings (2024), arXiv:2402.01883, https://arxiv.org/abs/2402.01883
- M. Pica Ciamarra, W. Ji, & M. Wyart, The energy cost of local rearrangements, not cooperative effects, makes a model glass solid, PNAS 121, e2400611121 (2024), arXiv:2302.05150, https://arxiv.org/abs/2302.05150
- M. Pica Ciamarra, J. C. Dyre, E. Lerner, & M. Wyart, Theories of the Glass Transition Based on Local Excitations, arXiv:2603.05209, https://arxiv.org/abs/2603.05209
- M. Pica Ciamarra, The Glass Transition: From Competing Theories to Discriminating Tests, Appl. Phys. Lett., arXiv:2610.36071, https://arxiv.org/abs/2610.36071
- A. Ninarello, L. Berthier, & D. Coslovich, Models and Algorithms for the Next Generation of Glass Transition Studies, Phys. Rev. X 7, 021039 (2017), arXiv:1704.08864, https://arxiv.org/abs/1704.08864
- L. Berthier, P. Charbonneau, D. Coslovich, A. Ninarello, M. Ozawa, & S. Yaida, Configurational entropy measurements in extremely supercooled liquids that break the glass ceiling, PNAS 114, 11356 (2017), arXiv:1704.08257, https://arxiv.org/abs/1704.08257

### Notes

- **Model ranking & zero-parameter Eq $\to$ Aging transfer ($G_p = G_{\rm step}(2)$):** On equilibrium $B_{\rm eff}$ ($\xi_{\rm rand}$), 2-parameter Hybrid Elastic-RFOT M6 ($R^2=0.959$, relRMSE $7.8\%$, $\mathrm{AIC}=43.6$; joint Eq + Aging $\mathrm{AIC}=94.4$) outperforms all 1- and 2-parameter competitors (Pure Shoving M2a $\mathrm{AIC}=191.9$, joint $210.5$; Pure RFOT M5 $209.0$, joint $344.5$; Hybrid $G_{\rm IS}$-RFOT M6b $154.7$, joint $206.7$), while 3-parameter Additive Elastic-RFOT M8 scores slightly lower $\mathrm{AIC}=39.9$ (relRMSE $7.4\%$; joint $80.6$). On shared-$t_0$ equilibrium $E_a^{\rm glob}$, the ranking reverses: 1-parameter Pure Shoving M2a achieves the lowest $\mathrm{AIC}=7.3$ ($R^2=0.969$, relRMSE $5.8\%$) ahead of M6 ($\mathrm{AIC}=8.6$, $\psi=0.14\pm 0.16$). On zero-parameter equilibrium-to-aging transfer to $B_{\rm eff}(t_w)$, Pure Shoving M2a yields lower relRMSE ($12.1\%$) than Hybrid Elastic-RFOT M6 ($21.4\%$ on $\xi_{\rm rand}$, $20.1\%$ on $\xi_{\rm avg}$), because rapid bath-$T_{\rm age}$ cavity pinning ($\xi_{\rm PTS}^{\rm rand}/\xi^{\rm eq}=0.94\text{–}0.98$ at $t_w=1000\text{–}5000$) causes M6 to overpredict late-aging $B_{\rm eff}$.
- **Key limitations:** (1) Below $T_{\rm MCT}$, $T$-jump linearity is verified over the reheating window ($\chi^2_{\rm red}=0.09\text{–}1.45$, $|c_{\rm quad}/\sigma_c|\le 0.67$) and benchmarked by direct equilibrium MD across $\Delta(1/T)=2.21$ at $T=0.104$, but larger extrapolation gaps at $T=0.090, 0.075, 0.068$ ($\Delta(1/T)=4.66, 7.45, 9.15$) remain untested without deeper equilibrium MD. (2) Large-$R$ cavity PT ($R\ge 2.1\text{–}2.65$, $N_{\rm mob}\approx 38\text{–}80$, $n_{\rm cav}=5\text{–}6$ for regenerated low-$T$ states) leaves a forward–random gap of $0.15\text{–}0.44$ (smallest 1–3 radii converge within $0.005\text{–}0.046$), bracketed throughout via $[\xi_{\rm rand}, \xi_{\rm avg}, \xi_{\rm fwd}]$. (3) Late-aging $t_w=3000, 5000$ uses $M=1$ extended trajectory ($M=3$ for $t_w\le 1000$; $n_{\rm cav}=4$ for aging PTS), and bath-$T_{\rm age}$ cavity pinning couples bath temperature to boundary pinning. (4) In finite-size checks ($N=500, 1000, 2000$), all observables agree within $1\sigma$ at $T=0.120$; at $T=0.075$, production $N=1000$ matches short-run $N=2000$ within $1.1\sigma$ in $G_{\rm IS}$ and $G_{\rm step}(2)$, while $N=500$ shows a $-15\%$ suppression in $G_{\rm step}(2)$.
- **Reproducibility:** Leftover pre-equilibration CSVs (12 old `tjump` files and 8 withdrawn $T=0.062$ equilibrium/PTS files; diagnostic trace `trace_N1000_T0.062_diag.csv` retained) have been removed, `reproduce_pc002605.py` enforces the exact 25-file Table 3 manifest (`EQ_TJUMP_GRID`) and deterministically regenerates `results_summary.json` and Figures 1–3, and `README.md` has been synchronized with `solution.md`.
