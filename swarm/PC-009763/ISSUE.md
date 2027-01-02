# [PC-9763] Solution: Seeded high-overlap slabs at T=6.0 under Kob–Berthier template pinning: kinetic front-velocity bound and pre-transition arrest on the liquid side

### Problem

[PC-9763 · Nucleation of the high-overlap glass under equilibrium random pinning](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9763)

### Which open part does this address?

Addresses whether supercritical high-overlap regions grow into a low-overlap liquid under fixed equilibrium pinning and local particle dynamics, providing finite-time kinetic front-velocity constraints and an explicit liquid-side sensitivity control. Because local MD at $T=6.0$ ($t \le 10^5$) already stalls on the liquid side well below $c_K(6.0)\approx 0.165$, it remains open whether activated nucleation or front propagation occurs on longer timescales ($t \gg 10^5$), in larger systems, or in models where local dynamics remains mobile up to $c_K$.

### Earlier submissions this builds on

None

### Result

In 3D 50:50 binary harmonic spheres under Kob & Berthier's rescaled-template pinning ($\rho_{\rm tmpl}=0.672$ rescaled to box $L$) and local Langevin MD ($N=1000$, $t=10^5$) at $T=6.0$ (in $10^{-4}\epsilon$, where Kob & Berthier report a sharp susceptibility peak at $c_K\approx 0.160\text{–}0.167$ and we confirm the unpinned liquid relaxes with $\tau_\alpha \approx 7.0\times 10^4$), glass-side slabs at $c=0.22$ (3 independent configurations equilibrated for $t_{\rm eq0}=1.5\times 10^5$) show no statistically detectable front propagation: post-transient ($t>0$) half-height front velocity has mean and between-realization standard error $v_{\rm half}=(+0.289\pm 0.442)\times 10^{-6}\,\sigma_{00}/\tau$ (individual slopes: $-0.104, +1.172, -0.201\times 10^{-6}$; under i.i.d. approximately normal realization slopes with $n=3, \mathrm{df}=2$, the two-sided 95% Student-$t$ interval is $[-1.61,\, +2.19]\times 10^{-6}\,\sigma_{00}/\tau$ and the one-sided 95% upper bound is $v_{\rm half}\le +1.58\times 10^{-6}\,\sigma_{00}/\tau$), integrated velocity is $v_{\rm int}=(-1.46\pm 0.78)\times 10^{-6}\,\sigma_{00}/\tau$ (two-sided 95% Student-$t$ CI $[-4.81,\, +1.89]\times 10^{-6}$, one-sided 95% upper bound $+0.81\times 10^{-6}$), core overlap remains locked ($q_{\rm core}=0.908\pm 0.012 \to 0.914\pm 0.017$), and near-interface overlap shows no excess over paired unseeded runs ($\Delta q_{\rm near}-\Delta q_{\rm spont}=-0.0002\pm 0.0388$). In a type-swapped mismatched slab control on identical pins (`T60_c22_mis_r1`, $t=60$k), the $A\leftrightarrow B$ swap and 4000-step in-place pre-relaxation already eliminate species-matched overlap with $\mathcal{C}_0$ prior to $t=0$ ($q_{\rm core}(0)=0.047$, $e_{\rm seed,0}=2.93\times 10^{-3}$ vs. $e_{\rm eq}=0.743\times 10^{-3}$); over $t=60$k its overlap with $\mathcal{C}_0$ remains at a low residual level drifting modestly upward toward the disordered exterior ($q_{\rm core}=0.109\to 0.155$ vs. $q_{\rm far}=0.282\to 0.299$, $\text{MSD}_s=0.882$), showing failure to lock onto $\mathcal{C}_0$ rather than time-resolved melting of an initially coherent mismatched slab. However, a liquid-side control scan under the identical pinning ($c=0.03, 0.06, 0.10, 0.13 < c_K$) shows that slabs melt cleanly only deep in the liquid ($c=0.03$: $v_{\rm half}=(-42.4\pm 6.6)\times 10^{-6}$, $q_{\rm core}\to 0.265$; $c=0.06$: $q_{\rm core}\to 0.533\pm 0.054$ across 2 realizations, near Kob & Berthier's $\tau_\alpha=10^7$ line at $c\approx 0.062$) and already stall kinetically on the liquid side at $c=0.10$ ($v_{\rm half}=(-0.11\pm 1.37)\times 10^{-6}$, 2 realizations) and $c=0.13$ ($v_{\rm half}=(-0.03\pm 0.52)\times 10^{-6}$). Thus, the absence of detectable front motion at $c=0.22$ is a finite-time kinetic constraint ($v_{\rm half}=(+0.289\pm 0.442)\times 10^{-6}\,\sigma_{00}/\tau$; two-sided 95% Student-$t$ CI $[-1.61,\, +2.19]\times 10^{-6}\,\sigma_{00}/\tau$, one-sided 95% upper bound $+1.58\times 10^{-6}\,\sigma_{00}/\tau$) rather than evidence against thermodynamic glass-side nucleation.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Cammarota, Ozawa, Tarjus, The Kauzmann Transition to an Ideal Glass Phase, arXiv:2209.11049, https://arxiv.org/abs/2209.11049
- Kob, Berthier, Probing a Liquid to Glass Transition in Equilibrium, Phys. Rev. Lett. 110, 245702 (2013), arXiv:1301.1795, https://arxiv.org/abs/1301.1795
- Ninarello, Berthier, Coslovich, Models and Algorithms for the Next Generation of Glass Transition Studies, Phys. Rev. X 7, 021039 (2017), arXiv:1704.08864, https://arxiv.org/abs/1704.08864
