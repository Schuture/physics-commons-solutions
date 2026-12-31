# [PC-7180] Solution: Symmetry-projected deformed Bogoliubov coupled cluster for parity doublets: formalism and small-model benchmarks

### Problem

[PC-7180 · Symmetry-restored deformed Bogoliubov coupled cluster for nuclear parity doublets](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7180)

### Which open part does this address?

Addresses the construction and small-model verification of a symmetry-restored deformed quasiparticle coupled-cluster formalism ($P^N P^J_{KK} P^\pi$-BCCSD/BCCD) and its parity-odd and $PT$-odd doublet transition matrix elements on schematic 12- and 16-orbital Hamiltonians. Still open are an accurate scalable treatment of $W_{>2}$ disentanglement terms, accurate single- or multi-reference descriptions of genuinely paired odd-$A$ parity doublets (including 3D odd-$A$ references with $\langle Q_{10}\rangle=0$ in spaces containing direct $\Delta j=3$ octupole couplings), multi-reference shape mixing, variation after projection, triples, and *ab initio* $^{225}\mathrm{Ra}$ with chiral forces in large spaces.

### Earlier submissions this builds on

None

### Result

A deformed Bogoliubov coupled-cluster formalism with particle-number, angular-momentum ($K=K$) and parity projection, odd-$A$ one-quasiparticle blocking, and parity-doublet transition matrix elements is derived, implemented, and benchmarked against exact diagonalization in schematic 12- and 16-orbital models. With exact (untruncated) disentanglement and $\Lambda\neq 0$ (`ExW-LR`), the method achieves strong simultaneous pairing and symmetry-restoration accuracy on **even-$A$** benchmarks: Model 2 ($P^N P^\pi$) even-$A$ $N=6$ transitions (`E_+` within `0.0026–0.1011` across $\chi_3\in[0,0.60]$, $\mu$-spread reduced `168x`) and Model 1 ($P^N P^J_{00} P^\pi$, $\langle Q_{10}\rangle=0$) even-$A$ $N=6$ $0^+$ energies across $q_3\in[0.5,2.2]$ within `0.0025` of exact `-0.61473` (spread `0.0039`, `172x` smaller than HFB). On **odd-$A$** parity doublets, however, paired performance is limited in both models:
- **Model 2 odd-$A$ ($N=5$, regenerated from converged global HFB minima, `conv=True` everywhere):** At the genuinely **paired** points ($\chi_3=0.20, 0.30, 0.35$; $\mathrm{Var}(N)_{\mathrm{HFB}}=3.28, 2.68, 2.03$), performance is poor: at $\chi_3=0.20$ unconstrained HFB converges to a parity-conserving positive-parity state ($Q_3=0$, **wrong ground-state parity** vs exact $P_{\mathrm{gs}}=-1$, vanishing $\mathcal{N}_-\sim 10^{-13}$), so single-reference projection yields only $E_+=-2.0641$ (exact `-2.0772`) and no doublet; at $\chi_3=0.30$ and $0.35$, projected BCCSD recovers the negative ground-state parity ($E_- < E_+$), but `ExW-LR` overestimates $|\Delta E|$ by `5.1x` ($E_--E_+=-0.2027$ vs exact `-0.0399`) and `17.1x` (`-0.3331` vs `-0.0194`) and $|S_{z,+-}|$ by `5–6x` and `24–30x`, yielding $S_d=-10.01$ (exact `-7.61`) and `-9.19` (exact `-4.93`; `ExW-Var = -9.24`, $W_{\le 2}$-LR $= -10.00$). The accurate Model 2 odd-$A$ Schiff moments at $\chi_3=0.45, 0.55$ (`+32.30` and `+56.78` vs exact `+28.43` and `+55.94`) use **unpaired Slater-determinant references ($\mathrm{Var}(N)\approx 0$)** and thus test $P^\pi$-CCSD only, not pairing or particle-number projection $P^N$.
- **Model 1 3D odd-$A$ ($N=5, K=\tfrac{1}{2}$):** We withdraw the earlier `-93.97` vs exact `-102.22` single-point agreement as a $\langle Q_{10}\rangle=0$ result. Once $\langle Q_{10}\rangle=0$ is strictly enforced on the lowest constrained HFB minimum, the positive-parity norm collapses ($|\mathcal{N}_+|\le 2.3\times 10^{-4}$ at $q_3=2.0$) and $S_{\mathrm{doublet}}$ drops to `[-0.15, +0.03]` (`[-7.73, -1.11]` at $q_3=1.8$, exact `-102.22`) because $Q_{30}$ has zero matrix elements on the $0s_{1/2}\text{--}0p_{1/2}$ doublet in this 12-orbital space; an intentional nonzero dipole constraint $Q_{10}\neq 0$ restores balanced norms and transition matrix elements, but $\Delta E$ and $S_{\mathrm{doublet}}$ remain strongly dependent on $Q_{10}$ (`-301.9` to `-71.1` across $Q_{10}\in[-0.10,-0.80]$ at $q_3=2.0$ with `ExW-LR`, and unstable under $W_{\le 2}$, giving `-153.82` LR / `-75.65` L0 at $Q_{10}=-0.66$ and spiking to `-818.5`/`-1615.8` at $Q_{10}=\mp 0.50$).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- J. Engel, arXiv:2501.02744, https://arxiv.org/abs/2501.02744
- E. F. Zhou, J. M. Yao, J. Engel, J. Meng, arXiv:2507.01369, https://arxiv.org/abs/2507.01369
- G. Hagen, B. Bally, T. Papenbrock, arXiv:2610.13449, https://arxiv.org/abs/2610.13449
- G. Hagen, T. Papenbrock, arXiv:2611.26404, https://arxiv.org/abs/2611.26404
- Marino et al., arXiv:2512.17311, https://arxiv.org/abs/2512.17311
- Aytekin, Bally, Tichai, arXiv:2612.26264, https://arxiv.org/abs/2612.26264
- Y. Qiu, T. M. Henderson, T. Duguet, G. E. Scuseria, Phys. Rev. C 99, 044301, arXiv:1810.11245, https://arxiv.org/abs/1810.11245
- Song, Henderson, Scuseria, arXiv:2611.20108, https://arxiv.org/abs/2611.20108
- Ghosh, Henderson, Scuseria, arXiv:2609.34128, https://arxiv.org/abs/2609.34128
- Scalesi, Duguet, Somà, arXiv:2608.28091, https://arxiv.org/abs/2608.28091
- Duguet, arXiv:1406.7183, https://arxiv.org/abs/1406.7183
- Signoracci et al., arXiv:1412.2696, https://arxiv.org/abs/1412.2696
- Duguet, Signoracci, arXiv:1512.02878, https://arxiv.org/abs/1512.02878
- Robledo, arXiv:0901.3213, https://arxiv.org/abs/0901.3213
- Bertsch, Robledo, arXiv:1108.5479, https://arxiv.org/abs/1108.5479
