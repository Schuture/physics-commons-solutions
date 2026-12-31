# [PC-1880] Solution: High-density shear-jamming boundary and rigidity diagnostics (N=250–2000) in the Jin–Yoshino 3D polydisperse model

### Problem

[PC-1880 · High-density boundary of the amorphous sphere jamming plane](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1880)

### Which open part does this address?

It addresses the high-density shear-jamming boundary $(\varphi_j, \gamma_j)$ and its microscopic rigidity, fabric, and amorphous-order diagnostics in the Jin–Yoshino 3D polydisperse model above earlier shear-jamming data ($\varphi_{\rm IJ}^{\max}=0.695$), across $N=250$–$2000$ (including a 3-seed ensemble at $N=500$). It does **not** claim a new isotropic jamming density lower bound: our audited isotropic parent states ($\varphi = 0.7066$–$0.7107$, ARC $\varphi_J^0 = 0.7067$–$0.7108$) sit below Berthier, Ghimenti & van Wijland's (2024) $4\times 10^7$-sweep NPT density ($\approx 0.7202$ at $N=1000$). What sets the maximum density, the ultimate boundary from $\varphi_J^0 \ge 0.720$, and a fractionation-suppressing theoretical upper bound remain open.

### Earlier submissions this builds on

None

### Result

For 3D frictionless spheres with exact $P(D)\propto D^{-3}$ and $D_{\min}/D_{\max}=0.45$, quasistatic Lees–Edwards shear jamming from six audited overlap-free, amorphous ($Q_6^{\rm w}\in[0.372,0.384]$, $f_{\rm xtal}^{\rm TWF}=0$), non-fractionated ($|z_2|,|z_3|\le 1.67$) `cSwap` parent states ($\varphi_J^0 = 0.7067$–$0.7108$, below Berthier et al.'s $0.7202$) traces a linear boundary across $N=250, 500$ (3 seeds), $1000, 2000$ in both $+\gamma$ and $-\gamma$ directions. On the common window $\varphi\in[0.685, 0.710]$, $\pm\gamma$-symmetrized lines for $N=500$ (s1), $1000, 2000$ collapse to dilatancy $|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j| = 0.3082, 0.2981, 0.3108$ ($R^2\ge 0.9997$, $\varphi_0^{\rm lin}=0.7113$; vs. $0.1713$ from $\varphi_{\rm eq}=0.643$ and $\pi/\sqrt{2}=2.2214$ for FCC), while the 3-seed $N=500$ ensemble gives $0.2867\pm 0.0018$ (SE) on $[0.675, 0.705]$ (matching $N=1000$'s $0.2862$) and $0.3007\pm 0.0051$ on $[0.685, 0.705]$, with $\le 0.13\%$ spread across $\Delta\gamma\in[0.001, 0.01]$ ($0.06\%$ at $N=1000$). Directional $\pm\gamma$ asymmetry tracks the sign of each parent's frozen shear fabric $F_{xz}$ across all five biased realizations and drops to $1.42\%$ at $N=1000$ ($F_{xz}=+0.0013$). Four audited shear-jammed certificates spanning $N=500, 1000, 2000$ (`cert_n500_sj700`, `cert_n500_sj685`, `cert_n1000_sj700`, `cert_n2000_sj700`; at $\varphi=0.700, \Delta\varphi=10^{-3}$, $B$ converges to $0.1935 \to 0.1916 \to 0.1914$ and `cert_n1000_sj700` is rigid already at $\Delta\varphi=10^{-4}$ with $B=0.1751, G=0.03319$) exhibit flat near-isostatic contact plateaus $Z_{\rm nr}(C)\in[5.91, 6.21]$ over $C\in[10^{-6}, 10^{-3}]$, contrasting sharply with the steep `cSwap` near-contact shell ($6.56$–$6.94$ at $C=10^{-3}$) on isotropic parents and resolving Hoy's (2025) cutoff-dependent apparent hyperstaticity. All ten `certs/*.cfg` files and `fcc_rand_864.cfg` are included and pass `reproduce.sh`.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Jin & Yoshino, A jamming plane of sphere packings, PNAS 118(14), e2021794118 (2021), arXiv:2003.10814, https://arxiv.org/abs/2003.10814
- Pan, Wang, Yoshino, Zhang & Jin, A review on shear jamming, Physics Reports (2023), arXiv:2306.13416, https://arxiv.org/abs/2306.13416
- Berthier, Ghimenti & van Wijland, Monte Carlo simulations of glass-forming liquids beyond Metropolis, J. Chem. Phys. 161, 114105 (2024), arXiv:2406.19704, https://arxiv.org/abs/2406.19704
- Hoy, Ultrastable jammed sphere packings with a wide range of particle dispersities, Phys. Rev. E 112, 045417 (2025), arXiv:2506.16521, https://arxiv.org/abs/2506.16521
