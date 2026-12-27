# PC-003243: Shear-Induced Gardner Criticality vs Spanning Avalanches in 2D Hard-Disk Glasses

## 1. Summary of Finding

In swap-equilibrated 2D continuously polydisperse hard-disk glasses ($P(\sigma)\propto\sigma^{-3}$, $\sigma_{\min}/\sigma_{\max}=0.45$, $\bar\sigma=1$) subjected to constant-volume, overlap-free quasistatic simple shear (NVT-LEBC) across system sizes $N \in \{64, 128, 256, 512, 1024, 2048\}$ ($L \approx 8.0\text{–}45.4\,\bar\sigma$, a $32\times$ span in $N$ and $5.7\times$ span in $L$; $N=2048$ held out from FSS model fits) and two parent densities ($\phi_g=0.820$ and $\phi_g=0.805$):

1. **No sharp finite-$d$ shear-induced Gardner critical transition is observed in $d=2$; the data support a rounded crossover with finite correlation length.**
   - Across $N=64\text{–}1024$ (and held-out $N=2048$), the within-sample cage-relative clone-overlap susceptibility $\tilde\chi_{AB}^{\max}(N)$ is flat across all six system sizes, and total $\chi_{AB}^{\max}(N)$ shows no growth on $N=64\text{–}1024$ (while held-out $N=2048$ in Campaign B shows a noisy sample-to-sample spike driven by $N_s=4$ parent-to-parent yield dispersion; see §4.4):
     - **Campaign A ($\phi_g=0.820 \to \phi=0.820$, entropic yielding):** $\chi_{AB}^{\max} = 12.42 \to 13.70 \to 15.14 \to 25.26 \to 13.38 \to 19.89$ (power-law exponent $\alpha = -0.004 \pm 0.086$ on $N=64\text{–}1024$, holdout $N=2048$ $z=+1.09$; saturating crossover $y_\infty = 14.05 \pm 1.40$, $\chi^2/\mathrm{dof}=1.40/3$, holdout $z=+1.04$; constant $y_0=13.86$, best AIC $3.53$, holdout $z=+1.07$); **within-sample** $\tilde\chi_{AB}^{\max} = 8.58 \to 9.88 \to 8.93 \to 10.77 \to 10.72 \to 12.49$ ($\alpha = 0.084 \pm 0.098$, holdout $z=+0.28$; saturating $y_\infty = 10.40 \pm 1.41$, holdout $z=+0.52$; constant AIC $2.98$, holdout $z=+0.68$).
     - **Campaign B ($\phi_g=0.820 \to \phi=0.835$, dilatant / finite-size shear-jamming precursor):** $\chi_{AB}^{\max} = 15.91 \to 20.57 \to 21.35 \to 17.28 \to 14.23 \to 41.45(12.18)$ (power-law on $N=64\text{–}1024$: $\alpha = -0.093 \pm 0.086$, $\chi^2/\mathrm{dof}=1.78/3$, constant $y_0=16.43$, AIC $4.97$; held-out $N=2048$ sits at $z=+2.23$ vs power-law and $+2.05$ vs constant due to sample-to-sample $\overline\chi_{AB}^{\max}=29.80 \pm 9.95$ among $N_s=4$ parents); **within-sample** $\tilde\chi_{AB}^{\max} = 10.61 \to 13.49 \to 12.77 \to 10.29 \to 11.29 \to 13.05$ ($\alpha = -0.030 \pm 0.115$, constant AIC $2.72$, holdout $z=+0.30$).
     - **Campaign C ($\phi_g=0.805 \to \phi=0.818$, shallower parent, $N=64\text{–}512$):** $\chi_{AB}^{\max} = 15.95 \to 11.27 \to 14.96 \to 18.19$ ($\alpha = 0.257 \pm 0.241$, constant AIC $3.67$; $\tilde\chi_{AB}^{\max} = 9.04 \to 4.36 \to 8.46 \to 9.69$, $\alpha = 0.500 \pm 0.260$ reflecting the low $N=128$ value) — wider error bars because $N\le 512$, consistent with either saturation or weak growth, while skewness still decays ($3.78\text{–}4.28 \to 2.19$) and $\xi_{AB} \le 1.58\,\bar\sigma$.
   - **Self-averaging skewness:** Peak skewness $\Gamma_{AB}^{\max}(N)$ shrinks systematically with $N$ in every campaign (A: $4.43 \to 1.43$; B: monotonically $3.97 \to 1.16$; C: $4.28 \to 2.19$), turning near-Gaussian at large strain — opposite to a critical point and characteristic of averaging over independent finite correlation volumes ($\xi^2 \ll L^2$).
   - **Finite real-space correlation lengths:** Direct exponential fits to radial correlations $C_{AB}(r)$ and $C_{\mathrm{na}}(r)$ ($C>0.015$) plateau at $\xi_{AB} \approx 1.35\text{–}2.09\,\bar\sigma$ and $\xi_{\mathrm{na}} \approx 1.08\text{–}1.74\,\bar\sigma$ for $\gamma \ge 0.064$ across $N=1024$ and $2048$ (plus one post-yield point $\xi_{\mathrm{na}}=2.62\,\bar\sigma$ at $N=2048$, Campaign B $\gamma=0.096$, which drops to $1.60\,\bar\sigma$ at $C>0.03$; no $L$-scaling relative to $L=45\,\bar\sigma$).

2. **The onset of shear-induced clone splitting ($\gamma_G^{\mathrm{split}}$) does NOT coincide with system-spanning single-step plastic avalanches; the later susceptibility peak ($\gamma_G^\chi$) tracks yielding and cumulative clone-divergence percolation.**
   - Separating the **onset** of sub-basin splitting ($\gamma_G^{\mathrm{split}}$, defined by $\Delta_{AB}/\Delta = 1.25$) from the **susceptibility peak** ($\gamma_G^\chi = \arg\max \chi_{AB}(\gamma)$), the **yield peak** ($\gamma_Y = \arg\max \langle\sigma_{xy}(\gamma)\rangle$), and **spanning-avalanche thresholds**:
     - In **Campaign A** ($\phi=0.820$): $\gamma_G^{\mathrm{split}} = 0.050\text{–}0.055$ ($N\ge 128$; $0.066$ at $N=64$) lies strictly below $\gamma_Y = 0.066\text{–}0.087$, $\gamma_{\mathrm{span},AB} = 0.068\text{–}0.084$ (where cumulative clone-divergence clusters wrap with $P_{\mathrm{span},AB}=0.10$), and $\gamma_G^\chi = 0.082\text{–}0.110$. At $\gamma=0.056$, topological wrapping of single-step plastic clusters is $P_{\mathrm{span}}(0.10) = 0.0000$ for all $N\ge 256$ (and $\le 0.023$ at $N=64, 128$), and at $N=1024, 2048$ it remains $0.0000$ at **every** strain up to $0.144$; the normalized cluster-size density $n(s)$ collapses intensively across $N=128\text{–}2048$ with finite cutoff $s_c \approx 10.6\text{–}20.7$ at $\gamma=0.056$.
     - In **Campaign B** ($\phi=0.835$): $\gamma_G^{\mathrm{split}} = 0.035\text{–}0.049$ ($N=64\text{–}2048$) occurs far below yielding with $P_{\mathrm{span}}(0.10) = 0.0000$ at $\gamma=0.056$ for all $N=64\text{–}2048$, and across all strains $\gamma \in [0, 0.16]$ $P_{\mathrm{span}}(0.10) = 0.0000$ at $N=512$ and $N=2048$ (and $0.0278$, i.e. 1 of 36 clones at a single post-yield step $\gamma=0.144$, at $N=1024$); at $d_c=0.15$, $P_{\mathrm{span}}(0.15) = 0.0000$ at every strain and every $N=64\text{–}2048$, even though peak $s_{\max,0.10}^{\max} \sim N^{0.866\pm 0.043}$ grows sub-linearly and single-step clusters are $3.15\text{–}4.88\times$ larger than matched uncorrelated Bernoulli site percolation at $N=1024$ (confirming genuine short-range elastic cooperativity without system-spanning wrapping).
     - **Finite-size shear jamming vs yielding discovery (Campaign B):** At small $N=64\text{–}256$, $\phi=0.835$ exhibits monotonic stress/pressure growth resembling shear jamming ($Z_{\mathrm{end}}=232.2$ at $N=64$), whereas at $N=512, 1024, 2048$ the same state **yields** cleanly with $\gamma_Y(N)$ dropping $0.102 \to 0.092 \to 0.076$ (yielding-only WLS slope $-0.255\pm 0.071$ on $N=512,1024,2048$; the `summary.json` fit including censored $0.160^*$ points at $N\le 256$ gives $-0.196\pm 0.019$), bringing $\gamma_Y$ directly onto $\gamma_G^\chi \approx 0.084\text{–}0.103$ and $\gamma_{\mathrm{span},AB} \approx 0.083\text{–}0.089$.
   - **Pre-yield vs post-yield caveat on $s_{\max}$:** In Campaign A, the peak single-step largest cluster grows sub-linearly as $s_{\max,0.10}^{\max} \sim N^{0.746\pm 0.042}$ (reaching $80.9$ disks, $4.0\%$ of $N=2048$, at $\gamma=0.120$ post-yield; $\ell_{\max}/L \approx 0.40\text{–}0.49$), while $P_{\mathrm{span}}(0.10)$ stays $\le 0.083$ for $N\ge 256$, vanishes at $N=1024, 2048$, and shrinks with finer $\Delta\gamma$ ($0.217\to 0.133\to 0.083$ as $\Delta\gamma: 0.016\to 0.008\to 0.004$). Because normalized $n(s) \sim s^{-\tau}e^{-s/s_c}$ ($\tau\approx 1.05\text{–}1.41$, $s_c\approx 65\text{–}150$ post-yield) collapses intensively across $N=128\text{–}2048$, the growth of $s_{\max}$ with $N$ at fixed $\gamma$ is dominated by extreme-value sampling of localized cooperative clusters (and finite-$\Delta\gamma$ merging post-yield), not system-spanning wrapping avalanches.

**Scope:** Strictly 2D thermal polydisperse hard disks under NVT-LEBC MC quasistatic shear with $\Delta\gamma=0.004\text{–}0.016$ and finite waiting time $t_w=1250\text{–}15000$ sweeps/step. This does **not** settle $d=3$ hard spheres, the strictly zero-rate athermal limit ($\dot\gamma\to 0$ at $Z\to\infty$), or equilibrium compression Gardner criticality.

---

## 2. Literature Context (all cited sources directly opened)

- **Charbonneau, Kurchan, Parisi, Urbani, Zamponi (2017)**, *Annu. Rev. Condens. Matter Phys.* 8, 265–288 (`arXiv:1605.03008`): poses whether the $d\to\infty$ shear-induced Gardner transition matches the onset of system-spanning avalanches in finite $d$.
- **Jin & Yoshino (2017)**, *Nat. Commun.* 8, 14935 (`arXiv:1610.07301`): demonstrates protocol-dependent shear modulus and aging above the compression Gardner density in 3D hard-sphere glasses; leaves finite-$d$ sharpness open.
- **Jin, Urbani, Zamponi, Yoshino (2018)**, *Sci. Adv.* (`arXiv:1803.04597`): maps the 3D stability-reversibility diagram under volume and shear strains ($N=500, 1000$; $N=2000$ only for $\gamma_Y$), showing $\gamma_G$ separates elastic reversible response from partially irreversible plasticity; does not perform FSS of $\chi_{AB}$ or avalanche spatial extent/spanning.
- **Liao & Berthier (2019)**, *Phys. Rev. X* 9, 011049 (`arXiv:1810.10256`): introduces the exact 2D hard-disk model used here ($P(\sigma)\propto\sigma^{-3}$, $\sigma_{\min}/\sigma_{\max}=0.45$, $\phi_{\mathrm{MCT}}\approx 0.795$, parent $(\phi_g, Z_g)=(0.820, 31)$, compression Gardner crossover $Z_G\approx 200$), cage-relative coordinates removing 2D Mermin–Wagner divergence, and $\chi_{AB}=\tilde\chi_{AB}+\overline\chi_{AB}$ decomposition; studies isotropic compression only (no shear).
- **Berthier et al. (2019)**, *J. Chem. Phys.* 151, 010901 (`arXiv:1902.10494`), **Li, Jin, Jiang, Wang (2021)**, *PNAS* 118, e2017392118 (`arXiv:2007.13953`), **Jin & Yoshino (2022)** review chapter (`arXiv:2206.07868`), **Liao, Berthier, Zhou, Xu (2023)**, *PNAS* 120, e2218218120 (`arXiv:2209.10917`), **Pan et al. (2023)**, *Phys. Rep.* 1038, 1–18 (`arXiv:2306.13416`), **Berthier, Biroli, Manning, Zamponi (2025)**, *Nat. Rev. Phys.* 7, 313–330 (`arXiv:2401.09385`), and **Wang, Pan, Jin (2024)** (`arXiv:2410.23797`): cover compression Gardner physics, gap scalings as structural precursor, shear jamming, and yielding reviews; none resolve FSS of the *shear-induced* Gardner transition vs spanning avalanches in hard-particle glasses.

---

## 3. Model, Algorithm, and Validation

### 3.1 Model and Protocol (`hd_shear.c`)
- **System:** $N$ 2D hard disks in a periodic square box of length $L = \sqrt{\pi \sum_i \sigma_i^2 / (4\phi)}$ under Lees–Edwards boundary conditions (LEBC). Diameters drawn via stratified inverse-CDF from $P(\sigma)\propto\sigma^{-3}$ with $\sigma_{\min}/\sigma_{\max}=0.45$, rescaled to $\bar\sigma=1$ ($\langle\sigma^2\rangle\approx 1.0526$, polydispersity $22.9\%$).
- **Parent preparation:** Fast harmonic soft-core overlap removal brings a low-density packing to exact $\phi_g$ (zero-overlap asserted; any residual overlap or density error $>10^{-6}$ exits fatally). Exact hard-disk swap + translational Metropolis MC (20% swap attempts with symmetric cutoff $|\sigma_i-\sigma_j|\le 0.35$, exact detailed balance) runs for `eq_sweeps = 40000` (plus convergence tests at `10000` and `160000`).
- **Cloning & shear:** Swap moves are permanently disabled. $N_c$ independent clones start from the identical parent at $(\phi_g, \gamma=0)$ with distinct PRNG streams, are independently compressed (hard-disk scaling with local tightest-pair unsticking, exact zero overlaps asserted) to target $\phi$, and sheared quasistatically in output steps $\Delta\gamma = 0.008$ using **exact overlap-free affine substeps** $\delta\gamma_k = \min(\delta\gamma_{\mathrm{rem}}, 0.002, 0.6\,s_{\min})$ where $s_{\min}$ solves $(\Delta x + s\Delta y)^2+\Delta y^2=\sigma_{ij}^2$ across neighbor pairs. Each checkpoint relaxes for $t_w=2500$ sweeps (adaptive step size) followed by $t_{\mathrm{samp}}=1000$ sweeps (frozen step size for exact detailed balance, sampled every 25 sweeps).
- **Virial pressure & shear stress:** Dual-scale near-contact gap histogram $h=r_{ij}/\sigma_{ij}-1$ ($h\in[0,0.004]$ fine and $[0,0.024]$ coarse, 8 bins each), log-linear extrapolated to $h\to 0^+$ for $Z=\beta P/\rho$ and linear extrapolated for $\sigma_{\mathrm{red}}=\beta\sigma_{xy}/\rho$.

### 3.2 Observables
- **Cage-relative coordinates** (cutoff $r_{\mathrm{nn}}=2.0\,\bar\sigma$, removing 2D Mermin–Wagner drift): $\mathbf{r}_{a,i} = \mathbf{R}_{a,i} - \frac{1}{N_i}\sum_{j\in\mathcal{N}_i}\mathbf{R}_{a,j}$. Measured intra-clone MSD $\Delta(\gamma)$, clone-to-clone $\Delta_{AB}(\gamma)$, time-averaged $\underline{\Delta}_{AB}(\gamma)$, and exact variance decomposition (Liao & Berthier 2019):
  $$\chi_{AB} = N\frac{\overline{\langle(\Delta_{ab}^\alpha)^2\rangle}-\overline{\langle\Delta_{ab}^\alpha\rangle}^2}{C_0} = \tilde\chi_{AB} + \overline\chi_{AB}, \qquad C_0 = \frac{1}{N}\sum_i \mathrm{Var}(\Delta_{ab,i}^\alpha).$$
  Also skewness $\Gamma_{AB}$ and Binder parameter $B_{AB}=\frac{1}{2}(3-m_4/m_2^2)$.
- **Avalanches & clusters:** Computed from step affine-subtracted, time-averaged cage-relative displacements $d_i(\gamma)$ (and Falk–Langer $D^2_{\min,i}$) across $d_c\in\{0.06, 0.10, 0.15, 0.22\}\,\bar\sigma$ and adaptive $3\sqrt{\Delta}$. Clusters connected at $r_{\mathrm{cut}}=2.0\,\bar\sigma$ under LEBC are tested for **exact topological periodic wrapping** ($P_{\mathrm{span}}$) via BFS unwrapped-coordinate mismatch $>L/2$ (or bounding span $\ge 0.99L$). Same wrapping/size analysis is applied to cumulative clone-divergence clusters $|\underline{\mathbf{r}}_{a,i}-\underline{\mathbf{r}}_{b,i}|>0.10$ ($s_{\max,AB}$, $P_{\mathrm{span},AB}$).
- **Order check:** Global hexatic order $|\Psi_6|$ and local crystalline fraction ($|\psi_{6,i}|>0.90$).

### 3.3 Unit Tests & Benchmark Validation
Compiled with portable strict IEEE-754 flags (`gcc -O3 -ffp-contract=off -Wall -Wextra -o hd_shear hd_shear.c -lm`; see §7 on FMA determinism), running `./hd_shear --mode test` passes **0 failures**:
1. **LEBC precomputed cell-list vs brute force:** 7,500/7,500 exact matches across $N=64,128,256$ and $\gamma \in [0, 1.37]$.
2. **Virial histogram vs one-sided Eppenga–Frenkel virtual scaling/shear** ($N=128,\phi=0.84,\gamma=0.06$): $Z_{\mathrm{hist}}=77.805$ vs $Z_{\mathrm{virt}}=76.012$ ($2.4\%$), $S_{\mathrm{hist}}=16.729$ vs $S_{\mathrm{virt}}=16.783$ ($0.3\%$), zero overlaps.
3. **Liao & Berthier (2019) benchmark** ($N=256,\phi_g=0.820$): $Z_{\mathrm{eq}}=31.42$ (LB2019: $\approx 31$), $|\Psi_6|=0.0452$, zero overlaps (`min_gap=3.081e-05`) after shear to $\gamma=0.20$. Compression EOS pilot ($N=128$, $\phi_g=0.820$) reproduced $\Delta_{AB}\approx\Delta$ for $Z\le 81$ and splitting above $Z_G\approx 180\text{–}220$ ($\phi_G\approx 0.857\text{–}0.858$, LB2019: $Z_G\approx 200$).
4. **Uniform-shift invariance of cage-relative MSD:** $\Delta_{\mathrm{CR}}=6.841\times 10^{-31}$.

**Hexatic/crystalline ordering check (zero ordering confirmed):**
- Campaign A ($\phi=0.820$): $\langle|\Psi_6|\rangle = 0.1308, 0.1093, 0.0655, 0.0406, 0.0258, 0.0328$ ($N=64\text{–}2048$; log-log slope $-0.483$ vs disorder $-0.500$).
- Campaign B ($\phi=0.835$): $\langle|\Psi_6|\rangle = 0.1305, 0.0967, 0.0565, 0.0517, 0.0378, 0.0181$ ($N=64\text{–}2048$; slope $-0.526$).
- Campaign C ($\phi=0.818$): $\langle|\Psi_6|\rangle = 0.1077, 0.0913, 0.0650, 0.0453$ ($N=64\text{–}512$; slope $-0.424$).
(Local $|\psi_{6,i}|>0.90$ remains constant at $0.14\text{–}0.17$ across all $N$, reflecting random 6-fold local cages rather than long-range order.)

---

## 4. Main Finite-Size Scaling Results (with 1000-draw sample bootstrap SEs)

### 4.1 Campaign A: $\phi_g=0.820 \to \phi=0.820$ (entropic yielding)
| $N$ | $L$ | $N_s$ | $N_c$ | $\gamma_Y$ | $\gamma_G^{\mathrm{split}}$ | $\gamma_G^\chi$ | $\gamma_{\mathrm{span},AB}$ | $\chi_{AB}^{\max}$ | $\tilde\chi_{AB}^{\max}$ | $\overline\chi_{AB}^{\max}$ | $\Gamma_{AB}^{\max}$ | $s_{\max,0.10}^{\max}$ | $P_{\mathrm{span},0.10}^{\max}$ | $\ell_{\max}/L$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 8.03 | 20 | 8 | $0.081(5)$ | $0.066(6)$ | $0.110(14)$ | $0.075(3)$ | $12.42(3.64)$ | $8.58(2.11)$ | $4.87(1.55)$ | $3.01(44)$ | 6.49 | 0.150 | 0.305 |
| 128 | 11.36 | 16 | 8 | $0.066(11)$ | $0.055(4)$ | $0.089(23)$ | $0.068(4)$ | $13.70(4.07)$ | $9.88(3.77)$ | $5.06(1.31)$ | $4.43(88)$ | 12.48 | 0.133 | 0.403 |
| 256 | 16.07 | 12 | 6 | $0.067(5)$ | $0.053(3)$ | $0.095(15)$ | $0.071(3)$ | $15.14(2.42)$ | $8.93(1.84)$ | $6.18(1.75)$ | $1.54(30)$ | 23.00 | 0.083 | 0.484 |
| 512 | 22.72 | 10 | 6 | $0.087(5)$ | $0.054(4)$ | $0.086(13)$ | $0.076(5)$ | $25.26(11.38)$ | $10.77(2.77)$ | $15.49(10.22)$ | $2.49(54)$ | 38.03 | 0.050 | 0.495 |
| 1024 | 32.13 | 6 | 6 | $0.073(3)$ | $0.052(4)$ | $0.103(20)$ | $0.081(1)$ | $13.38(1.61)$ | $10.72(1.68)$ | $3.47(0.81)$ | $2.36(59)$ | 50.19 | **0.000** | 0.451 |
| **2048** | **45.44** | **4** | **4** | **$0.081(4)$** | **$0.050(4)$** | **$0.082(17)$** | **$0.084(3)$** | **$19.89(5.63)$** | **$12.49(4.03)$** | **$9.12(2.84)$** | **$1.43(37)$** | **80.94** | **0.000** | **0.468** |

*(Parentheses give bootstrap 1-SE in last digits, or full value when decimal shown; $N=2048$ is held out from fits.)*

### 4.2 Campaign B: $\phi_g=0.820 \to \phi=0.835$ (dilatant $\to$ yielding at large $N$)
| $N$ | $L$ | $N_s$ | $N_c$ | $Z_{\mathrm{end}}$ | $\gamma_Y$ | $\gamma_G^{\mathrm{split}}$ | $\gamma_G^\chi$ | $\gamma_{\mathrm{span},AB}$ | $\chi_{AB}^{\max}$ | $\tilde\chi_{AB}^{\max}$ | $\overline\chi_{AB}^{\max}$ | $\Gamma_{AB}^{\max}$ | $s_{\max,0.10}^{\max}$ | $P_{\mathrm{span},0.10}^{\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 7.96 | 20 | 8 | 232.2 | $0.160^*$ | $0.048(4)$ | $0.123(28)$ | $0.074(9)$ | $15.91(4.72)$ | $10.61(3.92)$ | $6.18(1.70)$ | $3.97(90)$ | 1.91 | 0.038 |
| 128 | 11.26 | 16 | 8 | 119.0 | $0.154^*$ | $0.047(4)$ | $0.099(14)$ | $0.081(4)$ | $20.57(4.09)$ | $13.49(3.71)$ | $7.36(1.49)$ | $3.74(75)$ | 4.56 | 0.031 |
| 256 | 15.92 | 12 | 6 | 109.6 | $0.160^*$ | $0.040(5)$ | $0.110(19)$ | $0.071(4)$ | $21.35(5.84)$ | $12.77(3.97)$ | $9.62(2.78)$ | $3.21(77)$ | 7.89 | 0.014 |
| 512 | 22.51 | 10 | 6 | 96.8 | $0.102(16)$ | $0.035(4)$ | $0.103(19)$ | $0.088(5)$ | $17.28(2.52)$ | $10.29(2.23)$ | $7.29(1.69)$ | $2.65(66)$ | 12.80 | **0.000** |
| 1024 | 31.84 | 6 | 6 | 91.9 | $0.092(5)$ | $0.049(2)$ | $0.098(21)$ | $0.089(3)$ | $14.23(2.09)$ | $11.29(1.94)$ | $3.82(1.08)$ | $2.16(74)$ | 22.14 | 0.028 |
| **2048** | **45.03** | **4** | **4** | **83.0** | **$0.076(2)$** | **$0.044(4)$** | **$0.084(13)$** | **$0.083(6)$** | **$41.45(12.18)$** | **$13.05(5.87)$** | **$29.80(9.95)$** | **$1.16(35)$** | **47.19** | **0.000** |

*($^*$Monotonically rising stress up to $\gamma=0.16$ due to finite-size shear jamming. At $N=1024$, the single nonzero $P_{\mathrm{span}}(0.10)=0.0278$ occurs post-yield at $\gamma=0.144$, i.e. 1 of 36 clones; $P_{\mathrm{span}}(0.15)=0.0000$ at every strain for all $N=64\text{–}2048$.)*

### 4.3 Campaign C: $\phi_g=0.805 \to \phi=0.818$ (second parent density)
| $N$ | $L$ | $N_s$ | $N_c$ | $\gamma_Y$ | $\gamma_G^{\mathrm{split}}$ | $\gamma_G^\chi$ | $\gamma_{\mathrm{span},AB}$ | $\chi_{AB}^{\max}$ | $\tilde\chi_{AB}^{\max}$ | $\overline\chi_{AB}^{\max}$ | $\Gamma_{AB}^{\max}$ | $P_{\mathrm{span},0.10}^{\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 8.04 | 14 | 6 | $0.078(6)$ | $0.033(9)$ | $0.106(23)$ | $0.068(8)$ | $15.95(7.67)$ | $9.04(4.57)$ | $6.83(3.18)$ | $3.78(54)$ | 0.202 |
| 128 | 11.37 | 12 | 6 | $0.065(7)$ | $0.038(7)$ | $0.096(23)$ | $0.059(6)$ | $11.27(2.89)$ | $4.36(1.14)$ | $7.35(1.98)$ | $4.28(81)$ | 0.125 |
| 256 | 16.08 | 8 | 6 | $0.090(9)$ | $0.024(15)$ | $0.115(30)$ | $0.073(5)$ | $14.96(5.65)$ | $8.46(3.13)$ | $10.45(5.30)$ | $3.02(65)$ | 0.083 |
| 512 | 22.75 | 6 | 6 | $0.073(6)$ | $0.036(7)$ | $0.099(24)$ | $0.067(2)$ | $18.19(4.94)$ | $9.69(2.83)$ | $9.80(3.60)$ | $2.19(46)$ | 0.056 |

Shallower annealing shifts $\gamma_G^{\mathrm{split}}$ lower ($0.024\text{–}0.038$ vs $0.050\text{–}0.055$ in A), matching the expected parent-density trend.

### 4.4 FSS Model Comparison (fit on $N=64\text{–}1024$; holdout $N=2048$)
Comparing power-law divergence $y=AN^\alpha$, saturating crossover $y=y_\infty(1-e^{-\sqrt{N}/L_0})$, and constant $y=y_0$:

| Campaign | Observable | Power-law $\alpha$ | $\chi^2/\mathrm{dof}$ | AIC | $z_{2048}$ | Saturating $y_\infty, L_0$ | $\chi^2/\mathrm{dof}$ | AIC | $z_{2048}$ | Constant AIC ($z_{2048}$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A | $\chi_{AB}^{\max}$ | $-0.004\pm 0.086$ | 1.53/3 | 5.53 | $+1.09$ | $14.05, 3.2$ | 1.40/3 | 5.40 | $+1.04$ | **3.53** ($+1.07$) |
| A | $\tilde\chi_{AB}^{\max}$ | $+0.084\pm 0.098$ | 0.22/3 | 4.22 | $+0.28$ | $10.40, 5.1$ | 0.43/3 | 4.43 | $+0.52$ | **2.98** ($+0.68$) |
| A | $\overline\chi_{AB}^{\max}$ | $-0.138\pm 0.118$ | 2.40/3 | 6.40 | $+2.01$ | $4.36, 0.5$ | 3.85/3 | 7.85 | $+1.68$ | **5.85** ($+1.68$) |
| B | $\chi_{AB}^{\max}$ | $-0.093\pm 0.086$ | 1.78/3 | 5.78 | $+2.23$ | $16.43, 1.2$ | 2.97/3 | 6.97 | $+2.05$ | **4.97** ($+2.05$) |
| B | $\tilde\chi_{AB}^{\max}$ | $-0.030\pm 0.115$ | 0.66/3 | 4.66 | $+0.38$ | $11.32, 1.8$ | 0.72/3 | 4.72 | $+0.30$ | **2.72** ($+0.30$) |
| B | $\overline\chi_{AB}^{\max}$ | $-0.158\pm 0.104$ | 4.59/3 | 8.59 | $+2.55$ | $5.87, 0.5$ | 7.16/3 | 11.16 | $+2.40$ | 9.16 ($+2.40$) |

*(Note on `chib_ub_max`, $N=2048$ Campaign B outlier, and fixed-strain FSS — all reproduced by `extra_checks.py` §§7–8: `chib_max` uses the biased $1/N_s$ sample variance; with the `ddof=1` Bessel correction, `chib_ub_max` is $[5.13, 5.40, 6.74, 17.21, 4.17, 12.16]$ in A (flat, noisy) and $[6.51, 7.85, 10.49, 8.10, 4.58, 39.73]$ in B, where the single large $N=2048$ value comes from sample-to-sample yield-timing dispersion across only $N_s=4$ parents at $\gamma=0.088$ ($\Delta_{AB}=0.0083, 0.0116$ vs $0.0173, 0.0196$), while within-sample $\tilde\chi_{AB}^{\max}=13.05$ stays flat ($z=+0.30$). Fixed-strain bootstrap power-law fits on $N=64\text{–}1024$ confirm flat scaling across all tested strains for both $\chi_{AB}$ and $\tilde\chi_{AB}$: A $\gamma=0.056, 0.080, 0.112$ gives $\chi_{AB}$ $\alpha=+0.210\pm 0.188, +0.078\pm 0.095, -0.071\pm 0.086$ and $\tilde\chi_{AB}$ $\alpha=+0.133\pm 0.159, +0.150\pm 0.112, +0.025\pm 0.107$; B $\gamma=0.048, 0.088, 0.120$ gives $\chi_{AB}$ $\alpha=-0.174\pm 0.111, -0.096\pm 0.107, -0.135\pm 0.076$ and $\tilde\chi_{AB}$ $\alpha=-0.152\pm 0.113, -0.048\pm 0.135, -0.054\pm 0.101$.)*

### 4.5 Spatial Correlations, Cluster-Size Collapse, and Random-Percolation Null
- **Real-space correlation lengths** (exponential fit to $C(r)$ for $r\ge 1, C>0.015$):
  - Campaign A, $N=1024$ / $2048$: at $\gamma=0.064$, $\xi_{AB}=1.35/1.46$, $\xi_{\mathrm{na}}=1.12/1.47$; at $\gamma=0.096$, $\xi_{AB}=1.56/1.83$, $\xi_{\mathrm{na}}=1.23/1.66$; at $\gamma=0.128$, $\xi_{AB}=1.85/1.87$, $\xi_{\mathrm{na}}=1.36/1.52$; at $\gamma=0.144$, $\xi_{AB}=1.69/1.86$, $\xi_{\mathrm{na}}=1.08/1.74$.
  - Campaign B, $N=1024$ / $2048$: at $\gamma=0.064$, $\xi_{AB}=1.40/1.38$, $\xi_{\mathrm{na}}=1.17/1.14$; at $\gamma=0.096$, $\xi_{AB}=1.38/2.01$, $\xi_{\mathrm{na}}=1.13/2.62$; at $\gamma=0.128$, $\xi_{AB}=1.47/1.99$, $\xi_{\mathrm{na}}=1.18/1.58$; at $\gamma=0.160$, $\xi_{AB}=1.41/2.09$, $\xi_{\mathrm{na}}=1.43/1.44$.
  - *Cutoff sensitivity (`extra_checks.py` §10):* Across $C>0.01$, $0.015$, and $0.03$ for $\gamma>0$, $\xi_{AB}$ stays within $0.92\text{–}2.10\,\bar\sigma$ at both $N=1024$ and $2048$; $\xi_{\mathrm{na}}$ stays within $0.91\text{–}1.83\,\bar\sigma$ except the single $N=2048$ Campaign B $\gamma=0.096$ tail ($2.65/2.62\,\bar\sigma$ at $C>0.01/0.015$, $1.60\,\bar\sigma$ at $C>0.03$; still $\ll L=45.0\,\bar\sigma$).
- **Cooperative excess vs uncorrelated Bernoulli site percolation** (40 trials at matched $f_{\mathrm{act}}$ and $r_{\mathrm{cut}}=2.0$):
  - At $N=1024$, Campaign A ($d_c=0.10$): $s_{\max,\mathrm{data}}/s_{\max,\mathrm{null}} = 3.56$ ($\gamma=0.032$), $4.26$ ($0.056$), $4.61$ ($0.080$), $5.48$ ($0.112$). At $d_c=0.15$: $4.42$ ($0.080$), $5.12$ ($0.112$).
  - At $N=1024$, Campaign B ($d_c=0.10$): $3.15$ ($\gamma=0.032$), $3.35$ ($0.056$), $4.49$ ($0.080$), $4.88$ ($0.112$). Both `pspan_data` and `pspan_null` are `0.0000` at all four sampled strains in both A and B.
- **Normalized cluster-size density $n(s)$** ($d_c=0.10$, Campaign A): collapses intensively across $N=128\text{–}2048$ with $n(s)=A s^{-\tau}e^{-s/s_c}$ giving finite $s_c$: elastic $\gamma=0.032$ ($s_c\approx 2.6\text{–}8.5$), Gardner onset $\gamma=0.056$ ($\tau\approx 1.05\text{–}1.41$, $s_c\approx 10.6\text{–}20.7$), yield $\gamma=0.080$ ($\tau\approx 1.18\text{–}1.42$, $s_c\approx 20\text{–}135$), post-yield $\gamma=0.112$ ($\tau\approx 1.22\text{–}1.40$, $s_c\approx 65\text{–}150$). At $d_c=0.15$, $P_{\mathrm{span}}=0.0000$ at $N=1024, 2048$ in A and at all $N=64\text{–}2048$ in B.

---

## 5. Convergence Suite & Reversibility Check ($N=128$, $\phi_g=0.820 \to 0.820$)

| Run | $N_s$ | $N_c$ | `eq_sw` | $\Delta\gamma$ | `tw` | `samp` | $Z_{\mathrm{eq}}$ | $C_\sigma$ | $\gamma_Y$ | $\gamma_G^{\mathrm{split}}$ | $\gamma_G^\chi$ | $\chi_{AB}^{\max}$ | $\tilde\chi_{AB}^{\max}$ | $s_{\max,0.10}$ | $P_{\mathrm{span},0.10}$ | $\Delta_0$ | $\Delta_{AB,0}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `CONV_tw1250` | 10 | 6 | 40k | 0.008 | 1250 | 500 | 31.21 | 0.826 | 0.096 | 0.057 | 0.096 | 14.24 | 9.38 | 9.55 | 0.067 | 0.00587 | 0.00613 |
| `A_N128` (prod) | 16 | 8 | 40k | 0.008 | 2500 | 1000 | 31.20 | 0.777 | 0.064 | 0.055 | 0.088 | 13.69 | 9.82 | 12.48 | 0.133 | 0.00595 | 0.00622 |
| `CONV_tw7500` | 8 | 6 | 40k | 0.008 | 7500 | 3000 | 31.11 | 0.828 | 0.080 | 0.074 | 0.136 | 10.68 | 6.56 | 17.94 | 0.250 | 0.00577 | 0.00587 |
| `CONV_tw15000` | 5 | 5 | 40k | 0.008 | 15000 | 6000 | 30.51 | 0.822 | 0.072 | 0.078 | 0.080 | 10.35 | 6.43 | 18.72 | 0.240 | 0.00620 | 0.00593 |
| `CONV_dg016` | 10 | 6 | 40k | 0.016 | 2500 | 1000 | 31.21 | 0.826 | 0.096 | 0.064 | 0.096 | 19.75 | 9.79 | 17.88 | 0.217 | 0.00571 | 0.00601 |
| `CONV_dg004` | 10 | 6 | 40k | 0.004 | 2500 | 1000 | 31.21 | 0.826 | 0.068 | 0.057 | 0.088 | 12.41 | 6.37 | 11.00 | 0.083 | 0.00571 | 0.00601 |
| `CONV_eq10k` | 10 | 6 | 10k | 0.008 | 2500 | 1000 | 35.62 | 0.910 | 0.088 | 0.044 | 0.072 | 16.43 | 7.78 | 12.95 | 0.083 | 0.00550 | 0.00576 |
| `CONV_eq160k` | 10 | 6 | 160k | 0.008 | 2500 | 1000 | 30.93 | 0.565 | 0.072 | 0.057 | 0.096 | 13.52 | 8.29 | 14.00 | 0.133 | 0.00580 | 0.00613 |
| `CONV_nc12` | 8 | 12 | 40k | 0.008 | 2500 | 1000 | 31.11 | 0.828 | 0.080 | 0.066 | 0.096 | 9.44 | 7.28 | 14.69 | 0.156 | 0.00568 | 0.00602 |

*(Note: `A_N128` in §5 reports `extra_checks.py`'s discrete argmax $\gamma_Y=0.064$ and uninterpolated peak $\chi_{AB}^{\max}=13.69$, whereas §4.1 reports parabolic $\gamma_Y=0.066(11)$ and parabolic $\chi_{AB}^{\max}=13.70$.)*

**Reversibility check ($N=128$, $N_s=6$, unload from $\gamma_0$ back to $0$):**
- `rev_A` ($\phi=0.820$): $\Delta_{\mathrm{rev}}$ stays at cage baseline $0.00576\text{–}0.00593$ through $\gamma_0=0.104$ (while $\Delta_{\mathrm{rev,half}}$ rises $0.0070\to 0.0127$, partial irreversibility), then jumps $4.3\times$ to $0.0251$ ($\Delta_{\mathrm{rev}}^{\max}=0.717$) at $\gamma_0=0.136$ (irreversible yielding).
- `rev_B` ($\phi=0.835$): $\Delta_{\mathrm{rev}}$ stays at cage baseline $0.00359\text{–}0.00405$ through $\gamma_0=0.104$ (while $\Delta_{\mathrm{rev,half}}$ climbs $0.00425\to 0.00803$), then jumps $5.7\times$ to $0.0210$ ($\Delta_{\mathrm{rev}}^{\max}=0.509$) at $\gamma_0=0.136$.

---

## 6. Weakest Step & Limitations

1. **Incomplete swap-MC diameter decorrelation & finite waiting time:** At `eq_sweeps=40000`, $Z_{\mathrm{eq}}$ has converged to $31.20$ (matching $30.93$ at `160k` and LB2019 $\approx 31$) and shear metrics agree between `40k` and `160k`, **but** the diameter autocorrelation $C_\sigma$ has only decayed to $0.78\text{–}0.83$ ($0.57$ at `160k`). Likewise, $t_w=2500$ sweeps/step cannot rule out an ultra-slow logarithmic growth of $\chi_{AB}$ or a sharper divergence at $t_w \ge 10^7\text{–}10^8$ sweeps (as in Liao & Berthier 2019 at $Z\ge 200$).
2. **Modest large-$N$ sample counts & sample-to-sample variance $\overline\chi_{AB}$:** $N=1024$ ($N_s=6, N_c=6$) and $N=2048$ ($N_s=4, N_c=4$) leave wide bootstrap SEs on $\chi_{AB}^{\max}$ ($\pm 1.6\text{–}12.2$). In particular, at held-out $N=2048$ in Campaign B, sample-to-sample yield-timing variation across $N_s=4$ parents produces $\overline\chi_{AB}^{\max}=29.80 \pm 9.95$ (`chib_ub_max = 39.73`) and $\chi_{AB}^{\max}=41.45 \pm 12.18$ ($z=+2.23$ above the $N=64\text{–}1024$ fit), so we cannot exclude weak growth of sample-to-sample variance at $\phi=0.835$ without much larger $N_s$. The crossover conclusion rests on the joint evidence of flat $\chi_{AB}^{\max}$ on $N=64\text{–}1024$ (A: $\alpha=-0.004\pm 0.086$; B: $\alpha=-0.093\pm 0.086$), flat within-sample $\tilde\chi_{AB}^{\max}$ across all $N=64\text{–}2048$ (A: $\alpha=0.084\pm 0.098$, $z=+0.28$; B: $\alpha=-0.030\pm 0.115$, $z=+0.38$), monotonically decaying skewness $\Gamma_{AB}^{\max}$, and finite real-space $\xi_{AB}, \xi_{\mathrm{na}} \ll L$.
3. **Thermal vs athermal avalanche definition:** In thermal hard disks, finite-$\Delta\gamma$ displacements contain both thermal cage fluctuations and cooperative events; we mitigate this via time-averaged cage-relative coordinates, four $d_c$ thresholds, adaptive $3\sqrt{\Delta}$, `dgamma` checks, and a matched Bernoulli percolation null, but true athermal zero-rate stress-drop cascades ($d\to\infty$ or EDMD near shear jamming) can still differ.

---

## 7. Files and Reproduction

Packaged files:
- `hd_shear.c` — C simulator (`test`, `eq_check`, `eos`, `shear`, `reversibility`), compiled with strict IEEE-754 flags (`gcc -O3 -ffp-contract=off -Wall -Wextra -o hd_shear hd_shear.c -lm`)
- `analyze.py`, `null_percolation.py`, `extra_checks.py`, `make_figs.py` — analysis, bootstrap, null control, auxiliary checks (including Bessel-corrected `chib_ub_max`, fixed-strain bootstrap fits, yielding-only Campaign B $\gamma_Y$ fit, and $\xi$ cutoff sensitivity), and plotting
- `run_campA.sh`, `run_campB.sh`, `run_campC_conv.sh` — exact simulation commands and seeds
- `runs/` — all 122 raw simulation outputs (24 runs $\times$ `.sum`, `.samp`, `.pairs`, `.corr`, `.chist` plus `rev_A_N128.dat`, `rev_B_N128.dat`; 3.3 MB total)
- `analysis/` — `summary.json`, `A_0820_0820_fss.csv`, `B_0820_0835_fss.csv`, `C_0805_0818_fss.csv`, `null_perc_A.csv`, `null_perc_B.csv`, `extra_checks.txt`
- `figs/` — `fig1_gardner_fss.png`, `fig2_avalanches_fss.png`, `fig3_strains_and_scaling.png`, `fig4_correlations_and_psi6.png`

**Build determinism note:** Earlier builds using `-O3 -march=native` enabled CPU-dependent FMA contraction (`-ffp-contract=fast`), where a 1-ULP rounding difference in overlap checks triggers chaotic trajectory divergence in hard-disk MC (e.g., on Campaign A $N=64$, `-O3 -march=native` yields $\chi_{AB}^{\max}=11.10$ whereas strict IEEE-754 `-O3 -ffp-contract=off` yields $12.42$, both within the $N=64$ bootstrap SE). Standardizing `reproduce.sh` to `-O3 -ffp-contract=off` removes `-march=native` and produces identical trajectories across `-O1`, `-O2`, `-O3`, and `-O3 -ffp-contract=off`. All 122 files in `runs/` were generated with this portable IEEE-754 build, and every reported table, fit, error bar, and figure is rebuilt directly from `runs/`.

**Exact reproduce command** (~55 s on 1 core; pass `--all` to regenerate all 26 raw runs from scratch into `runs_repro/` and analyze them):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```
