# PC-003243: Shear-Induced Gardner Criticality vs Spanning Avalanches in 2D Hard-Disk Glasses

## 1. Summary of Finding

In swap-equilibrated 2D continuously polydisperse hard-disk glasses ($P(\sigma)\propto\sigma^{-3}$, $\sigma_{\min}/\sigma_{\max}=0.45$, $\bar\sigma=1$) subjected to constant-volume, overlap-free quasistatic simple shear (NVT-LEBC) across system sizes $N \in \{64, 128, 256, 512, 1024, 2048\}$ ($L \approx 8.0\text{–}45.4\,\bar\sigma$, a $32\times$ span in $N$ and $5.7\times$ span in $L$; $N=2048$ held out from FSS model fits) and two parent densities ($\phi_g=0.820$ and $\phi_g=0.805$):

1. **No sharp finite-$d$ shear-induced Gardner critical transition is observed in $d=2$; the data support a rounded crossover with finite correlation length.**
   - Across $N=64\text{–}2048$, the peak normalized cage-relative clone-overlap susceptibility $\chi_{AB}^{\max}(N)$ and its within-sample component $\tilde\chi_{AB}^{\max}(N)$ saturate rather than diverging (while sample-to-sample $\overline\chi_{AB}^{\max}(N)$ is flat in A and shows modest noisy upward drift in B within wide SEs; see §4.4):
     - **Campaign A ($\phi_g=0.820 \to \phi=0.820$, entropic yielding):** $\chi_{AB}^{\max} = 13.96 \to 14.25 \to 20.53 \to 18.94 \to 17.59 \to 14.83$ (power-law exponent $\alpha = 0.081 \pm 0.154$ on $N=64\text{–}1024$; saturating crossover $y_\infty = 18.72 \pm 4.36$, $\chi^2/\mathrm{dof}=0.37/3$, holdout $N=2048$ $z=-1.44$); **within-sample** $\tilde\chi_{AB}^{\max} = 6.87 \to 9.19 \to 10.15 \to 8.00 \to 8.79 \to 9.35$ ($\alpha = 0.064 \pm 0.124$; $y_\infty = 8.64 \pm 1.44$, holdout $z=+0.19$).
     - **Campaign B ($\phi_g=0.820 \to \phi=0.835$, dilatant / finite-size shear-jamming precursor):** $\chi_{AB}^{\max} = 15.82 \to 19.88 \to 25.06 \to 22.81 \to 23.69 \to 24.59$ ($\alpha = 0.149 \pm 0.121$; saturating crossover $y_\infty = 24.85 \pm 5.97$, $\chi^2/\mathrm{dof}=0.28/3$, holdout $N=2048$ $z=-0.02$); **within-sample** $\tilde\chi_{AB}^{\max} = 11.66 \to 14.45 \to 14.75 \to 15.25 \to 11.60 \to 10.20$ ($\alpha = 0.004 \pm 0.128$; $y_\infty = 13.77 \pm 2.46$, holdout $z=-0.80$).
     - **Campaign C ($\phi_g=0.805 \to \phi=0.818$, shallower parent, $N=64\text{–}512$):** $\chi_{AB}^{\max} = 14.29 \to 11.30 \to 15.69 \to 23.08$ ($\alpha = 0.328 \pm 0.207$; $\tilde\chi_{AB}^{\max}: \alpha = 0.284 \pm 0.210$) — wider error bars because $N\le 512$, consistent with either saturation or weak growth, while skewness still decays ($3.85 \to 2.16$) and $\xi_{AB} \le 1.63\,\bar\sigma$.
   - **Self-averaging skewness:** Peak skewness $\Gamma_{AB}^{\max}(N)$ shrinks systematically with $N$ in every campaign (A: $4.95 \to 1.24$; B: $3.77 \to 1.66\text{–}1.99$; C: $3.85 \to 2.16$), turning near-Gaussian ($\Gamma_{AB}\approx -0.3\text{ to }+0.5$) at large strain — opposite to a critical point and characteristic of averaging over independent finite correlation volumes ($\xi^2 \ll L^2$).
   - **Finite real-space correlation lengths:** Direct exponential fits to radial correlations $C_{AB}(r)$ and $C_{\mathrm{na}}(r)$ plateau at $\xi_{AB} \approx 1.2\text{–}2.1\,\bar\sigma$ and $\xi_{\mathrm{na}} \approx 1.0\text{–}1.9\,\bar\sigma$ across $N=1024$ and $2048$ (no $L$-scaling).

2. **The onset of shear-induced clone splitting ($\gamma_G^{\mathrm{split}}$) does NOT coincide with system-spanning single-step plastic avalanches; the later susceptibility peak ($\gamma_G^\chi$) tracks yielding and cumulative clone-divergence percolation.**
   - Separating the **onset** of sub-basin splitting ($\gamma_G^{\mathrm{split}}$, defined by $\Delta_{AB}/\Delta = 1.25$) from the **susceptibility peak** ($\gamma_G^\chi = \arg\max \chi_{AB}(\gamma)$), the **yield peak** ($\gamma_Y = \arg\max \langle\sigma_{xy}(\gamma)\rangle$), and **spanning-avalanche thresholds**:
     - In **Campaign A** ($\phi=0.820$): $\gamma_G^{\mathrm{split}} = 0.051\text{–}0.058$ ($N\ge 128$) lies strictly below $\gamma_Y = 0.073\text{–}0.088$, $\gamma_{\mathrm{span},AB} = 0.072\text{–}0.081$ (where cumulative clone-divergence clusters wrap with $P_{\mathrm{span},AB}=0.10$), and $\gamma_G^\chi = 0.073\text{–}0.126$. At $\gamma=0.056$, topological wrapping of single-step plastic clusters is $P_{\mathrm{span}}(0.10) = 0.000$ at all $N=64\text{–}2048$, and the normalized cluster-size density $n(s)$ collapses intensively across $N=128\text{–}2048$ with finite cutoff $s_c \approx 10\text{–}23$.
     - In **Campaign B** ($\phi=0.835$): $\gamma_G^{\mathrm{split}} = 0.038\text{–}0.049$ ($N=64\text{–}2048$) occurs far below yielding and with **zero** single-step spanning avalanches: $P_{\mathrm{span}}(0.10) = 0.0000$ at **every** strain $\gamma \in [0, 0.16]$ for all $N=512, 1024, 2048$ (and $P_{\mathrm{span}}(0.15) = 0.0000$ for all $N\ge 256$), even though peak $s_{\max,0.10}^{\max} \sim N^{0.866\pm 0.043}$ grows sub-linearly without wrapping. Even though single-step plastic clusters are $3.0\text{–}5.7\times$ larger than matched uncorrelated Bernoulli site percolation (confirming genuine short-range elastic cooperativity), they remain non-spanning.
     - **Finite-size shear jamming vs yielding discovery (Campaign B):** At small $N=64\text{–}256$, $\phi=0.835$ exhibits monotonic stress/pressure growth resembling shear jamming ($Z(0.16)=244.9$ at $N=64$), whereas at $N=512, 1024, 2048$ the same state **yields** cleanly with $\gamma_Y(N)$ dropping $0.105 \to 0.088 \to 0.074$ (yielding-only WLS slope $-0.253\pm 0.085$ on $N=512,1024,2048$; the `summary.json` fit including censored $0.160^*$ points at $N\le 256$ gives $-0.213\pm 0.009$), bringing $\gamma_Y$ directly onto $\gamma_G^\chi \approx 0.077\text{–}0.086$ and $\gamma_{\mathrm{span},AB} \approx 0.084\text{–}0.090$.
   - **Pre-yield vs post-yield caveat on $s_{\max}$:** In Campaign A, the peak single-step largest cluster grows sub-linearly as $s_{\max,0.10}^{\max} \sim N^{0.734\pm 0.042}$ (reaching $80.3$ disks, $3.9\%$ of $N=2048$, at $\gamma=0.112$ post-yield; $\ell_{\max}/L \approx 0.43\text{–}0.50$), while $P_{\mathrm{span}}(0.10)$ stays $\le 0.083$ for $N\ge 256$ (and shrinks with finer $\Delta\gamma$: $0.183\to 0.156\to 0.083$ as $\Delta\gamma: 0.016\to 0.008\to 0.004$). Because normalized $n(s) \sim s^{-\tau}e^{-s/s_c}$ ($\tau\approx 1.2\text{–}1.37$, $s_c\approx 55\text{–}93$ post-yield) collapses intensively across $N=128\text{–}2048$, the growth of $s_{\max}$ with $N$ at fixed $\gamma$ is dominated by extreme-value sampling of localized cooperative clusters (and finite-$\Delta\gamma$ merging post-yield), not system-spanning wrapping avalanches.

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
Running `./hd_shear --mode test` passes **0 failures**:
1. **LEBC precomputed cell-list vs brute force:** 7,500/7,500 exact matches across $N=64,128,256$ and $\gamma \in [0, 1.37]$.
2. **Virial histogram vs one-sided Eppenga–Frenkel virtual scaling/shear** ($N=128,\phi=0.84,\gamma=0.06$): $Z_{\mathrm{hist}}=85.61$ vs $Z_{\mathrm{virt}}=87.57$ ($2.2\%$), $S_{\mathrm{hist}}=14.10$ vs $S_{\mathrm{virt}}=14.96$ ($5.8\%$), zero overlaps.
3. **Liao & Berthier (2019) benchmark** ($N=256,\phi_g=0.820$): $Z_{\mathrm{eq}}=31.28$ (LB2019: $\approx 31$), $|\Psi_6|=0.0621$, zero overlaps after shear to $\gamma=0.20$. Compression EOS pilot ($N=128$, $\phi_g=0.820$, before shear runs) reproduced $\Delta_{AB}\approx\Delta$ for $Z\le 81$ and splitting above $Z_G\approx 180\text{–}220$ ($\phi_G\approx 0.857\text{–}0.858$, LB2019: $Z_G\approx 200$).
4. **Uniform-shift invariance of cage-relative MSD:** $\Delta_{\mathrm{CR}}=4.47\times 10^{-31}$.

**Hexatic/crystalline ordering check (zero ordering confirmed):**
- Campaign A ($\phi=0.820$): $\langle|\Psi_6|\rangle = 0.1290, 0.0999, 0.0744, 0.0459, 0.0571, 0.0333$ ($N=64\text{–}2048$; log-log slope $-0.369$ vs disorder $-0.500$).
- Campaign B ($\phi=0.835$): $\langle|\Psi_6|\rangle = 0.1312, 0.0956, 0.0533, 0.0543, 0.0290, 0.0184$ ($N=64\text{–}2048$; slope $-0.551$).
- Campaign C ($\phi=0.818$): $\langle|\Psi_6|\rangle = 0.1076, 0.0853, 0.0714, 0.0440$ ($N=64\text{–}512$; slope $-0.413$).
(Local $|\psi_{6,i}|>0.90$ remains constant at $0.14\text{–}0.17$ across all $N$, reflecting random 6-fold local cages rather than long-range order.)

---

## 4. Main Finite-Size Scaling Results (with 1000-draw sample bootstrap SEs)

### 4.1 Campaign A: $\phi_g=0.820 \to \phi=0.820$ (entropic yielding)
| $N$ | $L$ | $N_s$ | $N_c$ | $\gamma_Y$ | $\gamma_G^{\mathrm{split}}$ | $\gamma_G^\chi$ | $\gamma_{\mathrm{span},AB}$ | $\chi_{AB}^{\max}$ | $\tilde\chi_{AB}^{\max}$ | $\overline\chi_{AB}^{\max}$ | $\Gamma_{AB}^{\max}$ | $s_{\max,0.10}^{\max}$ | $P_{\mathrm{span},0.10}^{\max}$ | $\ell_{\max}/L$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 8.03 | 20 | 8 | $0.075(6)$ | $0.073(3)$ | $0.112(18)$ | $0.078(3)$ | $13.96(6.14)$ | $6.87(1.96)$ | $8.38(4.74)$ | $3.12(55)$ | 5.92 | 0.113 | 0.297 |
| 128 | 11.36 | 16 | 8 | $0.084(6)$ | $0.058(6)$ | $0.081(23)$ | $0.072(6)$ | $14.25(6.36)$ | $9.19(4.00)$ | $5.65(2.35)$ | $4.95(1.10)$ | 15.44 | 0.156 | 0.491 |
| 256 | 16.07 | 12 | 6 | $0.073(5)$ | $0.054(3)$ | $0.097(16)$ | $0.072(5)$ | $20.53(6.14)$ | $10.15(3.34)$ | $10.81(3.71)$ | $1.77(42)$ | 19.83 | 0.083 | 0.446 |
| 512 | 22.72 | 10 | 6 | $0.081(2)$ | $0.058(3)$ | $0.104(14)$ | $0.081(4)$ | $18.94(7.32)$ | $8.00(1.79)$ | $11.54(5.86)$ | $2.27(37)$ | 34.82 | 0.050 | 0.504 |
| 1024 | 32.13 | 6 | 6 | $0.088(9)$ | $0.052(2)$ | $0.073(18)$ | $0.077(6)$ | $17.59(4.93)$ | $8.79(2.27)$ | $9.86(3.18)$ | $1.22(22)$ | 47.08 | 0.028 | 0.426 |
| **2048** | **45.44** | **4** | **4** | **$0.080(7)$** | **$0.051(1)$** | **$0.126(22)$** | **$0.078(2)$** | **$14.83(2.70)$** | **$9.35(3.74)$** | **$10.20(3.22)$** | **$1.24(33)$** | **80.25** | **0.063** | **0.452** |

*(Parentheses give bootstrap 1-SE in last digits, or full value when decimal shown; $N=2048$ is held out from fits.)*

### 4.2 Campaign B: $\phi_g=0.820 \to \phi=0.835$ (dilatant $\to$ yielding at large $N$)
| $N$ | $L$ | $N_s$ | $N_c$ | $Z_{\mathrm{end}}$ | $\gamma_Y$ | $\gamma_G^{\mathrm{split}}$ | $\gamma_G^\chi$ | $\gamma_{\mathrm{span},AB}$ | $\chi_{AB}^{\max}$ | $\tilde\chi_{AB}^{\max}$ | $\overline\chi_{AB}^{\max}$ | $\Gamma_{AB}^{\max}$ | $s_{\max,0.10}^{\max}$ | $P_{\mathrm{span},0.10}^{\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 7.96 | 20 | 8 | 244.9 | $0.160^*$ | $0.049(3)$ | $0.121(25)$ | $0.075(6)$ | $15.82(4.04)$ | $11.66(3.67)$ | $5.28(1.25)$ | $3.26(59)$ | 1.86 | 0.031 |
| 128 | 11.26 | 16 | 8 | 111.5 | $0.155^*$ | $0.041(6)$ | $0.097(18)$ | $0.080(3)$ | $19.88(3.70)$ | $14.45(3.97)$ | $5.65(1.39)$ | $3.77(61)$ | 4.86 | 0.031 |
| 256 | 15.92 | 12 | 6 | 104.1 | $0.160^*$ | $0.041(4)$ | $0.090(12)$ | $0.072(5)$ | $25.06(6.60)$ | $14.75(4.62)$ | $10.26(3.04)$ | $3.29(87)$ | 7.49 | 0.028 |
| 512 | 22.51 | 10 | 6 | 98.2 | $0.105(9)$ | $0.038(4)$ | $0.103(9)$ | $0.090(5)$ | $22.81(5.03)$ | $15.25(4.16)$ | $7.58(2.03)$ | $1.74(30)$ | 13.22 | **0.000** |
| 1024 | 31.84 | 6 | 6 | 93.3 | $0.088(2)$ | $0.048(4)$ | $0.077(23)$ | $0.090(2)$ | $23.69(9.69)$ | $11.60(3.65)$ | $16.17(7.58)$ | $1.66(45)$ | 21.50 | **0.000** |
| **2048** | **45.03** | **4** | **4** | **83.6** | **$0.074(6)$** | **$0.040(5)$** | **$0.086(21)$** | **$0.084(3)$** | **$24.59(9.46)$** | **$10.20(4.46)$** | **$15.07(5.80)$** | **$1.99(40)$** | **47.31** | **0.000** |

*($^*$Monotonically rising stress up to $\gamma=0.16$ due to finite-size shear jamming; 3 of 160 clones at $N=64$ and 1 of 128 at $N=128$ hit jamming at $\gamma\in[0.152,0.160]$.)*

### 4.3 Campaign C: $\phi_g=0.805 \to \phi=0.818$ (second parent density)
| $N$ | $L$ | $N_s$ | $N_c$ | $\gamma_Y$ | $\gamma_G^{\mathrm{split}}$ | $\gamma_G^\chi$ | $\gamma_{\mathrm{span},AB}$ | $\chi_{AB}^{\max}$ | $\tilde\chi_{AB}^{\max}$ | $\overline\chi_{AB}^{\max}$ | $\Gamma_{AB}^{\max}$ | $P_{\mathrm{span},0.10}^{\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 8.04 | 14 | 6 | $0.080(6)$ | $0.031(9)$ | $0.144(29)$ | $0.063(7)$ | $14.29(4.50)$ | $6.22(2.03)$ | $8.17(2.86)$ | $3.85(56)$ | 0.167 |
| 128 | 11.37 | 12 | 6 | $0.059(9)$ | $0.041(6)$ | $0.096(24)$ | $0.060(7)$ | $11.30(3.06)$ | $5.74(1.68)$ | $7.46(1.76)$ | $3.34(77)$ | 0.139 |
| 256 | 16.08 | 8 | 6 | $0.081(9)$ | $0.047(5)$ | $0.118(24)$ | $0.074(5)$ | $15.69(2.89)$ | $8.78(2.47)$ | $8.27(2.24)$ | $1.95(32)$ | 0.104 |
| 512 | 22.75 | 6 | 6 | $0.076(9)$ | $0.037(7)$ | $0.102(23)$ | $0.067(3)$ | $23.08(5.69)$ | $9.84(2.95)$ | $14.56(5.25)$ | $2.16(46)$ | 0.056 |

Shallower annealing shifts $\gamma_G^{\mathrm{split}}$ lower ($0.031\text{–}0.047$ vs $0.051\text{–}0.058$ in A), matching the expected parent-density trend.

### 4.4 FSS Model Comparison (fit on $N=64\text{–}1024$; holdout $N=2048$)
Comparing power-law divergence $y=AN^\alpha$, saturating crossover $y=y_\infty(1-e^{-\sqrt{N}/L_0})$, and constant $y=y_0$:

| Campaign | Observable | Power-law $\alpha$ | $\chi^2/\mathrm{dof}$ | AIC | $z_{2048}$ | Saturating $y_\infty, L_0$ | $\chi^2/\mathrm{dof}$ | AIC | $z_{2048}$ | Constant AIC ($z_{2048}$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A | $\chi_{AB}^{\max}$ | $0.081\pm 0.154$ | 0.55/3 | 4.55 | $-1.88$ | $18.72, 5.8$ | 0.37/3 | 4.37 | $-1.44$ | **2.85** ($-0.82$) |
| A | $\tilde\chi_{AB}^{\max}$ | $0.064\pm 0.124$ | 0.65/3 | 4.65 | $+0.03$ | $8.64, 4.5$ | 0.51/3 | 4.51 | $+0.19$ | **2.93** ($+0.32$) |
| A | $\overline\chi_{AB}^{\max}$ | $0.184\pm 0.188$ | 1.32/3 | 5.32 | $-0.56$ | $11.03, 10.8$ | 1.23/3 | 5.23 | $-0.21$ | **4.27** ($+0.62$) |
| B | $\chi_{AB}^{\max}$ | $0.149\pm 0.121$ | 0.59/3 | 4.59 | $-0.46$ | $24.85, 7.3$ | 0.28/3 | 4.28 | **$-0.02$** | **4.12** ($+0.48$) |
| B | $\tilde\chi_{AB}^{\max}$ | $0.004\pm 0.128$ | 0.82/3 | 4.82 | $-0.72$ | $13.77, 3.5$ | 0.67/3 | 4.67 | $-0.80$ | **2.82** ($-0.70$) |
| B | $\overline\chi_{AB}^{\max}$ | $0.257\pm 0.146$ | 1.97/3 | 5.97 | $+0.45$ | $10.25, 12.0$ | 2.12/3 | 6.12 | $+0.87$ | 6.67 ($+1.52$) |

*(Note on biased $\overline\chi_{AB}$ and fixed-strain FSS: `chib_max` above uses the biased $1/N_s$ sample variance, multiplying $N=2048$ ($N_s=4$) by $3/4$ relative to $19/20$ at $N=64$. With the `ddof=1` Bessel correction, `chib_ub_max` is $[8.82, 6.03, 11.79, 12.83, 11.84, 13.60]$ in A (still flat) and $[5.56, 6.02, 11.20, 8.42, 19.41, 20.09]$ in B (modest upward drift within wide SEs). Accordingly, the crossover conclusion rests on flat $\chi_{AB}^{\max}$ and $\tilde\chi_{AB}^{\max}$, decaying skewness, and finite $\xi_{AB},\xi_{\mathrm{na}}$, not on claiming $\overline\chi_{AB}$ is strictly flat in B. Fixed-strain $\chi_{AB}(N)$ and $\tilde\chi_{AB}(N)$ at $\gamma=0, 0.048, 0.056, 0.080, 0.112$ in A and $0, 0.048, 0.064, 0.088, 0.120$ in B show the same flatness — e.g. A at $\gamma=0.056$: $\tilde\chi=[2.76, 3.90, 3.61, 2.31, 5.05, 4.11]$; B at $\gamma=0.088$: $\tilde\chi=[10.97, 11.83, 14.70, 11.00, 9.65, 9.40]$. Independent fixed-strain bootstrap fits confirm flat $\tilde\chi_{AB}$ everywhere (A $\gamma=0.056,0.080,0.112$: $\alpha=+0.107\pm 0.081, +0.084\pm 0.124, +0.020\pm 0.098$; B $\gamma=0.048,0.088,0.120$: $+0.010\pm 0.141, -0.044\pm 0.146, +0.013\pm 0.124$) and flat $\chi_{AB}$ except A at $\gamma=0.056$ ($\alpha=+0.335\pm 0.077$ on $N=64\text{–}1024$, where holdout $N=2048$ drops back to $4.87$).)*

### 4.5 Spatial Correlations, Cluster-Size Collapse, and Random-Percolation Null
- **Real-space correlation lengths** (exponential fit to $C(r)$ for $r\ge 1, C>0.015$):
  - Campaign A, $N=1024$ / $2048$: at $\gamma=0.064$, $\xi_{AB}=1.39/1.35$, $\xi_{\mathrm{na}}=1.21/1.45$; at $\gamma=0.096$, $\xi_{AB}=1.76/1.56$, $\xi_{\mathrm{na}}=1.33/1.89$; at $\gamma=0.144$, $\xi_{AB}=1.80/1.81$, $\xi_{\mathrm{na}}=1.56/1.33$.
  - Campaign B, $N=1024$ / $2048$: at $\gamma=0.064$, $\xi_{AB}=1.29/1.22$, $\xi_{\mathrm{na}}=1.04/1.17$; at $\gamma=0.128$, $\xi_{AB}=1.75/1.75$, $\xi_{\mathrm{na}}=1.22/1.58$; at $\gamma=0.160$, $\xi_{AB}=1.47/1.56$, $\xi_{\mathrm{na}}=1.22/1.49$.
  - *Cutoff sensitivity:* `xi` fits at $N=1024, 2048$ are stable between `C>0.015` and `C>0.03` ($1.2\text{–}2.1\,\bar\sigma$); lowering to `C>0.01` gives $2.31\text{–}2.72\,\bar\sigma$ on noisy $N=2048$ Campaign A tails (still finite relative to $L=45.4\,\bar\sigma$).
- **Cooperative excess vs uncorrelated Bernoulli site percolation** (40 trials at matched $f_{\mathrm{act}}$ and $r_{\mathrm{cut}}=2.0$):
  - At $N=1024$, Campaign A ($d_c=0.10$): $s_{\max,\mathrm{data}}/s_{\max,\mathrm{null}} = 3.59$ ($\gamma=0.032$), $4.28$ ($0.056$), $4.92$ ($0.080$), $4.91$ ($0.112$). At $d_c=0.15$: $5.28$ ($0.080$), $5.75$ ($0.112$).
  - At $N=1024$, Campaign B ($d_c=0.10$): $2.99$ ($0.032$), $4.02$ ($0.056$), $3.83$ ($0.080$), $4.55$ ($0.112$). Both `pspan_data` and `pspan_null` are `0.0000`.
- **Normalized cluster-size density $n(s)$** ($d_c=0.10$, Campaign A): collapses intensively across $N=128\text{–}2048$ with $n(s)=A s^{-\tau}e^{-s/s_c}$ giving $\tau\approx 1.2\text{–}1.37$ and finite $s_c$: elastic $\gamma=0.032$ ($s_c\approx 4.4\text{–}9.2$), Gardner onset $\gamma=0.056$ ($s_c\approx 10\text{–}23$), yield $\gamma=0.080$ ($s_c\approx 12\text{–}32$; $115\pm 96$ at $N=2048$), post-yield $\gamma=0.112$ ($s_c\approx 55\text{–}93$). At $d_c=0.15$, $P_{\mathrm{span}}=0.0000$ for all $N\ge 256$ in both A and B.

---

## 5. Convergence Suite & Reversibility Check ($N=128$, $\phi_g=0.820 \to 0.820$)

| Run | $N_s$ | $N_c$ | `eq_sw` | $\Delta\gamma$ | `tw` | `samp` | $Z_{\mathrm{eq}}$ | $C_\sigma$ | $\gamma_Y$ | $\gamma_G^{\mathrm{split}}$ | $\gamma_G^\chi$ | $\chi_{AB}^{\max}$ | $\tilde\chi_{AB}^{\max}$ | $s_{\max,0.10}$ | $P_{\mathrm{span},0.10}$ | $\Delta_0$ | $\Delta_{AB,0}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `CONV_tw1250` | 10 | 6 | 40k | 0.008 | 1250 | 500 | 31.25 | 0.806 | 0.088 | 0.058 | 0.120 | 13.97 | 9.10 | 8.90 | 0.067 | 0.00598 | 0.00622 |
| `A_N128` (prod) | 16 | 8 | 40k | 0.008 | 2500 | 1000 | 31.25 | 0.805 | 0.088 | 0.058 | 0.080 | 14.23 | 9.18 | 15.44 | 0.156 | 0.00576 | 0.00599 |
| `CONV_tw7500` | 8 | 6 | 40k | 0.008 | 7500 | 3000 | 31.15 | 0.802 | 0.072 | 0.070 | 0.088 | 18.35 | 13.40 | 16.75 | 0.188 | 0.00579 | 0.00586 |
| `CONV_tw15000` | 5 | 5 | 40k | 0.008 | 15000 | 6000 | 30.70 | 0.798 | 0.072 | $0.014^*$ | 0.088 | 12.78 | 8.49 | 18.00 | 0.240 | 0.00616 | 0.00605 |
| `CONV_dg016` | 10 | 6 | 40k | 0.016 | 2500 | 1000 | 31.25 | 0.806 | 0.080 | 0.065 | 0.096 | 18.71 | 10.99 | 17.05 | 0.183 | 0.00572 | 0.00619 |
| `CONV_dg004` | 10 | 6 | 40k | 0.004 | 2500 | 1000 | 31.25 | 0.806 | 0.068 | 0.054 | 0.096 | 13.26 | 5.08 | 11.43 | 0.083 | 0.00572 | 0.00619 |
| `CONV_eq10k` | 10 | 6 | 10k | 0.008 | 2500 | 1000 | 35.20 | 0.905 | 0.088 | 0.054 | 0.104 | 14.82 | 8.41 | 11.52 | 0.083 | 0.00580 | 0.00588 |
| `CONV_eq160k` | 10 | 6 | 160k | 0.008 | 2500 | 1000 | 31.13 | 0.586 | 0.072 | 0.065 | 0.104 | 16.36 | 10.08 | 14.58 | 0.167 | 0.00584 | 0.00604 |
| `CONV_nc12` | 8 | 12 | 40k | 0.008 | 2500 | 1000 | 31.15 | 0.802 | 0.080 | 0.060 | 0.112 | 10.43 | 7.17 | 15.15 | 0.146 | 0.00574 | 0.00623 |

*($^*$Transient single-sample hop among $N_s=5$ parents at $\gamma=0.016$; $\Delta_{AB}$ stays flat at $0.0082\text{–}0.0087$ with $\chi_{AB}=2.6\text{–}3.4$ until breaking out at $\gamma=0.072$, $\chi_{AB}=7.57$. Note also that `A_N128` in §5 reports `extra_checks.py`'s discrete argmax $\gamma_Y=0.088$ and uninterpolated peak $\chi_{AB}^{\max}=14.23$, whereas §4.1 reports parabolic $\gamma_Y=0.084(6)$ and pooled bootstrap $\chi_{AB}^{\max}=14.25$.)*

**Reversibility check ($N=128$, $N_s=6$, unload from $\gamma_0$ back to $0$):**
- `rev_A` ($\phi=0.820$): $\Delta_{\mathrm{rev}}$ stays at cage baseline $0.0056\text{–}0.0059$ through $\gamma_0=0.104$ (while $\Delta_{\mathrm{rev,half}}$ rises slightly $0.0069\to 0.0095$, partial irreversibility), then jumps $5\times$ to $0.0289$ ($\Delta_{\mathrm{rev}}^{\max}=0.734$) at $\gamma_0=0.136$ (irreversible yielding).
- `rev_B` ($\phi=0.835$): $\Delta_{\mathrm{rev}}$ stays at cage baseline $0.0036\text{–}0.0041$ through $\gamma_0=0.104$ (while $\Delta_{\mathrm{rev,half}}$ climbs $0.0043\to 0.0075$), then jumps $5.5\times$ to $0.0210$ ($\Delta_{\mathrm{rev}}^{\max}=0.502$) at $\gamma_0=0.136$.

---

## 6. Weakest Step & Limitations

1. **Incomplete swap-MC diameter decorrelation & finite waiting time:** At `eq_sweeps=40000`, $Z_{\mathrm{eq}}$ has converged to $31.25$ (matching $31.13$ at `160k` and LB2019 $\approx 31$) and shear metrics agree between `40k` and `160k`, **but** the diameter autocorrelation $C_\sigma$ has only decayed to $0.80$ ($0.59$ at `160k`). Likewise, $t_w=2500$ sweeps/step cannot rule out an ultra-slow logarithmic growth of $\chi_{AB}$ or a sharper divergence at $t_w \ge 10^7\text{–}10^8$ sweeps (as in Liao & Berthier 2019 at $Z\ge 200$).
2. **Modest large-$N$ sample counts & `chi_bar` variance bias:** $N=1024$ ($N_s=6, N_c=6$) and $N=2048$ ($N_s=4, N_c=4$) yield wide bootstrap SEs on $\chi_{AB}^{\max}$ ($\pm 2.7\text{–}9.7$), so weak power-law growth ($\alpha \lesssim 0.25$) is not excluded at $>2\sigma$ by $\chi_{AB}^{\max}$ alone. Furthermore, the biased $1/N_s$ variance in $\overline\chi_{AB}$ suppresses $N=2048$ relative to $N=64$; after `ddof=1` Bessel correction, `chib_ub_max` remains flat in A ($8.82\text{–}13.60$) but drifts upward noisily in B ($5.56\text{–}20.09$). The crossover conclusion therefore rests on the joint evidence of flat $\chi_{AB}^{\max}$ and within-sample $\tilde\chi_{AB}^{\max}$ (A: $\alpha=0.064\pm 0.124$; B: $\alpha=0.004\pm 0.128$), decaying skewness $\Gamma_{AB}^{\max}$, and finite $\xi_{AB}, \xi_{\mathrm{na}} < 2.1\,\bar\sigma$.
3. **Thermal vs athermal avalanche definition:** In thermal hard disks, finite-$\Delta\gamma$ displacements contain both thermal cage fluctuations and cooperative events; we mitigate this via time-averaged cage-relative coordinates, four $d_c$ thresholds, adaptive $3\sqrt{\Delta}$, `dgamma` checks, and a matched Bernoulli percolation null, but true athermal zero-rate stress-drop cascades ($d\to\infty$ or EDMD near shear jamming) can still differ. Also note that `make_figs.py` averages summary columns across files (exact single-file-per-$N$ in packaged `runs/`), and `extra_checks.py` reads the `N=128` file for `A_0820_0820`.

---

## 7. Files and Reproduction

Packaged in `submission/PC-003243/`:
- `hd_shear.c` — C (`-O3`) simulator (`test`, `eq_check`, `eos`, `shear`, `reversibility`)
- `analyze.py`, `null_percolation.py`, `extra_checks.py`, `make_figs.py` — analysis, bootstrap, null control, auxiliary checks, and plotting
- `run_campA.sh`, `run_campB.sh`, `run_campC_conv.sh` — exact simulation commands and seeds
- `runs/` — all `.sum`, `.samp`, `.pairs`, `.corr`, `.chist`, and `rev_*.dat` outputs (~3.3 MB)
- `analysis/` — `summary.json`, `A/B/C_fss.csv`, `null_perc_A/B.csv`, `extra_checks.txt`
- `figs/` — `fig1_gardner_fss.png`, `fig2_avalanches_fss.png`, `fig3_strains_and_scaling.png`, `fig4_correlations_and_psi6.png`

**Exact reproduce command** (from `submission/PC-003243/`, ~50 s on 1 core; add `--all` to regenerate all raw MC runs from scratch in ~100 min):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```
