# PC-001880: High-Density Shear-Jamming Boundary and Rigidity Diagnostics in the Jin–Yoshino 3D Polydisperse Model

## 1. Verdict and Exact Scoped Claim

**Verdict: `partial`.**

The exact three-dimensional amorphous close-packing limit $\varphi_{\rm GCP}$ and the true asymptotic upper boundary $(\varphi_j, \gamma_j)$ of the Jin–Yoshino jamming plane remain **open**. In particular, we do **not** claim a new isotropic jamming lower bound: our audited isotropic parent configurations at $\varphi = 0.7066$–$0.7107$ ($N=250$–$2000$) lie below the higher isotropic NPT compression density reported by Berthier, Ghimenti, and van Wijland (2024, `arXiv:2406.19704`, Sec. VII: $\varphi_J^{\rm cSwap}\approx 0.7202$ at $N=1000$, $P=10^{12}$, $4\times 10^7$ sweeps, which did not report $Q_6^{\rm w}$, fractionation, coordination $Z$, moduli, shear jamming, or $N$-scaling).

Within the **exact** fixed Jin–Yoshino 3D polydisperse frictionless hard-sphere model ($P(D)\propto D^{-3}$, $c = D_{\min}/D_{\max} = 0.45$, $\overline{D}=1$, zero transient degrees of freedom), our primary contribution is the **high-density quasistatic shear-jamming boundary $\gamma_j(\varphi_j)$ across $N=250, 500, 1000, 2000$ (including a 3-seed ensemble at $N=500$) and its microscopic rigidity, fabric, and amorphous-order diagnostics**, resting on ten independently audited configuration certificates (`certs/*.cfg`, `certs/*.json`):

1. **High-density shear-jamming boundary $\gamma_j(\varphi_j)$ with finite-size ($N=250$–$2000$), 3-seed $N=500$ ensemble, $\pm\gamma$ symmetry, and $\Delta\gamma$-convergence checks:**
   - Decompressing six audited `cSwap+MMC+ECMC` amorphous parent states (physical ARC jamming points $\varphi_J^0 = 0.70814$ at $N=250$; $0.71067, 0.70951, 0.70673$ across three independent seeds at $N=500$; $0.71075$ at $N=1000$; $0.71084$ at $N=2000$) and applying athermal quasistatic Lees–Edwards shear (`aqs_jam sj_sweep`, $\Delta\gamma = \pm 0.005$, $f_{\rm tol}=10^{-12}$) traces tightly linear shear-jamming boundaries across all six realizations and both shear directions ($R^2 = 0.9965$–$0.9999$).
   - **Finite-size and 3-seed ensemble collapse:** Over the common high-density window $\varphi \in [0.685, 0.710]$, the $\pm\gamma$-symmetrized boundaries across $N=500$ (s1), $1000$, and $2000$ collapse to dilatancy slope $|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j| = 0.3082$ ($R^2=0.9997$), $0.2981$ ($R^2=0.9999$), and $0.3108$ ($R^2=0.9998$), with matching extrapolated zero-strain intercepts $\varphi_0^{\rm lin} = 0.71133, 0.71127, 0.71126$. Across the **three independent $N=500$ seeds** (`cert_n500_iso`, `cert_n500_iso_s2`, `cert_n500_iso_s3`) on their common grid $\varphi \in [0.675, 0.705]$ (7 points per direction), symmetrized dilatancies are $0.2901, 0.2859, 0.2841$, giving ensemble mean **$|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j| = 0.2867 \pm 0.0018$** (SE; SD $=0.0031$, $1.1\%$ spread), matching $N=1000$ ($0.2862$ over $[0.675, 0.710]$) and $N=250$ ($0.2963$ over $[0.675, 0.705]$); over $[0.685, 0.705]$, the 3-seed $N=500$ mean is **$0.3007 \pm 0.0051$** (SE; SD $=0.0087$), matching $N=1000$ ($0.2981$) and $N=2000$ ($0.3108$). This dilatancy is **$\approx 1.7$–$1.8\times$ steeper in $\varphi$** than our shallower $\varphi_{\rm eq}=0.643$ boundary ($|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j| = 0.1713$, $N=500$, $n=3$) and **$\approx 7.3\times$ flatter** than the exact monodisperse FCC shear-jamming slope $|\mathrm{d}\varphi/\mathrm{d}\gamma|_{\gamma=0} = \pi/\sqrt{2} = 2.2214$.
   - **Microscopic origin of $\pm\gamma$ directional asymmetry:** Comparing $+\gamma$ and $-\gamma$ sweeps across all six independent parent realizations shows that directional bias tracks the exact sign of each parent's frozen finite-$N$ shear fabric $F_{xz}$ (and residual shear stress $\sigma_{xz}$ under isotropic overcompression): in all five biased realizations — $N=250$ ($F_{xz}=+0.0094$, $5.56\%$ asym.), $N=500$ s2 ($F_{xz}=+0.0068$, $2.98\%$), $N=500$ s3 ($F_{xz}=+0.0016$, $4.84\%$) with $|\gamma_j^+| > |\gamma_j^-|$ at every $\varphi$ point, and $N=500$ s1 ($F_{xz}=-0.0096$ at $10^{-3}$, $-0.0164$ at $10^{-4}$; $9.53\%$), $N=2000$ ($F_{xz}=-0.0044$, $8.40\%$) with $|\gamma_j^+| < |\gamma_j^-|$ at every $\varphi$ point — the sign of $|\gamma_j^+|-|\gamma_j^-|$ is strictly uniform across $\varphi$ and equals $\mathrm{sgn}(F_{xz})$. Meanwhile, the most isotropic parent $N=1000$ ($F_{xz}=+0.0013$, $\sigma_{xz}=+1.28\times 10^{-6}$) exhibits near-exact symmetry (**$1.42\%$** mean relative asymmetry across $[0.675, 0.710]$, mean signed difference $-1.4\times 10^{-4}$ with sign reversals).
   - **Step-size convergence (`dgamma_conv.csv`, `dgamma_conv_n1000.csv`):** Varying $\Delta\gamma$ across a full decade $\{0.01, 0.005, 0.0025, 0.001\}$ yields total relative spread $0.11\%$ at $\varphi=0.700$ ($\gamma_j \in [0.035039, 0.035078]$) and $0.13\%$ at $\varphi=0.685$ ($\gamma_j \in [0.082891, 0.083000]$) on `cert_n500_iso`, and **$0.06\%$** at $\varphi=0.700$ ($\gamma_j \in [0.038063, 0.038086]$) on `cert_n1000_iso`.
2. **Ten independently audited configuration certificates (`certs/*.cfg`, `certs/*.json`) — six isotropic parents and four shear-jammed states across $N=500, 1000, 2000$:**
   - Every certificate satisfies strict overlap-free hard-sphere geometry ($\min\text{gap} \ge 0$ by exact $O(N^2)$ Lees–Edwards check), exact Jin–Yoshino $P(D)$ (KS $p=1.0$), amorphous Voronoi-weighted order ($Q_6^{\rm w} \in [0.3719, 0.3844]$ inside Jin & Yoshino's $[0.368, 0.390]$ band vs. monodisperse FCC $0.574524$), zero Ten Wolde–Frenkel crystalline bonds ($f_{\rm xtal}^{\rm TWF} = 0.0$), zero spatial size fractionation ($|z_2|, |z_3| \le 1.67$), optimal HiGHS LP self-stress force balance, and verified positive harmonic moduli ($B>0, G>0, n_{\rm neg}=0$).
   - **Four audited shear-jammed certificates spanning $N=500 \to 1000 \to 2000$ at $\varphi=0.700$ plus $\varphi=0.685$:**
     - `cert_n500_sj700.cfg` ($\varphi=0.699829$, $\gamma=0.03520$): $F_{xz}=-0.0738$, $F_{\rm dev}=0.1489$ ($C=10^{-4}$), exact LP self-stress (imbalance $0.0$, $99.2\%$ load-bearing), rigid at $\Delta\varphi=10^{-3}$ ($Z_{\rm nr}=6.169$, $B=0.1935$, $G=0.04385$, $\sigma_{xz}=-1.083\times 10^{-4}$, $n_{\rm neg}=0$).
     - `cert_n500_sj685.cfg` ($\varphi=0.684991$, $\gamma=0.08289$): stronger fabric anisotropy ($F_{xz}=-0.0816$, $F_{\rm dev}=0.1643$ at $C=10^{-5}$), optimal LP self-stress down to $C=10^{-5}$ (imbalance $3.6\times 10^{-6}$, $99.0\%$ load-bearing), lower $Q_6^{\rm w}=0.3719$, rigid at $\Delta\varphi=10^{-3}$ ($Z_{\rm nr}=6.142$, $B=0.1977$, $G=0.03680$, $\sigma_{xz}=-6.645\times 10^{-5}$, $n_{\rm neg}=0$).
     - `cert_n1000_sj700.cfg` ($\varphi=0.699986$, $\gamma=0.03809$): $F_{xz}=-0.0683$, $F_{\rm dev}=0.1372$ ($C=10^{-5}$), optimal LP self-stress across $C\in[10^{-5}, 10^{-3}]$ ($94.6\%$–$92.2\%$ load-bearing), **rigid already at $\Delta\varphi=10^{-4}$** ($Z_{\rm nr}=6.053$, $B=0.1751$, prestress-enhanced $G=0.03319$ — $6.3\times$ larger than isotropic `cert_n500_iso`'s $0.00528$ at the same $\Delta\varphi$, $\sigma_{xz}=-8.50\times 10^{-6}$, $n_{\rm neg}=0$) and at $\Delta\varphi=10^{-3}$ ($Z_{\rm nr}=6.203$, $B=0.1916$, $G=0.03792$, $\sigma_{xz}=-1.084\times 10^{-4}$, $n_{\rm neg}=0$).
     - `cert_n2000_sj700.cfg` ($\varphi=0.699998$, $\gamma=0.03434$): $F_{xz}=-0.0726$, $F_{\rm dev}=0.1456$ ($C=10^{-5}$), optimal LP self-stress across $C\in[10^{-5}, 10^{-3}]$ ($96.1\%$–$93.9\%$ load-bearing, imbalance $\le 4.1\times 10^{-6}$), rigid at $\Delta\varphi=10^{-3}$ ($Z_{\rm nr}=6.212$, $B=0.1914$, $G=0.04414$, $\sigma_{xz}=-1.190\times 10^{-4}$, $n_{\rm neg}=0$). Across the three-size sequence at $\varphi=0.700$ ($\Delta\varphi=10^{-3}$), the bulk modulus converges to $0.1\%$ ($B = 0.1935 \to 0.1916 \to 0.1914$), coordination stabilizes at $Z_{\rm nr} = 6.169 \to 6.203 \to 6.212$, and shear modulus stays $G = 0.0379$–$0.0441$.
   - **Six audited isotropic parent certificates (`cert_n{250,500,1000,2000}_iso.cfg`, `cert_n500_iso_{s2,s3}.cfg`):** overlap-free at $\varphi=0.708043, 0.710665, 0.709320, 0.706556, 0.710546, 0.710485$; `cert_n500_iso` is rigid down to $\Delta\varphi=10^{-5}$ (within `+1` contact of exact PBC isostaticity: $N_c=1472$ vs. $3\times 491 - 2 = 1471$, $Z_{\rm nr}=5.9959$, $B=0.1652$, $G=4.852\times 10^{-4}$, $n_{\rm neg}=0$), while the other five parents are audited rigid at $\Delta\varphi=10^{-3}$ (matching their exact ARC $\varphi_J^0$ offsets of $9.4\times 10^{-5}$ to $3.6\times 10^{-4}$ above their saved densities). These serve as verified rigid amorphous high-density parent states (not a new isotropic lower bound, as they lie below Berthier et al.'s $0.7202$).
3. **Resolution of apparent hyperstaticity (Hoy 2025) via isotropic-vs-sheared contact-shell contrast:** On all five isotropic `cSwap` parents at $N\ge 500$, $Z_{\rm nr}(C)$ climbs steeply with gap cutoff ($Z_{\rm nr}(10^{-3}) = 6.562$–$6.937$ with $f_{\rm ratt}$ dropping to $0.006$–$0.032$) — reproducing Hoy's apparent hyperstaticity at $C=10^{-3}$ — whereas harmonic minimization on `cert_n500_iso` at $\Delta\varphi=10^{-5}$ lands within `+1` contact of exact PBC isostaticity ($N_c=1472$ vs. $1471$). By contrast, **all four physically AQS-sheared certificates across $N=500, 1000, 2000$ exhibit flat near-isostatic plateaus across two to three decades of gap cutoff**: `cert_n500_sj700` ($6.029\to 6.207$ over $[10^{-4},10^{-3}]$), `cert_n500_sj685` ($5.920 \to 5.987 \to 6.117$ over $[10^{-5}, 10^{-3}]$), `cert_n1000_sj700` ($5.927 \to 6.000 \to 6.148$ over $[10^{-5}, 10^{-3}]$), and `cert_n2000_sj700` ($5.905 \to 5.955 \to 6.005 \to 6.164$ over $[10^{-6}, 10^{-3}]$). Physical shear therefore erases the `cSwap`-induced near-contact shell buildup independently of system size.
4. **Algorithmic diagnostic — finite-$N$ `cSwap` discrete-rank freeze-out:** Once the effective displacement step $\delta$ drops below the mean adjacent-rank diameter spacing $\Delta D_{\rm adj}\sim (D_{\max}-D_{\min})/N$, the mean accepted rank jump $\langle \Delta r\rangle$ freezes to $0$, halting further densification in finite-time `turbo_ls` compression.
5. **Exact $c=0.45$ polydisperse crystal reference benchmarks (`fcc_benchmark.json`, `fcc_rand_864.cfg`):** Unfractionated random-assigned polydisperse FCC ($N=864$, `fcc_rand_864.cfg`, stored at its initial $\varphi=0.45$ FCC lattice state) jams under `aqs_jam arc_bisect` at $\varphi_{\rm IJ} \approx 0.6471$ ($[0.64703, 0.64709]$ at `max_iter=20000`, $0.64745$ at `max_iter=60000`) — **below** the amorphous MRJ point $0.655$. Meanwhile, monodisperse/fully-fractionated FCC gives $0.7404805$, and a **constructive fractionated $\mathrm{AlB}_2$+FCC mixture drawn from exact Jin–Yoshino $P(D)$** achieves $\varphi_{\rm mix} = 0.742753$ (`frac_large = 0.17`) $> 0.7404805$ (octahedral/tetrahedral FCC void ratios are $0.41421/0.22474 < 0.45$). Thus the monodisperse Kepler bound does not bound fractionated polydisperse crystals.

---

## 2. Exact Model and Analytical Moments

Following Jin & Yoshino (*PNAS* 118, e2021794118, 2021; `arXiv:2003.10814`), we simulate $N$ frictionless spheres in a 3D cubic box (side $L$, volume $V=L^3$) with Lees–Edwards periodic boundary conditions ($x \leftarrow x + \gamma z$ across the $z$-boundary) and continuous diameter distribution:
$$P(D) = \frac{2 D_{\min}^2}{1-c^2}\, D^{-3}, \qquad D \in [D_{\min}, D_{\min}/c], \qquad c = 0.45,$$
normalized to $\overline{D} = 1$:
- $D_{\min} = \frac{1+c}{2} = 0.725$, $D_{\max} = \frac{D_{\min}}{c} = \frac{29}{18} = 1.611111\ldots$
- $\overline{D^2} = \frac{1+c}{2(1-c)}\ln(1/c) = 1.0525783$, polydispersity $\Delta = \sqrt{\overline{D^2}-1} = 0.2292996$
- $\overline{D^3} = \frac{(1+c)^2}{4c} = 1.1680556$
- Packing fraction $\varphi = \frac{\pi}{6 L^3}\sum_{i=1}^N D_i^3$ (note `arXiv:2003.10814` prints a typo $(4/3)\pi D^3$ instead of $(\pi/6)D^3$).

Every configuration uses a stratified quantile draw rescaled to exact $\overline{D}=1$, passing a Kolmogorov–Smirnov test against the exact analytical CDF with $p = 1.0$ across all ten saved certificates (`KS_stat` from $2.50\times 10^{-4}$ at $N=2000$ to $2.00\times 10^{-3}$ at $N=250$) and `fcc_rand_864.cfg`.

For mechanical rigidity and quasistatic shear jamming, we use the harmonic soft-sphere potential:
$$U = \sum_{i<j:\, r_{ij}<D_{ij}} \frac{1}{2}\left(1 - \frac{r_{ij}}{D_{ij}}\right)^2, \qquad D_{ij} = \frac{D_i+D_j}{2}.$$

---

## 3. Literature Context (Primary Sources)

1. **Jin & Yoshino (2021), `arXiv:2003.10814`** (*PNAS* 118(14), e2021794118, *"A jamming plane of sphere packings"*): Defines the exact $c=0.45$ model. Uses swap MC for equilibration followed by physical compression (ARC) / quasistatic shear (AQS): reports MRJ $\varphi_J = 0.655(1)$, $\varphi_{\rm eq}=0.643 \to \varphi_{\rm IJ}^\infty = 0.690(1)$ ($N=8000$), $\varphi_{\rm eq}=0.655 \to \varphi_{\rm IJ}^{\max,\rm ath} = 0.695$ ($N=1000$). Its Voronoi-weighted bond-orientational order map places amorphous packings in $Q_6^{\rm w}\in[0.368, 0.390]$. Monodisperse FCC shear-jamming formula gives $|\mathrm{d}\varphi/\mathrm{d}\gamma|_{\gamma=0} = \pi/\sqrt{2}\approx 2.2214$.
2. **Pan, Wang, Yoshino, Zhang & Jin (2023), `arXiv:2306.13416`** (*Physics Reports*, *"A review on shear jamming"*): Reviews the jamming plane and notes that $\varphi_{\rm GCP}$ and the asymptotic sheared boundary remain unknown in $d=3$.
3. **Berthier, Ghimenti & van Wijland (2024), `arXiv:2406.19704`** (*J. Chem. Phys.* 161, 114105, *"Monte Carlo simulations of glass-forming liquids beyond Metropolis"*, Sec. VII): Studies the same 3D $P(\sigma)\propto\sigma^{-3}$ ($\Delta\approx 23\%$, $N=1000$) model under NPT compression to $P=10^{12}$ ($4\times 10^7$ sweeps), reporting $\varphi_J^{\rm MMC}\approx 0.6947$, $\varphi_{J,\rm pl}^{\rm MMC}\approx 0.66$, $\varphi_{J,\rm pl}^{\rm Swap}\approx 0.706$, $\varphi_{J,\rm pl}^{\rm cSwap}\approx 0.709$, $\varphi_J^{\rm Swap}\approx 0.719$, and **$\varphi_J^{\rm cSwap}\approx 0.7202$** (currently the highest reported isotropic density for this distribution, exceeding our finite-time parent states at $0.7066$–$0.7107$). Does **not** report $Q_6^{\rm w}$, fractionation, coordination, moduli, shear jamming, or $N$-scaling.
4. **Hoy (2025), `arXiv:2506.16521`** (*Phys. Rev. E* 112, 045417, *"Ultrastable jammed sphere packings with a wide range of particle dispersities"*): Uses Lubachevsky–Stillinger growth with SWAP + transient degrees of freedom (TDOF) at $N=1000$, obtaining $\varphi_J\simeq 0.662$ (no swap) and $0.705$ (SWAP+TDOF) at $\Delta=0.23$; measures $Z_J$ using gap cutoff $C=10^{-3}$ and reports apparent hyperstaticity and $f_{\rm ratt}<0.01$.

*Open gap addressed:* None of the cited papers maps the quasistatic shear-jamming boundary $\gamma_j(\varphi_j)$ above Jin & Yoshino's $\varphi_{\rm IJ}=0.695$ across multiple system sizes ($N=250$–$2000$) and independent seeds with $\pm\gamma$ symmetry and $\Delta\gamma$-convergence checks, audits shear-jammed configurations across $N=500, 1000, 2000$ for overlap-free geometry, LP self-stress, exact Hessian/moduli, $Q_6^{\rm w}$, and fractionation, or contrasts the cutoff-dependent near-contact shell $Z_{\rm nr}(C)$ between `cSwap`-compressed isotropic states and physically sheared states.

---

## 4. Algorithms, Parent Preparation, and Rate / $N$-Scaling

- **`hs_fast.c` (`-O3 -march=native`):** 14-cell forward half-stencil hard-sphere engine supporting `MMC`, `Swap`, collective swap (`cSwap`), `ECMC`, and hybrid `algo=5` (`cSwap+MMC+ECMC`, probability $p$ of `cSwap`, `ecmc_max_ev = 2N` cap). Global-balance EOS validation at $N=500$ reproduces BMCSL pressures ($\varphi=0.50$: BMCSL $Z=11.6805$, `algo=5` $Z=11.869$; $\varphi=0.58$: BMCSL $Z=20.6618$, `algo=5` $Z=20.841$, crystal-free). `turbo_ls` compresses with bounded exact-gap box rescaling every sweep (`eff_rate = max(rate, 2e-5)` for $\varphi < 0.58$).
- **`aqs_jam.c`:** 3D harmonic soft-sphere FIRE 2.0 minimizer (`pv >= 0.0` fix, exact Lees–Edwards PBC accelerated with an exact Lees–Edwards Verlet pair list verified to match direct $O(N^2)$ forces to machine precision) for `eval_moduli`, `arc_bisect` (state-following $\varphi_{\rm IJ}$), `sj_scan`, and `sj_sweep` (quasistatic shear jamming with reverse-shear `rev_rmsd` check).
- **`swap_fire.c`:** Discrete pair-swap + FIRE elastic optimizer (zero TDOF); stalled at $0.703368$ from $0.703266$, confirming collective rank swaps (`cSwap`) dominate high-density sampling.
- **`verify_cert.py`:** Independent Python auditor checking exact $P(D)$ moments & KS test, $O(N^2)$ Lees–Edwards `min_gap` and $\varphi$, contact plateau $Z_{\rm nr}(C)$ / $f_{\rm ratt}(C)$ / fabric tensor $(F_{xz}, F_{\rm dev})$, HiGHS LP self-stress force balance, exact harmonic Hessian eigenvalues (`n_neg_nonrot`), affine/non-affine moduli $G=G_A-G_{NA}$ and $B=B_A-B_{NA}$, periodic Voronoi-area-weighted $Q_6^{\rm w}$, unweighted 12-NN $q_6$, Ten Wolde–Frenkel solid-like bond fraction $f_{\rm xtal}^{\rm TWF}$, $S(k)_{\max}$ ($|\mathbf{n}|\le 12$, computed for $\gamma=0$), and fractionation checks (`d_corr_contact`, `d_corr_12nn`, $2^3$/$3^3$ sub-box mean-$D$ permutation $z$-scores).

### Parent Compression Rate & System-Size Scaling (`tls5_*.csv`, `algo=5`)

| Run | $N$ | Rate $r$ | Sweeps | Final $\varphi$ | Final $\min\text{gap}$ | Final $\delta$ | Final $\langle\Delta r\rangle$ | Time (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `tls5_n250_r2e6_s251.csv` | 250 | $2\times 10^{-6}$ | 180k | 0.708043 | `0.0` | $1.61\times 10^{-4}$ | **0.000** | 157.3 |
| `tls5_n500_r1e5.csv` | 500 | $1\times 10^{-5}$ | 80k | 0.702866 | `0.0` | $3.10\times 10^{-3}$ | 1.563 | 57.7 |
| `tls5_n500_r2e6.csv` ($p=0.35$) | 500 | $2\times 10^{-6}$ | 350k | 0.707979 | `-1.1e-16` | $2.24\times 10^{-4}$ | 1.000 | 223.4 |
| `tls5_n500_r2e6_s302.csv` ($p=0.45$, `s2`) | 500 | $2\times 10^{-6}$ | 200k | 0.709320 | `-1.1e-16` | $3.11\times 10^{-4}$ | 1.004 | 157.8 |
| `tls5_n500_r2e6_s303.csv` ($p=0.45$, `s3`) | 500 | $2\times 10^{-6}$ | 200k | 0.706556 | `0.0` | $3.11\times 10^{-4}$ | 1.000 | 158.7 |
| `tls5_n500_slow.csv` (`s1`) | 500 | $4\times 10^{-7}$ | 500k | **0.710665** | `-1.1e-16` | $1.12\times 10^{-5}$ | **0.000** | 485.7 |
| `tls5_n1000_r2e6_s501.csv` | 1000 | $2\times 10^{-6}$ | 240k | 0.709802 | `0.0` | $4.32\times 10^{-4}$ | 1.019 | 367.2 |
| `tls5_n1000_slow.csv` | 1000 | $5\times 10^{-7}$ | 280k | **0.710546** | `+2.2e-16` | $3.00\times 10^{-4}$ | 1.016 | 463.5 |
| `tls5_n2000_r2e6_s601.csv` | 2000 | $2\times 10^{-6}$ | 200k | 0.709850 | `-2.2e-16` | $1.16\times 10^{-3}$ | 1.822 | 402.6 |
| `tls5_n2000_push.csv` | 2000 | $5\times 10^{-7}$ | +80k | **0.710485** | `+3.7e-11` | $5.80\times 10^{-4}$ | 1.255 | 295.7 |
| `tls5_n4000_r5e6_s701.csv` | 4000 | $5\times 10^{-6}$ | 45k | 0.662053 | `+2.2e-7` | $4.15\times 10^{-2}$ | 57.94 | 166.4 *(fluid, not jammed)* |

Across the 3 seeds at $N=500, r=2\times 10^{-6}$, the mean final density is $\varphi = 0.707952 \pm 0.000798$ (SD $=0.001382$). All saved parent certificates lie in the `cSwap` compression plateau around $\varphi \approx 0.707$–$0.711$ (consistent with Berthier et al.'s $\varphi_{J,\rm pl}^{\rm cSwap}\approx 0.709$, and below their $4\times 10^7$-sweep NPT density $0.7202$). Exact physical ARC jamming points $\varphi_J^0$ of the six saved isotropic parents under `aqs_jam arc_bisect` (`tol=1e-5`, `ftol=1e-12`) are $0.708137$ ($N=250$), $0.710668$ ($N=500$ s1), $0.709510$ ($N=500$ s2), $0.706733$ ($N=500$ s3), $0.710748$ ($N=1000$), and $0.710844$ ($N=2000$). Tiny `-1e-16` roundoff gaps were rescaled up by `finalize_certs.py` to strict $\min\text{gap}\ge 0$ (`target=1e-13`) in all saved certificates.

---

## 5. Audited Configuration Certificates (`certs/*.cfg`, `certs/*.json`)

| Certificate | $N$ | $\gamma$ | $\varphi$ | $\min\text{gap}$ | KS $p$ | $Q_6^{\rm w}$ | $f_{\rm xtal}^{\rm TWF}$ | $S(k)_{\max}$ | $z_2 / z_3$ | $F_{xz}(10^{-3})$ | LP($10^{-3}$) LB / imb. | Rigid eval $\Delta\varphi$: $Z_{\rm nr}$, $B$, $G$, $n_{\rm neg}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `cert_n250_iso` | 250 | 0.0 | 0.7080434138 | `0.0` | 1.0 | 0.3769 | 0.0 | 9.67 | $-0.71/+0.91$ | $+0.0094$ | 91.8% / $1.0\times 10^{-5}$ | $10^{-3}$: 6.432, 0.2639, 0.04308, 0 *(at $10^{-4}$: $G=-0.00127$)* |
| `cert_n500_iso` (`s1`) | 500 | 0.0 | 0.7106652229 | $+1.00\times 10^{-13}$ | 1.0 | 0.3758 | 0.0 | 13.11 | $+0.32/-0.01$ | $-0.0096$ *($-0.0164$ at $10^{-4}$)* | 87.0% / `0.0` *(LP $10^{-4}$: 91.2% / $5.8\times 10^{-5}$)* | $10^{-5}$: 5.9959, 0.1652, $4.85\times 10^{-4}$, 0; $10^{-4}$: 6.1055, 0.1967, 0.00528, 0; $10^{-3}$: 6.780, 0.3114, 0.05573, 0 |
| `cert_n500_iso_s2` | 500 | 0.0 | 0.7093201387 | $+9.99\times 10^{-14}$ | 1.0 | 0.3844 | 0.0 | 13.46 | $+0.49/-1.39$ | $+0.0068$ | 87.9% / $1.9\times 10^{-5}$ | $10^{-3}$: 6.584, 0.2882, 0.03740, 0 |
| `cert_n500_iso_s3` | 500 | 0.0 | 0.7065555872 | `0.0` | 1.0 | 0.3769 | 0.0 | 10.58 | $+1.67/-1.14$ | $+0.0016$ | 87.5% / $5.5\times 10^{-6}$ | $10^{-3}$: 6.640, 0.3014, 0.04438, 0 |
| `cert_n1000_iso` | 1000 | 0.0 | 0.7105455181 | $+2.22\times 10^{-16}$ | 1.0 | 0.3829 | 0.0 | 11.39 | $+0.40/+1.05$ | $+0.0013$ | 84.4% / $5.8\times 10^{-11}$ | $10^{-3}$: 6.836, 0.3249, 0.06569, 0 *(relaxes to 0 at $10^{-4}$)* |
| `cert_n2000_iso` | 2000 | 0.0 | 0.7104848919 | $+7.44\times 10^{-12}$ | 1.0 | 0.3801 | 0.0 | 4.32 | $-1.22/-0.90$ | $-0.0044$ | 84.8% / $4.1\times 10^{-6}$ | $10^{-3}$: 6.835, 0.3267, 0.06302, 0 *(relaxes to 0 at $10^{-4}$)* |
| `cert_n500_sj700` | 500 | 0.03520 | 0.6998290898 | $+1.00\times 10^{-13}$ | 1.0 | 0.3747 | 0.0 | *(n/a, $\gamma\ne 0$)* | $-0.30/+0.63$ | $-0.0682$ *($-0.0738$ at $10^{-4}$)* | 95.9% / `0.0` *(LP $10^{-4}$: 99.2% / `0.0`)* | $10^{-3}$: 6.169, 0.1935, 0.04385, 0 *($\sigma_{xz}=-1.083\times 10^{-4}$)* |
| `cert_n500_sj685` | 500 | 0.08289 | 0.6849912151 | $+9.99\times 10^{-14}$ | 1.0 | 0.3719 | 0.0 | *(n/a, $\gamma\ne 0$)* | $-0.06/+0.65$ | $-0.0782$ *($-0.0816$ at $10^{-5}$)* | 96.8% / $1.3\times 10^{-6}$ *(LP $10^{-5}$: 99.0% / $3.6\times 10^{-6}$)* | $10^{-3}$: 6.142, 0.1977, 0.03680, 0 *($\sigma_{xz}=-6.645\times 10^{-5}$)* |
| `cert_n1000_sj700` | 1000 | 0.03809 | 0.6999855677 | $+9.97\times 10^{-14}$ | 1.0 | 0.3830 | 0.0 | *(n/a, $\gamma\ne 0$)* | $+0.69/+0.90$ | $-0.0637$ *($-0.0683$ at $10^{-5}$)* | 92.2% / $1.3\times 10^{-5}$ *(LP $10^{-5}$: 94.6% / $1.5\times 10^{-5}$)* | $10^{-4}$: 6.053, 0.1751, 0.03319, 0 *($\sigma_{xz}=-8.50\times 10^{-6}$)*; $10^{-3}$: 6.203, 0.1916, 0.03792, 0 *($\sigma_{xz}=-1.084\times 10^{-4}$)* |
| `cert_n2000_sj700` | 2000 | 0.03434 | 0.6999982365 | $+9.95\times 10^{-14}$ | 1.0 | 0.3799 | 0.0 | *(n/a, $\gamma\ne 0$)* | $-1.33/-0.54$ | $-0.0698$ *($-0.0726$ at $10^{-5}$)* | 93.9% / $3.4\times 10^{-6}$ *(LP $10^{-5}$: 96.1% / $4.1\times 10^{-6}$)* | $10^{-3}$: 6.212, 0.1914, 0.04414, 0 *($\sigma_{xz}=-1.190\times 10^{-4}$)* |

Reference FCC calibration (`fcc_benchmark.json`, monodisperse $N=500$, $\varphi=0.740478$): $Q_6^{\rm w}=0.5745242597$, $q_6=0.5745242597$, $f_{\rm xtal}^{\rm TWF}=1.0$, $S(k)_{\max}=500.0$. Every certificate sits squarely in Jin & Yoshino's amorphous band ($Q_6^{\rm w}\in[0.368, 0.390]$), has $f_{\rm xtal}^{\rm TWF}=0.0$, weak local size-ratio repulsion (`d_corr_12nn` between $-0.134$ and $-0.165$, `d_corr_contact` between $-0.028$ and $-0.075$), zero global fractionation ($|z_2|, |z_3| \le 1.67$), and Hessian linear-solve residuals $\le 5.6\times 10^{-14}$. On `cert_n500_iso`, $G(\Delta\varphi)$ scales with effective exponent $1.030$ across $\Delta\varphi\in[10^{-5}, 10^{-3}]$ — reflecting the steep `cSwap` near-contact shell ($\Delta Z = 0.0041 \to 0.1136 \to 0.7880$, $G/\Delta Z = 0.119 \to 0.046 \to 0.071$) rather than contradicting asymptotic $\Delta\varphi^{1/2}$ scaling — whereas on shear-jammed `cert_n1000_sj700`, finite anisotropic prestress gives a nearly flat shear modulus $G = 0.03319 \to 0.03792$ across $\Delta\varphi \in [10^{-4}, 10^{-3}]$.

---

## 6. High-Density Shear-Jamming Boundary, Symmetry, Convergence, and Crystal Benchmarks

### Shear-Jamming Boundaries Across $N=250, 500$ (3 Seeds), $1000, 2000$ ($\pm\gamma$, $\Delta\gamma=\pm 0.005$, $f_{\rm tol}=10^{-12}$)

| Dataset | Range $\varphi$ ($n$) | Linear fit $|\gamma_j| = a + b\varphi_j$ | $|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j|$ | $\varphi_0^{\rm lin}$ | $R^2$ | RMSE | Mean $\pm\gamma$ asym. |
|---|---:|---|---:|---:|---:|---:|---:|
| $N=250$ ($+\gamma$, `sj_n250_slow.csv`) | $[0.675,0.705]$ (7) | $2.4562 - 3.4621\varphi_j$ | 0.2888 | 0.70947 | 0.9979 | 0.00158 | — |
| $N=250$ ($-\gamma$, `sj_n250_neg.csv`) | $[0.675,0.705]$ (7) | $2.3321 - 3.2868\varphi_j$ | 0.3042 | 0.70952 | 0.9999 | 0.00038 | — |
| **$N=250$ symmetrized** | $[0.675,0.705]$ (7) | $2.3941 - 3.3744\varphi_j$ | **0.2963** | 0.70949 | 0.9993 | 0.00088 | **5.56%** ($+\gamma > -\gamma$, 7/7) |
| $N=500$ s1 ($+\gamma$, `sj_n500_slow.csv`) | $[0.675,0.710]$ (8) | $2.3239 - 3.2693\varphi_j$ | 0.3059 | 0.71082 | 0.9988 | 0.00132 | — |
| $N=500$ s1 ($-\gamma$, `sj_n500_neg.csv`) | $[0.675,0.710]$ (8) | $2.5214 - 3.5472\varphi_j$ | 0.2819 | 0.71081 | 0.9965 | 0.00243 | — |
| **$N=500$ s1 symmetrized** | $[0.675,0.710]$ (8) | $2.4227 - 3.4083\varphi_j$ | **0.2934** *(0.3082 on $[0.685,0.710]$)* | 0.71081 | 0.9977 | 0.00187 | **9.53%** ($+\gamma < -\gamma$, 8/8) |
| $N=500$ s2 ($+\gamma$, `sj_n500_s2_pos.csv`) | $[0.675,0.705]$ (7) | $2.4845 - 3.4978\varphi_j$ | 0.2859 | 0.71030 | 0.9988 | 0.00122 | — |
| $N=500$ s2 ($-\gamma$, `sj_n500_s2_neg.csv`) | $[0.675,0.705]$ (7) | $2.4837 - 3.4989\varphi_j$ | 0.2858 | 0.70986 | 0.9979 | 0.00159 | — |
| **$N=500$ s2 symmetrized** | $[0.675,0.705]$ (7) | $2.4841 - 3.4983\varphi_j$ | **0.2859** *(0.3012 on $[0.685,0.705]$)* | 0.71008 | 0.9984 | 0.00139 | **2.98%** ($+\gamma > -\gamma$, 7/7) |
| $N=500$ s3 ($+\gamma$, `sj_n500_s3_pos.csv`) | $[0.675,0.705]$ (7) | $2.5260 - 3.5714\varphi_j$ | 0.2800 | 0.70728 | 0.9990 | 0.00115 | — |
| $N=500$ s3 ($-\gamma$, `sj_n500_s3_neg.csv`) | $[0.675,0.705]$ (7) | $2.4531 - 3.4687\varphi_j$ | 0.2883 | 0.70719 | 0.9998 | 0.00051 | — |
| **$N=500$ s3 symmetrized** | $[0.675,0.705]$ (7) | $2.4895 - 3.5201\varphi_j$ | **0.2841** *(0.2917 on $[0.685,0.705]$)* | 0.70724 | 0.9995 | 0.00081 | **4.84%** ($+\gamma > -\gamma$, 7/7) |
| $N=1000$ ($+\gamma$, `sj_n1000_slow.csv`) | $[0.675,0.710]$ (8) | $2.4653 - 3.4676\varphi_j$ | 0.2884 | 0.71096 | 0.9990 | 0.00124 | — |
| $N=1000$ ($-\gamma$, `sj_n1000_neg.csv`) | $[0.675,0.710]$ (8) | $2.5018 - 3.5201\varphi_j$ | 0.2841 | 0.71072 | 0.9971 | 0.00219 | — |
| **$N=1000$ symmetrized** | $[0.675,0.710]$ (8) | $2.4836 - 3.4939\varphi_j$ | **0.2862** *(0.2981 on $[0.685,0.710]$)* | 0.71084 | 0.9982 | 0.00170 | **1.42%** ($+\gamma \approx -\gamma$) |
| $N=2000$ ($+\gamma$, `sj_n2000_slow.csv`) | $[0.685,0.710]$ (6) | $2.2167 - 3.1170\varphi_j$ | 0.3208 | 0.71118 | 0.9996 | 0.00050 | — |
| $N=2000$ ($-\gamma$, `sj_n2000_neg.csv`) | $[0.685,0.710]$ (6) | $2.3601 - 3.3179\varphi_j$ | 0.3014 | 0.71135 | 0.9999 | 0.00035 | — |
| **$N=2000$ symmetrized** | $[0.685,0.710]$ (6) | $2.2884 - 3.2174\varphi_j$ | **0.3108** | 0.71126 | 0.9998 | 0.00041 | **8.40%** ($+\gamma < -\gamma$, 6/6) |
| $N=500$, $\varphi_{\rm eq}=0.643$ (`sj_n500_eq643.csv`) | $[0.660,0.674]$ (3) | $4.0097 - 5.8371\varphi_j$ | **0.1713** | 0.68693 | 0.9998 | 0.00048 | — |

On the common grid $\varphi \in [0.675, 0.705]$, the 3-seed $N=500$ ensemble (`s1`: $0.2901$, `s2`: $0.2859$, `s3`: $0.2841$) gives symmetrized dilatancy **$0.2867 \pm 0.0018$** (SE; SD $=0.0031$) and mean directional asymmetry $5.34\%$ (ranging $2.98\%$–$8.20\%$); over $[0.685, 0.705]$, the 3-seed mean is **$0.3007 \pm 0.0051$** (SE; SD $=0.0087$), with a mild monotonic steepening with parent density ($\varphi_J^0 = 0.7067 \to 0.7095 \to 0.7107$ gives $0.2917 \to 0.3012 \to 0.3092$). On the common high-density window $\varphi \in [0.685, 0.710]$, the symmetrized curves for $N=500$ (s1), $1000$, $2000$ collapse to $|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j| = 0.3082, 0.2981, 0.3108$ ($R^2 \ge 0.9997$) and $\varphi_0^{\rm lin} = 0.71133, 0.71127, 0.71126$. Across all six realizations, reverse-shear displacement `rev_rmsd` grows smoothly from $0.0041$ at $\varphi=0.710$ to $0.061$–$0.068$ at $\varphi=0.685$ and $0.080$–$0.124$ at $\varphi=0.675$, showing mild plastic non-reversibility that grows with $\gamma_j$ while preserving the linear boundary.

### Strain-Step Convergence (`dgamma_conv.csv`, `dgamma_conv_n1000.csv`, `btol = 5e-5`)

| Parent & $\varphi$ | $\Delta\gamma = 0.01$ | $\Delta\gamma = 0.005$ | $\Delta\gamma = 0.0025$ | $\Delta\gamma = 0.001$ | Relative spread |
|---|---:|---:|---:|---:|---:|
| `cert_n500_iso`, $\varphi = 0.700$ | 0.0350391 | 0.0350391 | 0.0350781 | 0.0350625 | **0.11%** |
| `cert_n500_iso`, $\varphi = 0.685$ | 0.0828906 | 0.0828906 | 0.0829297 | 0.0830000 | **0.13%** |
| `cert_n1000_iso`, $\varphi = 0.700$ | 0.0380859 | 0.0380859 | 0.0380859 | 0.0380625 | **0.06%** |

### Physical State-Following J-Line (`jline_n1000.csv`, $N=1000$, `arc_bisect`)
$(\varphi_{\rm eq},\varphi_{\rm IJ}) =$ $(0.600, 0.66517)$, $(0.643, 0.68342)$, $(0.655, 0.68908)$, $(0.670, 0.69441)$, $(0.685, 0.70090)$, $(0.700, 0.70679)$. Parents came from `rate=2e-6` compression rather than long NVT equilibration, explaining why $\varphi_{\rm eq}=0.643$ gives $0.6834$ vs. Jin & Yoshino's equilibrated $0.690$.

### Exact Crystal Benchmarks (`fcc_benchmark.json`, `fcc_rand_864.cfg`, $c=0.45$)
- Monodisperse FCC: $\varphi = 0.74048049$; 100-slice fractionated FCC (`max` per slice): $0.72851382$ ($\to 0.74048049$ as slices $\to\infty$); unrelaxed $D_{\max}$ FCC: $0.206830$.
- Octahedral/tetrahedral void ratios in FCC: $\sqrt{2}-1 = 0.41421$ and $0.22474$, both $< 0.45$.
- Binary crystals: NaCl ($\alpha=0.45$) $=0.749599$; $\mathrm{AlB}_2$ ($\alpha=0.53$) $=0.781670$, ($\alpha=0.577$) $=0.779205$; constructive fractionated $\mathrm{AlB}_2$+FCC mixture drawn from exact Jin–Yoshino $P(D)$: **$\varphi_{\rm mix}=0.7427527$** (`frac_large = 0.17`) $> 0.7404805$.
- Random-assigned unfractionated polydisperse FCC (`fcc_rand_864.cfg`, $N=864$, KS $p=1.0$, stored at the initial unrelaxed $\varphi=0.45$ FCC lattice state): compressed by `aqs_jam arc_bisect`, it jams at $\varphi_{\rm IJ} = 0.64706$ $[0.64703, 0.64709]$ (`max_iter=20000`, verified in `reproduce.sh`; $0.64745$ at `max_iter=60000`), strictly $< 0.655$ (MRJ).

Figures: [fig1_jamming_plane.png](figs/fig1_jamming_plane.png), [fig2_scaling_and_convergence.png](figs/fig2_scaling_and_convergence.png), [fig3_rigidity_and_order.png](figs/fig3_rigidity_and_order.png).

---

## 7. Weakest Steps and Limitations

1. **Parent density below Berthier et al. (2024):** Our audited isotropic parent packings ($\varphi = 0.7066$–$0.7107$, ARC $\varphi_J^0 = 0.7067$–$0.7108$) sit below Berthier et al.'s (2024) $4\times 10^7$-sweep NPT density ($0.7202$ at $N=1000$). Consequently, the shear-jamming boundary traced here applies to parent states at $\varphi_J^0 \approx 0.707$–$0.711$, not the ultimate upper boundary from $\varphi_J^0 \ge 0.720$ or $\varphi_{\rm GCP}$.
2. **Single realization at $N=250, 1000, 2000$:** While we now include a 3-seed ensemble at $N=500$ (`cert_n500_iso`, `s2`, `s3`) showing $1.1\%$ seed-to-seed spread in symmetrized dilatancy, $N=250, 1000$, and $2000$ still use one parent realization each (in both $+\gamma$ and $-\gamma$ directions); larger multi-realization ensembles at $N\ge 1000$ would directly test $N^{-1/2}$ scaling of the frozen $F_{xz}$ bias.
3. **Finite-mobility $N=1000/2000$ isotropic endpoints and incomplete $N=4000$ run:** `tls5_n4000_r5e6_s701.csv` reached only $\varphi=0.66205$ (fluid, $\langle\Delta r\rangle=57.9$), and `cert_n1000_iso`/`cert_n2000_iso` had $\langle\Delta r\rangle > 1$ when stopped (ARC $\varphi_J^0$ lies $2.0\times 10^{-4}$ and $3.6\times 10^{-4}$ above their saved densities), so they are audited rigid at $\Delta\varphi=10^{-3}$; similarly `cert_n500_sj685` and `cert_n2000_sj700` are audited rigid at $\Delta\varphi=10^{-3}$ (at $\Delta\varphi=10^{-4}$, `cert_n2000_sj700` reached the 60k FIRE iteration cap with residual $f_{\max}=2.0\times 10^{-7}$ and 4 soft modes), whereas `cert_n1000_sj700` is rigid at both $\Delta\varphi=10^{-4}$ and $10^{-3}$ and `cert_n500_iso` down to $\Delta\varphi=10^{-5}$.
4. **Non-equilibrated J-line parents and no theoretical upper bound:** `jline_n1000.csv` parents came from `rate=2e-6` compression rather than long NVT equilibration, and no fractionation-suppressing theoretical upper bound on amorphous $\varphi_{\rm GCP}$ is proved.

---

## 8. File Manifest and Reproduction Command

- **Code:** `hs_fast.c`, `aqs_jam.c`, `swap_fire.c`, `verify_cert.py`, `finalize_certs.py`, `fcc_benchmark.py`, `build_rand_fcc.py`, `analyze_summary.py`, `make_figures.py`, `reproduce.sh`
- **Certificates & benchmarks:** `certs/cert_{n250_iso,n500_iso,n500_iso_s2,n500_iso_s3,n1000_iso,n2000_iso,n500_sj700,n500_sj685,n1000_sj700,n2000_sj700}.{cfg,json}`, `fcc_rand_864.cfg`, `fcc_benchmark.json`, `summary.json`
- **Data:** `sj_n{250,500,1000,2000}_{slow,neg}.csv` and `sj_n500_{s2,s3}_{pos,neg}.csv` (12 high-density shear-jamming sweeps), `sj_n500_eq643.csv`, `dgamma_conv.csv`, `dgamma_conv_n1000.csv`, `dgamma_conv.txt`, `jline_n1000.csv`, `tls5_*.csv` (11 parent compression runs)
- **Figures:** `figs/fig1_jamming_plane.png`, `figs/fig2_scaling_and_convergence.png`, `figs/fig3_rigidity_and_order.png`

Exact self-contained verification command (single-threaded, ~6.5 min):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```

This compiles all three C engines (`-O3 -march=native`), verifies the FCC and $\mathrm{AlB}_2$+FCC crystal benchmarks against `fcc_benchmark.json`, audits `fcc_rand_864.cfg` (exact $P(D)$ KS test and `arc_bisect` $\varphi_{\rm IJ} < 0.655$), audits all ten saved configuration certificates with `hs_fast audit`, `aqs_jam eval_moduli`, and `verify_cert.py` (exact $P(D)$ KS test, $O(N^2)$ overlap-free geometry, LP self-stress, Hessian $n_{\rm neg}=0$, $B>0$, $G>0$, $Q_6^{\rm w}$, $f_{\rm xtal}^{\rm TWF}<0.02$, and fractionation $z$-scores, plus $\Delta\varphi=10^{-5}$ near-isostaticity on `cert_n500_iso`), and regenerates `summary.json` and all 3 figures.
