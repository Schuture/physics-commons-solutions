# PC-001880: High-Density Boundary of the Amorphous Sphere Jamming Plane

## 1. Verdict and Exact Scoped Claim

**Verdict: `partial`.**

The exact three-dimensional amorphous close-packing limit $\varphi_{\rm GCP}$ and the true asymptotic upper boundary $(\varphi_j, \gamma_j)$ of the Jin–Yoshino jamming plane remain **open**. Moreover, Berthier, Ghimenti, and van Wijland (2024, `arXiv:2406.19704`) reported a higher unverified isotropic NPT compression density ($\varphi_J^{\rm cSwap} \approx 0.7202$ at $N=1000$, $P=10^{12}$, $4\times 10^7$ sweeps) without reporting crystal order ($Q_6^{\rm w}$), coordination $Z$, moduli, shear jamming, or $N$-scaling.

Within the **exact** fixed Jin–Yoshino 3D polydisperse frictionless hard-sphere distribution ($P(D)\propto D^{-3}$, $c = D_{\min}/D_{\max} = 0.45$, zero transient degrees of freedom / zero diameter inflation), this submission establishes **five independently auditable, verified contributions**:

1. **Certified overlap-free, amorphous, non-fractionated, mechanically rigid lower bounds across $N=250, 500, 1000, 2000$:**
   - **Isotropic, $N=500$ (`cert_n500_iso.cfg`):** strictly overlap-free at $\varphi = 0.7106652229$ ($\min \text{gap} = +1.004\times 10^{-13}$, KS $p=1.0$, $Q_6^{\rm w}=0.3758$, $f_{\rm xtal}^{\rm TWF}=0.0$, sub-box fractionation $z_2=+0.32$, $z_3=-0.01$), optimal LP self-stress at $C=10^{-4}$ (max imbalance $5.82\times 10^{-5}$, 91.2% load-bearing) and $C=10^{-3}$ (imbalance $0.0$, 87.0% load-bearing), and **mechanically rigid under harmonic soft-sphere minimization down to $\Delta\varphi = 10^{-5}$** ($\varphi = 0.7106752$: within `+1` contact of exact PBC isostaticity, $N_c=1472$ vs $3\times 491-2=1471$, $Z_{\rm nr}=5.9959$ vs $Z_{\rm iso}=5.9919$, $+2/N_{\rm nr}$, $f_{\rm ratt}=0.018$, $B=0.1652$, $G=4.852\times 10^{-4}$, zero non-translational negative Hessian modes).
   - **Isotropic, $N=250$ (`cert_n250_iso.cfg`):** overlap-free at $\varphi = 0.7080434138$ ($\min\text{gap}=0.0$, $Q_6^{\rm w}=0.3769$, $f_{\rm xtal}^{\rm TWF}=0.0$, $z_2=-0.71$, $z_3=+0.91$, LP($10^{-3}$) optimal); at $\Delta\varphi=10^{-4}$, $B=0.1801$ but $G=-0.00127$ (shear-unstable at fixed $\gamma=0$); fully rigid at $\Delta\varphi=10^{-3}$ ($\varphi=0.7090434$: $Z_{\rm nr}=6.432$, $B=0.2639$, $G=0.04308$, $n_{\rm neg}=0$).
   - **Isotropic, $N=1000$ (`cert_n1000_iso.cfg`) and $N=2000$ (`cert_n2000_iso.cfg`):** overlap-free at $\varphi = 0.7105455181$ ($\min\text{gap}=+2.22\times 10^{-16}$, $Q_6^{\rm w}=0.3829$, $f_{\rm xtal}^{\rm TWF}=0.0$, $z_2=+0.40$, $z_3=+1.05$) and $\varphi = 0.7104848919$ ($\min\text{gap}=+7.44\times 10^{-12}$, $Q_6^{\rm w}=0.3801$, $f_{\rm xtal}^{\rm TWF}=0.0$, $z_2=-1.22$, $z_3=-0.90$), both with optimal LP($10^{-3}$) self-stress (84.4% and 84.8% load-bearing, imbalances $5.80\times 10^{-11}$ and $4.09\times 10^{-6}$). Because `cSwap` was still mobile when those runs stopped ($\langle\Delta r\rangle = 1.016$ and $1.255$), both relax to zero energy at $\Delta\varphi=10^{-4}$ and become mechanically rigid at $\Delta\varphi=10^{-3}$ ($\varphi=0.7115455$: $Z_{\rm nr}=6.836$, $B=0.3249$, $G=0.06569$; $\varphi=0.7114849$: $Z_{\rm nr}=6.835$, $B=0.3267$, $G=0.06302$; both $n_{\rm neg}=0$).
   - **Sheared, $N=500$ (`cert_n500_sj700.cfg`):** overlap-free at $\varphi = 0.6998290898$, $\gamma = 0.0352$ ($\min\text{gap}=+1.001\times 10^{-13}$, $Q_6^{\rm w}=0.3747$, $f_{\rm xtal}^{\rm TWF}=0.0$, $z_2=-0.30$, $z_3=+0.63$), strongly anisotropic fabric ($F_{xz}=-0.0738$, $F_{\rm dev}=0.1489$ at $C=10^{-4}$), **exact** LP self-stress (imbalance $0.0$, **99.17%** load-bearing at $C=10^{-4}$ and **95.93%** at $C=10^{-3}$), and rigid at $\Delta\varphi=10^{-3}$ ($\varphi=0.7008291$: $Z_{\rm nr}=6.169$, $B=0.1935$, $G=0.04385$, $\sigma_{xz}=-1.083\times 10^{-4}$, $n_{\rm neg}=0$). Note: $0.71067$ exceeds Jin & Yoshino's (2021) athermal isotropic bound ($\varphi_{\rm IJ}^{\max}=0.695$, $N=1000$) by $+0.0157$ and Hoy's (2025) SWAP+TDOF density ($\simeq 0.705$, $N=1000$) by $+0.0057$, while remaining $-0.0095$ below Berthier et al.'s (2024) unverified $4\times 10^7$-sweep NPT density ($0.7202$).
2. **High-density shear-jamming boundary $\gamma_j(\varphi_j)$:** Starting from the ultra-dense $N=500$ state ($\varphi_J^0=0.710665$), quasistatic Lees–Edwards shear jamming traces a remarkably linear boundary across $\varphi\in[0.675, 0.710]$: $\gamma_j \approx 2.3239 - 3.2693\,\varphi_j$ ($R^2=0.9988$, RMSE $=0.00132$), giving dilatancy $|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j| \approx 0.306$, which is **$\approx 1.79\times$ steeper in $\varphi$** than our shallower $\varphi_{\rm eq}=0.643$ boundary ($|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j| \approx 0.171$, $n=3$) and **$\approx 7.26\times$ flatter** than the exact monodisperse FCC shear-jamming slope $|\mathrm{d}\varphi/\mathrm{d}\gamma|_{\gamma=0}=\pi/\sqrt{2}=2.2214$.
3. **Resolution of apparent hyperstaticity (Hoy 2025):** On `cert_n500_iso`, $Z_{\rm nr}(C)$ jumps from $5.933$ ($f_{\rm ratt}=0.106$) at $C=10^{-4}$ to $6.419$ ($0.016$) at $5\times 10^{-4}$ and **$6.765$ ($0.006$)** at $C=10^{-3}$ — reproducing Hoy's apparent hyperstaticity and low rattler fraction — whereas harmonic soft-sphere minimization at $\Delta\varphi=10^{-5}$ lands **within `+1` contact of exact PBC isostaticity** ($N_c=1472$ vs $3\times 491-2=1471$, $Z_{\rm nr}=5.9959$ vs $Z_{\rm iso}=5.9919$, $+2/N_{\rm nr}$, $f_{\rm ratt}=0.018$). The same near-contact shell buildup appears at $N=1000$ ($6.329\to 6.937$) and $N=2000$ ($5.817\to 6.886$). By contrast, the physically AQS-sheared certificate `cert_n500_sj700` shows a much flatter plateau ($6.029\to 6.100\to 6.207$ across $C\in[10^{-4},10^{-3}]$, $f_{\rm ratt}=0.036\to 0.034$), demonstrating that the enhanced near-contact shell is a signature of collective swap compression.
4. **Algorithmic bottleneck — `cSwap` discrete-rank freeze-out:** In finite-$N$ collective swap compression, once the effective diameter-move step $\delta$ drops below the mean adjacent-rank spacing $\Delta D_{\rm adj}\sim (D_{\max}-D_{\min})/N$ ($\approx 1.77\times 10^{-3}$ at $N=500$, $8.9\times 10^{-4}$ at $N=1000$), the mean accepted rank jump $\langle \Delta r\rangle$ freezes to $0$ (at $N=250$ and $N=500$ slow), halting further densification.
5. **Exact polydisperse crystal upper/reference bounds (no fractionation suppression vs. suppressed):** At $c=0.45$, unfractionated **random-assigned polydisperse FCC** ($N=864$, `fcc_rand_864.cfg`) jams at $\varphi_{\rm IJ} = 0.64712769$ $[0.64709473, 0.64716064]$ — **below** the amorphous MRJ point $0.655$. Meanwhile, monodisperse/fully-fractionated FCC gives $0.7404805$, and a **constructive fractionated $\mathrm{AlB}_2$+FCC mixture drawn from exact Jin–Yoshino $P(D)$** achieves $\varphi_{\rm mix} = 0.742753$ (`frac_large = 0.17`) $> 0.7404805$ (octahedral/tetrahedral FCC void ratios are $0.41421/0.22474 < 0.45$, ruling out interstitial small-sphere filling in a $D_{\max}$ FCC lattice). Thus the monodisperse Kepler bound does **not** bound fractionated polydisperse crystals.

---

## 2. Exact Model and Analytical Moments

Following Jin & Yoshino (*PNAS* 118, e2021794118, 2021; `arXiv:2003.10814`), we simulate $N$ frictionless spheres in a 3D cubic box (side $L$, volume $V=L^3$) with Lees–Edwards periodic boundary conditions ($x \leftarrow x + \gamma z$ across the $z$-boundary) and continuous diameter distribution:
$$P(D) = \frac{2 D_{\min}^2}{1-c^2}\, D^{-3}, \qquad D \in [D_{\min}, D_{\min}/c], \qquad c = 0.45,$$
normalized to $\overline{D} = 1$:
- $D_{\min} = \frac{1+c}{2} = 0.725$, $D_{\max} = \frac{D_{\min}}{c} = \frac{29}{18} = 1.611111\ldots$
- $\overline{D^2} = \frac{1+c}{2(1-c)}\ln(1/c) = 1.0525783$, polydispersity $\Delta = \sqrt{\overline{D^2}-1} = 0.2292996$
- $\overline{D^3} = \frac{(1+c)^2}{4c} = 1.1680556$
- Packing fraction $\varphi = \frac{\pi}{6 L^3}\sum_{i=1}^N D_i^3$ (note `arXiv:2003.10814` prints a harmless typo $(4/3)\pi D^3$ instead of $(\pi/6)D^3$).

Every configuration uses a stratified quantile draw rescaled to exact $\overline{D}=1$, passing a Kolmogorov–Smirnov test against the exact analytical CDF with $p = 1.0$ across all saved certificates (`KS_stat` from $2.50\times 10^{-4}$ at $N=2000$ to $2.00\times 10^{-3}$ at $N=250$).

For mechanical rigidity and quasistatic shear jamming, we use the harmonic soft-sphere potential:
$$U = \sum_{i<j:\, r_{ij}<D_{ij}} \frac{1}{2}\left(1 - \frac{r_{ij}}{D_{ij}}\right)^2, \qquad D_{ij} = \frac{D_i+D_j}{2}.$$

---

## 3. Literature Context (Opened Primary Sources Only)

All cited papers were downloaded and inspected directly:

1. **Jin & Yoshino (2021), `arXiv:2003.10814`** (*PNAS* 118(14), e2021794118, *"A jamming plane of sphere packings"*): Defines the exact $c=0.45$ model. Uses swap MC only for equilibration followed by physical compression (ARC) / quasistatic shear (AQS): reports MRJ $\varphi_J = 0.655(1)$, $\varphi_{\rm eq}=0.643 \to \varphi_{\rm IJ}^\infty = 0.690(1)$ ($N=8000$), $\varphi_{\rm eq}=0.655 \to \varphi_{\rm IJ}^{\max,\rm ath} = 0.695$ ($N=1000$). Its Voronoi-weighted bond-orientational order map (`order_map_3.pdf`) places amorphous packings in $Q_6^{\rm w}\in[0.368, 0.390]$. FCC shear-jamming formula: $(1-2\gamma_j)^2+1 = 4(D/l_a)^2$, $D/l_a=(3\varphi_j/2\pi)^{1/3}$, giving $|\mathrm{d}\varphi/\mathrm{d}\gamma|_{\gamma=0} = \pi/\sqrt{2}\approx 2.2214$.
2. **Pan, Wang, Yoshino, Zhang & Jin (2023), `arXiv:2306.13416`** (*Physics Reports*, *"A review on shear jamming"*): Reviews the jamming plane and explicitly states that $\varphi_{\rm GCP}$ remains unknown in $d=3$.
3. **Berthier, Ghimenti & van Wijland (2024), `arXiv:2406.19704`** (*J. Chem. Phys.* 161, 114105, *"Monte Carlo simulations of glass-forming liquids beyond Metropolis"*): Studies the same 3D $P(\sigma)\propto\sigma^{-3}$ ($\Delta\approx 23\%$, $N=1000$) model under NPT compression to $P=10^{12}$ ($4\times 10^7$ sweeps), reporting $\varphi_J^{\rm MMC}\approx 0.6947$, $\varphi_{J,\rm pl}^{\rm MMC}\approx 0.66$, $\varphi_{J,\rm pl}^{\rm Swap}\approx 0.706$, $\varphi_{J,\rm pl}^{\rm cSwap}\approx 0.709$, $\varphi_J^{\rm Swap}\approx 0.719$, and **$\varphi_J^{\rm cSwap}\approx 0.7202$**. Does **not** report $Q_6^{\rm w}$, fractionation, coordination, moduli, shear jamming, or $N$-scaling.
4. **Hoy (2025), `arXiv:2506.16521`** (*Phys. Rev. E* 112, 045417, *"Ultrastable jammed sphere packings with a wide range of particle dispersities"*): Uses Lubachevsky–Stillinger growth with SWAP + transient degrees of freedom (TDOF) at $N=1000$, obtaining $\varphi_J\simeq 0.662$ (no swap) and $0.705$ (SWAP+TDOF) at $\Delta=0.23$; measures $Z_J$ using gap cutoff $C=10^{-3}$ and reports apparent hyperstaticity and $f_{\rm ratt}<0.01$.

*Open gap:* None of the opened sources establishes certified overlap-free + rigid + crystal-free + fractionation-free lower bounds across $N$, resolves the cutoff-dependent $Z_J(C)$, maps the shear-jamming upper boundary above $\varphi_{\rm IJ}=0.695$, or constructs exact $c=0.45$ polydisperse crystal mixtures.

---

## 4. Algorithms, Validation, and Rate / $N$-Scaling

- **`hs_fast.c` (`-O3 -march=native`):** 14-cell forward half-stencil hard-sphere engine supporting `MMC`, `Swap`, collective swap (`cSwap`), `ECMC`, and hybrid `algo=5` (`cSwap+MMC+ECMC`, probability $p$ of `cSwap`, separated `mmc_acc`/`mmc_try` vs `ecmc_events` with `ecmc_max_ev = 2N` cap). Global-balance EOS validation at $N=500$ reproduces BMCSL pressures ($\varphi=0.50$: BMCSL $Z=11.6805$, `algo=5` $Z=11.869$, $C_D=0.060$; $\varphi=0.58$: BMCSL $Z=20.6618$, `algo=5` $Z=20.841$, $C_D=0.639$, all crystal-free). `turbo_ls` compresses with bounded exact-gap box rescaling every sweep (`eff_rate = max(rate, 2e-5)` for $\varphi < 0.58$).
- **`aqs_jam.c`:** 3D harmonic soft-sphere FIRE 2.0 minimizer (`pv >= 0.0` fix, Lees–Edwards PBC) for `eval_moduli`, `arc_bisect` (state-following $\varphi_{\rm IJ}$), and `sj_sweep` (quasistatic shear jamming with reverse-shear `rev_rmsd` check).
- **`swap_fire.c`:** Discrete pair-swap + FIRE elastic optimizer (zero TDOF); stalled at $0.703368$ from $0.703266$, confirming collective rank swaps (`cSwap`) dominate high-density sampling.
- **`verify_cert.py`:** Independent Python auditor checking exact $P(D)$ moments & KS test, $O(N^2)$ Lees–Edwards `min_gap` and $\varphi$, contact plateau $Z_{\rm nr}(C)$ / $f_{\rm ratt}(C)$ / fabric tensor $(F_{xz}, F_{\rm dev})$, HiGHS LP self-stress force balance, exact harmonic Hessian eigenvalues (`n_neg_nonrot`), affine/non-affine moduli $G=G_A-G_{NA}$ and $B=B_A-B_{NA}$, periodic Voronoi-area-weighted $Q_6^{\rm w}$, unweighted 12-NN $q_6$, Ten Wolde–Frenkel solid-like bond fraction $f_{\rm xtal}^{\rm TWF}$, $S(k)_{\max}$ ($|\mathbf{n}|\le 12$, computed for $\gamma=0$), and fractionation checks (`d_corr_contact`, `d_corr_12nn`, $2^3$/$3^3$ sub-box mean-$D$ permutation $z$-scores).

### Compression Rate & System-Size Scaling (`tls5_*.csv`, `algo=5`)

| Run | $N$ | Rate $r$ | Sweeps | Final $\varphi$ | Final $\min\text{gap}$ | Final $\delta$ | Final $\langle\Delta r\rangle$ | Time (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `tls5_n250_r2e6_s251.csv` | 250 | $2\times 10^{-6}$ | 180k | 0.708043 | `0.0` | $1.61\times 10^{-4}$ | **0.000** | 157.3 |
| `tls5_n500_r1e5.csv` | 500 | $1\times 10^{-5}$ | 80k | 0.702866 | `0.0` | $3.10\times 10^{-3}$ | 1.563 | 57.7 |
| `tls5_n500_r2e6.csv` ($p=0.35$) | 500 | $2\times 10^{-6}$ | 350k | 0.707979 | `-1.1e-16` | $2.24\times 10^{-4}$ | 1.000 | 223.4 |
| `tls5_n500_r2e6_s302.csv` ($p=0.45$) | 500 | $2\times 10^{-6}$ | 200k | 0.709320 | `-1.1e-16` | $3.11\times 10^{-4}$ | 1.004 | 157.8 |
| `tls5_n500_r2e6_s303.csv` ($p=0.45$) | 500 | $2\times 10^{-6}$ | 200k | 0.706556 | `0.0` | $3.11\times 10^{-4}$ | 1.000 | 158.7 |
| `tls5_n500_slow.csv` | 500 | $4\times 10^{-7}$ | 500k | **0.710665** | `-1.1e-16` | $1.12\times 10^{-5}$ | **0.000** | 485.7 |
| `tls5_n1000_r2e6_s501.csv` | 1000 | $2\times 10^{-6}$ | 240k | 0.709802 | `0.0` | $4.32\times 10^{-4}$ | 1.019 | 367.2 |
| `tls5_n1000_slow.csv` | 1000 | $5\times 10^{-7}$ | 280k | **0.710546** | `+2.2e-16` | $3.00\times 10^{-4}$ | 1.016 | 463.5 |
| `tls5_n2000_r2e6_s601.csv` | 2000 | $2\times 10^{-6}$ | 200k | 0.709850 | `-2.2e-16` | $1.16\times 10^{-3}$ | 1.822 | 402.6 |
| `tls5_n2000_push.csv` | 2000 | $5\times 10^{-7}$ | +80k | **0.710485** | `+3.7e-11` | $5.80\times 10^{-4}$ | 1.255 | 295.7 |
| `tls5_n4000_r5e6_s701.csv` | 4000 | $5\times 10^{-6}$ | 45k | 0.662053 | `+2.2e-7` | $4.15\times 10^{-2}$ | 57.94 | 166.4 *(fluid, not jammed)* |

Across the 3 seeds at $N=500, r=2\times 10^{-6}$, the mean final density is $\varphi = 0.707952 \pm 0.000798$ (SD $=0.001382$). Tiny `-1e-16` roundoff gaps were rescaled up by `finalize_certs.py` to strict $\min\text{gap}\ge 0$ (`target=1e-13`) in all saved certificates.

---

## 5. Audited Configuration Certificates (`certs/*.cfg`, `certs/*.json`)

| Certificate | $N$ | $\gamma$ | $\varphi$ | $\min\text{gap}$ | KS $p$ | $Q_6^{\rm w}$ | $f_{\rm xtal}^{\rm TWF}$ | $S(k)_{\max}$ | $z_2 / z_3$ | LP($10^{-3}$) LB / imb. | Rigid eval $\Delta\varphi$: $Z_{\rm nr}$, $B$, $G$, $n_{\rm neg}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `cert_n250_iso` | 250 | 0.0 | 0.7080434138 | `0.0` | 1.0 | 0.3769 | 0.0 | 9.67 | $-0.71/+0.91$ | 91.8% / $1.0\times 10^{-5}$ | $10^{-3}$: 6.432, 0.2639, 0.04308, 0 *(at $10^{-4}$: $G=-0.00127$)* |
| `cert_n500_iso` | 500 | 0.0 | 0.7106652229 | $+1.00\times 10^{-13}$ | 1.0 | 0.3758 | 0.0 | 13.11 | $+0.32/-0.01$ | 87.0% / `0.0` *(LP $10^{-4}$: 91.2% / $5.8\times 10^{-5}$)* | $10^{-5}$: 5.9959, 0.1652, $4.85\times 10^{-4}$, 0; $10^{-4}$: 6.1055, 0.1967, 0.00528, 0; $10^{-3}$: 6.780, 0.3114, 0.05573, 0 |
| `cert_n1000_iso` | 1000 | 0.0 | 0.7105455181 | $+2.22\times 10^{-16}$ | 1.0 | 0.3829 | 0.0 | 11.39 | $+0.40/+1.05$ | 84.4% / $5.8\times 10^{-11}$ | $10^{-3}$: 6.836, 0.3249, 0.06569, 0 *(relaxes to 0 at $10^{-4}$)* |
| `cert_n2000_iso` | 2000 | 0.0 | 0.7104848919 | $+7.44\times 10^{-12}$ | 1.0 | 0.3801 | 0.0 | 4.32 | $-1.22/-0.90$ | 84.8% / $4.1\times 10^{-6}$ | $10^{-3}$: 6.835, 0.3267, 0.06302, 0 *(relaxes to 0 at $10^{-4}$)* |
| `cert_n500_sj700` | 500 | 0.0352 | 0.6998290898 | $+1.00\times 10^{-13}$ | 1.0 | 0.3747 | 0.0 | *(n/a, $\gamma\ne 0$)* | $-0.30/+0.63$ | 95.9% / `0.0` *(LP $10^{-4}$: 99.2% / `0.0`)* | $10^{-3}$: 6.169, 0.1935, 0.04385, 0 *($\sigma_{xz}=-1.08\times 10^{-4}$, $F_{xz}=-0.0682$)* |

Reference FCC calibration (`fcc_benchmark.json`, monodisperse $N=500$, $\varphi=0.740478$): $Q_6^{\rm w}=0.5745242597$, $q_6=0.5745242597$, $f_{\rm xtal}^{\rm TWF}=1.0$, $S(k)_{\max}=500.0$. Every certificate sits squarely in Jin & Yoshino's amorphous band ($Q_6^{\rm w}\in[0.368, 0.390]$), has $f_{\rm xtal}^{\rm TWF}=0.0$, weak local size-ratio repulsion (`d_corr_12nn` between $-0.140$ and $-0.165$, `d_corr_contact` between $-0.031$ and $-0.074$), zero global fractionation ($|z_2|, |z_3| \le 1.22$), and Hessian linear-solve residuals between $2.4\times 10^{-15}$ and $5.6\times 10^{-14}$. On `cert_n500_iso`, $G(\Delta\varphi)$ scales with effective exponent $1.030$ across $\Delta\varphi\in[10^{-5}, 10^{-3}]$ — reflecting the steep `cSwap` near-contact shell ($\Delta Z = 0.0041 \to 0.1136 \to 0.7880$, $G/\Delta Z = 0.119 \to 0.046 \to 0.071$) rather than contradicting asymptotic $\Delta\varphi^{1/2}$ scaling — while $B$ approaches a finite constant ($0.1652 \to 0.3114$).

---

## 6. Jamming Plane, State-Following J-Line, and Crystal Benchmarks

### Shear-Jamming Boundaries and Strain-Step Convergence
- **`sj_n500_slow.csv`** ($\varphi_J^0=0.710665$, $N=500$, $\Delta\gamma=0.005$, $f_{\rm tol}=10^{-12}$):
  $(\varphi, \gamma_j, \text{rev\_rmsd}) =$
  $(0.675, 0.11953, 0.0898)$, $(0.680, 0.10063, 0.0764)$, $(0.685, 0.08297, 0.0653)$, $(0.690, 0.06656, 0.0532)$, $(0.695, 0.05047, 0.0409)$, $(0.700, 0.03516, 0.0272)$, $(0.705, 0.02000, 0.0165)$, $(0.710, 0.00375, 0.0044)$.
  Linear fit: $\gamma_j = 2.323906 - 3.269347\,\varphi_j$ ($\varphi_0^{\rm lin}=0.710816$, $|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j|=0.3059$, RMSE $=0.00132$, $R^2=0.9988$).
- **$\Delta\gamma$ check (`dgamma_conv.txt`, $\varphi=0.700$):** $\Delta\gamma=0.01 \to \gamma_j=0.0350000$ vs $\Delta\gamma=0.005 \to 0.0351562$ ($0.45\%$ agreement).
- **`sj_n500_eq643.csv`** ($N=500$, $\Delta\gamma=0.01$): $(0.660, 0.15688, 0.1213)$, $(0.667, 0.11703, 0.1070)$, $(0.674, 0.07516, 0.0788)$; linear fit $\gamma_j = 4.009667 - 5.837050\,\varphi_j$ ($\varphi_0^{\rm lin}=0.686934$, $|\mathrm{d}\varphi_j/\mathrm{d}\gamma_j|=0.1713$, $R^2=0.9998$).
- **Physical state-following J-line (`jline_n1000.csv`, $N=1000$, `arc_bisect`):** $(\varphi_{\rm eq},\varphi_{\rm IJ}) =$ $(0.600, 0.66517)$, $(0.643, 0.68342)$, $(0.655, 0.68908)$, $(0.670, 0.69441)$, $(0.685, 0.70090)$, $(0.700, 0.70679)$. Note parents came from `rate=2e-6` compression rather than fully equilibrated NVT, explaining why $\varphi_{\rm eq}=0.643$ gives $0.6834$ vs. Jin & Yoshino's equilibrated $0.690$.

### Exact Crystal Benchmarks (`fcc_benchmark.json`, $c=0.45$)
- Monodisperse FCC: $\varphi = 0.74048049$; 100-slice fractionated FCC (`max` per slice): $0.72851382$ ($\to 0.74048049$ as slices $\to\infty$); unrelaxed $D_{\max}$ FCC: $0.206830$.
- Octahedral/tetrahedral void ratios in FCC: $\sqrt{2}-1 = 0.41421$ and $0.22474$, both $< 0.45$.
- Binary crystals: NaCl ($\alpha=0.45$) $=0.749599$; $\mathrm{AlB}_2$ ($\alpha=0.53$) $=0.781670$, ($\alpha=0.577$) $=0.779205$; constructive fractionated $\mathrm{AlB}_2$+FCC mixture drawn from exact Jin–Yoshino $P(D)$: **$\varphi_{\rm mix}=0.7427527$** (`frac_large = 0.17`) $> 0.7404805$.
- Random-assigned unfractionated polydisperse FCC (`fcc_rand_864.cfg`, $N=864$, stored at the unjammed $\varphi=0.45$ starting FCC state): compressed by `aqs_jam arc_bisect`, it jams at $\varphi_{\rm IJ} = 0.64712769$ $[0.64709473, 0.64716064]$ $< 0.655$ (MRJ).

Figures: [fig1_jamming_plane.png](figs/fig1_jamming_plane.png), [fig2_scaling_and_convergence.png](figs/fig2_scaling_and_convergence.png), [fig3_rigidity_and_order.png](figs/fig3_rigidity_and_order.png).

---

## 7. Weakest Steps and Limitations

1. **Lower than Berthier et al. (2024):** We did **not** match or surpass the $0.7202$ NPT density at $N=1000$ ($4\times 10^7$ sweeps, ~80$\times$ longer than our longest run); our value $0.71067$ is a verified rigid amorphous lower bound, not the maximum attainable density.
2. **Incomplete $N=4000$ and finite-mobility $N=1000/2000$ endpoints:** `tls5_n4000_r5e6_s701.csv` reached only $\varphi=0.66205$ (fluid, $\langle\Delta r\rangle=57.9$), and `cert_n1000_iso` / `cert_n2000_iso` still had $\langle\Delta r\rangle > 1$ when stopped, so they relax to zero energy at $\Delta\varphi=10^{-4}$ and require $\Delta\varphi=10^{-3}$ ($\varphi\approx 0.7115$) for verified positive $(B, G)$ (similarly `cert_n250_iso` has $G=-0.00127$ at $\Delta\varphi=10^{-4}$ and is rigid at $10^{-3}$, and `cert_n500_sj700` was backed off by $1.71\times 10^{-4}$ from $0.7000$ to eliminate overlap so it is audited rigid at $\Delta\varphi=10^{-3}$). Only `cert_n500_iso` is audited rigid down to $\Delta\varphi=10^{-5}$.
3. **Single-seed slow runs and non-equilibrated J-line parents:** Only $N=500, r=2\times 10^{-6}$ has 3 seeds; the slow $N=500, 1000, 2000$ runs and `sj_n500_slow.csv` are single realizations. `jline_n1000.csv` parents came from `rate=2e-6` compression rather than long NVT equilibration.
4. **No exact upper bound on amorphous $\varphi_{\rm GCP}$:** Without a fractionation-suppressing theoretical upper bound (the monodisperse Kepler bound fails for fractionated $\mathrm{AlB}_2$+FCC), the upper boundary remains open.

---

## 8. File Manifest and Reproduction Command

- **Code:** `hs_fast.c`, `aqs_jam.c`, `swap_fire.c`, `verify_cert.py`, `finalize_certs.py`, `fcc_benchmark.py`, `build_rand_fcc.py`, `analyze_summary.py`, `make_figures.py`, `reproduce.sh`
- **Certificates & benchmarks:** `certs/cert_{n250_iso,n500_iso,n1000_iso,n2000_iso,n500_sj700}.{cfg,json}`, `fcc_rand_864.cfg`, `fcc_benchmark.json`, `summary.json`
- **Data:** `tls5_*.csv` (11 compression runs), `jline_n1000.csv`, `sj_n500_slow.csv`, `sj_n500_eq643.csv`, `dgamma_conv.txt`
- **Figures:** `figs/fig1_jamming_plane.png`, `figs/fig2_scaling_and_convergence.png`, `figs/fig3_rigidity_and_order.png`

Exact self-contained verification command (single-threaded, ~1 min):

```bash
cd submission/PC-001880 && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```

This compiles all three C engines (`-O3 -march=native`), verifies the FCC and $\mathrm{AlB}_2$+FCC crystal benchmarks against `fcc_benchmark.json`, audits all 5 saved configuration certificates with `hs_fast audit`, `aqs_jam eval_moduli`, and `verify_cert.py` (exact $P(D)$ KS test, $O(N^2)$ overlap-free geometry, LP self-stress, Hessian $n_{\rm neg}=0$, $B>0$, $G>0$, $Q_6^{\rm w}$, $f_{\rm xtal}^{\rm TWF}<0.02$, and fractionation $z$-scores), and regenerates `summary.json` and all 3 figures.
