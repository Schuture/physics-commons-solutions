# PC-007010: Field-Level Fisher Information on Primordial Non-Gaussianity in Deeply Nonlinear Structure

## Summary

This study provides a **partial computational result** on the open question in PC-007010 (*"Which computational method gives $R$ with a controlled error?"*) for a local quadratic bias forward model with constant-variance Gaussian white noise on small periodic grids, and quantifies the full marginalized ratio
$$R(k_{\max}) \equiv \frac{\sigma(f_{\rm NL};\, P+B)}{\sigma(f_{\rm NL};\, \text{full map})}$$
and its order-by-order closure by higher connected correlators ($P+B+T$, $+T_{\rm exch}$, $+5\text{pt}$, $+6\text{pt}$) and composite-operator correlators (`OC_2nd_LO` through `OC_4th_full`, following arXiv:2606.18227) in the deeply nonlinear quadratic regime where $\eta \equiv \sqrt{\mathrm{Var}(b_2(\delta^2-\langle\delta^2\rangle))/\mathrm{Var}(b_1\delta)} = \sqrt{2}\,|b_2|\sigma_\delta/|b_1| \ge 1$. Throughout, field-level and summary-statistic errors use the **exact same Fourier modes** ($0 < |\mathbf{k}| \le k_{\max}$) and are **marginalized over the exact same nuisance parameters** $(b_1, b_2, \sigma_\varepsilon)$ at $f_{\rm NL}^{\rm fid} = 0$, evaluated for both **local** ($f_{\rm NL}^{\rm loc}$) and **equilateral** ($f_{\rm NL}^{\rm eq}$) primordial bispectrum templates. Because error control is established empirically on small grids (1D $N=8, 16$ and 3D $3^3=27, 4^3=64$ against independent ground truths) rather than by a proven analytic bound at arbitrary $N$, and because non-local gravitational/N-body forward models and large survey volumes are not solved here, the open computational question remains open in general.

### Main findings

1. **Empirically validated computational method on small local-quadratic grids (partial result on `still_open`).**
   In the deeply nonlinear regime $\eta \ge 1$, the local quadratic map $\delta_g(x) = b_1\delta(x) + b_2(\delta^2(x)-\langle\delta^2\rangle)+\varepsilon(x)$ is 2-to-1 at every real-space cell, creating up to $2^{N}$ posterior basins separated by barriers growing as $\sigma_\varepsilon^{-2}$. We show quantitatively that:
   - **Single-branch saddle-point / perturbative inversion** (arXiv:2603.22415 App. A; arXiv:2606.18227 Eqs. 12–16) misses a growing fraction $f_{\rm neg}$ of true cells on the negative-slope branch ($b_1+2b_2\delta<0$: $f_{\rm neg}=24.0\%$ at $\eta=1.0$, $36.3\%$ at $\eta=2.0$) and produces complex discriminants for $15.7\%$ (at $\eta=1.0$, $\mathrm{SNR}=5$) to $24.6\%$ ($\eta=2.0$, $\mathrm{SNR}=2$) of noisy pixels.
   - **Connected-correlator FLP expansion** (arXiv:2604.25385 Eqs. 43–47) loses positive definiteness at $O(V_I)$ when $K_{\rm PS} = W_4/(2W_2^2) > 1$. In Model 0 at $\mathrm{SNR}=5$, $K_{\rm PS}=2.00$ ($\eta=0.50$), $4.16$ ($\eta=1.00$), and $5.33$ ($\eta=2.00$), giving $1 - K_{\rm PS} = -1.00, -3.16, -4.33 < 0$; on 1D colored $\Lambda$CDM ($N=16$, $\mathrm{SNR}=5$), pixel-level $K_{\rm PS}=1.79$ ($\eta=0.50$), $3.73$ ($\eta=1.00$), and $4.69$ ($\eta=2.00$).
   - **Naive prior importance sampling** collapses exponentially with grid size $N$ ($\mathrm{ESS}=2.46\to 1.09\to 1.00\to 1.00$ and $\Delta\ln Z = -1.24\to -39.39\to -140.25\to -574.99$ nats for $N=8,16,32,64$ at $\eta=1.0, \mathrm{SNR}=5$).
   - **Laplace MAP and single-mode Student-$t$ Laplace-IS** fail silently: at $N=8, \eta=1.5, \mathrm{SNR}=15$, Laplace-IS reports a seemingly healthy median $\mathrm{ESS}=648.6/2048$ (32%) yet misses $-4.47$ nats of posterior evidence (an $87\times$ missing-mass error) and yields normalized Fisher Frobenius error $\mathrm{Fro}=483.2$ against independent multi-mode ground truth. Across $N=8\to 64$ ($\eta=1.0, \mathrm{SNR}=5$), its missing-mass bias grows as $-0.66\to -3.12\to -4.40\to -13.36$ nats.
   - **Standard HMC without branch flips** (MAP-initialized) traps in local sign basins, yielding $\mathrm{Fro}=4.35$ ($N=8, \eta=1, \mathrm{SNR}=5$), $88.3$ ($N=8, \eta=1.5, \mathrm{SNR}=15$), $6.34$ ($N=16, \eta=1, \mathrm{SNR}=5$), and $356.2$ ($N=16, \eta=1.5, \mathrm{SNR}=10$) with $11\text{--}36\%$ error on $\sigma(f_{\rm NL})$.
   - **Branch-Flip Adaptive Tempered SMC (`BF-SMC`) with approximate-symmetry involution proposals $T_S$ + exact Edgeworth prior score + exact Stein zero-variance control variate (ZV-CV) + independent-split U-statistic:**
     1. The zero-mean-preserving, Jacobian-1 affine involution $T_S$ (single-cell $|S|=1$ and correlated-pair $|S|=2$ moves) serves as an **approximate-symmetry proposal**: it reflects the local quadratic parabola exactly on $u \in S$ while shifting every unflipped cell $j \notin S$ by $O(1/N)$ to preserve $\sum_x \delta_x = 0$, inducing a nonzero full-map log-likelihood change $\Delta\ln\mathcal{L} = O(1/(N\sigma_\varepsilon^2))$ (median noiseless $\Delta\ln\mathcal{L} = -4.34, -2.41, -1.29, -0.58$ at $N=8,16,32,64$ for $b_1=b_2=1, \mathrm{SNR}=5$) that is accounted for exactly in the Metropolis-Hastings acceptance step, achieving $28\text{--}44\%$ flip acceptance across 1D and 3D runs.
     2. Replacing the naive reparameterization $f_{\rm NL}$ score ($O(\sigma_\varepsilon^{-2})$ variance) with the exact Edgeworth prior score $h_{\rm prior}(\delta)=O(1)$ and applying an exact damped Gauss-Newton Stein ZV-CV on the zero-mean subspace $P_0$ for $(b_1, b_2, \sigma_\varepsilon)$ slashes within-sky conditional score variance in Model 0 ($\eta=1.0, \mathrm{SNR}=15$) by **$1096\times$** for $f_{\rm NL}$, **$30\times$** for $b_1$, **$52\times$** for $b_2$, and **$18\times$** for $\sigma_\varepsilon$ (from `Vw/F=[548.04, 12.59, 46.89, 7.98]` to `[0.50, 0.42, 0.91, 0.44]`), with zero bias (exact $P_0$ divergence verified to $\le 9.6\times 10^{-11}$).
     3. Running two independent particle clouds per sky yields the unbiased split estimator $\hat{F} = \frac{1}{R}\sum_r \frac{1}{2}(\hat{s}_A\hat{s}_B^T + \hat{s}_B\hat{s}_A^T)$ with separated sky-sampling SE ($6.1\text{--}17.3\%$ in 1D, $8.3\text{--}28.2\%$ in 3D) and SMC-only SE ($0.1\text{--}1.9\%$ across Experiment 3).
     4. **Independent coupled-field validation (zero reliance on SMC or $T_S$ flips):** On 1D colored $\Lambda$CDM at $N=8$ ($\eta=1.0, \mathrm{SNR}=5$ and $\eta=1.5, \mathrm{SNR}=15$), `BF-SMC` ($M=512$) agrees with **exhaustive $2^8$-branch multi-mode Student-$t$ importance sampling (`MM-IS`)** (median $K=41\text{--}56$ modes, median $\mathrm{ESS}=2505\text{--}2800/16384$, split $\ln Z$ RMSE $0.027\text{--}0.038$ nats, MC SE $0.5\text{--}1.4\%$) to **1.7–4.0%** in $\sigma(f_{\rm NL})$ ($\mathrm{Fro}=0.071\text{--}0.569$, $\Delta\ln Z = -0.008\text{ to }+0.011$ nats), tightening to **0.1–2.0%** ($\mathrm{Fro}=0.064\text{--}0.299$) at $M=1536$, and is independently triangulated by flip-free Parallel Tempering HMC (`PT-HMC`, agreeing with `MM-IS` to **1.5–3.1%**). At $N=16$ ($\eta=1.0, \mathrm{SNR}=5$ and $\eta=1.5, \mathrm{SNR}=10$), `BF-SMC` ($M=512$) agrees with **4-chain flip-free `PT-HMC`** (exact prior refreshes at $\beta=0$, swap acc $0.72\text{--}0.75$, MC SE $2.3\text{--}3.0\%$) to **2.2–5.1%** in $\sigma(f_{\rm NL})$ ($\mathrm{Fro}=0.109\text{--}0.302$, $\Delta\ln Z = -0.067\text{ to }-0.003$ nats) at $8.5\text{--}9.4\times$ lower wall time (`BF-SMC` $M=1536$: **4.8–5.5%**, $\mathrm{Fro}=0.071\text{--}0.193$). In **3D**, 4-chain flip-free `PT-HMC` independently validates `BF-SMC` on both **$3^3=27$** ($\eta=1.0, \mathrm{SNR}=5, R=40$, swap acc $0.691$: $\mathrm{Fro}=0.120/0.122$, $\sigma/\sigma_{\rm ref}=1.017/1.021$, $\Delta\ln Z=-0.126$ nats at $M=384$; $\mathrm{Fro}=0.096/0.094$, $\sigma/\sigma_{\rm ref}=1.102/1.106$ at $M=1024$) and **$4^3=64$** ($\eta=1.0, \mathrm{SNR}=5, R=25$, swap acc $0.661$, $\ln Z$ split RMSE $0.275$ nats: $\mathrm{Fro}=0.297/0.269$, $\sigma/\sigma_{\rm ref}=0.898/0.919$, $\Delta\ln Z=-0.129$ nats at $M=384$; $\mathrm{Fro}=0.262/0.219$, $\sigma/\sigma_{\rm ref}=0.902/0.931$ at $M=1024$, vs `std_hmc` $\mathrm{Fro}=13.0$, `laplace_is` $\mathrm{Fro}=115$, $\Delta\ln Z=-12.47$ nats, `prior_is` $\mathrm{Fro}=6871$, $\Delta\ln Z=-482.3$ nats). On exact Model 0 ($N=8, R=1000\text{--}2000, M=1024$, fixed-step HMC), paired `BF-SMC` matches exact quadrature on the same skies to `paired_Fro = 0.0024–0.0052` and `F_ff/F_ff_paired = 0.998–1.004`, giving finite marginalized $\sigma_{\rm split}$ on all four cases (`0.386` vs `0.389`, `1.409` vs `1.518`, `1.166` vs `1.139`, and `4.025` vs `3.706` at $\eta=1.5, \mathrm{SNR}=10$ despite exact $\mathrm{cond}(F)=5.18\times 10^5$, $R^2=0.9952$). On larger grids (1D $N=32, 64$ and 3D $5^3=125$), where independent ground truths are not run, error control rests on internal split diagnostics ($\ln Z$ split RMSE $0.28\text{--}0.54$ nats).

2. **Exact benchmark (Model 0, independent cells, 60-digit moment Fisher, $10^{-15}$ quadrature precision).**
   - In the deeply nonlinear regime $\eta = 1.0$, $\sigma(f_{\rm NL}; c_2,\dots,c_M)/\sigma_{\rm FL}$ falls slowly with correlator order $M$:
     - At $\mathrm{SNR}=5$: $M=5\to 3.47$, $M=6\to 2.24$, $M=8\to 1.53$, $M=10\to 1.28$, $M=12\to 1.16$, $M=14\to 1.10$.
     - At $\mathrm{SNR}=20$: $M=5\to 4.00$, $M=6\to 2.58$, $M=8\to 1.75$, $M=10\to 1.46$, $M=12\to 1.32$, $M=14\to 1.24$.
     - Even at $\mathrm{SNR}=50$, a **14-point** connected correlator still loses $26.3\%$ ($\eta=1.0$, $R_{14}=1.263$) and $50.1\%$ ($\eta=0.5$, $R_{14}=1.501$) relative to the full map.
   - **Fold-caustic mechanism:** As $\sigma_\varepsilon \to 0$ at $\eta=1.0$, $F_{ff}$ saturates to a finite constant ($4.0318\to 4.0365\to 4.0378$ at $\mathrm{SNR}=50,100,200$) while $F_{b_1b_1}, F_{b_2b_2}, F_{\sigma_\varepsilon\sigma_\varepsilon}$ diverge strictly as $\sigma_\varepsilon^{-3/2}$ ($2.829\approx 2^{3/2}$ per SNR doubling), because the fold location $y_v(b_1,b_2)=-b_1^2/(4b_2)-b_2s^2$ pins down $(b_1,b_2)$ and its smoothing width pins down $\sigma_\varepsilon$, while smooth polynomial moments saturate at a finite noiseless limit.

3. **1D colored $\Lambda$CDM ($P_L(k)$, local & equilateral $f_{\rm NL}$, marginalized over $b_1,b_2,\sigma_\varepsilon$, exact $k$-shells and explicit $N_{\rm bin}$ convergence).**
   All correlator Fishers are computed via 5-block antithetic common-random-numbers (CRN) pathwise derivatives for all 4 parameters ($150\text{k}\text{--}200\text{k}$ covariance draws, $80\text{k}\text{--}100\text{k}$ antithetic derivative evaluations in main 1D scans), providing unbiased U-statistic Fishers and leave-one-block-out jackknife MC SEs on every $R$ (quoted below as $R \pm \mathrm{SE}_{\rm corr}\,(\mathrm{SE}_{\rm tot})$, where $\mathrm{SE}_{\rm tot}$ combines correlator MC SE and field-level sky+SMC SE in quadrature; `†` flags correlator-side instability: relative MC SE $>10\%$ or $\mathrm{cond}>10^6$). Unless noted otherwise, all 1D ratios use **exact $k$-shells** ($N_{\rm bin}=4, 8, 16, 32$ for $N=8, 16, 32, 64$); where exact-shell higher $n$-point tuples are intractable ($N=64$ `P+B+T` and `5pt`, $N=32$ `5pt`), we report explicit $N_{\rm bin}$-convergence scans (Sec. 5.4).
   - In the Gaussian limit ($\eta=0, N=16, \mathrm{SNR}=5$, exact 8 shells), `P+B` recovers the exact analytical linear-Gaussian bound ($\sigma_{\rm PB}/\sigma_{\rm exact}=1.0004$ loc / $1.0041$ eq; $R_{\rm PB}=0.98\pm 0.01\,(0.08)$ loc / $1.10\pm 0.01\,(0.17)$ eq vs 250-sky `BF-SMC`, eliminating the $8\text{--}13\%$ binning loss at 4 bins).
   - Across the physical $R(k_{\max})$ scan ($b_1=b_2=1, \sigma_\varepsilon=0.5$, $z=0$ $\Lambda$CDM, $N=16$, exact 8 shells):
     - $k_{\max}=0.10\,h/\mathrm{Mpc}$ ($\eta=0.55$): `P+B` $=2.00\pm 0.06$ (loc) / $1.82\pm 0.04$ (eq); `P+B+T` $=1.00\pm 0.06$ / $0.99\pm 0.05$ (trispectrum closes the gap).
     - $k_{\max}=0.20\,h/\mathrm{Mpc}$ ($\eta=1.00$): `P+B` $=3.13\pm 0.10$ / $3.10\pm 0.12$; `P+B+T` $=1.48\pm 0.08$ / $1.48\pm 0.08$; `5pt` $=1.09\pm 0.01$ / $1.10\pm 0.01$.
     - $k_{\max}=0.50\,h/\mathrm{Mpc}$ ($\eta=1.83$): `P+B` $=7.02\pm 0.26\,(1.23)$ / $5.82\pm 0.15\,(1.02)$; `P+B+T` $=2.12\pm 0.10\,(0.38)$ / $2.15\pm 0.11\,(0.39)$; `5pt` $=1.62\pm 0.07\,(0.28)$ / $1.63\pm 0.07\,(0.29)$; `OC_3rd_full` $=1.51\pm 0.12\,(0.29)$ / $1.51\pm 0.12\,(0.29)$; `OC_4th_full` $=1.31\pm 0.05\,(0.23)^\dagger$ / $1.31\pm 0.05\,(0.23)^\dagger$ (exact-8-shell `6pt` [$D=1180$] in the bin scan is noisy/ill-conditioned: $1.18\pm 0.27^\dagger$ / $1.17\pm 0.27^\dagger$).
   - Across grid size $N=8\to 16\to 32\to 64$ ($\eta=1.0, \mathrm{SNR}=5, k_{\max}=0.40$, exact $k$-shells):
     - At **$N=64$ (exact 32 shells)**: `P+B` drops from $5.39/4.41$ (4 bins) to **$3.82\pm 0.07\,(0.50)$ loc / $3.49\pm 0.04\,(0.40)$ eq** ($D=373$; independent bin-scan seed gives $3.72\pm 0.07$ / $3.41\pm 0.04$, already converged by $N_{\rm bin}=16$: $3.80/3.41$), and `OC_3rd_full` ($D=192$) drops from $1.71/1.72$ to **$1.56\pm 0.07\,(0.22)^\dagger$ / $1.49\pm 0.05\,(0.18)^\dagger$** (bin-scan seed $1.58\pm 0.07$ / $1.50\pm 0.05$). Higher direct $n$-point correlators on $N=64$ also decrease moderately with finer binning: `P+B+T` moves from $2.62\pm 0.06$ / $2.52\pm 0.06$ (4 bins) to **$2.32\pm 0.05\,(0.30)$ / $2.23\pm 0.04\,(0.26)$** at $N_{\rm bin}=16$ ($D=2023$), and `5pt` moves from $2.06\pm 0.04$ / $2.00\pm 0.03$ (4 bins) to **$1.88\pm 0.07\,(0.25)$ / $1.87\pm 0.06\,(0.22)$** at $N_{\rm bin}=8$ ($D=1053$).
     - At **$N=32$ (exact 16 shells)**: `P+B` $=4.83\pm 0.09\,(0.36)$ / $4.28\pm 0.05\,(0.31)$ (down from 4-bin $5.65/4.81$), `P+B+T` $=2.32\pm 0.10\,(0.20)$ / $2.28\pm 0.10\,(0.19)$ ($D=860$, exact 16 shells; bin-scan seed $2.14\pm 0.07$ / $2.12\pm 0.07$), and `5pt` at $N_{\rm bin}=8$ $=1.59\pm 0.03\,(0.12)$ / $1.59\pm 0.03\,(0.12)$.
     - Across three independent replicates at $N=16, k_{\max}=0.40, \eta=1, \mathrm{SNR}=5$ (700 total skies, exact 8 shells), $\sigma(P+B)$ agrees to $3.4\text{--}6.7\%$ SD, $\sigma(P+B+T)$ to $4.2\text{--}4.8\%$ SD, and $\sigma(5\text{pt})$ to $0.1\text{--}0.6\%$ SD, yielding pooled exact-8-shell ratios `P+B` $=10.32\pm 0.55\,(0.76)$ / $8.44\pm 0.53\,(0.68)$, `P+B+T` $=2.43\pm 0.10\,(0.16)$ / $2.37\pm 0.10\,(0.16)$, and `5pt` $=1.60\pm 0.02\,(0.09)$ / $1.59\pm 0.02\,(0.08)$.
   - **Anti-aliased sharp-$k$ filtering** ($N=16, \eta=1.0, \mathrm{SNR}=5$, exact 8 shells) smears the caustic, cutting $K_{\rm PS}$ from $3.73$ to $2.06$ and exact-shell `P+B` from pooled $10.32/8.44$ to $2.20\pm 0.04\,(0.35)$ / $2.03\pm 0.05\,(0.30)$, while preserving the higher-order gap: `P+B+T` $=1.71\pm 0.03\,(0.27)$ / $1.61\pm 0.03\,(0.24)$, `5pt` $=1.41\pm 0.02\,(0.22)$ / $1.35\pm 0.02\,(0.20)$, `OC_3rd_full` $=1.70\pm 0.06\,(0.27)$ / $1.58\pm 0.05\,(0.24)$.

4. **3D cubic colored $\Lambda$CDM ($3^3, 4^3, 5^3$) and physics extensions (exact spherical $k$-shells and 5-block CRN MC SEs).**
   All 3D runs use **exact spherical $k$-shells** ($3$ shells on $3^3$, $9$ shells on $4^3$ and $5^3$, each a unique cubic-symmetry orbit, so `P+B` has zero binning loss; $150\text{k}$ Cov + $80\text{k}$ antithetic CRN derivs):
   - At $4^3$ ($L=36\,h^{-1}\mathrm{Mpc}$, $k_{\max}=0.605\,h/\mathrm{Mpc}$, $\mathrm{SNR}\approx 5$, exact 9 spherical shells):
     - $\eta=0.00$: `P+B` $=0.89\pm 0.00\,(0.08)$ loc / $1.02\pm 0.00\,(0.10)$ eq ($\sigma_{\rm PB}/\sigma_{\rm exact}=0.994/0.999$ against the exact analytical Gaussian bound, eliminating the $12\text{--}22\%$ 4-bin loss).
     - $\eta=0.99$: `P+B` drops from 4-bin $3.16/4.17$ to **$2.76\pm 0.04\,(0.25)$ loc / $3.17\pm 0.02\,(0.27)$ eq** ($D=52$), `P+B+T` drops from $2.02/2.03$ to **$1.83\pm 0.03\,(0.17)$ / $1.82\pm 0.03\,(0.15)$** ($D=241$; adding exact-shell exchange channel `P+B+T_exch` [$D=941, \mathrm{rank}=517$] shifts this only slightly to $1.79\pm 0.03\,(0.16)$ / $1.76\pm 0.02\,(0.15)$), `OC_2nd_LO` $=4.71\pm 0.07\,(0.42)$ / $4.30\pm 0.03\,(0.36)$, `OC_3rd_LO` $=2.45\pm 0.07\,(0.23)$ / $2.16\pm 0.05\,(0.19)$, `OC_3rd_full` $=1.55\pm 0.03\,(0.14)^\dagger$ / $1.40\pm 0.02\,(0.12)^\dagger$ ($\mathrm{cond}\approx 1.6\times 10^6$), and ill-conditioned `OC_4th_full` $=1.25\pm 0.04\,(0.12)^\dagger$ / $1.14\pm 0.03\,(0.10)^\dagger$.
     - $\eta=1.48$: `P+B` $=3.24\pm 0.04\,(0.72)$ / $4.00\pm 0.08\,(1.13)$, `P+B+T` $=2.33\pm 0.03\,(0.52)$ / $2.50\pm 0.04\,(0.71)$, `OC_3rd_full` $=2.03\pm 0.06\,(0.45)^\dagger$ / $2.06\pm 0.05\,(0.58)^\dagger$, `OC_4th_full` $=1.70\pm 0.24\,(0.45)^\dagger$ / $1.72\pm 0.23\,(0.54)^\dagger$.
   - **3D convergence & binning:** Across $3^3\to 4^3\to 5^3$ ($\eta=0.99, \mathrm{SNR}=5$, exact shells $3, 9, 9$), `P+B` moves from $5.12/7.18 \to 2.76/3.17 \to 2.42\pm 0.02\,(0.58) / 3.55\pm 0.05\,(0.70)$ and `P+B+T` stabilizes at $2.52^\dagger/2.70^\dagger \to 1.83\pm 0.03/1.82\pm 0.03 \to 1.69\pm 0.03\,(0.41)/1.83\pm 0.05\,(0.36)$. Explicit $k$-bin scans on $4^3$ ($N_{\rm bin}=3\to 4\to 5\to 6\to 8\to 9$) and $5^3$ ($N_{\rm bin}=4\to 6\to 9$) show convergence by $N_{\rm bin}=6\text{--}8$ to exact 9 shells (Sec. 6.3).
   - **3D scale-dependent bias & method cross-checks:** For halo-like biases ($b_1=b_2=2, \eta\approx 1.48, \mathrm{SNR}\approx 5$, exact 9 shells), adding universality scale-dependent bias $b_\phi = 2\delta_c(b_1-1)=3.372$ tightens $\sigma_{\rm FL}^{\rm loc}$ by $13.8\%$ ($3.32\times 10^3 \to 2.86\times 10^3$) and widens the low-order gap (`P+B` $2.32\pm 0.02 \to 2.84\pm 0.05$, `P+B+T` $1.64\pm 0.01 \to 1.95\pm 0.03$, `OC_3rd_full` $1.42\pm 0.03^\dagger \to 1.64\pm 0.07^\dagger$). On 3D $3^3=27$ and $4^3=64$ ($\eta=1.0, \mathrm{SNR}=5$), independent 4-chain flip-free `PT-HMC` validates `BF-SMC` ($\mathrm{Fro}=0.094\text{--}0.297$, $\Delta\ln Z=-0.13$ nats vs `laplace_is` $-5.10, -12.47$ nats and `prior_is` $-482.3$ nats).

---

## 1. Setup, Forward Model, and Exact Fisher Identities

### 1.1 Cosmology, grid conventions, and forward models

We adopt the flat $\Lambda$CDM cosmology used in arXiv:2606.18227 ($\Omega_m=0.3$, $\Omega_\Lambda=0.7$, $\Omega_b=0.048$, $h=0.7$, $n_s=0.967$, $\sigma_8=0.81$ at $z=0$) with BBKS transfer function and Sugiyama (1995) shape parameter, and Poisson factor
$$\mathcal{M}(k) = \frac{2 k^2 T(k)}{3 \Omega_m (H_0/c)^2}, \qquad P_L(k) = \mathcal{M}(k)^2 P_\Phi(k), \qquad P_\Phi(k) \propto k^{n_s-4}.$$
On a periodic $d$-dimensional grid ($d=1$ or $3$) of $N$ cells and box side $L$, we use the unitary DFT $\delta(\mathbf{m}) = N^{-1/2}\sum_{\mathbf{x}} e^{-i\mathbf{k}_{\mathbf{m}}\cdot\mathbf{x}}\delta(\mathbf{x})$, so Parseval reads $\sum_{\mathbf{x}}|\delta(\mathbf{x})|^2 = \sum_{\mathbf{m}}|\delta(\mathbf{m})|^2$ and the real-space linear variance is $\sigma_\delta^2 = N^{-1}\sum_{\mathbf{m}\neq 0} v_{\mathbf{m}}$, where $v_{\mathbf{m}} = (N/L^3)P_L(k_{\mathbf{m}})$ in 3D and $v_m = N\,[k_m^2 P_L(k_m)/(2\pi^2)]\,k_f$ in 1D (rescaled to the continuous 3D integral $\sigma_\delta(k_{\max})$ integrated over $[0.00314, k_{\max}]\,h\,\mathrm{Mpc}^{-1}$). The $\mathbf{k}=0$ mode is excluded from both $\delta$ and the observed map $\delta_g$ (except in the independent-cell Model 0 benchmark, which retains $k=0$ so $F_{\rm FL} = N F_{\rm 1cell}$ holds with zero finite-$N$ shift).

Our baseline forward model is:
$$\delta_g(\mathbf{x}) = \mathrm{Proj}_{\mathbf{k}\neq 0}\!\left[b_1 \delta(\mathbf{x}) + b_2\big(\delta^2(\mathbf{x}) - \langle\delta^2\rangle\big)\right] + \varepsilon(\mathbf{x}), \qquad \varepsilon(\mathbf{k}\neq 0)\sim \mathcal{N}(0, \sigma_\varepsilon^2).$$
We parameterize nonlinearity by the variance ratio
$$\eta \equiv \sqrt{\frac{\mathrm{Var}(b_2(\delta^2-\langle\delta^2\rangle))}{\mathrm{Var}(b_1\delta)}} = \frac{\sqrt{2}\,|b_2|\sigma_\delta}{|b_1|}, \qquad \mathrm{SNR} \equiv \frac{\sigma_g}{\sigma_\varepsilon} = \frac{\sqrt{b_1^2\sigma_\delta^2 + 2 b_2^2\sigma_\delta^4}}{\sigma_\varepsilon}.$$
The **deeply nonlinear regime** of PC-007010 corresponds to $\eta \ge 1$. For reference, at $z=0$ in $\Lambda$CDM, $\sigma_\delta(k_{\max}) = 0.390, 0.531, 0.710, 0.946, 1.134, 1.293$ at $k_{\max}=0.10, 0.14, 0.20, 0.30, 0.40, 0.50\,h\,\mathrm{Mpc}^{-1}$ (so for $b_1=b_2=1$, $\eta = 0.552, 0.750, 1.004, 1.337, 1.604, 1.829$).

Primordial non-Gaussianity enters at $\mathcal{O}(f_{\rm NL})$ through the initial bispectrum templates (normalized identically in the equilateral limit $k_1=k_2=k_3$):
$$B_{\Phi,t}^{\rm loc}(k_1,k_2,k_3) = 2\big(P_1 P_2 + P_2 P_3 + P_3 P_1\big),$$
$$B_{\Phi,t}^{\rm eq}(k_1,k_2,k_3) = 6\left[-P_1 P_2 - P_2 P_3 - P_3 P_1 - 2(P_1 P_2 P_3)^{2/3} + \big(P_1^{1/3}P_2^{2/3}P_3 + 5\text{ perms}\big)\right].$$
(In our 3D Extension 1, we additionally add the halo scale-dependent bias term $+ b_\phi f_{\rm NL}^{\rm loc}\Phi(\mathbf{x})$ with universality value $b_\phi = 2\delta_c(b_1-1)$, $\delta_c=1.686$.)

### 1.2 Exact Louis/Fisher identity, Edgeworth score, and zero-variance Stein control variate

For parameter vector $\theta = (f_{\rm NL}, b_1, b_2, \sigma_\varepsilon)$ evaluated at $f_{\rm NL}^{\rm fid}=0$, the marginal field-level score is
$$s_a(\delta_g) \equiv \frac{\partial \ln p(\delta_g|\theta)}{\partial \theta_a} = \mathbb{E}_{\delta \sim p(\delta|\delta_g,\theta_{\rm fid})}\!\left[g_a(\delta_g, \delta)\right], \qquad F_{ab}^{\rm FL} = \mathbb{E}_{\delta_g}\!\left[s_a(\delta_g)s_b(\delta_g)\right].$$
We use two exact variance-reduction identities for high-SNR field-level score estimation:

1. **Exact Edgeworth prior score for $f_{\rm NL}$** (eliminates $O(\sigma_\varepsilon^{-2})$ variance):
   Whether PNG is introduced via $\Phi = \Phi_G + f_{\rm NL} Q(\Phi_G)$ (symmetric quadratic kernel with zero $k=0$ mode) or via the Edgeworth initial PDF (arXiv:2603.22415 Eq. C.1), the first derivative of $\ln p(\delta|f_{\rm NL})$ at $f_{\rm NL}=0$ is identical:
   $$h_{f_{\rm NL}}^{\rm prior}(\delta) = \frac{1}{6\sqrt{N}}\sum_{\mathbf{m}_1+\mathbf{m}_2+\mathbf{m}_3=0} \frac{B_{\Phi,t}(k_1,k_2,k_3)}{v_{\phi,1}v_{\phi,2}v_{\phi,3}}\Phi(\mathbf{m}_1)\Phi(\mathbf{m}_2)\Phi(\mathbf{m}_3).$$
   Because both templates are separable in $k$, $h_{f_{\rm NL}}^{\rm prior}$ evaluates in $O(N\log N)$ FFTs (verified against brute-force triple sums to $8.8\times 10^{-16}$ local, $8.5\times 10^{-15}$ equilateral). Moreover, the corresponding separable quadratic IC map $\delta(f_{\rm NL}) = \delta + f_{\rm NL}\mathcal{M}\,Q(\Phi)$ satisfies $\Phi^T P_\Phi^{-1} Q(\Phi) = h_{f_{\rm NL}}^{\rm prior}(\delta)$ identically (verified to $\le 8.9\times 10^{-15}$ in 1D and 3D) with $\mathrm{Tr}(DQ(\Phi)) = 0$ (since $\Phi_{\mathbf{k}=0}=0$), enabling exact common-random-numbers (CRN) pathwise $f_{\rm NL}$ derivatives for all summary statistics in `summaries.py`.

2. **Exact damped Gauss-Newton Stein control variate on the zero-mean subspace $P_0$** (for $b_1, b_2, \sigma_\varepsilon$):
   For any smooth vector field $u(\delta)$, the divergence theorem on the $(N-1)$-dimensional zero-mean subspace ($P_0 = I - N^{-1}\mathbf{1}\mathbf{1}^T$) yields
   $$\mathbb{E}_{\delta|\delta_g}\!\left[\mathrm{div}_{P_0}(P_0 u) - u\cdot (P^{-1}\delta) + \sigma_\varepsilon^{-2}(P_0 u)\cdot (r\,g')\right] = 0,$$
   where $r = \delta_g - g_{\rm zm}(\delta)$ and $g'_x = b_1 + 2 b_2 \delta_x$. Choosing $u_x = W_x h_x$ with $W_x = g'_x/(g'^2_x + \kappa^2)$ and $\kappa^2 = 2|b_2|\sigma_\varepsilon$ cancels the $\sigma_\varepsilon^{-2}$ residual away from the fold $g'_x = 0$ with zero bias. For $\sigma_\varepsilon$, $h_x = r_x/\sigma_\varepsilon$ couples modes via $P_0$, so the exact trace is
   $$\mathrm{Tr}(P_0 J_{u_\varepsilon}) = \frac{N-1}{N}\sum_x W'_x \frac{r_x}{\sigma_\varepsilon} - \frac{1}{\sigma_\varepsilon}\left[\left(1-\frac{2}{N}\right)\sum_x W_x g'_x + \frac{1}{N^2}\Big(\sum_x W_x\Big)\Big(\sum_x g'_x\Big)\right],$$
   verified against orthogonal-basis finite differences to $5.1\times 10^{-11}$ (`b1`: $5.3\times 10^{-11}$, `b2`: $9.6\times 10^{-11}$).

### 1.3 Approximate-symmetry involution proposal $T_S$

For the local quadratic function $g(d) = b_1 d + b_2 d^2$, reflection about the parabola vertex $d_* = -b_1/(2b_2)$, i.e., $d \mapsto a - d$ with $a \equiv -b_1/b_2$, preserves $g(d)$ identically at a single cell. To respect the periodic zero-mean constraint $\sum_{x=0}^{N-1}\delta_x = 0$, for any proper non-empty subset $S \subset \{0,\dots,N-1\}$ we define the affine map
$$T_S(\delta)_u = a - \delta_u \quad (u\in S), \qquad T_S(\delta)_j = \delta_j + s_S \quad (j\notin S), \qquad s_S \equiv \frac{1}{N-|S|}\sum_{u\in S}(2\delta_u - a).$$
This map has three exact algebraic properties on the zero-mean subspace $P_0$: (i) $\sum_x T_S(\delta)_x = \sum_x \delta_x = 0$, (ii) $T_S(T_S(\delta)) = \delta$ (involution), and (iii) $|\det(DT_S|_{P_0})| = 1$ (unit Jacobian), while preserving $g(\delta_u)$ identically on the flipped cells $u \in S$.

Crucially, however, **$T_S$ does not preserve the full-map likelihood**: every unflipped cell $j \notin S$ is shifted by $s_S = O(1/N)$, which changes the map by $\Delta g_j = s_S(b_1 + 2b_2\delta_j) + b_2 s_S^2$ on all $N - |S|$ unflipped cells and produces a nonzero log-likelihood shift $\Delta\ln\mathcal{L} = O(1/(N\sigma_\varepsilon^2))$. In Check 5b of `exp0_checks.py` ($b_1=b_2=1, \mathrm{SNR}=5, |S|=1$, noiseless maps), the median full-map log-likelihood change scales cleanly as $1/N$: $\Delta\ln\mathcal{L} = -4.34$ ($N=8$), $-2.41$ ($N=16$), $-1.29$ ($N=32$), and $-0.58$ ($N=64$). Because the Metropolis-Hastings acceptance probability $\min(1, \exp[\Delta\ln p_{\rm prior} + \beta\Delta\ln\mathcal{L}])$ evaluates the exact full-map $\Delta\ln\mathcal{L}$ (verified against brute-force log-posterior differences to $\le 4.0\times 10^{-15}$), detailed balance is exact. Thus $T_S$ functions as an **approximate-symmetry proposal** whose full-map log-likelihood perturbation vanishes as $O(1/N)$ at fixed $\sigma_\varepsilon$, while jumping across the $O(\sigma_\varepsilon^{-2})$ barrier between parabola branches. We apply single-cell ($|S|=1$) and correlated-pair ($|S|=2$, pairing cells with largest $|P^{-1}_{xy}|$) sweeps inside adaptive tempered SMC ($\beta: 0\to 1$, $\mathrm{ESS}_{\rm target}=0.55$) interleaved with whitened leapfrog HMC (`BF-SMC`).

---

## 2. Exact Verification Checks (`exp0_checks.py`)

All 11 checks pass in ~4 s on 1 CPU core:
| # | Check | Result |
|---|---|---|
| 1 | Model 0 quadrature ($b_2=1, s=0.8, \sigma_\varepsilon=0.1$) | `norm-1=+2.22e-16`, `max|E[s]|=6.69e-16`, `rel_diff(reparam, edgeworth)=5.62e-16` |
| 2 | Unitary DFT real-space variance consistency | 1D $N=8$: `1.96e-16`; 3D $4^3$: `0.00e+00` |
| 3 | FFT PNG score vs brute-force triple sum (1D $N=8$) | `local`: `8.81e-16`; `equilateral`: `8.53e-15` |
| 4 | Initial-field Fisher $\mathbb{E}[g^2]/F_{\rm init}$ (3D $4^3$, 15k MC) | `local`: `0.9863`; `equilateral`: `0.9993` |
| 5 | Approximate-symmetry involution $T_S$ ($S=[2]$ and $S=[1,5]$) | $|T^2-I|\le 3.3\text{e-}16$, $|\sum|\le 3.3\text{e-}15$, $|\det_{P_0}|=1.000000000000$, $g_{\rm inv}(S)\le 1.1\text{e-}16$, $\max|\Delta g(\notin S)|=2.77\text{--}2.86$, $\Delta\ln\mathcal{L}=-30.6,-32.1$, MH incremental vs brute-force err $\le 4.0\text{e-}15$; median noiseless $\Delta\ln\mathcal{L}$ ($b_1=b_2=1,\mathrm{SNR}=5$): $-4.34$ ($N=8$), $-2.41$ ($16$), $-1.29$ ($32$), $-0.58$ ($64$) |
| 6 | Exact $P_0$ Stein divergences vs FD | `b1`: `5.30e-11`; `b2`: `9.63e-11`; `sig_e`: `5.07e-11` |
| 7 | Anti-aliased sharp-$k$ gradient vs FD ($N=16$) | `3.86e-10` |
| 8 | 3D $F_2[\delta,\delta]$ adjoint gradient vs FD ($4^3$) | `4.34e-10` |
| 9 | Pietroni & Schmidt (2604.25385) Eq. (47) criterion | Model 0 $\eta=1, \mathrm{SNR}=5$: $K_{\rm PS}=4.161$, $1-K_{\rm PS}=-3.161<0$ |
| 10 | Exact $O(f_{\rm NL})$ quadratic PNG map $\Phi^T P_\Phi^{-1} Q(\Phi) = h_{\rm prior}$ | 1D $N=16$: `3.49e-16` (loc), `6.29e-15` (eq); 3D $4^3$: `3.03e-16` (loc), `8.88e-15` (eq) |
| 11 | BLAS shell-projection/tuple summaries vs direct FFT + exact $\eta=0$ bound | 1D $N=16$ (8 shells): `2.37e-15`, 3D $4^3$ (9 shells): `3.04e-15`; exact $\eta=0$ ($\mathrm{SNR}=5$): 1D $N=16$ `13331.4 / 18607.6`, 3D $4^3$ `15819.8 / 10198.1` |

Additionally, in the exact linear-Gaussian limit $b_2=0$ ($N=16, d=15$, $\sigma_\varepsilon=0.5$), the exact analytical log-evidence $\ln Z = -22.14291$ matches Laplace (`-22.14291`, $\Delta=-1.2\times 10^{-13}$), Student-$t$ Laplace-IS (`-22.13510`, $\Delta=+0.0078$, $\mathrm{ESS}=2662$), and `BF-SMC` (`-22.13645`, $\Delta=+0.0065$), while prior IS collapses ($\mathrm{ESS}=1$, $\Delta=+1.4583$).

---

## 3. Experiment 1: Exact Independent-Cell Benchmark (Model 0)

In Model 0, $\delta_i = s(z_i + \tilde{f}_{\rm NL}(z_i^2-1))$ with $z_i\sim\mathcal{N}(0,1)$ i.i.d. and $\delta_{g,i} = b_1\delta_i + b_2(\delta_i^2-\langle\delta_i^2\rangle)+\varepsilon_i$ ($b_1=s=1, b_2=\eta/\sqrt{2}, \sigma_\varepsilon=\sqrt{1+\eta^2}/\mathrm{SNR}$). Because all cells decouple, exact per-cell $F_{\rm FL}$ is computed by root-splitting adaptive Gauss-Legendre quadrature (`norm-1 <= 2.4e-15`, `max|E[s]| <= 5.7e-15`), and exact asymptotic Gaussian-summary Fisher matrices for sample moments $c_2,\dots,c_M$ ($M=3\dots 14$, including mean-subtraction terms) are computed in **60-digit `decimal` arithmetic** (eliminating float64 covariance ill-conditioning completely; DPI $\lambda_{\max}(F_{\rm FL}^{-1/2}F_{14}F_{\rm FL}^{-1/2})\le 1.0000$ across all 30 parameter points).

### 3.1 Exact $R_M = \sigma(f_{\rm NL}; c_2..c_M)/\sigma_{\rm FL}$ (all 3 nuisance params marginalized)

| SNR | $\eta$ | $\sigma_{\rm FL}$ | $f_{\rm neg}$ | $f_{\rm cplx}$ | $K_{\rm PS}$ | $1-K_{\rm PS}$ | $M=5$ | $M=6$ | $M=8$ | $M=10$ | $M=12$ | $M=14$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.25 | 2.411 | 0.002 | 0.055 | 0.44 | +0.56 | 2.231 | 1.424 | 1.048 | 1.026 | 1.011 | 1.004 |
| 2 | 0.50 | 2.220 | 0.078 | 0.176 | 1.38 | $-0.38$ | 2.778 | 1.731 | 1.168 | 1.073 | 1.064 | 1.030 |
| 2 | 1.00 | 5.254 | 0.240 | 0.236 | 2.88 | $-1.88$ | 2.579 | 1.682 | 1.186 | 1.068 | 1.060 | 1.045 |
| 2 | 2.00 | 23.498 | 0.363 | 0.246 | 3.69 | $-2.69$ | 2.164 | 1.501 | 1.140 | 1.050 | 1.039 | 1.034 |
| 5 | 0.25 | 1.023 | 0.002 | 0.018 | 0.63 | +0.37 | 4.685 | 2.839 | 1.745 | 1.357 | 1.170 | 1.075 |
| 5 | 0.50 | 1.272 | 0.078 | 0.104 | 2.00 | $-1.00$ | 4.604 | 2.813 | 1.765 | 1.398 | 1.219 | 1.120 |
| 5 | 1.00 | 3.800 | 0.240 | 0.157 | 4.16 | $-3.16$ | 3.471 | 2.240 | 1.527 | 1.281 | 1.162 | 1.095 |
| 5 | 2.00 | 18.657 | 0.363 | 0.166 | 5.33 | $-4.33$ | 2.672 | 1.838 | 1.359 | 1.196 | 1.117 | 1.072 |
| 10 | 0.50 | 1.043 | 0.078 | 0.071 | 2.12 | $-1.12$ | 5.572 | 3.397 | 2.119 | 1.667 | 1.440 | 1.305 |
| 10 | 1.00 | 3.433 | 0.240 | 0.112 | 4.41 | $-3.41$ | 3.827 | 2.467 | 1.676 | 1.401 | 1.265 | 1.186 |
| 20 | 0.50 | 0.946 | 0.078 | 0.049 | 2.15 | $-1.15$ | 6.134 | 3.737 | 2.329 | 1.829 | 1.577 | 1.427 |
| 20 | 1.00 | 3.280 | 0.240 | 0.079 | 4.48 | $-3.48$ | 4.002 | 2.579 | 1.751 | 1.462 | 1.320 | 1.236 |
| 50 | 0.25 | 0.472 | 0.002 | 0.002 | 0.69 | +0.32 | 9.939 | 5.978 | 3.608 | 2.738 | 2.284 | 2.004 |
| 50 | 0.50 | 0.896 | 0.078 | 0.031 | 2.16 | $-1.16$ | 6.468 | 3.940 | 2.454 | 1.926 | 1.660 | 1.501 |
| 50 | 1.00 | 3.206 | 0.240 | 0.050 | 4.50 | $-3.50$ | 4.093 | 2.637 | 1.790 | 1.495 | 1.349 | 1.263 |
| 50 | 2.00 | 16.669 | 0.363 | 0.055 | 5.76 | $-4.76$ | 2.979 | 2.046 | 1.509 | 1.323 | 1.231 | 1.176 |

*(In Model 0, $P+B$ corresponds to 2 scalars $(c_2,c_3)$, which cannot jointly identify 4 parameters; full 4-parameter marginalization begins at $M=5$. Fixing $\sigma_\varepsilon$ allows $M=4$: at $\eta=1.0$, $R_4=1.48, 1.83, 1.97, 2.03, 2.07$ for $\mathrm{SNR}=2,5,10,20,50$. Full 30-row table in `data/exp1_exact_model0.json`.)*

### 3.2 Fold-caustic scaling as $\mathrm{SNR}\to\infty$ ($\eta=1.0$)

| SNR | $\sigma_\varepsilon$ | $F_{ff}$ | $F_{b_1 b_1}$ | $F_{b_2 b_2}$ | $F_{\sigma_\varepsilon\sigma_\varepsilon}$ | $\sigma(f_{\rm NL};\mathrm{FL})$ | $R_{M=6}$ | $R_{M=12}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.7071 | 2.8438 | 0.30 | 0.34 | 1.2 | 5.2535 | 1.682 | 1.060 |
| 5 | 0.2828 | 3.6752 | 1.42 | 1.02 | 4.8 | 3.7997 | 2.240 | 1.162 |
| 10 | 0.1414 | 3.9189 | 4.28 | 2.52 | 13.5 | 3.4329 | 2.467 | 1.265 |
| 20 | 0.0707 | 4.0030 | 12.45 | 6.66 | 38.4 | 3.2796 | 2.579 | 1.320 |
| 50 | 0.0283 | 4.0318 | 49.77 | 25.36 | 151.9 | 3.2055 | 2.637 | 1.349 |
| 100 | 0.0141 | 4.0365 | 141.04 | 71.02 | 429.9 | 3.1868 | 2.653 | 1.356 |
| 200 | 0.0071 | 4.0378 | 399.06 | 200.05 | 1216.3 | 3.1796 | 2.659 | 1.359 |

Physical explanation: the noiseless PDF has a fold singularity $p_0(y)\propto (y-y_v)^{-1/2}\Theta(y-y_v)$ at $y_v(b_1,b_2)=-b_1^2/(4b_2)-b_2 s^2$. Smoothing by $\sigma_\varepsilon$ gives $p\sim\sigma_\varepsilon^{-1/2}$ and $\partial_{y_v}p\sim\sigma_\varepsilon^{-3/2}$ over width $\sigma_\varepsilon$, so $F_{b_1b_1}, F_{b_2b_2}, F_{\sigma_\varepsilon\sigma_\varepsilon}\propto \sigma_\varepsilon^{-3/2}$ ($399.06/141.04 = 2.829$, $1216.3/429.9 = 2.829$, vs $2^{3/2}=2.828$). Because $y_v(b_1,b_2)$ is independent of $f_{\rm NL}$, $F_{ff}$ saturates to $\approx 4.038$ and $\sigma_{\rm FL}$ saturates to $\approx 3.18$, while polynomial moments saturate at much larger errors ($R_6\to 2.66, R_{12}\to 1.36$).

Cross-check against arXiv:2606.18227 (fixed $f_{\rm NL}=0$, inferring $b_2$ marginalized over $b_1,\sigma_\varepsilon$): at $\mathrm{SNR}=2, \eta=0.50$ we find $R_4(b_2)=2.525, R_6(b_2)=1.295$, rising at $\mathrm{SNR}=5$ to $R_4=4.177, R_6=2.033, R_{10}=1.290$ and at $\mathrm{SNR}=10$ to $R_4=5.103, R_6=2.470, R_{10}=1.542$, confirming their Appendix E noise-scaling trend.

---

## 4. Experiment 2: Independent Error-Control Method Benchmark

To test field-level Fisher accuracy without circularity (comparing `BF-SMC` only to a larger-$M$ ensemble of itself), we evaluate `BF-SMC` against **three independent ground truths**: (i) exact quadrature in independent-cell Model 0 (paired on identical skies to separate SMC error from finite-sky sampling noise), (ii) **exhaustive $2^8=256$-branch enumeration + balance-heuristic multi-mode Student-$t$ importance sampling (`MM-IS`)** at $N=8$ (zero reliance on SMC, tempering, or $T_S$ flips), and (iii) **flip-free Parallel Tempering HMC (`PT-HMC`)** with exact fresh prior draws at $\beta_0=0$ and stepping-stone $\ln Z$ at both $N=8$ and $N=16$ (zero reliance on SMC or $T_S$ flips).

### 4.1 Model 0 exact paired & asymptotic validation ($N=8$ independent cells, $k=0$ kept)

| $\eta$ | SNR | $R$ | $M$ | ZV+Edg | $R^2_{\rm collin}$ | $\sigma_{\rm split}$ (sky SE) | $\sigma_{\rm paired\,ex}$ (asymp) | $F_{ff}/F_{ff}^{\rm paired}$ | `paired_Fro` (`sky_Fro`) | Per-sky score RMSE `[f, b1, b2, se]` | `Vw / F_ex` `[f, b1, b2, se]` |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---|---|
| 0.5 | 5 | 1000 | 1024 | True | 0.8201 | $0.386\pm 0.039$ | $0.389$ ($0.450$) | 1.000 | 0.0043 (0.4060) | `[0.020, 0.019, 0.040, 0.018]` | `[0.74, 0.58, 2.90, 0.53]` |
| 1.0 | 5 | 1000 | 1024 | True | 0.9812 | $1.409\pm 0.150$ | $1.518$ ($1.343$) | 1.000 | 0.0024 (0.0824) | `[0.018, 0.020, 0.030, 0.016]` | `[0.63, 0.73, 1.63, 0.45]` |
| 1.0 | 15 | 400 | 64 | True | 0.9773 | $0.593\pm 0.411$ | $1.127$ ($1.176$) | 0.996 | 0.0551 (0.1700) | `[0.064, 0.075, 0.103, 0.086]` | `[0.47, 0.41, 0.89, 0.45]` |
| 1.0 | 15 | 400 | 256 | True | 0.9773 | $1.061\pm 0.585$ | $1.127$ ($1.176$) | 1.002 | 0.0152 (0.1700) | `[0.031, 0.039, 0.051, 0.042]` | `[0.48, 0.42, 0.91, 0.44]` |
| 1.0 | 15 | 1000 | 1024 | True | 0.9773 | $1.166\pm 0.174$ | $1.139$ ($1.176$) | 1.004 | 0.0052 (0.1462) | `[0.016, 0.019, 0.024, 0.020]` | `[0.50, 0.42, 0.91, 0.44]` |
| 1.0 | 15 | 400 | 512 | **False** | 0.9773 | `inf` | $1.127$ ($1.176$) | 0.874 | 0.1196 (0.1700) | **`[0.797, 0.116, 0.214, 0.101]`** | **`[548.04, 12.59, 46.89, 7.98]`** |
| 1.5 | 10 | 2000 | 1024 | True | **0.9952** | **$4.025\pm 4.663$** | $3.706$ ($3.016$) | **0.998** | **0.0028** (0.1356) | `[0.023, 0.021, 0.017, 0.017]` | `[1.14, 0.70, 0.46, 0.43]` |

*Interpretation of Model 0 collinearity:* Using fixed-step leapfrog HMC inside Model 0 `BF-SMC` ($M=1024$, eliminating a small final-stage adaptive-MALA bias present in the original code), paired `BF-SMC` matches exact quadrature on the **identical skies** to `paired_Fro = 0.0024–0.0052` (an order of magnitude below the finite-$R$ sky error `sky_Fro = 0.082–0.406`), $F_{ff}/F_{ff}^{\rm paired}=0.998\text{--}1.004$, and per-sky score RMSE of $1.6\text{--}4.0\%$ across all four parameters. Every `ZV+Edg` case now yields a finite marginalized $\sigma_{\rm split}$ closely matching its paired exact sky value (`0.386` vs `0.389`, `1.409` vs `1.518` / asymp `1.343`, `1.166` vs `1.139` / asymp `1.176`, and `4.025` vs `3.706` / asymp `3.016`), while at $\eta=1.5, \mathrm{SNR}=10$ the exact $4\times 4$ Fisher matrix has eigenvalues $[1.65\times 10^{-4}, 16.19, 30.43, 85.18]$ (**condition number $5.18\times 10^5$**, $R^2=0.9952$, $208\times$ Schur amplification), explaining its wide bootstrap sky SE. Spatially correlated colored $\Lambda$CDM fields reduce $R^2$ to $0.10\text{--}0.52$, removing this collinearity pathology.

### 4.2 Coupled 1D colored $\Lambda$CDM benchmarks against independent ground truths

At $N=8$, the primary independent reference is exhaustive $2^8$-branch `MM-IS` ($2\times 16{,}384$ draws/sky; median $K=41$ distinct modes at $\eta=1, \mathrm{SNR}=5$ and $K=56$, max $93$ at $\eta=1.5, \mathrm{SNR}=15$; median $\mathrm{ESS}=2800$ and $2505$ with 10th percentiles $1511$ and $1143$; split $\ln Z$ RMSE $0.027$ and $0.038$ nats; split MC SE on $\sigma_{\rm ref}$ only $0.5\%$ and $1.4\%$), cross-checked by flip-free `PT-HMC`. At $N=16$, the primary independent reference is **4-chain flip-free `PT-HMC`** ($22$ and $26$ temperatures, $2400$ and $2600$ post-burnin steps/chain, U-statistic across all 4 chains; replica-exchange acceptance $0.75$ and $0.72$; stepping-stone split $\ln Z$ RMSE $0.104$ and $0.151$ nats; split MC SE on $\sigma_{\rm ref}$ $2.3\text{--}3.0\%$).

| Case (Primary Independent Ref) | Method | Time | $\Delta\ln Z$ vs ref | `loc` $\sigma/\sigma_{\rm ref}$ (MC SE) | `loc` Fro | `loc` `sc_f` | `eq` $\sigma/\sigma_{\rm ref}$ | `eq` Fro |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| $N=8,\eta=1.0,\mathrm{SNR}=5$ | `laplace_map` | 0.0 s | $-0.82$ | 0.932 (0.0%) | 37.01 | 0.429 | 0.961 | 37.00 |
| ($R=100$, ref: `mm_is`, | `laplace_is` ($t_5$, ESS 95.8) | 2.2 s | $-0.62$ | 1.003 (2.5%) | 16.25 | 0.385 | 1.002 | 16.23 |
| $K=41$, ESS 2800, MC SE 0.5%) | `prior_is` (8k, ESS 2.8) | 4.6 s | $-1.53$ | 1.001 (4.7%) | 16.27 | 0.408 | 0.976 | 16.26 |
| | `std_hmc` (no flips) | 24.7 s | — | 1.133 (2.4%) | 4.35 | 0.282 | 1.119 | 4.35 |
| | `bf_mcmc` ($T_S$, 400 steps) | 123.1 s | — | 1.079 (3.6%) | 0.220 | 0.191 | 1.063 | 0.207 |
| | `pt_hmc` (flip-free, 2 ch) | 93.6 s | $+0.005$ | **1.016** (1.4%) | **0.111** | 0.066 | **1.015** | **0.111** |
| | **`bf_smc` ($M=512$)** | **13.7 s** | **$+0.011$** | **1.017** (0.8%) | **0.071** | **0.037** | **1.018** | **0.071** |
| | **`bf_smc` ($M=1536$)** | **27.0 s** | *(split 0.115)* | **1.019** (0.5%) | **0.064** | **0.026** | **1.020** | **0.066** |
| $N=8,\eta=1.5,\mathrm{SNR}=15$ | `laplace_map` | 0.0 s | $-4.83$ | 0.840 (0.0%) | 521.4 | 0.895 | 0.849 | 521.4 |
| ($R=80$, ref: `mm_is`, | `laplace_is` ($t_5$, ESS **648.6**) | 1.7 s | **$-4.47$** | 0.913 (1.3%) | **483.2** | 0.891 | 0.926 | **483.2** |
| $K=56$, ESS 2505, MC SE 1.4%) | `prior_is` (8k, ESS 1.0) | 3.4 s | $-48.48$ | non-PD | 13860 | 0.857 | non-PD | 13860 |
| | `std_hmc` (no flips) | 18.8 s | — | 0.893 (2.6%) | 88.27 | 1.136 | 0.887 | 88.27 |
| | `bf_mcmc` ($T_S$, 400 steps) | 87.4 s | — | 3.188 (8.7%) | 2.866 | 2.124 | 3.494 | 2.882 |
| | `pt_hmc` (flip-free, 2 ch) | 82.5 s | $-0.015$ | **1.031** (2.6%) | **0.394** | 0.182 | **1.018** | **0.397** |
| | **`bf_smc` ($M=512$)** | **15.4 s** | **$-0.008$** | **0.962** (1.1%) | **0.563** | **0.122** | **0.960** | **0.569** |
| | **`bf_smc` ($M=1536$)** | **30.4 s** | *(split 0.218)* | **0.999** (1.4%) | **0.297** | **0.093** | **0.993** | **0.299** |
| $N=16,\eta=1.0,\mathrm{SNR}=5$ | `laplace_map` | 0.0 s | $-2.73$ | 0.567 (0.0%) | 76.05 | 0.731 | 0.581 | 76.06 |
| ($R=60$, ref: 4-ch `pt_hmc`, | `laplace_is` ($t_5$, ESS 22.8) | 2.7 s | $-2.11$ | 0.743 (5.7%) | 41.75 | 0.616 | 0.798 | 41.78 |
| swap 0.75, MC SE 3.0%/2.8%) | `prior_is` (8k, ESS 1.0) | 7.6 s | $-26.19$ | 1.662 (16.6%) | 98.14 | 0.593 | 1.862 | 98.13 |
| | `std_hmc` (no flips) | 17.0 s | — | 0.704 (2.2%) | 6.34 | 0.425 | 0.747 | 6.35 |
| | `bf_mcmc` ($T_S$, 400 steps) | 144.7 s | — | 0.942 (4.3%) | 0.284 | 0.205 | 0.948 | 0.275 |
| | **`bf_smc` ($M=512$)** | **22.1 s** | **$-0.003$** | **0.978** (3.4%) | **0.109** | **0.054** | **0.974** | **0.113** |
| | **`bf_smc` ($M=1536$)** | **45.1 s** | *(split 0.166)* | **0.945** (1.6%) | **0.072** | **0.048** | **0.948** | **0.071** |
| $N=16,\eta=1.5,\mathrm{SNR}=10$ | `laplace_map` | 0.0 s | $-9.24$ | 0.617 (0.0%) | 604.3 | 1.763 | 0.724 | 604.3 |
| ($R=50$, ref: 4-ch `pt_hmc`, | `laplace_is` ($t_5$, ESS 67.9) | 2.4 s | $-8.35$ | 0.852 (6.2%) | 756.7 | 1.703 | 0.865 | 756.7 |
| swap 0.72, MC SE 2.3%/2.7%) | `prior_is` (8k, ESS 1.0) | 6.5 s | $-132.51$ | non-PD | 3507 | 0.997 | non-PD | 3507 |
| | `std_hmc` (no flips) | 14.8 s | — | 0.635 (1.7%) | 356.2 | 1.662 | 0.714 | 356.2 |
| | `bf_mcmc` ($T_S$, 400 steps) | 118.7 s | — | non-PD | 1.710 | 1.315 | non-PD | 1.760 |
| | **`bf_smc` ($M=512$)** | **24.3 s** | **$-0.067$** | **0.949** (1.3%) | **0.302** | **0.267** | **0.962** | **0.298** |
| | **`bf_smc` ($M=1536$)** | **49.7 s** | *(split 0.201)* | **0.952** (1.5%) | **0.192** | **0.166** | **0.948** | **0.193** |

*Summary of independent error control:* Across all four coupled-field benchmarks, `BF-SMC` ($M=512$) agrees with completely independent, flip-free, SMC-free ground truths to **1.7–5.1%** in $\sigma(f_{\rm NL})$ ($\mathrm{Fro}=0.071\text{--}0.569$, mean $\Delta\ln Z = -0.067\text{ to }+0.011$ nats), while `BF-SMC` ($M=1536$) agrees to **0.1–5.5%** ($\mathrm{Fro}=0.064\text{--}0.299$, within $\sim 1.5\text{--}2\sigma$ of the combined sampler and independent-reference MC SEs) at $4\text{--}9\times$ lower wall time than `MM-IS` / 4-chain `PT-HMC`. By contrast, every baseline that omits multi-modal exploration fails catastrophically ($\mathrm{Fro}=4.35\text{--}13{,}860$), and untempered `bf_mcmc` fails at high SNR (`SNR=10–15`) due to slow autocorrelation.

### 4.3 Grid-size scaling ($N=8,16,32,64$, 1D $\Lambda$CDM, $\eta=1.0, \mathrm{SNR}=5, R=20$)

| $N$ | `prior_is` ESS | `prior_is` $\Delta\ln Z$ | `laplace_is` ESS | `laplace_is` $\Delta\ln Z$ | `laplace_map` $\Delta\ln Z$ | `bf_smc` stages | `bf_smc` $\ln Z$ RMSE | `bf_smc` flip acc | Time |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 2.46 | $-1.24$ | 58.15 | $-0.66$ | $-0.97$ | 7.8 | 0.148 | 0.300 | 2.0 s |
| 16 | 1.09 | $-39.39$ | 42.28 | $-3.12$ | $-3.76$ | 12.1 | 0.233 | 0.334 | 5.4 s |
| 32 | 1.00 | $-140.25$ | 7.85 | $-4.40$ | $-5.35$ | 16.7 | 0.279 | 0.339 | 15.5 s |
| 64 | 1.00 | $-574.99$ | 2.97 | $-13.36$ | $-15.40$ | 25.1 | 0.338 | 0.312 | 59.7 s |

Single-mode `laplace_is` loses $13.36$ nats ($\sim 6.3\times 10^5\times$ missing posterior mass) at $N=64$, while `bf_smc` maintains $30\text{--}34\%$ approximate-symmetry flip acceptance and split $\ln Z$ RMSE $\le 0.34$ nats with polynomial growth in adaptive stages ($7.8\to 25.1$). Note that for $N=32, 64$ we have only these internal split diagnostics rather than an independent ground truth.

---

## 5. Experiment 3: 1D Colored $\Lambda$CDM — $R(k_{\max})$, Exact $k$-Shells, and Bin-Convergence

All main 1D summaries now use **exact $k$-shells** covering $0 < |k| \le k_{\max}$ ($N_{\rm bin} = N/2 = 4, 8, 16, 32$ exact shells for $N = 8, 16, 32, 64$, capturing 100% of isotropic parity-even power-spectrum and bispectrum configurations with zero binning loss). To eliminate the score-function $J_{f_{\rm NL}}$ noise and unsplit nuisance-derivative bias, all correlator Fishers use **$K=5$ independent simulation blocks** with exact **antithetic CRN pathwise derivatives** for all 4 parameters ($150\text{k}$ covariance draws and $80\text{k}$ antithetic derivative evaluations for $N=8, 16$ and AA; $200\text{k}/100\text{k}$ for $N=32, 64$), exact Chan covariance pooling, and an unbiased $2K$-fold Hartlap-corrected U-statistic Fisher. Every entry reports $R \pm \mathrm{SE}_{\rm corr}$ (leave-one-block-out jackknife correlator MC SE); combined total uncertainties $\mathrm{SE}_{\rm tot} = \sqrt{\mathrm{SE}_{\rm corr}^2 + \mathrm{SE}_{\rm FL}^2}$ are stored for every entry in `data/exp3_1d_colored.json` and shown explicitly in Tables 5.3–5.4. Entries marked `†` are flagged **correlator-unstable** (relative correlator MC SE $>10\%$, non-PD jackknife replicate, or $\mathrm{cond}>10^6$). Because exact-shell 6-point tuples at $N=16$ ($D=1180, \mathrm{cond}\sim 1.4\times 10^7$) and exact-shell 4/5-point tuples at $N=64$ become ill-conditioned or intractable, Tables 5.1–5.2 report up to `5pt` and `OC_4F` at exact 8 shells while Section 5.4 explicitly tests binning convergence for `P+B`, `P+B+T`, `+T_exch`, `5pt`, `6pt`, and all `OC`s across $N_{\rm bin}$ up to exact shells at $N=16, 32, 64$.

Field-level `BF-SMC` runs use `n_skies=250` (`200` for $N=8,16,32$ convergence and AA, `80` for $N=64$), `n_part=384` (`640` at $\mathrm{SNR}=10$), yielding `sig_f_se_sky = 6.1–17.3%` and propagated SMC-only SE of `0.1–1.9%` (recovered directly from `F_fl_plug - F_fl`).

### 5.1 Physical $R(k_{\max})$ scan ($b_1=1, b_2=1, \sigma_\varepsilon=0.5$, $z=0$ $\Lambda$CDM, $N=16$, exact 8 $k$-shells, $R \pm \mathrm{SE}_{\rm corr}$)

| $k_{\max}$ | $\eta$ | SNR | $K_{\rm PS}$ | Shape | $\sigma_{\rm FL}$ (sky, SMC SE) | `P+B` | `P+B+T` | `+5pt` | `OC_2L` | `OC_3L` | `OC_3F` | `OC_4F` |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 0.55 | 0.9 | 0.42 | loc | $2.56\text{e}4$ (13.5%, 1.9%) | $2.00\pm 0.06$ | $1.00\pm 0.06$ | $0.95\pm 0.04$ | $3.57\pm 0.30$ | $1.19\pm 0.09$ | $1.13\pm 0.03$ | $1.07\pm 0.08$ |
| 0.10 | 0.55 | 0.9 | 0.42 | eq | $3.14\text{e}4$ (14.2%, 1.8%) | $1.82\pm 0.04$ | $0.99\pm 0.05$ | $0.93\pm 0.03$ | $2.39\pm 0.08$ | $1.13\pm 0.07$ | $1.06\pm 0.02$ | $1.02\pm 0.06$ |
| 0.14 | 0.75 | 1.3 | 1.32 | loc | $1.29\text{e}4$ (16.3%, 0.7%) | $2.31\pm 0.06$ | $1.33\pm 0.06$ | $1.00\pm 0.02$ | $11.38\pm 0.61$ | $1.59\pm 0.08$ | $1.12\pm 0.02$ | $1.06\pm 0.03^\dagger$ |
| 0.14 | 0.75 | 1.3 | 1.32 | eq | $1.57\text{e}4$ (16.7%, 0.7%) | $2.31\pm 0.07$ | $1.33\pm 0.06$ | $1.00\pm 0.02$ | $5.04\pm 0.24$ | $1.53\pm 0.08$ | $1.10\pm 0.01$ | $1.04\pm 0.03^\dagger$ |
| 0.20 | 1.00 | 2.0 | 2.58 | loc | $8.41\text{e}3$ (10.7%, 0.6%) | $3.13\pm 0.10$ | $1.48\pm 0.08$ | $1.09\pm 0.01$ | $5.74\pm 0.33$ | $1.58\pm 0.11$ | $1.06\pm 0.02$ | $0.97\pm 0.02^\dagger$ |
| 0.20 | 1.00 | 2.0 | 2.58 | eq | $1.05\text{e}4$ (10.7%, 0.5%) | $3.10\pm 0.12$ | $1.48\pm 0.08$ | $1.10\pm 0.01$ | $5.27\pm 0.16$ | $1.57\pm 0.11$ | $1.05\pm 0.03$ | $0.97\pm 0.01^\dagger$ |
| 0.30 | 1.34 | 3.2 | 4.03 | loc | $5.38\text{e}3$ (10.7%, 0.7%) | $5.96\pm 0.43$ | $2.00\pm 0.07$ | $1.52\pm 0.04$ | $6.38\pm 0.49$ | $2.10\pm 0.10$ | $1.33\pm 0.04$ | $0.98\pm 0.09^\dagger$ |
| 0.30 | 1.34 | 3.2 | 4.03 | eq | $6.77\text{e}3$ (11.5%, 0.6%) | $5.47\pm 0.42$ | $2.03\pm 0.07$ | $1.54\pm 0.04$ | $6.00\pm 0.46$ | $2.12\pm 0.10$ | $1.33\pm 0.04$ | $0.98\pm 0.09^\dagger$ |
| 0.40 | 1.61 | 4.3 | 4.37 | loc | $5.40\text{e}3$ (9.1%, 1.1%) | $5.28\pm 0.17$ | $1.85\pm 0.09$ | $1.45\pm 0.03$ | $5.42\pm 0.15$ | $1.87\pm 0.10$ | $1.29\pm 0.09$ | $1.01\pm 0.14^\dagger$ |
| 0.40 | 1.61 | 4.3 | 4.37 | eq | $6.99\text{e}3$ (9.0%, 1.1%) | $4.94\pm 0.08$ | $1.85\pm 0.09$ | $1.45\pm 0.03$ | $5.06\pm 0.07$ | $1.88\pm 0.10$ | $1.28\pm 0.07$ | $1.03\pm 0.11^\dagger$ |
| 0.50 | 1.83 | 5.4 | 4.89 | loc | $4.97\text{e}3$ (17.1%, 0.9%) | $7.02\pm 0.26$ | $2.12\pm 0.10$ | $1.62\pm 0.07$ | $7.19\pm 0.29$ | $2.15\pm 0.10$ | $1.51\pm 0.12$ | $1.31\pm 0.05^\dagger$ |
| 0.50 | 1.83 | 5.4 | 4.89 | eq | $6.43\text{e}3$ (17.3%, 0.8%) | $5.82\pm 0.15$ | $2.15\pm 0.11$ | $1.63\pm 0.07$ | $5.86\pm 0.13$ | $2.18\pm 0.11$ | $1.51\pm 0.12$ | $1.31\pm 0.05^\dagger$ |

*(At exact 8 shells, `P+B` drops $4\text{--}11\%$ relative to 4 bins across $k_{\max}=0.10\text{--}0.50$, `P+B+T` drops $2\text{--}6\%$, and `5pt` drops $5\text{--}8\%$. Values slightly below $1.0$ at $k_{\max}=0.10$ [`0.93–0.95` for `5pt`] lie well within the $13.5\text{--}14.2\%$ finite-sky SE of $\sigma_{\rm FL}$.)*

### 5.2 Nonlinearity ($\eta$), SNR, and anti-aliasing controls ($N=16, k_{\max}=0.40$, exact 8 $k$-shells, $R \pm \mathrm{SE}_{\rm corr}$)

| Scan / Control | $\eta$ | SNR | $K_{\rm PS}$ | Shape | $\sigma_{\rm FL}$ (sky, SMC SE) | `P+B` | `P+B+T` | `+5pt` | `OC_2L` | `OC_3L` | `OC_3F` | `OC_4F` |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\eta$ scan | 0.00 | 5.0 | 0.00 | loc | $1.36\text{e}4$ (8.2%, 0.1%) | $0.98\pm 0.01$ | $0.98\pm 0.01$ | $0.98\pm 0.01$ | $1.00\pm 0.01$ | $1.00\pm 0.01$ | $1.00\pm 0.01$ | $1.00\pm 0.01$ |
| $\eta$ scan | 0.00 | 5.0 | 0.00 | eq | $1.71\text{e}4$ (15.3%, 0.4%) | $1.10\pm 0.01$ | $1.09\pm 0.01$ | $1.09\pm 0.01$ | $1.32\pm 0.01$ | $1.32\pm 0.01$ | $1.32\pm 0.01$ | $1.32\pm 0.01$ |
| $\eta$ scan | 0.25 | 5.0 | 0.56 | loc/eq | $6.54/8.97\text{e}3$ (8%) | $2.09\pm 0.01$ / $2.14\pm 0.01$ | $1.41\pm 0.04$ / $1.39\pm 0.04$ | $1.20\pm 0.01$ / $1.18\pm 0.01$ | $2.10\pm 0.01$ / $2.45\pm 0.02$ | $1.43\pm 0.04$ / $1.51\pm 0.05$ | $1.13\pm 0.03$ / $1.16\pm 0.03$ | $1.06\pm 0.11^\dagger$ / $1.08\pm 0.13^\dagger$ |
| $\eta$ scan | 0.50 | 5.0 | 1.79 | loc/eq | $8.83/11.9\text{e}3$ (6–7%) | $1.80\pm 0.02$ / $2.05\pm 0.02$ | $1.21\pm 0.03$ / $1.23\pm 0.04$ | $1.03\pm 0.01$ / $1.02\pm 0.01$ | $1.81\pm 0.02$ / $2.12\pm 0.02$ | $1.24\pm 0.03$ / $1.30\pm 0.04$ | $1.04\pm 0.02$ / $1.04\pm 0.02$ | $1.00\pm 0.06^\dagger$ / $0.99\pm 0.07^\dagger$ |
| $\eta$ scan | 0.75 | 5.0 | 2.85 | loc/eq | $6.57/8.42\text{e}3$ (8%) | $3.65\pm 0.07$ / $4.67\pm 0.15$ | $2.06\pm 0.05$ / $2.08\pm 0.06$ | $1.49\pm 0.04$ / $1.47\pm 0.03$ | $3.94\pm 0.15$ / $4.73\pm 0.19$ | $2.22\pm 0.05$ / $2.21\pm 0.05$ | $1.62\pm 0.07$ / $1.53\pm 0.07$ | $1.27\pm 0.11^\dagger$ / $1.22\pm 0.10^\dagger$ |
| $\eta$ scan | 1.00 | 5.0 | 3.73 | loc/eq | $6.35/7.96\text{e}3$ (8%) | $9.23\pm 0.51$ / $7.84\pm 0.72$ | $1.98\pm 0.14$ / $1.98\pm 0.14$ | $1.38\pm 0.02$ / $1.40\pm 0.02$ | $16.54\pm 2.45^\dagger$ / $9.01\pm 0.91^\dagger$ | $2.10\pm 0.15$ / $2.06\pm 0.15$ | $1.34\pm 0.15^\dagger$ / $1.31\pm 0.14^\dagger$ | $0.89\pm 0.35^\dagger$ / $0.90\pm 0.33^\dagger$ |
| $\eta$ scan | 1.50 | 5.0 | 4.44 | loc/eq | $6.43/8.25\text{e}3$ (8%) | $4.68\pm 0.26$ / $4.10\pm 0.19$ | $1.62\pm 0.08$ / $1.61\pm 0.09$ | $1.29\pm 0.05$ / $1.29\pm 0.05$ | $4.88\pm 0.24$ / $4.27\pm 0.14$ | $1.66\pm 0.08$ / $1.64\pm 0.08$ | $0.98\pm 0.19^\dagger$ / $0.97\pm 0.19^\dagger$ | $0.55\pm 0.29^\dagger$ / $0.54\pm 0.28^\dagger$ |
| $\eta$ scan | 2.00 | 5.0 | 4.69 | loc/eq | $5.52/7.18\text{e}3$ (12%) | $5.09\pm 0.42$ / $4.86\pm 0.33$ | $1.92\pm 0.02$ / $1.94\pm 0.02$ | $1.51\pm 0.03$ / $1.52\pm 0.04$ | $5.16\pm 0.39$ / $4.86\pm 0.31$ | $2.01\pm 0.01$ / $2.04\pm 0.02$ | $1.42\pm 0.02^\dagger$ / $1.41\pm 0.02^\dagger$ | $1.18\pm 0.09^\dagger$ / $1.18\pm 0.08^\dagger$ |
| SNR scan | 1.00 | 2.0 | 2.50 | loc/eq | $9.36/11.3\text{e}3$ (10%) | $7.35\pm 0.33$ / $6.53\pm 0.27$ | $1.54\pm 0.10$ / $1.59\pm 0.09$ | $1.05\pm 0.05$ / $1.10\pm 0.04$ | $11.96\pm 0.79$ / $7.81\pm 0.43$ | $1.59\pm 0.11$ / $1.63\pm 0.10$ | $1.08\pm 0.05$ / $1.08\pm 0.04$ | $0.89\pm 0.11^\dagger$ / $0.92\pm 0.10^\dagger$ |
| SNR scan | 1.00 | 5.0 | 3.67 | loc/eq | $5.51/7.11\text{e}3$ (7%) | $10.01\pm 0.82$ / $8.38\pm 1.15^\dagger$ | $2.44\pm 0.19$ / $2.35\pm 0.19$ | $1.59\pm 0.04$ / $1.56\pm 0.04$ | $19.54\pm 3.72^\dagger$ / $10.38\pm 2.10^\dagger$ | $2.65\pm 0.26$ / $2.52\pm 0.24$ | $1.57\pm 0.16^\dagger$ / $1.46\pm 0.15^\dagger$ | $1.05\pm 0.34^\dagger$ / $1.03\pm 0.32^\dagger$ |
| SNR scan | 1.00 | 10.0 | 3.92 | loc/eq | $4.32/5.49\text{e}3$ (10%) | $12.69\pm 1.40^\dagger$ / $10.38\pm 1.97^\dagger$ | $3.19\pm 0.08$ / $3.09\pm 0.08$ | $1.99\pm 0.03$ / $1.96\pm 0.03$ | $30.02\pm 11.19^\dagger$ / $12.62\pm 2.82^\dagger$ | $3.40\pm 0.12$ / $3.26\pm 0.10$ | $2.14\pm 0.03$ / $2.02\pm 0.03$ | $1.62\pm 0.01^\dagger$ / $1.58\pm 0.01^\dagger$ |
| **Anti-aliased** | 1.00 | 5.0 | **2.06** | loc/eq | $4.74/6.36\text{e}3$ (15%) | **$2.20\pm 0.04$ / $2.03\pm 0.05$** | **$1.71\pm 0.03$ / $1.61\pm 0.03$** | **$1.41\pm 0.02$ / $1.35\pm 0.02$** | $4.14\pm 0.10$ / $3.68\pm 0.09$ | $2.31\pm 0.11$ / $2.09\pm 0.09$ | $1.70\pm 0.06$ / $1.58\pm 0.05$ | $1.44\pm 0.03^\dagger$ / $1.36\pm 0.02^\dagger$ |

*(At $\eta=0.00$, exact-8-shell `P+B` yields $\sigma_{\rm PB} = 1.334\times 10^4$ loc / $1.868\times 10^4$ eq, matching the exact analytical linear-Gaussian $(f_{\rm NL}, b_2)$ bound $\sigma_{\rm exact} = 1.333\times 10^4$ / $1.861\times 10^4$ to $\sigma_{\rm PB}/\sigma_{\rm exact} = 1.0004$ / $1.0041$; the `0.98 ± 0.08` / `1.10 ± 0.17` ratios reflect only the 250-sky finite-ensemble fluctuation of `BF-SMC`.)*

*Replicate consistency at $N=16, k_{\max}=0.40, \eta=1.0, \mathrm{SNR}=5$ (exact 8 shells):* Across the three independent runs sharing this parameter point (`N16_eta1.00`, `N16_eta1_SNR5`, `conv_N16`; 700 total skies), the 5-block CRN exact-shell correlator errors $\sigma_S$ agree tightly: `P+B` gives `[58632, 55091, 55656]` (3.4% SD local, down from 11.9% SD at 4 bins) and `[62340, 59611, 54532]` (6.7% SD equil.), `P+B+T` gives `[12603, 13446, 13855]` (4.8% SD) and `[15789, 16728, 17148]` (4.2% SD), and `P+B+T+5` gives `[8741, 8733, 8751]` (0.1% SD) and `[11121, 11094, 10998]` (0.6% SD). Pooling all 700 skies gives $\sigma_{\rm FL}^{\rm loc}=5469\pm 280$, $\sigma_{\rm FL}^{\rm eq}=6971\pm 352$, and exact-8-shell pooled ratios: `P+B` $=10.32\pm 0.55_{\rm corr}\,(0.76_{\rm tot})$ / $8.44\pm 0.53_{\rm corr}\,(0.68_{\rm tot})$, `P+B+T` $=2.43\pm 0.10\,(0.16)$ / $2.37\pm 0.10\,(0.16)$, `5pt` $=1.60\pm 0.02\,(0.09)$ / $1.59\pm 0.02\,(0.08)$, `OC_3rd_full` $=1.64\pm 0.09\,(0.13)$ / $1.55\pm 0.08\,(0.12)$, `OC_4th_full` $=1.15\pm 0.18\,(0.19)^\dagger$ / $1.13\pm 0.17\,(0.18)^\dagger$.

### 5.3 Grid-size convergence ($N = 8, 16, 32, 64$, $k_{\max}=0.40, \eta=1.0, \mathrm{SNR}=5$, exact $k$-shells, $R \pm \mathrm{SE}_{\rm corr}\,(\mathrm{SE}_{\rm tot})$)

| $N$ | Exact shells | $R_{\rm skies}$ | Shape | `P+B` ($D$) | `P+B+T` ($D$) | `+5pt` | `OC_2L` | `OC_3L` | `OC_3F` |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 8 | 4 | 200 | loc | $39.17\pm 16.91\,(17.57)^\dagger$ (9) | $2.84\pm 0.23\,(0.42)$ (25) | $1.86\pm 0.05\,(0.23)$ | $53.55\pm 48.77^\dagger$ | $2.82\pm 0.21\,(0.40)$ | $2.08\pm 0.05\,(0.26)$ |
| 8 | 4 | 200 | eq | $18.41\pm 4.07\,(4.61)^\dagger$ (9) | $2.75\pm 0.21\,(0.39)$ (25) | $1.83\pm 0.05\,(0.22)$ | $19.02\pm 4.31^\dagger$ | $2.74\pm 0.18\,(0.37)$ | $2.01\pm 0.05\,(0.24)$ |
| 16 | 8 | 200 | loc | $11.74\pm 1.49\,(2.08)^\dagger$ (29) | $2.92\pm 0.20\,(0.41)$ (134) | $1.85\pm 0.06\,(0.24)$ | $18.17\pm 3.27^\dagger$ | $3.12\pm 0.26\,(0.47)$ | $2.04\pm 0.17\,(0.30)$ |
| 16 | 8 | 200 | eq | $9.03\pm 0.78\,(1.39)$ (29) | $2.84\pm 0.21\,(0.42)$ (134) | $1.82\pm 0.05\,(0.24)$ | $10.23\pm 0.52\,(1.40)$ | $2.99\pm 0.26\,(0.46)$ | $1.93\pm 0.15\,(0.29)$ |
| 32 | 16 | 200 | loc | $4.83\pm 0.09\,(0.36)$ (101) | $2.32\pm 0.10\,(0.20)$ (860) | — | $18.96\pm 3.22^\dagger$ | $2.73\pm 0.16\,(0.25)$ | $1.53\pm 0.11\,(0.15)^\dagger$ |
| 32 | 16 | 200 | eq | $4.28\pm 0.05\,(0.31)$ (101) | $2.28\pm 0.10\,(0.19)$ (860) | — | $5.98\pm 0.18\,(0.46)$ | $2.53\pm 0.13\,(0.22)$ | $1.47\pm 0.09\,(0.14)^\dagger$ |
| 64 | 32 | 80 | loc | $3.82\pm 0.07\,(0.50)$ (373) | *(see Sec. 5.4)* | *(see Sec. 5.4)* | $8.21\pm 0.50\,(1.17)$ | $2.83\pm 0.08\,(0.37)$ | $1.56\pm 0.07\,(0.22)^\dagger$ |
| 64 | 32 | 80 | eq | $3.49\pm 0.04\,(0.40)$ (373) | *(see Sec. 5.4)* | *(see Sec. 5.4)* | $4.71\pm 0.11\,(0.55)$ | $2.54\pm 0.05\,(0.30)$ | $1.49\pm 0.05\,(0.18)^\dagger$ |

*(At $N=8$ and $N=16$, few available triangle shapes still produce $(b_2, f_{\rm NL})$ collinearity in `P+B` even with exact $k$-shells; once $N\ge 32$, exact-shell `P+B` stabilizes cleanly to $3.82/3.49$ at $N=64$ with $1.1\text{--}1.9\%$ correlator MC SE.)*

### 5.4 1D $k$-bin convergence to exact shells ($N=64$, $N=32$, pooled $N=16$, and $k_{\max}=0.50$, $R \pm \mathrm{SE}_{\rm corr}\,(\mathrm{SE}_{\rm tot})$)

To isolate binning compression across both `P+B` and higher-order correlators (including `P+B+T`, `+T_exch`, `5pt`, `6pt`, and `OC`s), we sweep $N_{\rm bin}$ from $4$ up to exact $k$-shells on identical stored full-map `BF-SMC` errors (`150k–200k` Cov, `60k–100k` antithetic CRN derivs):

| Case (Exact shells) | $N_{\rm bin}$ | `P+B` $D$ | `P+B+T` $D$ | `P+B` (loc / eq) | `P+B+T` (loc / eq) | `+5pt` (loc / eq) | `+6pt` (loc / eq) | `OC_3F` (loc / eq) |
|---|---:|---:|---:|---|---|---|---|---|
| $N=64, \eta=1$ (32) | 4 | 18 | 51 | $5.39\pm 0.15\,(0.71)$ / $4.41\pm 0.09\,(0.52)$ | $2.62\pm 0.06\,(0.35)$ / $2.52\pm 0.06\,(0.30)$ | $2.06\pm 0.04\,(0.27)$ / $2.00\pm 0.03\,(0.23)$ | $1.55\pm 0.06^\dagger$ / $1.54\pm 0.06^\dagger$ | $1.71\pm 0.09^\dagger$ / $1.72\pm 0.07^\dagger$ |
| $N=64, \eta=1$ (32) | 6 | 39 | 152 | $4.51\pm 0.08\,(0.59)$ / $3.94\pm 0.06\,(0.46)$ | $2.50\pm 0.09\,(0.34)$ / $2.41\pm 0.07\,(0.29)$ | $1.90\pm 0.03\,(0.25)$ / $1.86\pm 0.02\,(0.21)$ | $1.49\pm 0.06^\dagger$ / $1.48\pm 0.04^\dagger$ | $1.80\pm 0.06^\dagger$ / $1.75\pm 0.05^\dagger$ |
| $N=64, \eta=1$ (32) | 8 | 60 | 317 | $4.26\pm 0.11\,(0.56)$ / $3.71\pm 0.06\,(0.43)$ | $2.72\pm 0.17\,(0.39)$ / $2.60\pm 0.15\,(0.34)$ | **$1.88\pm 0.07\,(0.25)$ / $1.87\pm 0.06\,(0.22)$** | — | $1.87\pm 0.05^\dagger$ / $1.78\pm 0.04^\dagger$ |
| $N=64, \eta=1$ (32) | 12 | 132 | 987 | $3.94\pm 0.13\,(0.53)$ / $3.55\pm 0.09\,(0.42)$ | $2.56\pm 0.14\,(0.36)$ / $2.46\pm 0.13\,(0.31)$ | — | — | $1.85\pm 0.11^\dagger$ / $1.75\pm 0.10^\dagger$ |
| $N=64, \eta=1$ (32) | 16 | 192 | 2023 | $3.80\pm 0.05\,(0.49)$ / $3.41\pm 0.02\,(0.39)$ | **$2.32\pm 0.05\,(0.30)$ / $2.23\pm 0.04\,(0.26)$** | — | — | $1.71\pm 0.04^\dagger$ / $1.61\pm 0.03^\dagger$ |
| **$N=64, \eta=1$ (32)** | **32 (ex)** | **373** | — | **$3.72\pm 0.07\,(0.49)$ / $3.41\pm 0.04\,(0.40)$** | — | — | — | **$1.58\pm 0.07\,(0.22)$ / $1.50\pm 0.05\,(0.18)$** |
| $N=32, \eta=1$ (16) | 4 | 18 | 51 | $5.65\pm 0.32\,(0.52)$ / $4.81\pm 0.28\,(0.44)$ | $2.50\pm 0.10\,(0.20)$ / $2.43\pm 0.09\,(0.20)$ | $1.83\pm 0.11\,(0.17)$ / $1.81\pm 0.09\,(0.16)$ | — | $1.61\pm 0.09\,(0.15)$ / $1.61\pm 0.09\,(0.14)$ |
| $N=32, \eta=1$ (16) | 6 | 36 | 143 | $5.38\pm 0.25\,(0.46)$ / $4.67\pm 0.24\,(0.41)$ | $2.42\pm 0.10\,(0.20)$ / $2.39\pm 0.10\,(0.20)$ | $1.67\pm 0.03\,(0.12)$ / $1.69\pm 0.03\,(0.12)$ | — | $1.63\pm 0.03\,(0.12)$ / $1.61\pm 0.03\,(0.12)$ |
| $N=32, \eta=1$ (16) | 8 | 53 | 286 | $5.06\pm 0.19\,(0.41)$ / $4.48\pm 0.10\,(0.33)$ | $2.41\pm 0.11\,(0.21)$ / $2.37\pm 0.11\,(0.20)$ | **$1.59\pm 0.03\,(0.12)$ / $1.59\pm 0.03\,(0.12)$** | — | $1.60\pm 0.02\,(0.12)$ / $1.55\pm 0.02\,(0.11)$ |
| $N=32, \eta=1$ (16) | 12 | 86 | 640 | $4.80\pm 0.12\,(0.37)$ / $4.39\pm 0.14\,(0.34)$ | $2.36\pm 0.04\,(0.18)$ / $2.33\pm 0.04\,(0.17)$ | — | — | $1.68\pm 0.07^\dagger$ / $1.63\pm 0.06^\dagger$ |
| **$N=32, \eta=1$ (16)** | **16 (ex)** | **101** | **860** | **$4.67\pm 0.25\,(0.42)$ / $4.14\pm 0.13\,(0.32)$** | **$2.14\pm 0.07\,(0.17)$ / $2.12\pm 0.07\,(0.16)$** | — | — | **$1.55\pm 0.03\,(0.12)$ / $1.48\pm 0.03\,(0.11)$** |
| $N=16$ pool (8) | 4 | 16 | 47 | $11.06\pm 1.90^\dagger$ / $8.80\pm 1.33^\dagger$ | $2.46\pm 0.20\,(0.24)$ / $2.41\pm 0.19\,(0.22)$ | $1.64\pm 0.03\,(0.09)$ / $1.65\pm 0.03\,(0.09)$ | $1.37\pm 0.07^\dagger$ / $1.34\pm 0.08^\dagger$ | $1.78\pm 0.12$ / $1.73\pm 0.12$ |
| $N=16$ pool (8) | 6 | 25 | 102 | $8.71\pm 0.84\,(0.95)$ / $7.22\pm 0.41\,(0.55)$ | $2.84\pm 0.22\,(0.27)$ / $2.77\pm 0.20\,(0.24)$ | $1.66\pm 0.04\,(0.09)$ / $1.64\pm 0.03\,(0.09)$ | $1.31\pm 0.04^\dagger$ / $1.32\pm 0.04^\dagger$ | $1.81\pm 0.03^\dagger$ / $1.76\pm 0.03^\dagger$ |
| **$N=16$ pool (8)** | **8 (ex)** | **29** | **134** | **$8.47\pm 0.91^\dagger$ / $6.96\pm 0.49\,(0.60)$** | **$2.56\pm 0.09\,(0.16)$ / $2.48\pm 0.07\,(0.15)$** | **$1.58\pm 0.03\,(0.09)$ / $1.58\pm 0.03\,(0.09)$** | **$1.23\pm 0.06^\dagger$ / $1.23\pm 0.07^\dagger$** | **$1.77\pm 0.07$ / $1.67\pm 0.07$** |
| $N=16, k_{0.5}$ (8) | 4 | 16 | 47 | $8.32\pm 0.56\,(1.53)$ / $7.09\pm 0.45\,(1.31)$ | $2.44\pm 0.12\,(0.43)$ / $2.49\pm 0.14\,(0.46)$ | $1.80\pm 0.02\,(0.31)$ / $1.81\pm 0.02\,(0.32)$ | $1.36\pm 0.09^\dagger$ / $1.35\pm 0.10^\dagger$ | $1.52\pm 0.04$ / $1.52\pm 0.04$ |
| **$N=16, k_{0.5}$ (8)** | **8 (ex)** | **29** | **134** | **$7.88\pm 0.68\,(1.51)$ / $6.28\pm 0.38\,(1.16)$** | **$2.18\pm 0.22^\dagger$ / $2.20\pm 0.24^\dagger$** | **$1.68\pm 0.01\,(0.29)$ / $1.70\pm 0.02\,(0.30)$** | **$1.18\pm 0.27^\dagger$ / $1.17\pm 0.27^\dagger$** | **$1.62\pm 0.35^\dagger$ / $1.61\pm 0.35^\dagger$** |

*Key binning findings:*
1. **Large 4-bin compression loss in `P+B`:** On 1D $N=64$, going from $N_{\rm bin}=4$ to all 32 exact shells cuts `P+B` by **$31\%$ local** ($5.39\to 3.72$, independent Table 5.3 seed $3.82$) and **$23\%$ equilateral** ($4.41\to 3.41$, Table 5.3 seed $3.49$), converging already by $N_{\rm bin}=16$ ($3.80/3.41$). On 1D $N=32$, going from 4 bins to exact 16 shells cuts `P+B` by $14\text{--}17\%$.
2. **Moderate but real binning shift in higher orders:** Going from $N_{\rm bin}=4$ to finer bins lowers `P+B+T` by $11\text{--}14\%$ on $N=64$ ($2.62/2.52 \to 2.32/2.23$ at $N_{\rm bin}=16$) and $13\text{--}14\%$ on $N=32$ ($2.50/2.43 \to 2.14/2.12$ at exact 16 shells), lowers `5pt` by $7\text{--}13\%$ at $N_{\rm bin}=8$ ($2.06/2.00 \to 1.88/1.87$ on $N=64$; $1.83/1.81 \to 1.59/1.59$ on $N=32$), and lowers `OC_3rd_full` by $8\text{--}13\%$ at exact shells ($1.71/1.72 \to 1.58/1.50$ on $N=64$; $1.61/1.61 \to 1.55/1.48$ on $N=32$). At $N=16$ exact 8 shells, adding `P+B+T_exch` ($D=364$, only 10 independent combinations beyond `P+B+T`) changes `P+B+T` by $\le 0.01$ ($2.56/2.48 \to 2.55/2.47$ pooled; $2.18/2.20 \to 2.18/2.20$ at $k_{\max}=0.50$), while `6pt` ($D=1180, \mathrm{cond}\sim 1.4\times 10^7$) is ill-conditioned and flagged `†`.
3. **Physical conclusion preserved:** Even with zero binning loss in `P+B` and fine/exact binning in higher correlators, a large deeply nonlinear gap remains (`P+B` $\approx 3.4\text{--}3.8\times$ at 1D $N=64$, `P+B+T` $\approx 2.2\text{--}2.3\times$, `5pt` $\approx 1.9\times$, `OC_3rd_full` $\approx 1.5\text{--}1.6\times$).

### 5.5 Diagnostic notes on correlator-side Monte Carlo stability

- **Empirical covariance sample-size ($N_{\rm cov}$) & Hartlap stability at high $D$ (`--ncov-check`):** Because Hartlap's $(N_{\rm cov}-D-2)/(N_{\rm cov}-1)$ factor is exact only for Gaussian summaries, we verified 1D $N=64$ exact 32-shell `P+B` ($D=373$) across an $8\times$ span in $N_{\rm cov}$ (`50k/40k` $\to$ `100k/80k` $\to$ `200k/120k` $\to$ `400k/200k` cov/deriv draws; stored in `ncov_conv_1d_N64`): `P+B` remains flat at `3.732±0.141 / 3.489±0.117` $\to$ `3.896±0.104 / 3.489±0.073` $\to$ `3.737±0.055 / 3.402±0.043` $\to$ **`3.861±0.037 / 3.462±0.021`** (`hartlap = 0.9991`), confirming zero systematic finite-$N_{\rm cov}$ bias. On 1D $N=64$, $N_{\rm bin}=4, 8, 16, 32$ form strictly nested dyadic partitions (`8, 4, 2, 1` shells/bin), so the minor upward excursion of `P+B+T` at $N_{\rm bin}=8$ (`2.72±0.17` vs `2.62±0.06` at $N_{\rm bin}=4$) is a $0.55\sigma$ heavy-tail sampling fluctuation.
- **Heavy-tail moment variance (`OC_4th_full`, `P+B+T+5+6`, and `N16_eta1.50` high-order rows):** `OC_44` is quadratic in $y^4$, so its empirical covariance involves 16th–32nd Gaussian moments when $\eta\ge 1$. Even with $150\text{k}\text{--}200\text{k}$ covariance draws and antithetic CRN derivatives, `OC_4th_full` reaches condition numbers $2\times 10^6\text{--}10^9$ and correlator MC SEs up to $28\text{--}53\%$ (producing noisy sub-unity values such as $0.55\pm 0.29^\dagger$ at $\eta=1.50$ or non-PD jackknife replicates on `conv_N64` $D=320$, whereas the independent bin-scan seed yields $1.16\pm 0.13^\dagger / 1.14\pm 0.11^\dagger$). Every such unstable entry is flagged `†` and should not be interpreted as a converged Fisher bound.
- **Comparison with original score-function estimator:** Replacing the original score-function $J_{f_{\rm NL}}$ and unsplit $10\text{k}$ nuisance finite differences with 5-block antithetic CRN eliminated downward $\sigma_S$ bias and cut seed-to-seed SD across the three $N=16, \eta=1, \mathrm{SNR}=5$ replicates at exact 8 shells to $3.4\text{--}6.7\%$ (`P+B`), $4.2\text{--}4.8\%$ (`P+B+T`), and $0.1\text{--}0.6\%$ (`5pt`).

---

## 6. Experiment 4: 3D Cubic Colored $\Lambda$CDM Grids and Physics Extensions

We extend the full matched-mode, 4-parameter marginalized analysis to 3D periodic $\Lambda$CDM grids (`L=36.0 Mpc/h` at $4^3$, `k_f=0.175`, `k_max=0.605 h/Mpc`, $\sigma_\delta=1.058$, `n_part=384`) using **exact spherical $k$-shells** ($N_{\rm bin}=3$ exact shells on $3^3$, $N_{\rm bin}=9$ exact shells on $4^3$ and $5^3$; on all three grids, every distinct $|\mathbf{k}|$ shell is a single cubic-symmetry orbit of $(|m_x|,|m_y|,|m_z|)$, so exact-shell `P+B` captures 100% of isotropic power-spectrum and bispectrum configurations with zero binning loss). All main 3D summaries use 5-block antithetic CRN with $150\text{k}$ total covariance draws and $80\text{k}$ antithetic derivative evaluations ($125\text{k}/60\text{k}$ in the binning convergence scans of Sec. 6.3). Exact-shell summary dimensions on $4^3$ (9 shells) are $D=9$ (`P`), $52$ (`P+B`), $241$ (`P+B+T`), $941$ (`P+B+T_exch`, $\mathrm{rank}=517$), $18$ (`OC_2nd_LO`), $27$ (`OC_2nd_full`), $36$ (`OC_3rd_LO`), $54$ (`OC_3rd_full`), and $90$ (`OC_4th_full`); on $5^3$ (9 shells), `P+B` has $D=95$ and `P+B+T` has $D=535$. Tables below quote $R \pm \mathrm{SE}_{\rm corr}\,(\mathrm{SE}_{\rm tot})$.

### 6.1 3D $4^3$ nonlinearity scan (exact 9 spherical $k$-shells, $\mathrm{SNR}\approx 5$, `n_skies=80`, `120` at $\eta=0.99$)

| $\eta_{\rm eff}$ | Shape | $\sigma_{\rm FL}$ (sky SE) | `P+B` | `P+B+T` | `OC_2L` | `OC_2F` | `OC_3L` | `OC_3F` | `OC_4F` | $\ln Z$ RMSE | flip acc |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | loc | $1.77\text{e}4$ (9.3%) | $0.89\pm 0.00\,(0.08)$ | $0.89\pm 0.00\,(0.08)$ | $1.36\pm 0.00\,(0.13)$ | $1.36\pm 0.00\,(0.13)$ | $1.36\pm 0.00\,(0.13)$ | $1.35\pm 0.00\,(0.13)$ | $1.34\pm 0.00\,(0.13)$ | 0.315 | 0.000 |
| 0.00 | eq | $1.00\text{e}4$ (10.1%) | $1.02\pm 0.00\,(0.10)$ | $1.02\pm 0.00\,(0.10)$ | $1.98\pm 0.01\,(0.20)$ | $1.98\pm 0.01\,(0.20)$ | $1.98\pm 0.01\,(0.20)$ | $1.97\pm 0.01\,(0.20)$ | $1.95\pm 0.01\,(0.20)$ | 0.315 | 0.000 |
| 0.49 | loc | $4.41\text{e}3$ (13.1%) | $3.72\pm 0.05\,(0.49)$ | $1.87\pm 0.01\,(0.24)$ | $7.47\pm 0.10\,(0.98)$ | $2.29\pm 0.02\,(0.30)$ | $2.25\pm 0.01\,(0.29)$ | $1.31\pm 0.01\,(0.17)$ | $1.12\pm 0.00\,(0.15)^\dagger$ | 0.426 | 0.104 |
| 0.49 | eq | $7.96\text{e}3$ (8.9%) | $1.97\pm 0.01\,(0.18)$ | $1.52\pm 0.01\,(0.13)$ | $5.23\pm 0.04\,(0.47)$ | $2.35\pm 0.02\,(0.21)$ | $2.32\pm 0.02\,(0.21)$ | $1.41\pm 0.01\,(0.13)$ | $1.22\pm 0.01\,(0.11)^\dagger$ | 0.426 | 0.104 |
| 0.99 | loc | $3.21\text{e}3$ (8.8%) | $2.76\pm 0.04\,(0.25)$ | $1.83\pm 0.03\,(0.17)$ | $4.71\pm 0.07\,(0.42)$ | $2.86\pm 0.05\,(0.26)$ | $2.45\pm 0.07\,(0.23)$ | $1.55\pm 0.03\,(0.14)^\dagger$ | $1.25\pm 0.04\,(0.12)^\dagger$ | 0.432 | 0.342 |
| 0.99 | eq | $6.87\text{e}3$ (8.3%) | $3.17\pm 0.02\,(0.27)$ | $1.82\pm 0.03\,(0.15)$ | $4.30\pm 0.03\,(0.36)$ | $2.52\pm 0.02\,(0.21)$ | $2.16\pm 0.05\,(0.19)$ | $1.40\pm 0.02\,(0.12)^\dagger$ | $1.14\pm 0.03\,(0.10)^\dagger$ | 0.432 | 0.342 |
| 1.48 | loc | $2.33\text{e}3$ (22.1%) | $3.24\pm 0.04\,(0.72)$ | $2.33\pm 0.03\,(0.52)$ | $3.91\pm 0.08\,(0.87)$ | $3.26\pm 0.08\,(0.72)$ | $2.71\pm 0.04\,(0.60)$ | $2.03\pm 0.06\,(0.45)^\dagger$ | $1.70\pm 0.24\,(0.45)^\dagger$ | 0.401 | 0.438 |
| 1.48 | eq | $4.65\text{e}3$ (28.2%) | $4.00\pm 0.08\,(1.13)$ | $2.50\pm 0.04\,(0.71)$ | $4.19\pm 0.09\,(1.19)$ | $3.33\pm 0.09\,(0.94)$ | $2.74\pm 0.04\,(0.77)$ | $2.06\pm 0.05\,(0.58)^\dagger$ | $1.72\pm 0.23\,(0.54)^\dagger$ | 0.401 | 0.438 |

*(At $\eta=0.00$, exact-9-shell `P+B` yields $\sigma_{\rm PB} = 1.572\times 10^4$ loc / $1.018\times 10^4$ eq, matching the exact analytical linear-Gaussian $(f_{\rm NL}, b_2)$ Fisher bound $\sigma_{\rm exact} = 1.582\times 10^4$ / $1.020\times 10^4$ to $\sigma_{\rm PB}/\sigma_{\rm exact} = 0.994$ / $0.999$—eliminating the $12\text{--}22\%$ binning loss of the previous 4-bin estimate; the $0.89\pm 0.08$ local ratio reflects the $+1.3\sigma$ finite-sky fluctuation of the 80-sky `BF-SMC` ensemble. At $\eta=0.99$, adding the exact-shell exchange-momentum trispectrum channel `P+B+T_exch` [$D=941, \mathrm{rank}=517$] lowers `P+B+T` only slightly from $1.83\pm 0.03$ / $1.82\pm 0.03$ to $1.79\pm 0.03\,(0.16)$ loc / $1.76\pm 0.02\,(0.15)$ eq, confirming that the $\sim 1.8\times$ trispectrum gap is not an artifact of shell-averaging the quadrilateral diagonal $q=|\mathbf{k}_1+\mathbf{k}_2|$. Correlator MC SEs on `P+B`, `P+B+T`, and `OC_3rd_full` are $0.6\text{--}3.0\%$; at $\eta\ge 0.99$, `OC_3rd_full` is flagged `†` due to $\mathrm{cond}\approx 1.6\times 10^6$ slightly exceeding $10^6$, and `OC_4th_full` has $\mathrm{cond}\sim 5\times 10^8$.)*

### 6.2 3D grid-size convergence (exact spherical $k$-shells, $k_{\rm Nyq}=0.35\,h/\mathrm{Mpc}$, $\eta_{\rm eff}\approx 0.99$, $\mathrm{SNR}\approx 5$)

| Grid ($N$) | $L$ [$h^{-1}\mathrm{Mpc}$] | $k_{\max}$ | $R_{\rm skies}$ | Exact shells | Shape | $\sigma_{\rm FL}$ (sky SE) | `P+B` | `P+B+T` | `OC_2L` | `OC_3L` | `OC_3F` | `OC_4F` | $\ln Z$ RMSE |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $3^3$ (27) | 26.93 | 0.404 | 100 | 3 | loc | $6.30\text{e}3$ (11.0%) | $5.12\pm 0.14\,(0.58)$ | $2.52\pm 0.28\,(0.39)^\dagger$ | $7.64\pm 0.34\,(0.91)$ | $2.79\pm 0.35\,(0.47)^\dagger$ | $1.58\pm 0.09\,(0.20)^\dagger$ | $1.26\pm 0.12\,(0.18)^\dagger$ | 0.266 |
| $3^3$ (27) | 26.93 | 0.404 | 100 | 3 | eq | $8.16\text{e}3$ (10.6%) | $7.18\pm 0.39\,(0.86)$ | $2.70\pm 0.31\,(0.42)^\dagger$ | $9.74\pm 0.75\,(1.28)$ | $2.91\pm 0.38\,(0.49)^\dagger$ | $1.60\pm 0.09\,(0.19)^\dagger$ | $1.28\pm 0.11\,(0.18)^\dagger$ | 0.266 |
| $4^3$ (64) | 36.00 | 0.605 | 120 | 9 | loc | $3.21\text{e}3$ (8.8%) | $2.76\pm 0.04\,(0.25)$ | $1.83\pm 0.03\,(0.17)$ | $4.71\pm 0.07\,(0.42)$ | $2.45\pm 0.07\,(0.23)$ | $1.55\pm 0.03\,(0.14)^\dagger$ | $1.25\pm 0.04\,(0.12)^\dagger$ | 0.432 |
| $4^3$ (64) | 36.00 | 0.605 | 120 | 9 | eq | $6.87\text{e}3$ (8.3%) | $3.17\pm 0.02\,(0.27)$ | $1.82\pm 0.03\,(0.15)$ | $4.30\pm 0.03\,(0.36)$ | $2.16\pm 0.05\,(0.19)$ | $1.40\pm 0.02\,(0.12)^\dagger$ | $1.14\pm 0.03\,(0.10)^\dagger$ | 0.432 |
| $5^3$ (125) | 44.88 | 0.485 | 25 | 9 | loc | $2.34\text{e}3$ (24.1%) | $2.42\pm 0.02\,(0.58)$ | $1.69\pm 0.03\,(0.41)$ | $4.10\pm 0.06\,(0.99)$ | $2.26\pm 0.06\,(0.55)$ | $1.41\pm 0.05\,(0.35)^\dagger$ | $1.14\pm 0.06\,(0.28)^\dagger$ | 0.544 |
| $5^3$ (125) | 44.88 | 0.485 | 25 | 9 | eq | $5.01\text{e}3$ (19.8%) | $3.55\pm 0.05\,(0.70)$ | $1.83\pm 0.05\,(0.36)$ | $5.69\pm 0.06\,(1.13)$ | $2.12\pm 0.07\,(0.43)$ | $1.25\pm 0.05\,(0.25)^\dagger$ | $1.00\pm 0.05\,(0.20)^\dagger$ | 0.544 |

*(With exact spherical $k$-shells, correlator MC SEs on `P+B` and `P+B+T` at $4^3$ and $5^3$ are $0.6\text{--}2.7\%$, while $5^3$ total SE is dominated by its $R=25$ sky ensemble. Moving from 4 bins to exact 9 shells lowers `P+B` by $13\%$ loc / $24\%$ eq on $4^3$ and $9\%$ loc / $23\%$ eq on $5^3$, and lowers `P+B+T` by $9\text{--}10\%$ on $4^3$ and $6\text{--}7\%$ on $5^3$.)*

### 6.3 3D $k$-bin convergence to exact spherical shells ($4^3$ and $5^3$, $\eta=0.99$, $\mathrm{SNR}=5$, $R \pm \mathrm{SE}_{\rm corr}\,(\mathrm{SE}_{\rm tot})$)

| Grid | $N_{\rm bin}$ | `P+B` $D$ | `P+B+T` $D$ | `P+B` (loc / eq) | `P+B+T` (loc / eq) | `+T_exch` (loc / eq) | `OC_2L` (loc / eq) | `OC_3L` (loc / eq) | `OC_3F` (loc / eq) | `OC_4F` (loc / eq) |
|---|---:|---:|---:|---|---|---|---|---|---|---|
| $4^3$ | 3 | 13 | 28 | $3.20\pm 0.04\,(0.29)$ / $4.10\pm 0.10\,(0.36)$ | $2.11\pm 0.05\,(0.19)$ / $2.03\pm 0.06\,(0.18)$ | — | $5.72\pm 0.13$ / $4.78\pm 0.11$ | $2.52\pm 0.11$ / $2.21\pm 0.09$ | $1.60\pm 0.03$ / $1.45\pm 0.03$ | $1.28\pm 0.01^\dagger$ / $1.17\pm 0.01^\dagger$ |
| $4^3$ | 4 | 20 | 53 | $3.13\pm 0.05\,(0.28)$ / $4.09\pm 0.08\,(0.35)$ | $1.97\pm 0.01\,(0.18)$ / $1.99\pm 0.02\,(0.17)$ | $1.88\pm 0.01$ / $1.90\pm 0.02$ | $5.76\pm 0.19$ / $5.05\pm 0.17$ | $2.45\pm 0.02$ / $2.17\pm 0.01$ | $1.57\pm 0.02$ / $1.43\pm 0.02$ | $1.28\pm 0.02^\dagger$ / $1.17\pm 0.02^\dagger$ |
| $4^3$ | 5 | 27 | 83 | $3.03\pm 0.04\,(0.27)$ / $3.91\pm 0.01\,(0.33)$ | $2.14\pm 0.07\,(0.20)$ / $2.18\pm 0.09\,(0.20)$ | — | $5.54\pm 0.07$ / $4.76\pm 0.03$ | $2.82\pm 0.15$ / $2.44\pm 0.11$ | $1.66\pm 0.02^\dagger$ / $1.50\pm 0.02^\dagger$ | $1.29\pm 0.01^\dagger$ / $1.18\pm 0.01^\dagger$ |
| $4^3$ | 6 | 35 | 127 | $2.76\pm 0.04\,(0.25)$ / $3.26\pm 0.05\,(0.28)$ | $1.87\pm 0.02\,(0.17)$ / $1.86\pm 0.03\,(0.16)$ | $1.81\pm 0.02$ / $1.80\pm 0.02$ | $4.90\pm 0.09$ / $4.44\pm 0.07$ | $2.43\pm 0.03$ / $2.15\pm 0.04$ | $1.49\pm 0.03^\dagger$ / $1.35\pm 0.03^\dagger$ | $1.12\pm 0.12^\dagger$ / $1.03\pm 0.10^\dagger$ |
| $4^3$ | 8 | 47 | 211 | $2.69\pm 0.01\,(0.24)$ / $3.18\pm 0.02\,(0.27)$ | $1.81\pm 0.02\,(0.16)$ / $1.81\pm 0.02\,(0.15)$ | — | $4.72\pm 0.04$ / $4.49\pm 0.07$ | $2.38\pm 0.05$ / $2.12\pm 0.04$ | $1.58\pm 0.01^\dagger$ / $1.43\pm 0.01^\dagger$ | $1.25\pm 0.01^\dagger$ / $1.14\pm 0.01^\dagger$ |
| **$4^3$** | **9 (exact)** | **52** | **241** | **$2.74\pm 0.04\,(0.25)$ / $3.20\pm 0.07\,(0.28)$** | **$1.86\pm 0.03\,(0.17)$ / $1.84\pm 0.03\,(0.16)$** | **$1.82\pm 0.02$ / $1.78\pm 0.03$** | **$4.60\pm 0.10$ / $4.37\pm 0.09$** | **$2.43\pm 0.07$ / $2.16\pm 0.06$** | **$1.55\pm 0.05^\dagger$ / $1.41\pm 0.04^\dagger$** | **$1.26\pm 0.04^\dagger$ / $1.15\pm 0.03^\dagger$** |
| $5^3$ | 4 | 23 | 58 | $2.66\pm 0.02\,(0.64)$ / $4.47\pm 0.07\,(0.89)$ | $1.87\pm 0.04\,(0.45)$ / $2.06\pm 0.08\,(0.41)$ | — | $4.66\pm 0.08$ / $6.16\pm 0.12$ | $2.40\pm 0.09$ / $2.24\pm 0.09$ | $1.49\pm 0.02$ / $1.31\pm 0.02$ | $1.17\pm 0.01^\dagger$ / $1.02\pm 0.01^\dagger$ |
| $5^3$ | 6 | 40 | 153 | $2.44\pm 0.03\,(0.59)$ / $3.71\pm 0.04\,(0.73)$ | $1.70\pm 0.04\,(0.41)$ / $1.84\pm 0.05\,(0.37)$ | — | $4.01\pm 0.05$ / $5.64\pm 0.13$ | $2.23\pm 0.07$ / $2.08\pm 0.07$ | $1.44\pm 0.06^\dagger$ / $1.27\pm 0.05^\dagger$ | $1.15\pm 0.05^\dagger$ / $1.01\pm 0.04^\dagger$ |
| **$5^3$** | **9 (exact)** | **95** | **535** | **$2.42\pm 0.01\,(0.58)$ / $3.54\pm 0.04\,(0.70)$** | **$1.69\pm 0.03\,(0.41)$ / $1.83\pm 0.05\,(0.37)$** | — | **$4.09\pm 0.05$ / $5.66\pm 0.11$** | **$2.29\pm 0.09$ / $2.13\pm 0.09$** | **$1.55\pm 0.12^\dagger$ / $1.36\pm 0.10^\dagger$** | **$1.19\pm 0.06^\dagger$ / $1.04\pm 0.05^\dagger$** |

Binning compression at $N_{\rm bin}=4$ inflated `P+B` substantially (by $14\%$ loc / $28\%$ eq on $4^3$ and $10\%$ loc / $26\%$ eq on $5^3$) and `P+B+T` moderately (by $6\text{--}13\%$), whereas `OC_3rd_full` shifted by only $1\text{--}4\%$. Note that on $4^3$, linear bin edges at $N_{\rm bin}=5$ (`[[0,1],[2],[3,4,5],[6],[7,8]]`) are not a nested refinement of $N_{\rm bin}=4$ (`[[0,1],[2,3],[4,5,6],[7,8]]`), explaining the small non-monotonic bump in `P+B+T` at $N_{\rm bin}=5$, whereas $N_{\rm bin}=8\to 9$ is strictly nested and converged. By $N_{\rm bin}=6\to 8\to 9$ (exact shells), every summary converges cleanly (independent seeds for $4^3$ exact 9 shells in Table 6.1 and Table 6.3 agree to $\le 0.03$ across `P+B` and `P+B+T`). Direct $N_{\rm cov}$ sample-size convergence tests (`--ncov-check`, stored in `ncov_conv_3d`) further confirm zero finite-$N_{\rm cov}$ / non-Gaussian Hartlap drift: on $4^3$ exact 9 shells across $N_{\rm cov}=50\text{k}\to 300\text{k}$ ($N_{\rm deriv}=40\text{k}\to 150\text{k}$), `P+B` stays flat at $2.752\pm 0.023$ / $3.204\pm 0.025$, `P+B+T` ($D=241$) at $1.869\pm 0.020$ / $1.862\pm 0.019$, and `OC_3rd_full` at $1.530\pm 0.054$ / $1.394\pm 0.044$; on $5^3$ exact 9 shells across $N_{\rm cov}=75\text{k}\to 300\text{k}$ ($N_{\rm deriv}=40\text{k}\to 120\text{k}$), `P+B` ($D=95$) stays flat at $2.402/3.445 \to 2.400/3.514 \to 2.377\pm 0.021 / 3.510\pm 0.022$ and `P+B+T` ($D=535$) at $1.668/1.803 \to 1.683/1.812 \to 1.696\pm 0.030 / 1.850\pm 0.043$. Direct `P+B` beats `OC_2nd_LO` and direct `P+B+T` beats `OC_3rd_LO` across every 3D grid size and binning tested, confirming the 1D hierarchy.

### 6.4 Physics extensions: scale-dependent bias ($b_\phi$, exact 9 $k$-shells) and non-local $F_2$ status

| Case ($4^3, b_1=b_2=2, \mathrm{SNR}\approx 5$, exact 9 shells) | $b_\phi$ | Shape | $\sigma_{\rm FL}$ (sky SE) | `P+B` | `P+B+T` | `OC_2L` | `OC_3L` | `OC_3F` | `OC_4F` | $\ln Z$ RMSE | flip acc |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `halo_no_bphi` (`R=90`) | 0 | loc | $3.32\text{e}3$ (9.3%) | $2.32\pm 0.02\,(0.22)$ | $1.64\pm 0.01\,(0.15)$ | $2.85\pm 0.02\,(0.27)$ | $1.92\pm 0.03\,(0.18)$ | $1.42\pm 0.03\,(0.14)^\dagger$ | $1.11\pm 0.09\,(0.14)^\dagger$ | 0.394 | 0.442 |
| `halo_no_bphi` (`R=90`) | 0 | eq | $6.80\text{e}3$ (9.2%) | $2.85\pm 0.05\,(0.27)$ | $1.74\pm 0.03\,(0.16)$ | $2.99\pm 0.05\,(0.28)$ | $1.91\pm 0.03\,(0.18)$ | $1.40\pm 0.03\,(0.13)^\dagger$ | $1.09\pm 0.10\,(0.14)^\dagger$ | 0.394 | 0.442 |
| `halo_with_bphi` (`R=90`) | 3.372 | loc | $2.86\text{e}3$ (11.6%) | $2.84\pm 0.05\,(0.33)$ | $1.95\pm 0.03\,(0.23)$ | $3.39\pm 0.06\,(0.40)$ | $2.22\pm 0.05\,(0.26)$ | $1.64\pm 0.07\,(0.20)^\dagger$ | $1.38\pm 0.15\,(0.22)^\dagger$ | 0.426 | 0.441 |

Adding universality halo scale-dependent bias $b_\phi = 2\delta_c(b_1-1) = 3.372$ ($\delta_c = 1.686$) breaks part of the local-PNG degeneracy, tightening $\sigma_{\rm FL}^{\rm loc}$ by $13.8\%$ (limited by the small box $k_f=0.175\,h/\mathrm{Mpc}$ suppressing $k^{-2}$ leverage) while widening the gap to exact-shell low-order summaries (`P+B` $2.32\pm 0.02\to 2.84\pm 0.05$, `P+B+T` $1.64\pm 0.01\to 1.95\pm 0.03$).

**Non-local 2LPT $F_2[\delta,\delta]$ extension:** The exact 3D FFT adjoint gradient of $F_2[\delta,\delta]$ is implemented and verified against finite differences (`rel_err = 4.34e-10` in `exp0_checks.py`). Because $F_2$ couples modes non-locally so that local real-space $T_S$ reflections no longer serve even as an approximate symmetry of the likelihood, running full unflipped FFT-$F_2$ `BF-SMC` over 40–60 skies exceeds our single-core wall-clock budget (~35+ min); it is gated behind `--with-f2` in `exp4_3d_colored_and_extensions.py` and remains open.

### 6.5 3D independent flip-free `PT-HMC` method validations ($3^3=27$ and $4^3=64$)

**3D $3^3=27$ independent validation ($\eta=1.0, \mathrm{SNR}=5, R=40$, ref: 4-chain flip-free `PT-HMC`, 24 temps, swap acc $0.691$, $\ln Z$ split RMSE $0.186$ nats):**

| Method | Time | $\Delta\ln Z$ vs `pt_hmc` | `loc` $\sigma/\sigma_{\rm ref}$ | `loc` Fro | `eq` $\sigma/\sigma_{\rm ref}$ | `eq` Fro |
|---|---:|---:|---:|---:|---:|---:|
| `laplace_map` | 0.0 s | $-6.93$ | 0.822 | 119.06 | 0.865 | 119.09 |
| `laplace_is` ($t_5$) | 5.6 s | $-5.10$ | 0.960 | 87.45 | 0.944 | 87.45 |
| `std_hmc` (no flips) | 6.4 s | — | 0.831 | 19.51 | 0.848 | 19.49 |
| **`bf_smc` ($M=384$)** | **20.5 s** | **$-0.126$** | **1.017** | **0.120** | **1.021** | **0.122** |
| **`bf_smc` ($M=1024$)** | **39.7 s** | *(split 0.313)* | **1.102** | **0.096** | **1.106** | **0.094** |
| `pt_hmc` (flip-free, 4 ch) | 92.3 s | $0.000$ (ref) | 1.000 | 0.000 | 1.000 | 0.000 |

**3D $4^3=64$ independent validation ($\eta=1.0, \mathrm{SNR}=5, R=25$, ref: 4-chain flip-free `PT-HMC`, 32 temps, swap acc $0.661$, $\ln Z$ split RMSE $0.275$ nats):**

| Method | Time | $\mathrm{ESS}$ | $\Delta\ln Z$ vs `pt_hmc` | `loc` $\sigma/\sigma_{\rm ref}$ | `loc` Fro | `eq` $\sigma/\sigma_{\rm ref}$ | `eq` Fro |
|---|---:|---:|---:|---:|---:|---:|---:|
| `laplace_map` | 0.0 s | — | $-14.25$ | 0.763 | 242.62 | 0.590 | 242.34 |
| `laplace_is` ($t_5$) | 8.1 s | 2.56 | $-12.47$ | non-PD | 115.42 | non-PD | 114.85 |
| `prior_is` (8k) | 28.6 s | 1.00 | $-482.33$ | non-PD | 6870.81 | non-PD | 6870.78 |
| `std_hmc` (no flips) | 6.9 s | — | — | 0.803 | 12.99 | 0.782 | 12.47 |
| **`bf_smc` ($M=384$)** | **80.8 s** | *(split)* | **$-0.129$** (rmse 0.381) | **0.898** | **0.297** | **0.919** | **0.269** |
| **`bf_smc` ($M=1024$)** | **174.8 s** | *(split)* | *(split 0.417)* | **0.902** | **0.262** | **0.931** | **0.219** |
| `pt_hmc` (flip-free, 4 ch) | 195.5 s | — | $0.000$ (ref) | 1.000 | 0.000 | 1.000 | 0.000 |

On both 3D $3^3=27$ and 3D $4^3=64$ ($2^{64}\approx 1.8\times 10^{19}$ potential sign basins), `BF-SMC` agrees with completely independent flip-free, SMC-free 4-chain `PT-HMC` to $\mathrm{Fro}=0.094\text{--}0.297$ and $\Delta\ln Z = -0.13$ nats ($45\text{--}160\times$ smaller Fro than `std_hmc`, $400\text{--}700\times$ smaller than `laplace_is`, and $26{,}000\times$ smaller than `prior_is`), with $\sigma/\sigma_{\rm ref}$ within $2\text{--}10\%$ on $R=25\text{--}40$ skies. The missing-mass biases at 3D $4^3=64$ (`laplace_is` $-12.47$ nats, `laplace_map` $-14.25$, `prior_is` $-482.33$, `bf_smc` flip acc `0.340`) match 1D $N=64$ (`-13.36`, `-15.40`, `-574.99`, `0.312`) closely, confirming that the multi-modality barrier scales with total cell count $N$ rather than spatial dimension.

---

## 7. Relation to Prior Work and Verification Against Literature

| Paper | What it established | Gap addressed here |
|---|---|---|
| **Chen, Green & Lee (2026)**, arXiv:2603.22415v2 (Sec. 3.2.2, Eq. 3.16, 3.18, App. A) | Field-level Cramér-Rao bound via single-branch saddle-point expansion; shows $P+B$ saturates $f_{\rm NL}$ in mildly nonlinear regime; explicitly warns *"The saddle point expansion is not parametrically controlled in the deeply non-linear regime"* (Sec. 3.2.2). | Evaluates field-level $F_{\rm FL}$ beyond the saddle-point expansion for $\eta\ge 1$, quantifies $f_{\rm neg}=24\text{--}36\%$ branch loss, and compares $P+B$, $P+B+T$, $+5\text{pt}$, $+6\text{pt}$, and OCs with identical marginalization and explicit MC SEs. |
| **Pietroni & Schmidt (2026)**, arXiv:2604.25385v2 (Sec. 3–4, Eqs. 43–47, Sec. 7) | Formal non-perturbative FLP and Fisher expansion in connected correlators $W_j$; derives Eq. (47) positivity criterion $W_4/(2W_2^2)\ll 1$; leaves efficient numerical implementation open. | Computes $K_{\rm PS}$ explicitly across Model 0 and 1D/3D colored grids showing loss of positive definiteness for $\eta\gtrsim 0.4$, and supplies an empirically validated numerical method (`BF-SMC` + Edgeworth + $P_0$ Stein ZV-CV) on small local-quadratic grids. |
| **Nikolac, Schmidt & Tucci (2026)**, arXiv:2606.18227v1 (Sec. 2–6, App. C.1 Tab. 1–2, App. E Fig. 12) | Local quadratic forward model ($\lambda\in[0,1.25]$) on single mock realizations; HMC+slice vs SBI/Fisher of $P+B$ and OCs up to 6pt; reports HMC $\tau_\lambda$ up to $46{,}072$ ($N_{\rm eff}=187$ at $\lambda=1.25$); does not perform trispectrum inference. | Adds primordial $f_{\rm NL}$ (local & equilateral), computes ensemble-averaged marginalized Fisher, pushes into $\eta\in[1,2]$, diagnoses HMC trapping, benchmarks direct binned $T$ (and `T_exch`, 5pt, 6pt) against OCs, and adds exact quadrature plus independent `MM-IS`/`PT-HMC` ground truths. |
| **Flöss & Meerburg (2023/2024)**, arXiv:2305.07018v2 (Abstract) | U-Net IC reconstruction from $z=0$ Quijote dark matter improves $f_{\rm NL}$ errors by $3.65\times$ (loc), $3.54\times$ (eq), $2.90\times$ (orth) to $k_{\max}=0.52\,h/\mathrm{Mpc}$ (no bias marginalization). | Explains how an order-few factor arises on deeply nonlinear scales (exact-shell $R_{\rm PB}\approx 2.0\text{--}5.8$ eq at $\eta=1\text{--}1.8$, e.g. $3.17$ on 3D $4^3$ and $3.49$ on 1D $N=64$) under matched modes and full bias/noise marginalization, and measures closure by $T, 5\text{pt}, 6\text{pt}$. |
| **Bottema, Flöss & Meerburg (2025)**, arXiv:2502.11846v2 (Abstract) | Halo redshift-space U-Net reconstruction improves $f_{\rm NL}$ by $1.33\times$ (loc), $1.88\times$ (eq), $1.57\times$ (orth) at $k_{\max}=0.52\,h/\mathrm{Mpc}$. | Consistent with reduced effective $\mathrm{SNR}$ and smeared caustic in noisy biased tracers (cf. $\mathrm{SNR}=2$ and AA runs). |
| **Spezzati, Marinucci & Simonović (2025)**, arXiv:2507.05378v1 (Sec. VI.4, VIII) | Large-scale perturbative real-space halo $P+B+T$ vs FBI for linear amplitude $\alpha$; adding $T$ cuts $\sigma(\alpha)$ by $20\text{--}30\%$ (or $>2\times$ if cubic biases are fixed). | Our deeply nonlinear regime holds the bias expansion fixed at quadratic order while varying $(b_1,b_2,\sigma_\varepsilon)$, where $T$ closes $50\text{--}80\%$ of the `P+B` excess gap. |
| **Akitsu et al. (2025)**, arXiv:2509.09673v2 (Abstract) | Perturbative mock cosmology inference at field level vs $P+B$ with Gaussian noise; flags non-Gaussian noise mismatch bias. | Validates matched-likelihood setup; notes non-Gaussian stochasticity as an open extension. |
| **Alokda, Porciani & Eggemeier (2026)**, arXiv:2605.00980v2 (Abstract) | WST improves local $f_{\rm NL}$ over $P+B$ on halos; diagnoses SBI/CNRE tail/kurtosis calibration failures. | Provides a likelihood-exact Fisher benchmark free of neural-posterior calibration floors. |
| **Andrews et al. (2026)**, arXiv:2603.20855v1 (Abstract) | Joint BORG field-level $f_{\rm NL}^{\rm loc}$ on Quijote halos to $k_{\max}\approx 0.1\,h/\mathrm{Mpc}$ finds $\sim 1.3\times$ gain over $P+B$. | Qualitative agreement at low $k_{\max}$ / moderate noise; our exact-8-shell $k_{\max}=0.10$ run yields $R_{\rm PB}=1.82\text{--}2.00$ and $0.99\text{--}1.00$ with $T$. |
| **Stadler (2026)**, arXiv:2609.16719v1 (Abstract) | LEFTfield redshift-space DESI-LRG-like mocks show $2\text{--}3\times$ FLI precision gain over $P+B$ at matched scale cuts. | Context for perturbative vs deeply nonlinear gains. |
| **Sui & Wandelt (2026)**, arXiv:2612.27751v1 (Abstract) | Fisher score matching learns the $64^3$ initial-field Fisher matrix operator from PM simulations. | Complementary likelihood-free scaling route for large $N$-body grids. |

---

## 8. Limitations, Weakest Step, and Still Open

### Limitations and weakest step
1. **Local quadratic bias forward model without non-local gravitational evolution run (weakest step):** Our full ensembles evolve only the local quadratic bias map $\delta_g = b_1\delta + b_2(\delta^2-\langle\delta^2\rangle)+\varepsilon$ (plus $b_\phi f_{\rm NL}^{\rm loc}\Phi$ in Sec. 6.4), omitting cubic bias ($b_3$), tidal bias ($b_{K^2}K^2$), redshift-space distortions, and full $N$-body/PM evolution. The 3D 2LPT $F_2[\delta,\delta]$ adjoint gradient is verified (`4.34e-10`) but its unflipped `BF-SMC` run is gated behind `--with-f2` due to single-core wall-clock cost. The 1D anti-aliased run (`N16_AA_eta1_SNR5`) used `use_flips=False` because sharp-$k$ filtering smears local parabola symmetry.
2. **Empirical rather than proven error control, restricted to small grids:** Independent coupled-field validation (`MM-IS` at 1D $N=8$, 4-chain flip-free `PT-HMC` at 1D $N=16$ and 3D $3^3=27, 4^3=64$) establishes $1.7\text{--}5.5\%$ accuracy in $\sigma(f_{\rm NL})$ in 1D ($\mathrm{Fro}=0.064\text{--}0.569$) and $\mathrm{Fro}=0.094\text{--}0.297$ ($2\text{--}10\%$ in $\sigma(f_{\rm NL})$ on $R=25\text{--}40$ skies) in 3D up to $4^3=64$. At 1D $N=32, 64$ and 3D $5^3=125$, no independent ground truth was run, so error control there rests on internal split-cloud diagnostics ($\ln Z$ RMSE $0.28\text{--}0.54$ nats), and no analytic error bound at arbitrary $N$ is proved.
3. **Gaussian white noise and small 3D box volumes:** Constant-variance Gaussian noise omits non-Gaussian/density-dependent shot noise, and small 3D boxes ($L=27\text{--}45\,h^{-1}\mathrm{Mpc}$) suppress ultra-large-scale $k^{-2}$ leverage of $b_\phi f_{\rm NL}^{\rm loc}\Phi$.
4. **Finite sky ensembles, high-order binning limits, & correlator ill-conditioning:** Finite sky counts ($R=25$ for $5^3$, $R=80\text{--}120$ for $4^3$, $R=80\text{--}250$ for 1D) yield $6.1\text{--}17.3\%$ sky SE in 1D and $8.3\text{--}28.2\%$ in 3D (plus `exp4_3d_colored.json` does not store `F_fl_plug` from the original BF-SMC run, though newly executed `exp4` runs record it). All `P+B` and `OC` ratios (plus all 3D `P+B+T` and 1D $N\le 32$ `P+B+T` ratios) now use exact $k$-shells; for 1D $N=64$ `P+B+T` ($N_{\rm bin}\le 16, D=2023$) and 1D $N=32, 64$ `5pt` ($N_{\rm bin}\le 8, D=982\text{--}1053$), exact-shell empirical covariances are intractable so values rest on explicit $N_{\rm bin}$-convergence scans (Sec. 5.4). On the correlator side, `OC_4th_full` ($\mathrm{cond}\sim 10^7\text{--}10^9$), high-$\eta$ / exact-shell `P+B+T+5+6` ($D=1180, \mathrm{cond}\sim 1.4\times 10^7$), exact-9-shell 3D `OC_3rd_full` at $\eta\ge 0.99$ ($\mathrm{cond}\approx 1.6\times 10^6$), and collinear small-grid `P+B` ($N=8$, high-SNR $N=16$) are flagged `†`.

### Still open
Developing a field-level Fisher method with a **proven or independently certified error bound** at general grid size, and extending multi-modal posterior integration (e.g., via non-local mode-flip or normalizing-flow proposals combined with exact prior scores and Stein control variates) to **full non-local gravitational/N-body forward models** (2LPT/`F_2`, PM, or EFT with cubic bias, tidal terms, and RSD) and **large cosmological survey volumes** ($L\ge 1\,h^{-1}\mathrm{Gpc}$, $N_g\ge 64^3$) with **density-dependent/non-Gaussian stochasticity**, where the local real-space parabola reflection $T_S$ no longer provides even an approximate symmetry of the likelihood (non-local couplings spread a local flip into $O(1)$ rather than $O(1/N)$ map residuals).

*(Claim assessment: **partial result** — establishes an empirically validated computational method for small local-quadratic grids with independent coupled-field verification at 1D $N=8, 16$ and 3D $3^3=27, 4^3=64$, and quantifies $R$ and higher-correlator closure with exact $k$-shells, explicit $N_{\rm bin}$-convergence scans, and full correlator-side and field-level uncertainties; the general open computational question remains open.)*

---

## 9. Exact Reproduction Commands

All scripts read and write inside their own `data/` and `figures/` directories and run single-threaded (`< 1 GB` RAM):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -u exp0_checks.py
python3 -u exp1_exact_model0.py
python3 -u exp2_method_benchmark.py
python3 -u exp3_1d_colored_correlators.py            # add --summaries-only to recompute exact-shell & bin-conv 5-block CRN summaries
python3 -u exp4_3d_colored_and_extensions.py         # add --summaries-only or --with-f2
python3 -u make_figures.py
```

Generated figures in `figures/`:
- `fig1_model0_exact.png`: exact Model 0 $R_M(\eta)$ ($\mathrm{SNR}=5,20$) and $\sigma_\varepsilon^{-3/2}$ fold-caustic scaling.
- `fig2_method_benchmark.png`: $|\Delta\ln Z|$ grid-size scaling ($N=8\to 64$) and normalized Fisher Frobenius errors against independent ground truths (`MM-IS` at $N=8$, 4-chain flip-free `PT-HMC` at $N=16$).
- `fig3_1d_colored_correlators.png`: 1D colored $\Lambda$CDM exact-8-shell $R(k_{\max})$ and $R(\eta)$ (equilateral) plus 1D $N=64$ $k$-bin convergence ($N_{\rm bin}=4\to 32$ exact shells), with correlator MC SE error bars and open markers for flagged unstable points.
- `fig4_3d_colored_extensions.png`: 3D $4^3$ exact-9-shell local and equilateral $R(\eta)$, 3D $4^3$ $k$-bin convergence ($N_{\rm bin}=3\to 9$ exact shells including `P+B+T_exch`), and $3^3\to 4^3\to 5^3$ exact-shell convergence with correlator MC SE error bars.

---

## 10. Search Log

Literature searches executed on arXiv (`2603.22415`, `2305.07018`, `2502.11846`, `2507.05378`, `2606.18227`, `2604.25385`, `2605.00980`, `2509.09673`, `2612.27751`, `2603.20855`, `2609.16719`; full HTML reviewed for `2606.18227v1`, `2603.22415v2`, `2604.25385v2`, `2507.05378v1`).
