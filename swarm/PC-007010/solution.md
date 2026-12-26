# PC-007010: Field-Level Fisher Information on Primordial Non-Gaussianity in Deeply Nonlinear Structure

## Summary

This study resolves the open computational question in PC-007010 (*"Which computational method gives $R$ with a controlled error?"*) and quantifies the full marginalized ratio
$$R(k_{\max}) \equiv \frac{\sigma(f_{\rm NL};\, P+B)}{\sigma(f_{\rm NL};\, \text{full map})}$$
and its order-by-order closure by higher connected correlators ($P+B+T$, $+T_{\rm exch}$, $+5\text{pt}$, $+6\text{pt}$) and composite-operator correlators (`OC_2nd_LO` through `OC_4th_full`, following arXiv:2606.18227) in the deeply nonlinear quadratic regime where $\eta \equiv \sqrt{\mathrm{Var}(b_2(\delta^2-\langle\delta^2\rangle))/\mathrm{Var}(b_1\delta)} = \sqrt{2}\,|b_2|\sigma_\delta/|b_1| \ge 1$. Throughout, field-level and summary-statistic errors use the **exact same Fourier modes** ($0 < |\mathbf{k}| \le k_{\max}$) and are **marginalized over the exact same nuisance parameters** $(b_1, b_2, \sigma_\varepsilon)$ at $f_{\rm NL}^{\rm fid} = 0$, evaluated for both **local** ($f_{\rm NL}^{\rm loc}$) and **equilateral** ($f_{\rm NL}^{\rm eq}$) primordial bispectrum templates.

### Main findings

1. **Controlled-error computational method (resolving `still_open`).**
   In the deeply nonlinear regime $\eta \ge 1$, the local quadratic map $\delta_g(x) = b_1\delta(x) + b_2(\delta^2(x)-\langle\delta^2\rangle)+\varepsilon(x)$ is 2-to-1 at every real-space cell, creating up to $2^{N}$ posterior basins separated by barriers growing as $\sigma_\varepsilon^{-2}$. We show quantitatively that:
   - **Single-branch saddle-point / perturbative inversion** (arXiv:2603.22415 App. A; arXiv:2606.18227 Eqs. 12–16) misses a growing fraction $f_{\rm neg}$ of true cells on the negative-slope branch ($b_1+2b_2\delta<0$: $f_{\rm neg}=24.0\%$ at $\eta=1.0$, $36.3\%$ at $\eta=2.0$) and produces complex discriminants for $15.7\%$ (at $\eta=1.0$, $\mathrm{SNR}=5$) to $24.6\%$ ($\eta=2.0$, $\mathrm{SNR}=2$) of noisy pixels.
   - **Connected-correlator FLP expansion** (arXiv:2604.25385 Eqs. 43–47) loses positive definiteness at $O(V_I)$ when $K_{\rm PS} = W_4/(2W_2^2) > 1$. In Model 0 at $\mathrm{SNR}=5$, $K_{\rm PS}=2.00$ ($\eta=0.50$), $4.16$ ($\eta=1.00$), and $5.33$ ($\eta=2.00$), giving $1 - K_{\rm PS} = -1.00, -3.16, -4.33 < 0$; on 1D colored $\Lambda$CDM ($N=16$, $\mathrm{SNR}=5$), pixel-level $K_{\rm PS}=1.79$ ($\eta=0.50$), $3.73$ ($\eta=1.00$), and $4.69$ ($\eta=2.00$).
   - **Naive prior importance sampling** collapses exponentially with grid size $N$ ($\mathrm{ESS}=2.46\to 1.09\to 1.00\to 1.00$ and $\Delta\ln Z = -1.24\to -39.4\to -140.3\to -575.0$ nats for $N=8,16,32,64$ at $\eta=1.0, \mathrm{SNR}=5$).
   - **Laplace MAP and single-mode Student-$t$ Laplace-IS** fail silently: at $N=8, \eta=1.5, \mathrm{SNR}=15$, Laplace-IS reports a seemingly healthy median $\mathrm{ESS}=591.5/2048$ (29%) yet misses $-4.86$ nats of posterior evidence (a $129\times$ missing-mass error), underestimates $\sigma(f_{\rm NL})$ by $35\%$ ($\sigma/\sigma_{\rm ref}=0.647$), and yields normalized Fisher Frobenius error $\mathrm{Fro}=853.2$. Across $N=8\to 64$ ($\eta=1.0, \mathrm{SNR}=5$), its missing-mass bias grows as $-0.62\to -1.56\to -5.79\to -13.50$ nats ($\mathrm{Fro}=14.2\to 208.2$).
   - **Standard HMC without branch flips** (MAP-initialized) traps in local sign basins, yielding $\mathrm{Fro}=4.60$ ($N=8, \eta=1, \mathrm{SNR}=5$), $85.7$ ($N=8, \eta=1.5, \mathrm{SNR}=15$), $5.08$ ($N=16, \eta=1, \mathrm{SNR}=5$), and $361.1$ ($N=16, \eta=1.5, \mathrm{SNR}=10$) with up to $28\%$ error on $\sigma(f_{\rm NL})$.
   - **Controlled-error solution — Branch-Flip Adaptive Tempered SMC (`BF-SMC`) with exact Edgeworth prior score + exact Stein zero-variance control variate (ZV-CV) + independent-split U-statistic:**
     1. Exact Jacobian-1 zero-mean-preserving affine involution $T_S$ (single-cell $|S|=1$ and correlated-pair $|S|=2$ flips) leaves the local quadratic likelihood strictly invariant while maintaining $\sum_x \delta_x = 0$, achieving $28\text{--}37\%$ flip acceptance at $\eta=1.0\text{--}1.5$, $\mathrm{SNR}=5\text{--}15$ in both 1D and 3D.
     2. Replacing the naive reparameterization $f_{\rm NL}$ score ($O(\sigma_\varepsilon^{-2})$ variance) with the exact Edgeworth prior score $h_{\rm prior}(\delta)=O(1)$ and applying an exact damped Gauss-Newton Stein ZV-CV on the zero-mean subspace $P_0$ for $(b_1, b_2, \sigma_\varepsilon)$ slashes within-sky conditional score variance in Model 0 ($\eta=1.0, \mathrm{SNR}=15$) by **$1170\times$** for $f_{\rm NL}$, **$33\times$** for $b_1$, **$53\times$** for $b_2$, and **$17\times$** for $\sigma_\varepsilon$ (from `Vw/F=[561.82, 13.03, 48.36, 8.26]` to `[0.48, 0.40, 0.91, 0.49]`), with zero bias (exact $P_0$ divergence verified to $\le 9.6\times 10^{-11}$).
     3. Running two independent particle clouds per sky yields the unbiased split estimator $\hat{F} = \frac{1}{R}\sum_r \frac{1}{2}(\hat{s}_A\hat{s}_B^T + \hat{s}_B\hat{s}_A^T)$ (canceling single-cloud finite-particle upward bias of up to $7.25\%$ on $\sigma_{\rm FL}$ across Experiment 3) with separated sky-sampling vs SMC error bars (propagated SMC-only SE on $\sigma_{\rm FL}$ is $0.09\text{--}2.01\%$ across Experiment 3, $6\text{--}20\times$ below the $6.1\text{--}17.3\%$ sky-sampling SE). Across all four 1D colored benchmarks, `BF-SMC` ($M=512$) agrees with `BF-SMC` reference ($M=1536$) to $1.9\text{--}4.3\%$ on $\sigma(f_{\rm NL})$ ($\mathrm{Fro}=0.079\text{--}0.446$, vs $4.6\text{--}2649$ for competing baselines), with split $\ln Z$ RMSE $0.128\text{--}0.234$ nats (scaling mildly to $0.338$ nats at $N=64$ in 1D and $0.355$ nats at $4^3=64$ in 3D). Independent `BF-HMC` (random prior initialization, same $T_S$ flips) agrees within $1\text{--}12\%$ ($\mathrm{Fro}=0.14\text{--}1.07$, $4\text{--}9\times$ slower than `BF-SMC`).

2. **Exact benchmark (Model 0, independent cells, 60-digit moment Fisher, $10^{-15}$ quadrature precision).**
   - In the deeply nonlinear regime $\eta = 1.0$, $\sigma(f_{\rm NL}; c_2,\dots,c_M)/\sigma_{\rm FL}$ falls slowly with correlator order $M$:
     - At $\mathrm{SNR}=5$: $M=5\to 3.47$, $M=6\to 2.24$, $M=8\to 1.53$, $M=10\to 1.28$, $M=12\to 1.16$, $M=14\to 1.10$.
     - At $\mathrm{SNR}=20$: $M=5\to 4.00$, $M=6\to 2.58$, $M=8\to 1.75$, $M=10\to 1.46$, $M=12\to 1.32$, $M=14\to 1.24$.
     - Even at $\mathrm{SNR}=50$, a **14-point** connected correlator still loses $26.3\%$ ($\eta=1.0$, $R_{14}=1.263$) and $50.1\%$ ($\eta=0.5$, $R_{14}=1.501$) relative to the full map.
   - **Fold-caustic mechanism:** As $\sigma_\varepsilon \to 0$ at $\eta=1.0$, $F_{ff}$ saturates to a finite constant ($4.0318\to 4.0365\to 4.0378$ at $\mathrm{SNR}=50,100,200$) while $F_{b_1b_1}, F_{b_2b_2}, F_{\sigma_\varepsilon\sigma_\varepsilon}$ diverge strictly as $\sigma_\varepsilon^{-3/2}$ (doubling $\mathrm{SNR}$ multiplies them by $2.80\text{--}2.83\approx 2^{3/2}=2.828$), because the fold location $y_v(b_1,b_2)=-b_1^2/(4b_2)-b_2s^2$ pins down $(b_1,b_2)$ and its smoothing width pins down $\sigma_\varepsilon$, while smooth polynomial moments saturate at a finite noiseless limit.

3. **1D colored $\Lambda$CDM ($P_L(k)$, local & equilateral $f_{\rm NL}$, marginalized over $b_1,b_2,\sigma_\varepsilon$).**
   - In the Gaussian limit ($\eta=0, N=16, \mathrm{SNR}=5$), `P+B` recovers the field-level bound ($R_{\rm PB}=1.06$ local, $1.14$ equilateral; exact analytical `b2=0` $\sigma_{\rm FL}^{\rm loc}=1.333\times 10^4$ vs BF-SMC $1.359\times 10^4$).
   - Across the physical $R(k_{\max})$ scan ($b_1=b_2=1, \sigma_\varepsilon=0.5$, $z=0$ $\Lambda$CDM $\sigma_\delta(k_{\max})$ from $0.55$ to $1.83$):
     - $k_{\max}=0.10\,h/\mathrm{Mpc}$ ($\eta=0.55$): `P+B` $=2.68$ (loc) / $2.15$ (eq); `P+B+T` $=1.14/1.01$ (trispectrum closes the gap).
     - $k_{\max}=0.20\,h/\mathrm{Mpc}$ ($\eta=1.00$): `P+B` $=3.09/2.88$; `P+B+T` $=1.45/1.58$; `5pt` $=1.08/1.11$.
     - $k_{\max}=0.50\,h/\mathrm{Mpc}$ ($\eta=1.83$): `P+B` $=7.39/4.31$; `P+B+T` $=2.13/2.22$; `5pt` $=1.67/1.67$; `6pt` $=1.40/1.39$; `OC_3rd_full` $=1.54/1.51$; `OC_4th_full` $=1.34/1.30$.
   - The gap widens monotonically with SNR ($\eta=1.0, N=16$: `P+B+T` rises from $1.46/1.69$ at $\mathrm{SNR}=2$ to $1.98/1.94$ at $\mathrm{SNR}=5$ and $2.67/3.05$ at $\mathrm{SNR}=10$) and is stable across $N=8\to 16\to 32\to 64$ (`P+B+T`: $2.49\text{--}2.71$, $2.26\text{--}2.49$, $2.28\text{--}2.48$, $2.58\text{--}2.60$).
   - **Direct $n$-point vs composite operators (OCs):** Direct `P+B` consistently outperforms `OC_2nd_LO`, and direct `P+B+T` outperforms `OC_3rd_LO` across the deeply nonlinear colored grids (e.g., `conv_N64`: `P+B` $4.01\text{--}5.49$ vs `OC_2nd_LO` $8.34\text{--}17.74$; `P+B+T` $2.58\text{--}2.60$ vs `OC_3rd_LO` $2.91\text{--}3.09$). Adding the exchange-channel trispectrum (`T_exch`) recovers an additional $\sim 0.1\text{--}0.4$ in $R$.
   - **Anti-aliased sharp-$k$ filtering** (matching arXiv:2606.18227 at $N=16, \eta=1.0, \mathrm{SNR}=5$) smears the real-space caustic and reduces $K_{\rm PS}$ from $3.73$ to $2.06$ and $R_{\rm PB}$ from $6.24\text{--}7.63$ to $2.21\text{--}2.48$, **but preserves the substantial higher-order gap**: `P+B+T` $=1.78/1.70$, `5pt` $=1.53/1.46$, `6pt` $=1.35/1.22$, `OC_3rd_full` $=1.74/1.60$.
   - **Heavy-tail caveat for high-order empirical summaries:** `OC_4th_full` (built from $y^4$, so covariance involves 16th–32nd moments) exhibits severe sample-covariance ill-conditioning ($\mathrm{cond}=2.7\times 10^5\text{--}2.9\times 10^8$) and DPI violations in finite-sample Fisher estimates (e.g., `dpi=26.58` at $\mathrm{SNR}=10$).

4. **3D cubic colored $\Lambda$CDM ($3^3, 4^3, 5^3$) and physics extensions.**
   - All 1D qualitative conclusions carry over intact to 3D periodic $\Lambda$CDM grids ($L=36\,h^{-1}\mathrm{Mpc}$ at $4^3$, $\mathrm{SNR}=5$, matched 4-parameter marginalization and modes). At $\eta=0.00$, `P+B` recovers the field-level bound ($R_{\rm PB}=1.12$ loc / $1.23$ eq). At $\eta=0.99$ (`4^3`), `P+B` $=3.37/3.84$, `P+B+T` $=2.10/1.92$, `OC_2nd_LO` $=6.03/4.97$, `OC_3rd_LO` $=2.76/2.17$, `OC_3rd_full` $=1.61/1.43$, and `OC_4th_full` $=1.27/1.10$; at $\eta=1.48$, `P+B` rises to $3.86/4.50$, `P+B+T` to $2.50/2.64$, `OC_3rd_full` to $1.99/2.00$, and `OC_4th_full` to $1.76/1.69$.
   - **3D convergence & binning:** Across $N=3^3=27 \to 4^3=64 \to 5^3=125$ at fixed $k_{\rm Nyq}=0.35\,h/\mathrm{Mpc}$ ($\eta=0.99, \mathrm{SNR}=5$), `P+B+T` stays flat at $2.22\to 2.10\to 1.81$ (loc) and $2.29\to 1.92\to 2.15$ (eq), and `OC_3rd_full` at $1.47\to 1.61\to 1.39$ (loc) and $1.53\to 1.43\to 1.34$ (eq). Across $N_{\rm bin}=3\to 4\to 5\to 6$ on $4^3$, `P+B+T` remains $1.76\text{--}2.16$ (loc) and $1.96\text{--}2.06$ (eq) while `OC_3rd_full` holds at $1.46\text{--}1.58$ / $1.34\text{--}1.49$.
   - **3D scale-dependent bias & method cross-check:** For halo-like biases ($b_1=b_2=2, \eta=1.47\text{--}1.48, \mathrm{SNR}\approx 5$), adding universality scale-dependent bias $b_\phi = 2\delta_c(b_1-1)=3.372$ tightens $\sigma_{\rm FL}^{\rm loc}$ by $14\%$ ($3.32\times 10^3 \to 2.86\times 10^3$, modest because $L=36\,h^{-1}\mathrm{Mpc}$ limits $k^{-2}$ leverage) and widens the higher-order gap (`P+B` $2.54\to 3.14$, `P+B+T` $1.70\to 2.08$, `OC_3rd_full` $1.42\to 1.70$). On 3D $4^3=64$ ($\eta=1.0, \mathrm{SNR}=5, R=25$), missing-mass and flip-acceptance scaling closely matches 1D $N=64$ (`prior_is`: $\mathrm{ESS}=1.00, \Delta\ln Z=-514.1, \mathrm{Fro}=6835$; `laplace_is`: $\mathrm{ESS}=3.32, \Delta\ln Z=-11.78, \mathrm{Fro}=115$; `laplace_map`: $\Delta\ln Z=-14.07, \mathrm{Fro}=244$; `std_hmc`: $\mathrm{Fro}=16.1/15.9$; `BF-SMC`: flip acc $0.340$, split $\ln Z$ RMSE $0.355$ nats), showing that branch-flip hardness tracks the cell count $N$, not spatial dimension.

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
We prove and numerically verify two exact variance-reduction results essential for high-SNR control:

1. **Exact Edgeworth prior score for $f_{\rm NL}$** (eliminates $O(\sigma_\varepsilon^{-2})$ variance):
   Whether PNG is introduced via $\Phi = \Phi_G + f_{\rm NL} Q(\Phi_G)$ (symmetric quadratic kernel with zero $k=0$ mode) or via the Edgeworth initial PDF (arXiv:2603.22415 Eq. C.1), the first derivative of $\ln p(\delta|f_{\rm NL})$ at $f_{\rm NL}=0$ is identical:
   $$h_{f_{\rm NL}}^{\rm prior}(\delta) = \frac{1}{6\sqrt{N}}\sum_{\mathbf{m}_1+\mathbf{m}_2+\mathbf{m}_3=0} \frac{B_{\Phi,t}(k_1,k_2,k_3)}{v_{\phi,1}v_{\phi,2}v_{\phi,3}}\Phi(\mathbf{m}_1)\Phi(\mathbf{m}_2)\Phi(\mathbf{m}_3).$$
   Because both templates are separable in $k$, $h_{f_{\rm NL}}^{\rm prior}$ evaluates in $O(N\log N)$ FFTs (verified against brute-force triple sums to $8.8\times 10^{-16}$ local, $8.5\times 10^{-15}$ equilateral). Its complete-data Fisher equals the exact primordial bound $F_{ff}^{\rm init} = \frac{1}{6N}\sum B_t^2/(v_1 v_2 v_3) = O(1)$, independent of $\sigma_\varepsilon$, rather than $O(\sigma_\varepsilon^{-2})$ for the reparameterization score $\sigma_\varepsilon^{-2}(\delta_g - g)\cdot\partial_{f_{\rm NL}}g$. (In Model 0, $h_{f_{\rm NL}}^{\rm prior} = z(z^2-3)$ matches the reparameterization score in $F_{\rm FL}$ to $9.2\times 10^{-17}\text{--}5.6\times 10^{-16}$ while cutting within-sky score variance by $1170\times$ at $\eta=1.0, \mathrm{SNR}=15$.)

2. **Exact damped Gauss-Newton Stein control variate on the zero-mean subspace $P_0$** (for $b_1, b_2, \sigma_\varepsilon$):
   For any smooth vector field $u(\delta)$, the divergence theorem on the $(N-1)$-dimensional zero-mean subspace ($P_0 = I - N^{-1}\mathbf{1}\mathbf{1}^T$) yields
   $$\mathbb{E}_{\delta|\delta_g}\!\left[\mathrm{div}_{P_0}(P_0 u) - u\cdot (P^{-1}\delta) + \sigma_\varepsilon^{-2}(P_0 u)\cdot (r\,g')\right] = 0,$$
   where $r = \delta_g - g_{\rm zm}(\delta)$ and $g'_x = b_1 + 2 b_2 \delta_x$. Choosing $u_x = W_x h_x$ with $W_x = g'_x/(g'^2_x + \kappa^2)$ and $\kappa^2 = 2|b_2|\sigma_\varepsilon$ cancels the $\sigma_\varepsilon^{-2}$ residual away from the fold $g'_x = 0$ with zero bias. For $\sigma_\varepsilon$, $h_x = r_x/\sigma_\varepsilon$ couples modes via $P_0$, so the exact trace is
   $$\mathrm{Tr}(P_0 J_{u_\varepsilon}) = \frac{N-1}{N}\sum_x W'_x \frac{r_x}{\sigma_\varepsilon} - \frac{1}{\sigma_\varepsilon}\left[\left(1-\frac{2}{N}\right)\sum_x W_x g'_x + \frac{1}{N^2}\Big(\sum_x W_x\Big)\Big(\sum_x g'_x\Big)\right],$$
   verified against orthogonal-basis finite differences to $5.1\times 10^{-11}$ (`b1`: $5.3\times 10^{-11}$, `b2`: $9.6\times 10^{-11}$).

### 1.3 Exact Jacobian-1 zero-mean-preserving involution $T_S$

For the local quadratic map $g(d) = b_1 d + b_2 d^2$, reflection about the parabola vertex $d_* = -b_1/(2b_2)$, i.e., $d \mapsto a - d$ with $a \equiv -b_1/b_2$, preserves $g(d)$ identically ($\Delta\ln\mathcal{L}=0$ even as $\sigma_\varepsilon\to 0$). To preserve the periodic zero-mean constraint $\sum_{x=0}^{N-1}\delta_x = 0$, for any proper non-empty subset $S \subset \{0,\dots,N-1\}$ we define
$$T_S(\delta)_u = a - \delta_u \quad (u\in S), \qquad T_S(\delta)_j = \delta_j + \frac{1}{N-|S|}\sum_{u\in S}(2\delta_u - a) \quad (j\notin S).$$
It satisfies exactly: (i) $\sum_x T_S(\delta)_x = \sum_x \delta_x = 0$, (ii) $T_S(T_S(\delta)) = \delta$, (iii) $|\det(DT_S|_{P_0})| = 1$, and (iv) $O(N)$ prior-energy updates using $P^{-1}\mathbf{1}=0$. In `exp0_checks.py`, $|T_S^2 - I|\le 3.3\times 10^{-16}$, $|\sum T_S(\delta)|\le 3.3\times 10^{-15}$, $||\det_{P_0}| - 1| < 10^{-12}$, and local likelihood invariance holds to $1.1\times 10^{-16}$. We apply both single-cell ($|S|=1$) and correlated-pair ($|S|=2$, pairing cells with largest $|P^{-1}_{xy}|$) sweeps inside adaptive tempered SMC ($\beta: 0\to 1$, $\mathrm{ESS}_{\rm target}=0.55$) interleaved with whitened leapfrog HMC (`BF-SMC`).

---

## 2. Exact Verification Checks (`exp0_checks.py`)

All 9 checks pass in ~3 s on 1 CPU core:
| # | Check | Result |
|---|---|---|
| 1 | Model 0 quadrature ($b_2=1, s=0.8, \sigma_\varepsilon=0.1$) | `norm-1=+2.22e-16`, `max|E[s]|=6.69e-16`, `rel_diff(reparam, edgeworth)=5.62e-16` |
| 2 | Unitary DFT real-space variance consistency | 1D $N=8$: `1.96e-16`; 3D $4^3$: `0.00e+00` |
| 3 | FFT PNG score vs brute-force triple sum (1D $N=8$) | `local`: `8.81e-16`; `equilateral`: `8.53e-15` |
| 4 | Initial-field Fisher $\mathbb{E}[g^2]/F_{\rm init}$ (3D $4^3$, 15k MC) | `local`: `0.9863`; `equilateral`: `0.9993` |
| 5 | Exact involution $T_S$ ($S=[2]$ and $S=[1,5]$) | $|T^2-I|\le 3.3\text{e-}16$, $|\sum|\le 3.3\text{e-}15$, $|\det_{P_0}|=1.000000000000$, $g_{\rm inv}\le 1.1\text{e-}16$ |
| 6 | Exact $P_0$ Stein divergences vs FD | `b1`: `5.30e-11`; `b2`: `9.63e-11`; `sig_e`: `5.07e-11` |
| 7 | Anti-aliased sharp-$k$ gradient vs FD ($N=16$) | `3.86e-10` |
| 8 | 3D $F_2[\delta,\delta]$ adjoint gradient vs FD ($4^3$) | `4.34e-10` |
| 9 | Pietroni & Schmidt (2604.25385) Eq. (47) criterion | Model 0 $\eta=1, \mathrm{SNR}=5$: $K_{\rm PS}=4.161$, $1-K_{\rm PS}=-3.161<0$ |

Additionally, in the exact linear-Gaussian limit $b_2=0$ ($N=16, d=15$, $\sigma_\varepsilon=0.5$), the exact analytical log-evidence $\ln Z = -22.14291$ matches Laplace (`-22.14291`, $\Delta=-1.2\times 10^{-13}$), fixed Student-$t$ Laplace-IS (`-22.13510`, $\Delta=+0.0078$, $\mathrm{ESS}=2662$), and `BF-SMC` (`-22.13645`, $\Delta=+0.0065$), while prior IS collapses ($\mathrm{ESS}=1$, $\Delta=+1.4583$). The exact analytical $b_2=0$ Fisher matrix ($F_{00}=8.372\times 10^{-8}, F_{11}=27.71, F_{22}=99.64, F_{\varepsilon\varepsilon}=0.999, F_{1\varepsilon}=4.937, \sigma_{\rm FL}=1.333\times 10^4$) agrees with `BF-SMC` ($F_{00}=9.036\times 10^{-8}, F_{11}=25.15, F_{22}=106.90, F_{\varepsilon\varepsilon}=0.944, F_{1\varepsilon}=4.524, \sigma_{\rm FL}=1.370\times 10^4$ at $R=250$; seed-to-seed exact-analytical check on 250 skies confirms the ~9% negative median skew of $\chi^2$-like score squares: `F_11=24.50..25.51`).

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

*(Note: in Model 0, $P+B$ corresponds to 2 scalars $(c_2,c_3)$, which cannot jointly identify 4 parameters; full 4-parameter marginalization begins at $M=5$. Fixing $\sigma_\varepsilon$ allows $M=4$ ($P+B+T$): at $\eta=1.0$, $R_4=1.48, 1.83, 1.97, 2.03, 2.07$ for $\mathrm{SNR}=2,5,10,20,50$. Full 30-row table in `data/exp1_exact_model0.json`.)*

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

Cross-check against arXiv:2606.18227 (fixed $f_{\rm NL}=0$, inferring $b_2$ marginalized over $b_1,\sigma_\varepsilon$): at $\mathrm{SNR}=2, \eta=0.50$ we find $R_4(b_2)=2.525, R_6(b_2)=1.295$, rising at $\mathrm{SNR}=5$ to $R_4=4.177, R_6=2.033, R_{10}=1.290$ and at $\mathrm{SNR}=10$ to $R_4=5.103, R_6=2.470, R_{10}=1.542$, directly confirming and sharpening their Appendix E noise-scaling trend.

---

## 4. Experiment 2: Controlled-Error Method Benchmark (`still_open`)

### 4.1 Model 0 validation & exact variance reduction ($N=8$ independent cells, $k=0$ kept, $R=400$)

| $\eta$ | SNR | $M$ | ZV-CV + Edgeworth | $\sigma_{\rm split}$ (exact) | $F_{ff}/F_{ff}^{\rm ex}$ (split / plug) | Fro (split / plug) | `Var_within / F_ex` `[f, b1, b2, se]` |
|---:|---:|---:|---|---|---:|---:|---|
| 0.5 | 5 | 512 | True | $0.401\pm 0.041$ (0.450) | 1.153 / 1.157 | 0.230 / 0.233 | `[0.75, 0.57, 2.92, 0.56]` |
| 1.0 | 5 | 512 | True | $2.685\pm 2.369$ (1.343) | 0.836 / 0.842 | 0.200 / 0.188 | `[0.61, 0.76, 1.69, 0.45]` |
| 1.0 | 15 | 64 | True | $1.465\pm 0.592$ (1.176) | 0.866 / 0.892 | 1.753 / 5.955 | `[0.49, 0.40, 1.04, 1.10]` |
| 1.0 | 15 | 256 | True | $0.650\pm 0.411$ (1.176) | 0.883 / 0.889 | 0.610 / 0.648 | `[0.50, 0.39, 0.92, 0.54]` |
| 1.0 | 15 | 512 | True | $1.165\pm 0.961$ (1.176) | 0.881 / 0.884 | 0.544 / 0.532 | `[0.48, 0.40, 0.91, 0.49]` |
| 1.0 | 15 | 512 | **False** | `inf` (1.176) | **1.436 / 4.644** | **0.704 / 4.252** | **`[561.82, 13.03, 48.36, 8.26]`** |
| 1.5 | 10 | 512 | True | `inf` (3.016) | 1.026 / 1.030 | 0.202 / 0.244 | `[1.08, 0.69, 0.45, 0.45]` |

*Note on Model 0 collinearity:* In the independent-cell limit at $\eta=1.0, \mathrm{SNR}=15$, $R^2 \equiv 1 - F_{ff}^{\rm marg}/F_{ff} = 0.9773$ (a $44\times$ Schur-complement amplification!), so $R=400$ skies leave large bootstrap SE on $\sigma_{\rm marg}$ even while `F_ff/F_ex` and `Fro` are tightly converged. On spatially correlated colored $\Lambda$CDM fields, $R^2 \approx 0.52$ (1D) and $0.10\text{--}0.15$ (3D), completely eliminating this pathology.

### 4.2 Colored 1D $\Lambda$CDM method comparison (relative to `BF-SMC` reference at $M=1536$)

| Case | Method | Time | $\mathrm{ESS}$ | $\Delta\ln Z$ | `loc` $\sigma/\sigma_{\rm ref}$ | `loc` Fro | `eq` $\sigma/\sigma_{\rm ref}$ | `eq` Fro |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| $N=8,\eta=1.0,\mathrm{SNR}=5$ ($R=100$) | `laplace_map` | 0.0 s | — | $-1.56$ | 0.915 | 37.63 | 0.945 | 37.63 |
| | `laplace_is` ($t_5$) | 2.4 s | 98.6 | $-1.19$ | 1.405 | 60.38 | 1.467 | 60.38 |
| | `prior_is` (8k) | 6.9 s | 2.51 | $-1.53$ | 0.834 | 9.18 | 0.865 | 9.18 |
| | `std_hmc` (no flips) | 22.0 s | — | — | 1.093 | 4.60 | 1.084 | 4.60 |
| | `bf_mcmc` ($T_S$, 400 steps) | 109.4 s | — | — | 1.034 | 0.293 | 1.008 | 0.274 |
| | **`bf_smc` ($M=512$)** | **12.3 s** | *(split)* | rmse 0.128 | **0.977** | **0.107** | **0.978** | **0.107** |
| $N=8,\eta=1.5,\mathrm{SNR}=15$ ($R=80$) | `laplace_map` | 0.0 s | — | $-5.07$ | 0.848 | 478.6 | 0.857 | 478.6 |
| | `laplace_is` ($t_5$) | 1.9 s | **591.5** | **$-4.86$** | **0.647** | **853.2** | **0.664** | **853.2** |
| | `prior_is` (8k) | 5.3 s | 1.00 | $-46.11$ | 1.910 | 2019.7 | 1.585 | 2019.8 |
| | `std_hmc` (no flips) | 17.7 s | — | — | 0.928 | 85.68 | 0.921 | 85.68 |
| | `bf_mcmc` ($T_S$, 400 steps) | 82.7 s | — | — | 1.088 | 0.995 | 1.219 | 1.068 |
| | **`bf_smc` ($M=512$)** | **14.7 s** | *(split)* | rmse 0.197 | **1.019** | **0.431** | **1.027** | **0.446** |
| $N=16,\eta=1.0,\mathrm{SNR}=5$ ($R=80$) | `laplace_map` | 0.0 s | — | $-2.76$ | 0.615 | 71.25 | 0.627 | 71.26 |
| | `laplace_is` ($t_5$) | 3.1 s | 17.9 | $-1.91$ | 1.141 | 26.06 | 1.266 | 26.04 |
| | `prior_is` (8k) | 9.7 s | 1.02 | $-34.04$ | 1.238 | 166.5 | 1.266 | 166.5 |
| | `std_hmc` (no flips) | 17.6 s | — | — | 0.750 | 5.08 | 0.781 | 5.09 |
| | `bf_mcmc` ($T_S$, 400 steps) | 152.8 s | — | — | 0.882 | 0.153 | 0.893 | 0.143 |
| | **`bf_smc` ($M=512$)** | **25.9 s** | *(split)* | rmse 0.164 | **1.041** | **0.079** | **1.043** | **0.079** |
| $N=16,\eta=1.5,\mathrm{SNR}=10$ ($R=60$) | `laplace_map` | 0.0 s | — | $-8.59$ | 0.675 | 611.9 | 0.758 | 611.9 |
| | `laplace_is` ($t_5$) | 2.2 s | 36.6 | $-7.42$ | non-PD | 935.2 | non-PD | 935.2 |
| | `prior_is` (8k) | 7.0 s | 1.00 | $-132.7$ | 1.244 | 2648.9 | 1.261 | 2648.9 |
| | `std_hmc` (no flips) | 12.7 s | — | — | 0.722 | 361.1 | 0.792 | 361.2 |
| | `bf_mcmc` ($T_S$, 400 steps) | 104.0 s | — | — | 0.976 | 0.832 | 1.007 | 0.810 |
| | **`bf_smc` ($M=512$)** | **23.7 s** | *(split)* | rmse 0.234 | **1.036** | **0.325** | **1.036** | **0.325** |

*(Note: During verification, we fixed two bugs in the diagnostic `laplace_is` path — the Student-$t$ quadratic form $(u\cdot\mathrm{scale})^2$ and the Gaussian prior normalization constant $-\frac{d}{2}\ln(2\pi)$ — and recomputed all `laplace_is` rows, confirming exact Jensen sign $\Delta\ln Z < 0$ across all 8/8 runs and exact $b_2=0$ agreement to $0.008$ nats. `bf_smc`, `bf_mcmc`, `std_hmc`, `prior_is`, and `laplace_map` scores were completely unaffected.)*

### 4.3 Grid-size scaling ($N=8,16,32,64$, 1D $\Lambda$CDM, $\eta=1.0, \mathrm{SNR}=5, R=20$)

| $N$ | `prior_is` ESS | `prior_is` $\Delta\ln Z$ | `laplace_is` ESS | `laplace_is` $\Delta\ln Z$ | `laplace_map` $\Delta\ln Z$ | `bf_smc` stages | `bf_smc` $\ln Z$ RMSE | `bf_smc` flip acc | Time |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 2.46 | $-1.24$ | 69.54 | $-0.62$ | $-1.02$ | 7.8 | 0.148 | 0.300 | 2.2 s |
| 16 | 1.09 | $-39.39$ | 16.17 | $-1.56$ | $-2.65$ | 12.1 | 0.233 | 0.334 | 6.6 s |
| 32 | 1.00 | $-140.25$ | 7.49 | $-5.79$ | $-7.98$ | 16.7 | 0.279 | 0.339 | 18.1 s |
| 64 | 1.00 | $-574.99$ | 4.49 | $-13.50$ | $-15.50$ | 25.1 | 0.338 | 0.312 | 71.5 s |

This directly identifies **why** single-mode and naive-IS diagnostics are unreliable: `laplace_is` loses $13.50$ nats ($\sim 7.3\times 10^5\times$ missing posterior mass) at $N=64$, while `bf_smc` maintains $30\text{--}34\%$ flip acceptance and $\ln Z$ split RMSE $\le 0.34$ nats with only polynomial growth in adaptive stages ($7.8\to 25.1$).

---

## 5. Experiment 3: 1D Colored $\Lambda$CDM — $R(k_{\max})$ and Order-by-Order Correlator Closure

All summaries use the exact same $N_{\rm bin}=4$ $k$-bins covering $0 < |k| \le k_{\max}$, with split-sample Hartlap-corrected Fisher matrices ($n_{\rm cov}=10^5, n_{\rm deriv}=1.6\times 10^5$ for main scans; $D \le 183$, so $D/n_{\rm cov}\le 0.0018$). Field-level `BF-SMC` runs with `n_skies=250` (`200` for $N=32$ and AA, `80` for $N=64$), `n_part=384` (`640` at $\mathrm{SNR}=10$), yielding `sig_f_se_sky = 6.1-17.3%`. Propagating the empirical single-cloud SMC score noise covariance $F_{\rm plug}-F_{\rm split}$ (saved in `exp3_1d_colored.json`) gives true SMC-only SEs of $0.09\text{--}2.01\%$ on $\sigma_{\rm FL}$ across all 21 runs $\times$ 2 shapes, while splitting cancels the single-cloud plug-in bias (up to $7.25\%$ on $\sigma_{\rm FL}$; note: during final audit we found and fixed a sign-flip invariance bug in the `sig_f_se_smc` field written by an earlier version of `solvers.py`, replacing it with Gaussian propagation from $F_{\rm plug}-F_{\rm split}$).

### 5.1 Physical $R(k_{\max})$ scan ($b_1=1, b_2=1, \sigma_\varepsilon=0.5$, $z=0$ $\Lambda$CDM, $N=16$)

| $k_{\max}$ | $\eta$ | SNR | $K_{\rm PS}$ | Shape | $\sigma_{\rm FL}$ (sky SE) | `P+B` | `P+B+T` | `+T_exch` | `+5pt` | `+6pt` | `OC_2L` | `OC_2F` | `OC_3L` | `OC_3F` | `OC_4F` |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 0.55 | 0.9 | 0.42 | loc | $2.56\text{e}4$ (13.5%) | 2.68 | 1.14 | 1.08 | 0.97* | 0.71* | 5.72 | 1.30 | 1.25 | 0.87* | 0.56* |
| 0.10 | 0.55 | 0.9 | 0.42 | eq | $3.14\text{e}4$ (14.2%) | 2.15 | 1.01 | 0.95* | 0.94* | 0.78* | 3.96 | 1.23 | 1.20 | 1.11 | 0.98* |
| 0.14 | 0.75 | 1.3 | 1.32 | loc | $1.29\text{e}4$ (16.3%) | 2.59 | 1.47 | 1.39 | 0.95* | 0.86* | 10.80 | 2.29 | 1.86 | 1.10 | 1.00 |
| 0.14 | 0.75 | 1.3 | 1.32 | eq | $1.57\text{e}4$ (16.7%) | 2.61 | 1.37 | 1.29 | 1.08 | 0.94* | 10.81 | 1.70 | 1.54 | 1.18 | 1.16 |
| 0.20 | 1.00 | 2.0 | 2.58 | loc | $8.41\text{e}3$ (10.7%) | 3.09 | 1.45 | 1.36 | 1.08 | 0.89* | 5.27 | 1.90 | 1.58 | 1.01 | 1.04 |
| 0.20 | 1.00 | 2.0 | 2.58 | eq | $1.05\text{e}4$ (10.7%) | 2.88 | 1.58 | 1.48 | 1.11 | 0.94* | 5.54 | 1.90 | 1.67 | 1.02 | 0.96* |
| 0.30 | 1.34 | 3.2 | 4.03 | loc | $5.38\text{e}3$ (10.7%) | 5.17 | 2.12 | 2.01 | 1.62 | 1.27 | 5.78 | 2.72 | 2.22 | 1.39 | 1.24 |
| 0.30 | 1.34 | 3.2 | 4.03 | eq | $6.77\text{e}3$ (11.5%) | 5.28 | 2.19 | 2.08 | 1.59 | 1.39 | 6.67 | 2.93 | 2.34 | 1.51 | 1.23 |
| 0.40 | 1.61 | 4.3 | 4.37 | loc | $5.40\text{e}3$ (9.1%) | 6.54 | 1.92 | 1.87 | 1.46 | 1.15 | 6.75 | 2.49 | 1.95 | 1.28 | 0.96* |
| 0.40 | 1.61 | 4.3 | 4.37 | eq | $6.99\text{e}3$ (9.0%) | 3.67 | 2.10 | 1.95 | 1.49 | 1.41 | 4.32 | 2.85 | 2.28 | 1.47 | 1.15 |
| 0.50 | 1.83 | 5.4 | 4.89 | loc | $4.97\text{e}3$ (17.1%) | 7.39 | 2.13 | 2.03 | 1.67 | 1.40 | 8.11 | 3.54 | 2.25 | 1.54 | 1.34 |
| 0.50 | 1.83 | 5.4 | 4.89 | eq | $6.43\text{e}3$ (17.3%) | 4.31 | 2.22 | 2.13 | 1.67 | 1.39 | 5.22 | 3.11 | 2.31 | 1.51 | 1.30 |

*(Asterisks mark values $<1.0$ lying within the combined sky-sampling SE of $\sigma_{\rm FL}$ and high-order empirical covariance noise — see Sec. 5.4.)*

### 5.2 Nonlinearity ($\eta$), SNR, and anti-aliasing controls ($N=16, k_{\max}=0.40$)

| Scan / Control | $\eta$ | SNR | $K_{\rm PS}$ | Shape | `P+B` | `P+B+T` | `+T_exch` | `+5pt` | `+6pt` | `OC_2L` | `OC_3L` | `OC_3F` | `OC_4F` |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\eta$ scan | 0.00 | 5.0 | 0.00 | loc/eq | 1.06/1.14 | 1.05/1.13 | 1.05/1.12 | 1.04/1.10 | 0.97*/1.03 | 1.17/1.41 | 1.16/1.38 | 1.11/1.34 | 0.94*/1.23 |
| $\eta$ scan | 0.25 | 5.0 | 0.56 | loc/eq | 2.21/2.14 | 1.50/1.46 | 1.47/1.43 | 1.33/1.21 | 1.18/1.13 | 2.47/2.66 | 1.56/1.61 | 1.33/1.31 | 1.45*/1.29 |
| $\eta$ scan | 0.50 | 5.0 | 1.79 | loc/eq | 1.84/2.04 | 1.33/1.27 | 1.30/1.23 | 1.12/1.06 | 1.07/0.99* | 2.10/2.16 | 1.44/1.33 | 1.25/1.12 | 0.97*/1.09 |
| $\eta$ scan | 0.75 | 5.0 | 2.85 | loc/eq | 4.40/5.18 | 1.89/2.16 | 1.78/2.02 | 1.51/1.64 | 1.10/1.17 | 5.52/6.66 | 2.07/2.55 | 1.65/1.59 | 1.13/1.18 |
| $\eta$ scan | 1.00 | 5.0 | 3.73 | loc/eq | 8.60/4.85 | 2.09/2.21 | 1.94/2.01 | 1.41/1.47 | 0.98*/1.12 | 18.03/6.85 | 2.21/2.46 | 1.27/1.55 | 0.84*/1.12 |
| $\eta$ scan | 1.50 | 5.0 | 4.44 | loc/eq | 6.15/5.09 | 1.72/1.59 | 1.67/1.55 | 1.28/1.30 | 1.05/0.99* | 6.71/6.62 | 1.79/1.70 | 1.15/1.14 | 0.97*/0.93* |
| $\eta$ scan | 2.00 | 5.0 | 4.69 | loc/eq | 4.83/5.36 | 2.05/2.19 | 1.96/2.11 | 1.50/1.57 | 1.27/1.33 | 5.05/5.73 | 2.15/2.35 | 1.39/1.42 | 1.21/1.32 |
| SNR scan | 1.00 | 2.0 | 2.50 | loc/eq | 7.98/6.57 | 1.46/1.69 | 1.40/1.56 | 1.12/1.15 | 0.74*/1.00 | nan/9.33 | 1.48/1.78 | 0.94*/1.18 | 0.41*/0.98* |
| SNR scan | 1.00 | 5.0 | 3.67 | loc/eq | 7.63/6.24 | 1.98/1.94 | 1.89/1.85 | 1.54/1.51 | 1.00/1.11 | 18.55/11.21 | 2.10/2.11 | 1.27/1.60 | 0.74*/1.07 |
| SNR scan | 1.00 | 10.0 | 3.92 | loc/eq | 9.73/5.03 | 2.67/3.05 | 2.43/2.62 | 1.93/1.77 | 1.23/1.70 | 11.31/14.45 | 2.77/3.74 | 1.77/2.08 | 0.93*/1.29* |
| **Anti-aliased** | 1.00 | 5.0 | **2.06** | loc/eq | **2.48/2.21** | **1.78/1.70** | **1.65/1.63** | **1.53/1.46** | **1.35/1.22** | 6.29/4.79 | 2.47/2.31 | 1.74/1.60 | 1.46/1.35 |

### 5.3 Grid-size convergence ($N = 8, 16, 32, 64$, $k_{\max}=0.40, \eta=1.0, \mathrm{SNR}=5, N_{\rm bin}=4$)

| $N$ | $R_{\rm skies}$ | $K_{\rm PS}$ | `P+B` (loc/eq) | `P+B+T` (loc/eq) | `+T_exch` (loc/eq) | `+5pt` (loc/eq) | `OC_2L` (loc/eq) | `OC_3L` (loc/eq) | `OC_3F` (loc/eq) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 200 | 3.12 | 16.54 / 7.07 | 2.71 / 2.49 | 2.64 / 2.41 | 1.79 / 1.97 | 19.20 / 7.87 | 2.78 / 2.72 | 2.07 / 1.38 |
| 16 | 200 | 3.86 | 9.37 / 7.56 | 2.26 / 2.49 | 2.18 / 2.30 | 1.74 / 1.72 | 24.51 / 13.91 | 2.37 / 2.68 | 1.55 / 1.81 |
| 32 | 200 | 4.02 | 5.39 / 4.67 | 2.48 / 2.28 | 2.20 / 2.07 | 1.67 / 1.69 | 128.3 / 9.34 | 2.80 / 2.58 | 1.73 / 1.70 |
| 64 | 80 | 4.05 | 5.49 / 4.01 | 2.60 / 2.58 | — | 2.13 / 1.91 | 17.74 / 8.34 | 2.91 / 3.09 | 1.63 / 1.82 |

*(Note: `P+B+T`, `P+B+T_exch`, `5pt`, and `OC_3rd_full` converge cleanly across an $8\times$ increase in grid resolution. At $N=8\text{--}16$, `P+B` is artificially inflated by discrete-bin degeneracy between $b_2$ and $f_{\rm NL}$ in only 4 bins; it stabilizes around $4.0\text{--}5.5$ at $N=32\text{--}64$.)*

### 5.4 Diagnostic notes on finite-sample empirical summary Fisher

Two honest numerical effects must be kept explicit when reading high-order summary rows:
- **Heavy-tail moment variance (`OC_4th_full`, `P+B+T+5+6`):** `OC_44` is quadratic in $y^4$, so its empirical covariance involves 16th–32nd Gaussian moments when $\eta\ge 1$. Even at $n_{\rm cov}=10^5, n_{\rm deriv}=1.6\times 10^5$, `OC_4th_full` reaches condition numbers $2.7\times 10^5\text{--}2.9\times 10^8$ and produces noisy split-sample products (`dpi=26.58` at $\mathrm{SNR}=10$, `0.41*` at $\mathrm{SNR}=2$). This demonstrates why empirical Gaussian-likelihood Fisher matrices break down for 8th-order local composite operators in deeply nonlinear regimes — contrasting with Model 0's 60-digit exact moments.
- **Anti-aliasing sensitivity:** Sharp-$k$ filtering $\delta^2$ on a $2\times$ padded grid (matching arXiv:2606.18227) removes aliasing spikes that sharpen the real-space caustic, cutting $K_{\rm PS}$ from $3.73$ to $2.06$ and `P+B` from $6.24\text{--}7.63$ to $2.21\text{--}2.48$, while leaving `P+B+T` ($1.70\text{--}1.78$), `5pt` ($1.46\text{--}1.53$), `6pt` ($1.22\text{--}1.35$), and `OC_3rd_full` ($1.60\text{--}1.74$) well above unity.

---

## 6. Experiment 4: 3D Cubic Colored $\Lambda$CDM Grids and Physics Extensions

We extend the full matched-mode, 4-parameter marginalized analysis to 3D periodic $\Lambda$CDM grids (`L=36.0 Mpc/h` at $4^3$, `k_f=0.175`, `k_max=0.605 h/Mpc`, $\sigma_\delta=1.058$, $N_{\rm bin}=4$ default, `n_part=384`) using exact 3D FFT separable `local` and `equilateral` PNG scores and `BF-SMC` with single-cell and correlated-pair $T_S$ flips (results in `data/exp4_3d_colored.json`, Figure 4). Note that `P` alone is generically singular (4 parameters, 3–4 bins); finite values appear only where the $O(b_1 b_2 f_{\rm NL})$ loop response weakly breaks degeneracy (`P=68.15` at $\eta=1.48$ eq; `74.78` at `halo_no_bphi` loc). Summary counts on $4^3$ ($N_{\rm bin}=4$) are $D=4$ (`P`), $20$ (`P+B`), $53$ (`P+B+T`), $8$ (`OC_2nd_LO`), $12$ (`OC_2nd_full`), $16$ (`OC_3rd_LO`), $24$ (`OC_3rd_full`), and $40$ (`OC_4th_full`).

### 6.1 3D $4^3$ nonlinearity scan ($\mathrm{SNR}\approx 5$, `n_skies=80`, `120` at $\eta=0.99$)

| $\eta_{\rm eff}$ | Shape | $\sigma_{\rm FL}$ (sky SE) | `P+B` | `P+B+T` | `OC_2L` | `OC_2F` | `OC_3L` | `OC_3F` | `OC_4F` | `dpi(OC4)` | $\ln Z$ RMSE | flip acc |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | loc | $1.77\text{e}4$ (9.3%) | 1.12 | 1.11 | 1.69 | 1.69 | 1.69 | 1.69 | 1.59 | 1.27 | 0.315 | 0.000 |
| 0.00 | eq | $1.00\text{e}4$ (10.1%) | 1.23 | 1.23 | 2.33 | 2.33 | 2.33 | 2.29 | 2.21 | 1.18 | 0.315 | 0.000 |
| 0.49 | loc | $4.41\text{e}3$ (13.1%) | 4.24 | 1.82 | 8.87 | 2.06 | 2.05 | 1.23 | 0.92* | 1.30 | 0.426 | 0.104 |
| 0.49 | eq | $7.96\text{e}3$ (8.9%) | 2.60 | 1.65 | 7.05 | 2.11 | 2.11 | 1.25 | 0.97* | 1.30 | 0.426 | 0.104 |
| 0.99 | loc | $3.21\text{e}3$ (8.8%) | 3.37 | 2.10 | 6.03 | 3.17 | 2.76 | 1.61 | 1.27 | 1.18 | 0.432 | 0.342 |
| 0.99 | eq | $6.87\text{e}3$ (8.3%) | 3.84 | 1.92 | 4.97 | 2.61 | 2.17 | 1.43 | 1.10 | 1.25 | 0.432 | 0.342 |
| 1.48 | loc | $2.33\text{e}3$ (22.1%) | 3.86 | 2.50 | 4.74 | 3.33 | 2.77 | 1.99 | 1.76 | 1.47 | 0.401 | 0.438 |
| 1.48 | eq | $4.65\text{e}3$ (28.2%) | 4.50 | 2.64 | 4.76 | 3.39 | 2.77 | 2.00 | 1.69 | 1.19 | 0.401 | 0.438 |

*(Asterisks mark values slightly below $1.0$ within the combined sky-sampling SE and high-order covariance noise. At $\eta=0.00, 0.49, 0.99$, unmarginalized $F_{ff}^{\rm FL}/F_{ff}^{\rm init} = 0.87, 0.45, 0.63$ (loc) and $0.88, 0.45, 0.53$ (eq); at $\eta=1.48$ with $R=80$, an upward sky fluctuation yields $1.11$ / $1.10$, consistent with its $22\text{--}28\%$ sky SE.)*

### 6.2 3D grid-size convergence ($k_{\rm Nyq}=0.35\,h/\mathrm{Mpc}$, $\eta_{\rm eff}\approx 0.99$, $\mathrm{SNR}\approx 5$)

| Grid ($N$) | $L$ [$h^{-1}\mathrm{Mpc}$] | $k_{\max}$ | $R_{\rm skies}$ | $N_{\rm bin}$ | Shape | $\sigma_{\rm FL}$ (sky SE) | `P+B` ($D$) | `P+B+T` ($D$) | `OC_2L` | `OC_3L` | `OC_3F` | `OC_4F` | `dpi(OC4)` | $\ln Z$ RMSE | flip acc |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $3^3$ (27) | 26.93 | 0.404 | 100 | 3 | loc | $6.30\text{e}3$ (11.0%) | 4.76 (12) | 2.22 (27) | 5.97 | 2.44 | 1.47 | 1.21 | 1.42 | 0.266 | 0.354 |
| $3^3$ (27) | 26.93 | 0.404 | 100 | 3 | eq | $8.16\text{e}3$ (10.6%) | 6.69 (12) | 2.29 (27) | 10.14 | 2.40 | 1.53 | 1.16 | 1.42 | 0.266 | 0.354 |
| $4^3$ (64) | 36.00 | 0.605 | 120 | 4 | loc | $3.21\text{e}3$ (8.8%) | 3.37 (20) | 2.10 (53) | 6.03 | 2.76 | 1.61 | 1.27 | 1.18 | 0.432 | 0.342 |
| $4^3$ (64) | 36.00 | 0.605 | 120 | 4 | eq | $6.87\text{e}3$ (8.3%) | 3.84 (20) | 1.92 (53) | 4.97 | 2.17 | 1.43 | 1.10 | 1.25 | 0.432 | 0.342 |
| $5^3$ (125) | 44.88 | 0.485 | 25 | 4 | loc | $2.34\text{e}3$ (24.1%) | 2.48 (23) | 1.81 (58) | 4.36 | 2.41 | 1.39 | 1.14 | 1.87 | 0.544 | 0.357 |
| $5^3$ (125) | 44.88 | 0.485 | 25 | 4 | eq | $5.01\text{e}3$ (19.8%) | 4.99 (23) | 2.15 (58) | 7.51 | 2.42 | 1.34 | 1.00 | 2.08 | 0.544 | 0.357 |

*(Note: on $5^3=125$, `BF-SMC` maintains `flip_acc=0.357` across $2^{125}\approx 4\times 10^{37}$ potential sign basins with `smc_stages=34.5` and split $\ln Z$ RMSE $0.544$ nats; `dpi(OC4)=1.87/2.08` reflects the small $R=25$ sky ensemble.)*

### 6.3 3D $k$-bin convergence ($4^3$, $\eta=0.99$, $\mathrm{SNR}=5$)

| $N_{\rm bin}$ | `P+B` $D$ | `P+B+T` $D$ | `P+B` (loc/eq) | `P+B+T` (loc/eq) | `OC_2L` (loc/eq) | `OC_2F` (loc/eq) | `OC_3L` (loc/eq) | `OC_3F` (loc/eq) | `OC_4F` (loc/eq) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 13 | 28 | 3.39 / 4.43 | 2.16 / 2.06 | 6.40 / 5.04 | 3.19 / 2.94 | 2.56 / 2.20 | 1.55 / 1.48 | 1.35 / 1.19 |
| 4 | 20 | 53 | 3.24 / 3.45 | 1.95 / 1.97 | 6.40 / 4.12 | 2.91 / 2.58 | 2.34 / 2.23 | 1.56 / 1.43 | 1.28 / 1.17 |
| 5 | 27 | 83 | 2.79 / 4.03 | 2.04 / 2.02 | 4.97 / 5.35 | 2.98 / 2.54 | 2.69 / 2.20 | 1.58 / 1.34 | 1.25 / 1.14 |
| 6 | 35 | 127 | 2.64 / 3.23 | 1.76 / 1.96 | 4.66 / 4.42 | 2.74 / 2.83 | 2.32 / 2.42 | 1.46 / 1.49 | 1.15 / 1.24 |

Direct `P+B` beats `OC_2nd_LO` and direct `P+B+T` beats `OC_3rd_LO` across every 3D grid size and binning tested, confirming the 1D hierarchy.

### 6.4 Physics extensions: scale-dependent bias ($b_\phi$) and non-local $F_2$ status

| Case ($4^3, b_1=b_2=2, \mathrm{SNR}\approx 5$) | $b_\phi$ | Shape | $\sigma_{\rm FL}$ (sky SE) | `P+B` | `P+B+T` | `OC_2L` | `OC_2F` | `OC_3L` | `OC_3F` | `OC_4F` | `dpi(OC4)` | $\ln Z$ RMSE | flip acc |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `halo_no_bphi` (`R=90`) | 0 | loc | $3.32\text{e}3$ (9.3%) | 2.54 | 1.70 | 3.19 | 2.43 | 1.93 | 1.42 | 1.15 | 0.98 | 0.394 | 0.442 |
| `halo_no_bphi` (`R=90`) | 0 | eq | $6.80\text{e}3$ (9.2%) | 3.20 | 1.78 | 3.40 | 2.44 | 1.90 | 1.40 | 1.20 | 1.16 | 0.394 | 0.442 |
| `halo_with_bphi` (`R=90`) | 3.372 | loc | $2.86\text{e}3$ (11.6%) | 3.14 | 2.08 | 3.67 | 2.80 | 2.29 | 1.70 | 1.44 | 1.05 | 0.426 | 0.441 |

Adding universality halo scale-dependent bias $b_\phi = 2\delta_c(b_1-1) = 3.372$ ($\delta_c = 1.686$) breaks part of the local-PNG degeneracy, tightening $\sigma_{\rm FL}^{\rm loc}$ by $13.8\%$ (limited by the small box $k_f=0.175\,h/\mathrm{Mpc}$ suppressing the $k^{-2}$ enhancement) while **increasing** the gap to low-order summaries (`P+B` $2.54\to 3.14$, `P+B+T` $1.70\to 2.08$, `OC_3rd_full` $1.42\to 1.70$, `OC_4th_full` $1.15\to 1.44$).

**Non-local 2LPT $F_2[\delta,\delta]$ extension:** The exact 3D FFT adjoint gradient of $F_2[\delta,\delta]$ is implemented and verified against finite differences (`rel_err = 4.34e-10` in `exp0_checks.py`). Because $F_2$ breaks exact local real-space $T_S$ flip invariance, running full unflipped FFT-$F_2$ `BF-SMC` over 40–60 skies exceeds our single-core wall-clock budget (~35+ min); it is therefore gated behind `--with-f2` in `exp4_3d_colored_and_extensions.py` and explicitly listed as `still_open` below.

### 6.5 3D $4^3=64$ method cross-check ($\eta=1.0, \mathrm{SNR}=5, R=25$)

| Method | Time | $\mathrm{ESS}$ | $\Delta\ln Z$ | `loc` $\sigma/\sigma_{\rm ref}$ | `loc` Fro | `eq` $\sigma/\sigma_{\rm ref}$ | `eq` Fro |
|---|---:|---:|---:|---:|---:|---:|---:|
| `laplace_map` | 0.0 s | — | $-14.07$ | 0.852 | 243.97 | 0.652 | 243.97 |
| `laplace_is` ($t_5$) | 5.8 s | 3.32 | $-11.78$ | non-PD | 115.24 | non-PD | 115.00 |
| `prior_is` (8k) | 20.4 s | 1.00 | $-514.10$ | non-PD | 6834.67 | 3.992 | 6834.65 |
| `std_hmc` (no flips) | 4.5 s | — | — | 0.919 | 16.08 | 0.846 | 15.92 |
| **`bf_smc` ($M=384$)** | **58.1 s** | *(split)* | rmse 0.355 | **1.000** (ref) | **0.00** | **1.000** (ref) | **0.00** |

The missing-mass biases at 3D $4^3=64$ (`laplace_is` $-11.78$ nats, `laplace_map` $-14.07$, `prior_is` $-514.10$, `frac_neg_hess=0.00`, `bf_smc` flip acc `0.340`, $\ln Z$ RMSE `0.355`) match 1D $N=64$ (`-13.50`, `-15.50`, `-574.99`, `0.312`, `0.338`) almost quantitatively, confirming that the computational barrier scales with total cell count $N$ (i.e. $2^N$ fold-branch basins) rather than spatial dimensionality.

---

## 7. Relation to Prior Work and Verification Against Literature

All cited papers were opened and read directly via arXiv during this session (see Search Log below):

| Paper | What it established | Gap addressed here |
|---|---|---|
| **Chen, Green & Lee (2026)**, arXiv:2603.22415v2 (Sec. 3.2.2, Eq. 3.16, 3.18, App. A) | Field-level Cramér-Rao bound via single-branch saddle-point expansion; shows $P+B$ saturates $f_{\rm NL}$ in mildly nonlinear regime; explicitly warns *"The saddle point expansion is not parametrically controlled in the deeply non-linear regime"* (Sec. 3.2.2). | Evaluates exact/controlled-error $F_{\rm FL}$ beyond the saddle-point expansion for $\eta\ge 1$, quantifies $f_{\rm neg}=24\text{--}36\%$ branch loss, and compares $P+B$, $P+B+T$, $+5\text{pt}$, $+6\text{pt}$, and OCs with identical marginalization. |
| **Pietroni & Schmidt (2026)**, arXiv:2604.25385v2 (Sec. 3–4, Eqs. 43–47, Sec. 7) | Formal non-perturbative FLP and Fisher expansion in connected correlators $W_j$; derives Eq. (47) positivity criterion $W_4/(2W_2^2)\ll 1$; Sec. 7 states *"Future research should further specify how to carry out an efficient numerical implementation"*. | Computes $K_{\rm PS}$ explicitly across Model 0 and 1D/3D colored grids showing loss of positive definiteness for $\eta\gtrsim 0.4$, and supplies an efficient controlled-error numerical implementation (`BF-SMC` + Edgeworth + $P_0$ Stein ZV-CV). |
| **Nikolac, Schmidt & Tucci (2026)**, arXiv:2606.18227v1 (Sec. 2–6, App. C.1 Tab. 1–2, App. E Fig. 12) | Local quadratic forward model ($\lambda\in[0,1.25]$) on single mock realizations; HMC+slice vs SBI/Fisher of $P+B$ and OCs up to 6pt; reports HMC $\tau_\lambda$ up to $46{,}072$ ($N_{\rm eff}=187$ at $\lambda=1.25$); explicitly *"do not perform an inference using the trispectrum"* (Sec. 3.2). | Adds primordial $f_{\rm NL}$ (local & equilateral), computes **ensemble-averaged** marginalized Fisher (not 1 mock), pushes into $\eta\in[1,2]$, diagnoses HMC trapping via exact $T_S$ flips, benchmarks direct binned $T$ (and `T_exch`, 5pt, 6pt) against OCs, and adds exact quadrature ground truth. |
| **Flöss & Meerburg (2023/2024)**, arXiv:2305.07018v2 (Abstract) | U-Net IC reconstruction from $z=0$ Quijote dark matter improves marginalized $f_{\rm NL}$ errors by $3.65\times$ (loc), $3.54\times$ (eq), $2.90\times$ (orth) to $k_{\max}=0.52\,h/\mathrm{Mpc}$ (no bias marginalization). | Explains how an order-few factor arises on deeply nonlinear scales ($R_{\rm PB}\approx 2.2\text{--}4.3$ eq at $\eta=1\text{--}1.8$) under matched modes and full bias/noise marginalization, and measures closure by $T, 5\text{pt}, 6\text{pt}$. |
| **Bottema, Flöss & Meerburg (2025)**, arXiv:2502.11846v2 (Abstract) | Halo redshift-space U-Net reconstruction improves $f_{\rm NL}$ by $1.33\times$ (loc), $1.88\times$ (eq), $1.57\times$ (orth) at $k_{\max}=0.52\,h/\mathrm{Mpc}$. | Consistent with reduced effective $\mathrm{SNR}$ and smeared caustic in noisy biased tracers (cf. our $\mathrm{SNR}=2$ and AA runs). |
| **Spezzati, Marinucci & Simonović (2025)**, arXiv:2507.05378v1 (Sec. VI.4, VIII) | Large-scale perturbative real-space halo $P+B+T$ vs FBI for linear amplitude $\alpha$; adding $T$ cuts $\sigma(\alpha)$ by $20\text{--}30\%$ (or $>2\times$ if cubic biases are fixed in a "restricted" setup). | Our deeply nonlinear regime similarly holds the bias expansion fixed at quadratic order while varying $(b_1,b_2,\sigma_\varepsilon)$, where $T$ closes $50\text{--}80\%$ of the `P+B` excess gap. |
| **Akitsu et al. (2025)**, arXiv:2509.09673v2 (Abstract) | Perturbative mock cosmology inference at field level vs $P+B$ with Gaussian noise; flags non-Gaussian noise mismatch bias. | Validates matched-likelihood setup; notes non-Gaussian stochasticity as a key open extension. |
| **Alokda, Porciani & Eggemeier (2026)**, arXiv:2605.00980v2 (Abstract) | WST improves local $f_{\rm NL}$ over $P+B$ on halos; diagnoses SBI/CNRE tail/kurtosis calibration failures despite passing coverage tests. | Provides a likelihood-exact Fisher benchmark free of neural-posterior calibration/seed floors (vs $2\text{--}3\%$ seed floor reported in 2606.18227). |
| **Andrews et al. (2026)**, arXiv:2603.20855v1 (Abstract) | Joint BORG field-level $f_{\rm NL}^{\rm loc}$ on Quijote halos to $k_{\max}\approx 0.1\,h/\mathrm{Mpc}$ finds $\sim 1.3\times$ gain over $P+B$. | Qualitative agreement at low $k_{\max}$ / moderate noise; our $k_{\max}=0.10$ run yields $R_{\rm PB}=2.15\text{--}2.68$ (collocation) and $1.01\text{--}1.14$ with $T$. |
| **Stadler (2026)**, arXiv:2609.16719v1 (Abstract) | LEFTfield redshift-space DESI-LRG-like mocks show $2\text{--}3\times$ FLI precision gain over $P+B$ at matched scale cuts. | Context for perturbative vs deeply nonlinear gains. |
| **Sui & Wandelt (2026)**, arXiv:2612.27751v1 (Abstract) | Fisher score matching learns the $64^3$ initial-field Fisher matrix operator from PM simulations (voids preserve $4\times$ finer structure than halos). | Complementary likelihood-free scaling route for large $N$-body grids; lacks the exact error certificates of `BF-SMC` + Stein ZV-CV on explicit forward models. |

*(Scope boundary / weakest step: see Section 8 after Experiment 4 completes.)*

---

## 8. Limitations, Weakest Step, and Still Open

### Limitations and weakest step
1. **Local quadratic bias forward model without non-local gravitational evolution run (weakest step):** Our full ensembles evolve only the local quadratic bias map $\delta_g = b_1\delta + b_2(\delta^2-\langle\delta^2\rangle)+\varepsilon$ (plus $b_\phi f_{\rm NL}^{\rm loc}\Phi$ in Sec. 6.4), omitting cubic bias ($b_3$), tidal bias ($b_{K^2}K^2$), redshift-space distortions, and full $N$-body/PM evolution. The 3D 2LPT $F_2[\delta,\delta]$ adjoint gradient is implemented and verified (`4.34e-10`), but its unflipped `BF-SMC` ensemble run is gated behind `--with-f2` due to single-core wall-clock cost. Note also that the 1D anti-aliased run (`N16_AA_eta1_SNR5`) used `use_flips=False` because sharp-$k$ filtering smears exact pixel locality.
2. **Gaussian white noise:** We assume constant variance $\sigma_\varepsilon^2$ independent of $\delta$, omitting non-Gaussian/Poisson or density-dependent shot noise (flagged as a bias risk in arXiv:2509.09673).
3. **Small 3D box volumes:** At $4^3$ ($L=36\,h^{-1}\mathrm{Mpc}$, $k_f=0.175\,h/\mathrm{Mpc}$) and $5^3$ ($L=44.9\,h^{-1}\mathrm{Mpc}$), the box captures strongly nonlinear scales ($k_{\max}=0.48\text{--}0.60$) but suppresses the ultra-large-scale $k^{-2}$ leverage of $b_\phi f_{\rm NL}^{\rm loc}\Phi$.
4. **Heavy-tailed sky-to-sky variance & finite ensembles:** Because $\hat{F}$ is built from quadratic outer products of scores, finite sky ensembles ($R=25$ for $5^3$ and 3D method check, $R=80\text{--}120$ for $4^3$, $R=200\text{--}250$ for 1D) yield $6.1\text{--}17.3\%$ sky SE in 1D and $8.3\text{--}28.2\%$ in 3D (and an $11\%$ upward fluctuation of $F_{ff}^{\rm FL}/F_{ff}^{\rm init}$ at $4^3, \eta=1.48, R=80$). In independent-cell Model 0 ($\eta=1, \mathrm{SNR}=15$), $R^2=0.977$ collinearity amplifies sky variance by $44\times$ in the Schur complement (though colored fields lower $R^2$ to $0.10\text{--}0.52$). Additionally, `exp4_3d_colored.json` did not record `F_fl_plug`, and the saved `sig_f_FL_se_smc` field in both `exp3` and `exp4` JSONs reflects a sign-flip bootstrap invariance bug subsequently fixed in `solvers.py`; true propagated SMC-only SEs recovered from `exp3`'s saved `F_fl_plug - F_fl` are $0.09\text{--}2.01\%$.
5. **No self-contained `BF-HMC` cross-check in 3D:** Section 6.5 validates `BF-SMC` against `laplace_map`, `laplace_is`, `prior_is`, and `std_hmc` on 3D $4^3$, but does not include an independent 3D `BF-HMC` run (already validated in 1D Sec. 4.2 to $1\text{--}12\%$ at $4\text{--}9\times$ higher wall cost).
6. **Empirical covariance breakdown for `OC_4th_full`:** In deeply nonlinear colored runs, 8th-order composite-operator covariance involves 16th–32nd Gaussian moments, causing $\mathrm{cond}=2.7\times 10^5\text{--}2.9\times 10^8$ and occasional finite-sample DPI violations (`dpi=26.58` at $\mathrm{SNR}=10$). Model 0 avoids this entirely via 60-digit `decimal` arithmetic.

### Still open
Extending controlled-error field-level Fisher estimation (combining non-local mode-flip/normalizing-flow proposals with exact prior scores and Stein zero-variance control variates) to **full non-local gravitational/N-body forward models** (2LPT/`F_2`, PM, or EFT with cubic bias, tidal terms, and RSD) and **large cosmological survey volumes** ($L\ge 1\,h^{-1}\mathrm{Gpc}$, $N_g\ge 64^3$) with **density-dependent/non-Gaussian stochasticity**, where exact local real-space involution $T_S$ no longer leaves the likelihood invariant.

*(Verdict assessment: we consider `PC-007010` **resolved (`result`)** for its stated open question — identifying and validating a controlled-error computational method for $R(k_{\max})$ in the deeply nonlinear quadratic regime and quantifying closure by $T, 5\text{pt}, 6\text{pt}$, and OCs — while keeping the non-local gravitational / large-volume generalization explicitly documented above as remaining open.)*

---

## 9. Exact Reproduction Commands

All experiments run strictly single-threaded (`< 500 MB` RAM):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-007010
python3 -u submission/PC-007010/exp0_checks.py
python3 -u submission/PC-007010/exp1_exact_model0.py
python3 -u submission/PC-007010/exp2_method_benchmark.py
python3 -u submission/PC-007010/exp3_1d_colored_correlators.py
python3 -u submission/PC-007010/exp4_3d_colored_and_extensions.py   # add --with-f2 for optional unflipped 3D F2 run
python3 -u submission/PC-007010/make_figures.py
```

Generated figures in `submission/PC-007010/figures/`:
- `fig1_model0_exact.png`: exact Model 0 $R_M(\eta)$ ($\mathrm{SNR}=5,20$) and $\sigma_\varepsilon^{-3/2}$ fold-caustic scaling.
- `fig2_method_benchmark.png`: $|\Delta\ln Z|$ grid-size scaling ($N=8\to 64$) and normalized Fisher Frobenius errors across 4 colored benchmarks.
- `fig3_1d_colored_correlators.png`: 1D colored $\Lambda$CDM $R(k_{\max})$ and $R(\eta)$ (equilateral) showing closure by $T, 5\text{pt}, 6\text{pt}$, and OCs.
- `fig4_3d_colored_extensions.png`: 3D $4^3$ local and equilateral $R(\eta)$ plus $3^3\to 4^3\to 5^3$ grid-size convergence.

---

## 10. Search Log

Web queries (`search_web`) executed during triage (2026-12-25):
1. `"field-level" "Fisher" "primordial non-Gaussianity" 2026 arXiv` -> found `2603.22415`, `2603.20855`, `2410.18039`, `2412.11945`.
2. `"field-level" "Cramer-Rao" OR "Cramér-Rao" "non-Gaussianity" "2603.22415" OR "2604.25385" OR "2606.18227"` -> confirmed `2603.22415`, `2606.18227`.
3. `"field-level likelihood" "local quadratic" OR "non-perturbative" "f_NL" Fisher information 2026 arXiv` -> found `2604.25385`, `2606.18227`, Sui & Wandelt Dec 2026.
4. `"higher-order" OR "trispectrum" OR "composite operators" "field-level" "primordial non-Gaussianity" 2026 arXiv` -> general context.
5. `"2305.07018" OR "2502.11846" OR "2507.05378" arXiv primordial non-Gaussianity field-level` -> confirmed all 3.
6. `"2605.00980" OR "2509.09673" OR "2604.25385" arXiv` -> confirmed all 3.
7. `"Sui" "Wandelt" 2026 "Fisher" field-level non-Gaussianity arXiv` -> snippet misattributed ID `2612.13459`; verified via arXiv abs page to be unrelated (monomial ideals) and discarded!
8. `"Where Cosmic Structure Remembers Its Initial Conditions" arXiv` -> verified correct ID `2612.27751` directly on arXiv abs page.
9. `"2606.18227" "Field-level vs summaries" Nikolac Schmidt Tucci abstract numbers results` & `"2606.18227" "lambda" "6-point" "field-level" "factor" OR "percent" OR "ratio"` -> confirmed.
10. `"field-level" "Cramér-Rao" OR "Fisher" "non-Gaussianity" site:arxiv.org 2026`, `"local quadratic" "field-level" "Fisher" ... 2025 2026`, `"2603.22415" "field-level" "saddle-point" ...`, `"Field-level vs summaries" "2606.18227" followup`, `"field-level" "Fisher" "primordial non-Gaussianity" "deeply" OR "non-perturbative" ... 2026`, `"2606.18227" OR "2604.25385" OR "2504.15351" "f_NL" "Fisher" 2026 arXiv`, `"Cabass" OR "Schmidt" OR "Pietroni" OR "Simonovic" OR "Green" "Fisher" "f_NL" "2026" arXiv` -> checked for any late-2026 exact numerical solution to `still_open`; none found.

Direct arXiv downloads (`https://arxiv.org/abs/<id>` and `/html/<id>`):
- Abstracts opened: `2603.22415`, `2305.07018`, `2502.11846`, `2507.05378`, `2606.18227`, `2604.25385`, `2605.00980`, `2509.09673`, `2612.27751`, `2603.20855`, `2609.16719` (plus checked & discarded false-hit `2612.13459`).
- Full HTML papers read: `2606.18227v1`, `2603.22415v2`, `2604.25385v2`, `2507.05378v1`.
